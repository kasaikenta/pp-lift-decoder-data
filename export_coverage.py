"""Extract the weight-31 execution receipts from the completed SQLite snapshot."""

import argparse
import gzip
import io
import json
import sqlite3
import sys
import zlib
from pathlib import Path


LEVELS = (2048, 16384, 131072, 1048576, 8388608)


def export(database, stream):
    uri = database.resolve().as_uri() + "?mode=ro"
    with sqlite3.connect(uri, uri=True) as connection:
        settings = {key: json.loads(value) for key, value in connection.execute(
            "select key,value from meta where key in "
            "('code_sha256','solver_sha256','status','input_sha256','lower','upper')"
        )}
        assert settings["status"] == "lower_bound_reached" and settings["lower"] == 32
        assert settings["upper"] == 34
        audit = json.loads(connection.execute("select record from audits where w=31").fetchone()[0])
        assert audit["complete"] and audit["code_sha256"] == settings["code_sha256"]
        assert connection.execute("select count(*) from tasks where status='active'").fetchone() == (0,)
        assert connection.execute("select count(*) from tasks where w>=32").fetchone() == (0,)
        total = connection.execute("select count(*) from tasks where w=31 and status='excluded'").fetchone()[0]
        records = connection.execute(
            "select l,s,i,record from attempts where w=31 and status='excluded'"
        )
        print(json.dumps({"cutoff": 31, "levels": LEVELS, "settings": settings,
                          "compact_receipt_count": total, "audit": audit}, sort_keys=True), file=stream)
        print("side\tlevel\tresidue\troots\towned\tcompleted\tfrontier\tdigest\tcommon_nodes", file=stream)
        exported = 0
        for level, side, residue, packed in records:
            document = json.loads(zlib.decompress(packed))
            terminal = document["terminal"]
            assert document["returncode"] == 0 and not document["witnesses"]
            assert document["sector"] == side and document["solver_sha256"] == settings["solver_sha256"]
            assert (terminal["W"], terminal["shard"], terminal["shards"], terminal["split_weight"]) == (
                31, residue, LEVELS[level], 6)
            assert terminal["status"] == "excluded" and terminal["partition"] == "hash_prefix_v1"
            assert terminal["continuation_used"] and terminal["roots_completed"] == 156
            assert terminal["frontier_owned"] == terminal["completed_subtrees"]
            print(side, level, residue, terminal["roots_completed"], terminal["frontier_owned"],
                  terminal["completed_subtrees"], terminal["frontier_seen"], terminal["frontier_digest"],
                  terminal["common_nodes"], sep="\t", file=stream)
            exported += 1
        assert exported == total


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    args = parser.parse_args()
    with gzip.GzipFile(fileobj=sys.stdout.buffer, mode="wb", mtime=0) as compressed:
        with io.TextIOWrapper(compressed, encoding="utf-8", newline="\n") as output:
            export(args.database, output)
