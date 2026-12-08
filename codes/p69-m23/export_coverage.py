"""Extract the completed weight-29 residues from the original read-only archive."""

import csv
import gzip
import hashlib
import io
import json
import sqlite3
import struct
import sys
import zlib
from pathlib import Path


EVIDENCE = Path(__file__).resolve().parent / 'evidence'
CUTOFF = 29
LEVEL_COUNT = 6
FIELDS = ('side', 'level', 'residue', 'roots', 'owned', 'frontier', 'digest', 'common_nodes')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def transcript(receipt, stdout, stderr, origin):
    if origin == 'linux-zlib-v1':
        packet = zlib.decompress(receipt)
        receipt_len, stdout_len = struct.unpack_from('>II', packet)
        end_receipt = 8 + receipt_len
        end_stdout = end_receipt + stdout_len
        assert end_stdout <= len(packet)
        return packet[8:end_receipt], packet[end_receipt:end_stdout], packet[end_stdout:]
    return receipt, stdout, stderr


def export(snapshot, target):
    audit = json.loads((EVIDENCE / 'audit-w29.json').read_text())
    campaigns = [json.loads((EVIDENCE / f'campaign-w29-l{level}.json').read_text())
                 for level in range(LEVEL_COUNT)]
    levels = [campaign['config']['shards'] for campaign in campaigns]
    manifest = {'audit': audit, 'levels': levels, 'roots': 138, 'split_weight': 6}
    database = snapshot.resolve().as_uri() + '?mode=ro&immutable=1'
    with sqlite3.connect(database, uri=True) as db, gzip.GzipFile(
        filename='', fileobj=target, mode='wb', compresslevel=6, mtime=0
    ) as archive, io.TextIOWrapper(archive, encoding='utf-8', newline='') as stream:
        excluded = set(db.execute(
            "SELECT l,s,i FROM tasks WHERE w=? AND status='excluded'", (CUTOFF,)
        ))
        assert not db.execute(
            "SELECT 1 FROM tasks WHERE w=? AND status NOT IN ('excluded','split') LIMIT 1",
            (CUTOFF,)
        ).fetchone()
        stream.write(json.dumps(manifest, sort_keys=True) + '\n')
        output = csv.writer(stream, delimiter='\t', lineterminator='\n')
        output.writerow(FIELDS)
        attempts = 0
        for level, side, residue, receipt, stdout, stderr, origin in db.execute(
            'SELECT l,s,i,receipt,stdout,stderr,origin FROM attempts WHERE w=? ORDER BY id',
            (CUTOFF,)
        ):
            attempts += 1
            raw, stdout, stderr = transcript(receipt, stdout, stderr, origin)
            receipt = json.loads(raw)
            terminal = receipt.get('terminal')
            if not terminal or terminal.get('status') != 'excluded':
                continue
            key = (level, side, residue)
            excluded.remove(key)
            campaign = campaigns[level]
            config = campaign['config']
            assert receipt['returncode'] == 0 and receipt['hard_timeout'] is False
            assert digest(stdout) == receipt['stdout_sha256']
            assert digest(stderr) == receipt['stderr_sha256']
            assert terminal == json.loads(stdout.splitlines()[-1])
            assert receipt['code_sha256'] == campaign['code_sha256'] == audit['search_code_sha256']
            assert receipt['sector'] == side and receipt['shard'] == residue
            assert receipt['source_sha256'] == campaign['engine']['source_sha256']
            assert receipt['executable_sha256'] == campaign['engine']['executable_sha256']
            assert receipt['input_sha256'] == campaign['input_sha256'][side]
            assert receipt['symmetry_sha256'] == campaign['symmetry_sha256'][side]
            assert terminal['W'] == terminal['effective_W'] == config['cutoff'] == CUTOFF
            assert terminal['shard'] == residue and terminal['shards'] == levels[level]
            assert terminal['split_weight'] == config['split_weight'] == manifest['split_weight']
            assert terminal['roots_completed'] == manifest['roots']
            assert terminal['partition'] == 'hash_prefix_v1'
            output.writerow((side, level, residue, terminal['roots_completed'],
                             terminal['frontier_owned'], terminal['frontier_seen'],
                             terminal['frontier_digest'], terminal['common_nodes']))
        assert attempts == audit['attempts_read_back'] and not excluded


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Verification requires Python assertions to be enabled.')
    export(Path(sys.argv[1]), sys.stdout.buffer)
