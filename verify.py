"""Rebuild the binary code and check its witness and weight-31 coverage."""

import csv
import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def popcount(value):
    return bin(value).count("1")


popcount = getattr(int, "bit_count", popcount)


def load(path):
    return json.loads((ROOT / path).read_bytes())


def digest(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def bits(sites, n):
    assert len(sites) == len(set(sites)) and all(0 <= i < n for i in sites)
    return sum(1 << i for i in sites)


def reduce_row(row, pivots):
    while row:
        pivot = pivots.get(row.bit_length() - 1)
        if pivot is None:
            break
        row ^= pivot
    return row


def basis(rows):
    pivots = {}
    for row in rows:
        if residual := reduce_row(row, pivots):
            pivots[residual.bit_length() - 1] = residual
    return pivots


def build_rows(design, coordinate_map):
    m, period = design["m"], design["P"]
    a1, a2 = design["a"]
    b1, b2 = design["b"]
    v, w = (0, a1, a1, a2, a2, 0), (0, 0, b1, b1, b2, b2)
    shifts = (([0] * 6, [a + b for a, b in zip(v, w)]), (v, w))
    slots, incidence = [], [[defaultdict(list) for _ in range(6 * period)] for _ in range(2)]
    symbol_rows = [[], []]
    for side, pair in enumerate(shifts):
        for offsets in pair:
            for position in range(period):
                row = []
                for col, offset in enumerate(offsets):
                    symbol = col * period + (position - offset) % period
                    index = len(slots)
                    incidence[side][symbol][len(symbol_rows[side])] = index
                    row.append(index)
                    slots.append(symbol)
                symbol_rows[side].append(row)
    intersections = defaultdict(list)
    for x, z in zip(*incidence):
        for (r, i), (s, j) in itertools.product(x.items(), z.items()):
            intersections[r, s].append((i, j))
    parent = list(range(len(slots)))

    def root(i):
        while i != parent[i]:
            i = parent[i]
        return i

    for pair in intersections.values():
        (i, j), (k, l) = pair
        parent[root(i)] = root(l)
        parent[root(k)] = root(j)
    groups = defaultdict(list)
    for edge in range(len(slots)):
        groups[root(edge)].append(edge)
    assert len(groups) == len(design["labels"]) == 52
    coefficients = [0] * len(slots)
    for group, coefficient in zip(groups.values(), design["labels"]):
        for edge in group:
            coefficients[edge] = coefficient
    modulus = 2 * m + 1

    def atom(i):
        j = min(i % modulus, -i % modulus)
        return 1 << (j - 1) if j else 0

    def multiplication_support(coefficient):
        for column in range(m):
            value = atom(coefficient + column + 1) ^ atom(coefficient - column - 1)
            for row in range(m):
                if (value >> row) & 1:
                    yield row, column

    output = []
    for side, rows in enumerate(symbol_rows):
        physical_rows = []
        for row in rows:
            physical = [0] * m
            for edge in row:
                for i, j in multiplication_support(coefficients[edge]):
                    if side:
                        i, j = j, i
                    physical[i] |= 1 << coordinate_map[slots[edge] * m + j]
            physical_rows.extend(physical)
        output.append(physical_rows)
    return output


def read_matrix(name, n):
    with (ROOT / name).open() as f:
        width, checks, generators = map(int, next(f).split())
        assert width == n
        rows = []
        for line in f:
            size, *support = map(int, line.split())
            assert size == len(support)
            rows.append(bits(support, n))
    assert len(rows) == checks + generators
    return rows[:checks], rows[checks:]


def xor_group(rows):
    value = 0
    for row in rows:
        value ^= row
    return value


def verify_code(manifest):
    settings = manifest["settings"]
    assert digest("data/code.json") == settings["code_sha256"]
    for name, value in settings["input_sha256"].items():
        assert digest(f"data/{name}") == value
    code = load("data/code.json")
    design = load("data/design.json")
    n, period = code["n"], code["cyclic_period"]
    coordinate_map = load("data/s26-w29-coordinate-map.json")
    assert n == 4056 and period == design["P"] == design["m"] == 26
    assert sorted(coordinate_map) == list(range(n))
    hx, hz = [[bits(row, n) for row in code[key]] for key in ("hx", "hz")]
    assert [hx, hz] == build_rows(design, coordinate_map)
    assert all(popcount(x & z) % 2 == 0 for x in hx for z in hz)
    bx, bz = basis(hx), basis(hz)
    assert len(bx) == len(bz) == 1352 and n - len(bx) - len(bz) == 1352
    assert [max(map(popcount, rows)) for rows in (hx, hz)] == [12, 12]
    maxima = []
    for rows, pivots in ((hx, bx), (hz, bz)):
        maxima.append(max(sum((r >> q) & 1 for r in rows) for q in range(n)))
        for support in rows:
            row = sum(1 << (q // period * period + (q + 1) % period)
                      for q in range(n) if support >> q & 1)
            assert reduce_row(row, pivots) == 0
    extra = []
    for rows in (hx, hz):
        added = [xor_group(rows[i:i + period]) for i in range(0, len(rows), period)]
        assert len(added) == 52 and all(popcount(value) == 6 for value in added)
        extra.append(rows + added)
    assert read_matrix("data/X.mat", n) == (hz, hx)
    assert read_matrix("data/Z.mat", n) == (hx, hz)
    assert read_matrix("data/X-aug.mat", n) == (extra[1], extra[0])
    assert read_matrix("data/Z-aug.mat", n) == (extra[0], extra[1])
    witness = load("evidence/independent-audit.json")["verified_witness"]
    assert witness["code_sha256"] == settings["code_sha256"] and witness["side"] == "X"
    word = bits(witness["support"], n)
    assert popcount(word) == witness["weight"] == 34
    assert all(popcount(z & word) % 2 == 0 for z in hz)
    assert reduce_row(word, bx)
    return maxima


def verify_cover():
    with gzip.open(ROOT / "evidence/coverage-w31.tsv.gz", "rt", encoding="utf-8") as f:
        manifest = json.loads(next(f))
        assert manifest == load("evidence/manifest.json")
        levels = manifest["levels"]
        assert levels == [2048, 16384, 131072, 1048576, 8388608]
        assert manifest["cutoff"] == 31 and manifest["audit"]["bound"] == 32
        assert manifest["audit"] == load("evidence/latest-audit.json")
        partitions = {"X": set(), "Z": set()}
        sums, owned, frontiers = defaultdict(int), defaultdict(int), defaultdict(set)
        for entry in csv.DictReader(f, delimiter="\t"):
            side = entry["side"]
            level, residue, roots, count, completed, frontier, common = (
                int(entry[key]) for key in
                ("level", "residue", "roots", "owned", "completed", "frontier", "common_nodes")
            )
            assert 0 <= level < len(levels) and 0 <= residue < levels[level]
            assert roots == 156 and 0 <= count == completed <= frontier
            assert (level, residue) not in partitions[side]
            partitions[side].add((level, residue))
            sums[side] += levels[-1] // levels[level]
            owned[side] += count
            frontiers[side].add((frontier, entry["digest"], common))
    counts = {}
    for side, leaves in partitions.items():
        for level, residue in leaves:
            assert not any((i, residue % levels[i]) in leaves for i in range(level))
        assert sums[side] == levels[-1]
        ((frontier, fingerprint, _),) = frontiers[side]
        assert owned[side] == frontier
        counts[side] = {"leaves": len(leaves), "frontier_seen": frontier, "frontier_digest": fingerprint}
    assert counts == manifest["audit"]["coverage"]
    assert sum(x["leaves"] for x in counts.values()) == manifest["compact_receipt_count"]
    return manifest, counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions to be enabled.")
    manifest, counts = verify_cover()
    maxima = verify_code(manifest)
    print(json.dumps({"status": "PASS", "code_sha256": manifest["settings"]["code_sha256"],
                      "n": 4056, "k": 1352, "max_column_weights": maxima,
                      "verified_witness_weight": 34, "weight31_coverage": counts}, indent=2))
