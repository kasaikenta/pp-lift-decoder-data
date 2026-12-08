"""Verify the P69 and GF(512) constructions, witnesses and archived coverage."""

import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

from verify import basis, bits, popcount, read_matrix, reduce_row, xor_group


ROOT = Path(__file__).resolve().parent
CODES = ROOT / 'codes'


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def folded(index, prime):
    return min(index % prime, -index % prime)


def rebuild(design, reference):
    period, degree = design['P'], design['m']
    prime = 2 * degree + 1
    step = design['frobenius_step']
    shifts = design['shifts_X0_X1_Z0_Z1']
    labels = design['base_beta_indices_1_based_X0_X1_Z0_Z1']
    assert period % degree == 0 and pow(2, degree, prime) in (1, prime - 1)
    assert len({folded(pow(2, exponent, prime), prime) for exponent in range(degree)}) == degree

    def block(coefficient):
        for j in range(1, degree + 1):
            for i in (folded(coefficient + j, prime), folded(coefficient - j, prime)):
                if i:
                    yield i - 1, j - 1

    result = [[], []]
    for group, (offsets, seeds) in enumerate(zip(shifts, labels)):
        side = group // 2
        for r in range(period):
            binary_rows = [0] * degree
            for j, (offset, seed) in enumerate(zip(offsets, seeds)):
                t = (r - offset) % period
                coefficient = folded(seed * pow(2, step * r, prime), prime)
                for input_row, input_column in block(coefficient):
                    i, a = (input_column, input_row) if side else (input_row, input_column)
                    binary_rows[i] ^= 1 << ((j * period + t) * degree + a)
            result[side].extend(binary_rows)
    assert result == reference


def syndrome(rows, word):
    return all(popcount(row & word) % 2 == 0 for row in rows)


def verify_matrix(directory):
    code = load(directory / 'code.json')
    design = load(directory / 'explicit-construction.json')
    n, period, degree = code['n'], design['P'], design['m']
    fingerprint = digest(directory / 'code.json')
    assert fingerprint == design['code_fingerprint'] and n == 6 * period * degree == design['n']
    rows = [[bits(support, n) for support in code['h' + side]] for side in ('x', 'z')]
    rebuild(design, rows)
    assert all(syndrome(rows[1], x) for x in rows[0])
    ranks = [len(basis(bank)) for bank in rows]
    assert ranks == [2 * period * degree] * 2 and n - sum(ranks) == design['k']
    assert [max(map(popcount, bank)) for bank in rows] == [design['max_check_weight']] * 2 == [12, 12]
    columns = [max(Counter(q for support in code['h' + side] for q in support).values())
               for side in ('x', 'z')]
    assert columns == [4, 4]
    generator, = code['symmetry_generators']
    expected = [
        (j * period + (t + 1) % period) * degree
        + folded(pow(2, design['frobenius_step'], 2 * degree + 1) * a, 2 * degree + 1) - 1
        for j in range(6) for t in range(period) for a in range(1, degree + 1)
    ]
    assert generator == expected and sorted(generator) == list(range(n))
    for side in ('x', 'z'):
        supports = {tuple(sorted(s)) for s in code['h' + side]}
        assert {tuple(sorted(generator[q] for q in s)) for s in supports} == supports
    return code, rows, {'n': n, 'k': design['k'], 'max_column_weight': columns,
                         'sha256': fingerprint, 'roots': 6 * degree}


def check_p69_cover(path, matrix_identity):
    expected = load(path / 'audit-w29.json')
    independent = load(path / 'independent-audit.json')
    assert expected['complete'] and expected['cutoff'] == 29
    assert expected['code_sha256'] == independent['code_sha256'] == matrix_identity['sha256']
    assert independent['audited_stages'][-1] == 29
    assert independent['lower'] == 30 and independent['upper'] == 46
    with gzip.open(path / 'coverage-w29.tsv.gz', 'rt', encoding='utf-8') as stream:
        header = json.loads(next(stream))
        assert header['audit'] == expected and header['roots'] == matrix_identity['roots'] == 138
        levels = header['levels']
        assert levels == [32, 256, 2048, 16384, 131072, 524288]
        leaves = {'X': set(), 'Z': set()}
        frontier = {'X': set(), 'Z': set()}
        own = Counter()
        for line in csv.DictReader(stream, delimiter='\t'):
            side = line['side']
            level, residue, count, seen, roots, common = (
                int(line[field]) for field in ('level', 'residue', 'owned', 'frontier', 'roots', 'common_nodes')
            )
            assert 0 <= level < len(levels) and 0 <= residue < levels[level]
            assert roots == header['roots'] and 0 <= count <= seen <= common
            item = (level, residue)
            assert item not in leaves[side]
            leaves[side].add(item)
            frontier[side].add((seen, line['digest'], common))
            own[side] += count

    for side, records in leaves.items():
        assert sum(levels[-1] // levels[level] for level, _ in records) == levels[-1]
        for level, residue in records:
            assert not any((i, residue % levels[i]) in records for i in range(level))
        (seen, fingerprint, _), = frontier[side]
        assert own[side] == seen
        assert expected['coverage'][side] == {
            'leaves': len(records), 'frontier_seen': seen, 'frontier_digest': fingerprint
        }
    return expected['coverage']


def verify_p69():
    directory = CODES / 'p69-m23'
    code, (hx, hz), result = verify_matrix(directory)
    evidence = directory / 'evidence'
    independent = load(evidence / 'independent-audit.json')
    witness = independent['witness']
    n = code['n']
    word = bits(witness['support'], n)
    conjugate = bits(independent['conjugate_support'], n)
    assert witness['side'] == 'Z' and popcount(word) == witness['weight'] == 46
    assert syndrome(hx, word) and syndrome(hz, conjugate) and popcount(word & conjugate) % 2 == 1
    assert reduce_row(word, basis(hz))

    augmented = [bank + [xor_group(bank[i:i + 23]) for i in range(0, len(bank), 23)] for bank in (hx, hz)]
    for bank in augmented:
        assert len(bank) == 3312 and all(popcount(row) == 6 for row in bank[3174:])
    assert read_matrix(str(directory / 'inputs/X.mat'), n) == (augmented[1], augmented[0])
    assert read_matrix(str(directory / 'inputs/Z.mat'), n) == (augmented[0], augmented[1])
    model = {**code}
    for key, bank in zip(('hx', 'hz'), augmented):
        model[key] = code[key] + [[i for i in range(n) if row >> i & 1] for row in bank[3174:]]
    model_bytes = (json.dumps(model, sort_keys=True, indent=2) + '\n').encode()
    search_fingerprint = hashlib.sha256(model_bytes).hexdigest()
    assert search_fingerprint == load(evidence / 'audit-w29.json')['search_code_sha256']
    for level, modulus in enumerate((32, 256, 2048, 16384, 131072, 524288)):
        campaign = load(evidence / f'campaign-w29-l{level}.json')
        assert campaign['code_sha256'] == search_fingerprint
        config = campaign['config']
        assert config['cutoff'] == 29 and config['split_weight'] == 6 and config['shards'] == modulus
        assert digest(directory / 'solver/build.json') == campaign['engine']['build_sha256']
        for name, sha in campaign['engine']['source_sha256'].items():
            assert digest(directory / 'solver' / name) == sha
        for side in ('X', 'Z'):
            matrix = directory / 'inputs' / f'{side}.mat'
            sym = directory / 'inputs' / f'{side}.symmetry'
            assert digest(matrix) == campaign['input_sha256'][side]
            assert digest(sym) == campaign['symmetry_sha256'][side]
            assert list(map(int, sym.read_text().split())) == [n, 1, *code['symmetry_generators'][0]]
    result['bounds'] = [30, 46]
    result['coverage_w29'] = check_p69_cover(evidence, result)
    return result


def verify_gf512(directory):
    code, rows, result = verify_matrix(directory)
    n = code['n']
    witness = load(directory / 'witness-pair.json')
    archive = load(directory / 'portable-verification.json')
    assert witness['code_fingerprint'] == result['sha256']
    side = ('X', 'Z').index(witness['witness_side'])
    assert witness['partner_side'] == ('Z', 'X')[side]
    word, partner = (bits(witness[key], n) for key in ('witness', 'partner'))
    distance = witness['witness_weight']
    assert popcount(word) == distance and popcount(partner) == witness['partner_weight']
    assert syndrome(rows[1-side], word) and syndrome(rows[side], partner)
    assert popcount(word & partner) % 2 == 1
    assert archive['archive_sha256'] == digest(directory / 'distance-evidence.tar.gz')
    audit = archive['archive_audit']['result']
    assert audit['code_sha256'] == result['sha256']
    assert audit['cutoff'] == distance - 1 and audit['all_required_shards_excluded']
    assert distance == audit['distance_lower_bound'] == archive['exact_distance']
    result['exact_distance'] = distance
    result['lower_bound_archive'] = archive['archive_sha256']
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Verification requires Python assertions to be enabled.')
    report = {'status': 'PASS', 'p69-m23': verify_p69()}
    for name in ('p27-m9', 'p54-m9'):
        report[name] = verify_gf512(CODES / name)
    json.dump(report, sys.stdout, indent=2)
    print()
