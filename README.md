# Pair-partition CSS codes and distance evidence

This research dataset accompanies the manuscript by Yoji Uchiyama and
Kenta Kasai. All four binary CSS codes have rate 1/3 and maximum check weight
12 in the supplied generating sets.

| Physical length | Logical qubits | Coefficient field | Verified distance | Data |
| ---: | ---: | --- | --- | --- |
| 4056 | 1352 | GF(2^26) | 32 ≤ d ≤ 34 | [data](data/) · [evidence](evidence/) |
| 9522 | 3174 | GF(2^23) | 30 ≤ d ≤ 46 | [P69](codes/p69-m23/) |
| 1458 | 486 | GF(512) | d = 14 | [P27](codes/p27-m9/) |
| 2916 | 972 | GF(512) | d = 16 | [P54](codes/p54-m9/) |

The distances of the 4056- and 9522-qubit codes are still bounded intervals.
Their exclusion campaigns ended after completing weight 31 and weight 29,
respectively.

## The 4056-qubit code

| Item | Path |
| --- | --- |
| Binary matrices and orbit-ordered coordinates | [code.json](data/code.json) |
| Fixed nonbinary parameters and coefficient labels | [design.json](data/design.json) |
| Map from symbol-major qubits to audit coordinates | [coordinate map](data/s26-w29-coordinate-map.json) |
| Original and augmented engine inputs | [data/](data/) |
| Compact weight-31 execution receipts and manifest | [evidence/](evidence/) |
| Weight-34 X support and independent audit | [independent-audit.json](evidence/independent-audit.json) |
| Explicit stop confirmation | [threshold-stop.json](evidence/threshold-stop.json) |
| Supplied search source and upstream license | [solver/](solver/) |

All supports use zero-based physical qubit indices. Each JSON row is the list
of indices where that binary row is one. The coordinate map goes from the
original symbol-major index to the audit index. In `.mat` files, the first line
gives the length, number of syndrome rows and number of stabilizer rows. Each
subsequent row starts with its support size. The X input uses the Z check
matrix as syndrome rows and the X check matrix as stabilizer rows.

### Verify the data

Run `python3 verify.py` with Python 3.8 or later and assertions enabled. The
verifier uses only the standard library. It rebuilds both matrices from the
fixed labels, verifies CSS commutation, ranks, the cyclic row-space
automorphism, the augmented inputs and the weight-34 witness. It also verifies
that the completed residues cover the entire search separately for X and Z,
with no duplicate or overlapping leaves. It reconciles each side's owned
subtree total with the common frontier.

The lower bound rests on completed integer searches and their audited
execution receipts. The compact receipts contain per-leaf termination and
frontier information. They do not contain a proof trace for every pruned
branch. The offline verifier checks the matrix, witness and receipt coverage.
It does not redo all of the native searches.

The [manifest](evidence/manifest.json) identifies the physical code, input
hashes, recorded solver executable hash, partition settings and terminal
coverage counts. The independent snapshot audit read 653,402 attempts,
including earlier cutoffs and incomplete attempts. The compact archive
includes only the 374,109 completed weight-31 leaf receipts. Its generation
from the original SQLite evidence store is reproducible with
`python3 export_coverage.py /path/to/evidence.sqlite > evidence/coverage-w31.tsv.gz`.
The original store remains with the research experiment.

### Replay a search leaf

The native search is derived from Jong Yeon Lee's
[QEDist](https://arxiv.org/abs/2611.21709v1). The supplied fast implementation
adds the continuation and pruning refinements described in the manuscript.
The [MIT license](solver/LICENSE.txt) accompanies the solver source.

On a C++17 environment, build the replay executable:

```sh
mkdir -p build
c++ -O3 -std=c++17 solver/exact.cpp -o build/search
```

Choose a side, level and residue from `evidence/coverage-w31.tsv.gz`. Let
`modulus` be the matching element of the manifest's `levels` array. Then run:

```sh
side=X
residue=0
modulus=8388608
build/search "data/${side}.mat" 26 31 3600 --shard "$residue" "$modulus" 6 \
  18446744073709551615 fractional=2 repair-depth=8 even-repairs=4 \
  proposed-additions=on "continue-matrix=data/${side}-aug.mat"
```

The values above illustrate the interface; use the receipt's exact side,
residue and modulus to replay a recorded leaf. A successful exclusion reports
the full root count and matching frontier and ownership values. A timeout
must remain incomplete. A different compiler or platform can produce a
different executable hash. The recorded production hash identifies the
historical Linux executable, not a requirement that rebuilt binaries be
byte-identical.

## The 9522-qubit code

[Explicit construction](codes/p69-m23/explicit-construction.json) gives the
shift vectors and basis indices at row position zero. The bases, ranks and
cyclic coordinate permutation can be checked from
[the physical matrices](codes/p69-m23/code.json). The
[independent audit](codes/p69-m23/evidence/independent-audit.json) includes the
weight-46 Z support and an anticommuting X partner.

Run `python3 verify_additional.py` from the repository root. The verifier
rebuilds the physical matrices, checks both kernels and the witness pairing,
verifies the redundant rows in the search inputs, and reconciles the complete
weight-29 cover in both sectors. The compact archive contains 147,518 X
leaves and 145,520 Z leaves. The [exporter](codes/p69-m23/export_coverage.py)
validates completed transcripts against the matching campaign, engine and
input identities while extracting the receipts from the original SQLite
snapshot. The source snapshot remains with the research experiment.

The [native solver](codes/p69-m23/solver/) and its recorded inputs permit a
search-leaf replay. Build its `exact.cpp` as C++17, choose a side and residue
from the weight-29 archive, and use the corresponding modulus in the
matching campaign JSON. The arguments, relative to the P69 directory, are
`inputs/X.mat 1 29 3600 --shard RESIDUE MODULUS 6 18446744073709551615 fractional=2 repair-depth=8 even-repairs=4 proposed-additions=on symmetry-file=inputs/X.symmetry`.
Use `Z` instead of `X` for Z-sector replay. The last modulus is four times
its predecessor. The other levels refine by a factor of eight.

## The two GF(512) codes

Each directory gives the row-position-zero coefficients and shifts, physical
matrices, anticommuting witness pair and a portable final-cutoff audit
archive. The cutoff-13 archive covers all eight P27 sector shards, and the
cutoff-15 archive covers all eight P54 sector shards. The separate witness
pairs tighten the upper bounds to 14 and 16, respectively.

`python3 verify_additional.py` checks the construction and witness pairs and
matches each archive to the audited lower bound. To re-audit an archive using
its bundled QEDist checker, extract it to a fresh directory and follow
`VERIFY.txt` with Python 3.10 or newer. That audit reads the execution
receipts without executing the archived native binary. All sixteen final
shards were also run using locally rebuilt native executables, and matched
the recorded search results. The archived runs concern these fixed
coefficients and physical matrices.

The [numerical supplement](supplement/README.md) contains the decoder measurements, cohort counts, settings, lift arrays, logical supports and search totals cited by the appendices.
