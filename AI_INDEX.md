# AI index

Machine-oriented map of this package. Every statement below points to the file that supports it.

## Identity

- Title: When epidemic onset is not sharp: a four-regular counterexample to Aldous's SIR conjecture, a degree-three boundary in the Markov model, and finite tests for network models
- Author: Anonymous. Date: 2026-12-12. Text CC0-1.0 ([LICENSE-TEXT.md](LICENSE-TEXT.md)); code MIT ([LICENSE](LICENSE)).
- Version 0.1.0-candidate. DOI [10.5281/zenodo.25133920](https://doi.org/10.5281/zenodo.25133920); all versions [10.5281/zenodo.25133919](https://doi.org/10.5281/zenodo.25133919). Repository https://github.com/ipitchford/epidemic-onset-not-sharp. Citation metadata: [CITATION.cff](CITATION.cff).
- Status: AI-assisted; internally checked by independent exact computation and adversarial review; not peer reviewed; not formalised in a proof assistant. No priority claim.

## Claims and where they are supported

Numbering follows [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex)).

| Claim | Kind | Support |
|---|---|---|
| Proposition 1: the printed Conjecture 1 of Aldous (2017) fails by a quantifier-order (subsequence) example | proof | manuscript Section 2.2 |
| Theorem 2: persistent two-point limit on 4-regular graphs; refutes also the subsequence form | proof plus exact values | manuscript Sections 2-4; [supplement/verify_connector.py](supplement/verify_connector.py), [supplement/values.py](supplement/values.py), [independent-checks/independent_check.py](independent-checks/independent_check.py) |
| Theorem 4: no mixed regime in maximum degree three (homogeneous exponential model only) | proof | manuscript Section 5 |
| Proposition 6, Theorem 7: quantifier issue in Aldous (2016) full-sequence statement; exact continuity criterion | proof | manuscript Section 6 |
| Theorem 8, Corollary 9: large cuts restore a deterministic onset (tree or cactus local limits) | proof | manuscript Section 7 |
| Theorem 10: exact moment requirement D_j | proof plus exhaustive check on 1,099 small graphs | [independent-checks/queue_check.py](independent-checks/queue_check.py), [supplement/network_test.py](supplement/network_test.py) |
| Corollary 11: two-moment bracket for mean outbreak size | proof plus exact check on 29 household topologies | [independent-checks/independent_check.py](independent-checks/independent_check.py) |
| Theorem 12, Proposition 13: two-contact sign test; equality points | proof plus interval certificates | [supplement/profile_grid.py](supplement/profile_grid.py), [supplement/grid_test.csv](supplement/grid_test.csv), [independent-checks/grid/](independent-checks/grid/) |
| Section 10: 55,878 of 85,840 comparisons signed on 2,146 published networks; network 89 | exact and interval computation from pinned public sources | [supplement/corpus.py](supplement/corpus.py), [supplement/corpus.csv](supplement/corpus.csv), [supplement/paths.py](supplement/paths.py), [supplement/network89_exact.csv](supplement/network89_exact.csv) |
| Section 11: directional reach in 316 Belgian household graphs | exact rational computation | [supplement/households.py](supplement/households.py), [supplement/graphs.csv](supplement/graphs.csv), [supplement/asymmetry.csv](supplement/asymmetry.csv) |

## Scope limits (do not over-read)

- The counterexample graphs are non-explicit and astronomically large; the mixed interval has width about 2.5e-4. Not a model of any population.
- The mixed regime needs fewer initial cases than satellite communities (k = o(log n)).
- The degree-three boundary is proved only for identical people, exponential infectious periods and equal contact rates.
- Finite results assume static unweighted contacts and a common transmissibility law with equal probability to each contact; strict signs assume a uniform index case; the sign test has no calendar deadline.
- No observed infection outcomes are used anywhere.

## Reproduction

- Default replay: `cd supplement && python3 -B verify.py` (about 20 s). Expected output in [supplement/verification.txt](supplement/verification.txt) for the full replay from sources.
- Independent re-derivation: `cd independent-checks && python3 -B independent_check.py --selfcheck graphs.csv`; expected output [independent-checks/independent_check_output.txt](independent-checks/independent_check_output.txt).
- Source data and checksums: [supplement/household-sources.md](supplement/household-sources.md), [supplement/profile-sources.md](supplement/profile-sources.md). Third-party simulation estimates and contact records are not redistributed.
- Search record (not a priority certificate): [supplement/search.md](supplement/search.md).
- File integrity: [SHA256SUMS](SHA256SUMS).

## Release records

- Replay of this release (commands, interpreter, results, negative controls): [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md). Environment: [ENVIRONMENT.txt](ENVIRONMENT.txt).
- Prior-art map, sources read, limitation triage and extension scout: [RESEARCH_GATES.json](RESEARCH_GATES.json) (a record of a targeted search, not a priority claim).
- Continuous integration (default replay and the three independent checks on Linux): [.github/workflows/verify.yml](.github/workflows/verify.yml).
- Deposit metadata: [.zenodo.json](.zenodo.json). Licences: [LICENSE-TEXT.md](LICENSE-TEXT.md) (text and data, CC0-1.0), [LICENSE](LICENSE) (code, MIT).
- Not re-run for this release: the C++ corpus audit in [independent-checks/corpus/](independent-checks/corpus/README.md); `independent-checks/grid/check.py` has no `-O` guard, so run it without `-O`.
