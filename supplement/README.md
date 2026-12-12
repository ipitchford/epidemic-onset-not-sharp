# Supplement: calculations, aggregate data and source notes

This folder holds the computational evidence for the manuscript `../manuscript.pdf`. The manuscript presents analytical proofs; the code establishes the finite calculations, exact rational values and interval bounds quoted there. Nothing here is a proof of an asymptotic theorem, a formal verification, or a validation against observed infections.

Python 3.10 or later, standard library only. Run commands from this folder, leave assertions enabled (no `-O`) and use `-B`. Tested with CPython 3.12. On systems where `python3` is not a full interpreter, use an explicit one, for example `uv run --no-project --python 3.12 python3 -B verify.py`. (`network_test.py --selftest` imports sibling modules, so do not run it with Python's `-I` isolation flag.)

## Reproduce the evidence

```sh
python3 -B verify.py
```

About 20 seconds on one thread. Runs in a temporary directory and compares every regenerated table and log byte for byte with the recorded ones: the diamond and connector values, rational interpolation and root brackets, household calculations, the 40-setting profile grid, the exact network 89 enclosures and calendar-loss bounds (`network89_exact.csv`, `paths_exact.txt`), and the self-test of `network_test.py`. It reuses the aggregate tables `topology_counts.csv` and `corpus.csv` and does not regenerate them.

To rebuild everything from the original public sources, download the three pinned files listed in `household-sources.md` and `profile-sources.md` and run

```sh
python3 -B verify.py --diaries Goeyvaerts.rda --original compiled_pub_els.rds combined_empirical_diff_fs.csv
```

About 35 seconds. Each source file is checked by SHA-256 before it is read. This regenerates the household topology table, the structural statistics and sign counts for all 2,146 networks (`topology_counts.csv`, `corpus.csv`) and the comparison of network 89 with the archived simulation estimates (`network89.csv`). The output of a successful run is `verification.txt`.

## Use the test on another graph

```sh
python3 -B network_test.py --graph edges.csv
python3 -B network_test.py --household 11
python3 -B network_test.py --selftest
```

`edges.csv` is UTF-8 with header `source,target`, one undirected edge per row, arbitrary nonempty labels; a blank target declares an isolated vertex. Duplicate edges and self-loops are rejected; disconnected components are kept. Weighted, directed or time-ordered contact data need a different model.

The output gives the moment requirements D_j (Theorem 10 of the manuscript): the JSON array starts at outbreak-moment order one and repeats its last entry indefinitely. It then classifies the 40 settings of Burchard et al. (2026) by the two-contact test (Theorem 12) and the moment criterion. In the output the key `D` is the mean infectious duration (written τ in the manuscript) and `c` the matched constant daily probability. `higher` and `lower` are certified strict signs for a uniform seed, no calendar cap and independent individual recovery; `equal` applies to forests; `unresolved` means the sufficient test does not decide the sign. An unresolved setting may still be decidable by an exact calculation on a small graph: `profile_grid.csv` contains exact signs for all 29 household topologies, and `../independent-checks/independent_check.py` computes the two-moment bracket of Corollary 11 for any graph with at most 12 people. The lookup uses the 40 comparison thresholds in `corpus.csv`; keep that file beside the script.

## Evidence map

| Question | Files |
|---|---|
| Which conjecture, which prior work? | `target.yaml`, `search.md`, `queries.txt` (a targeted search record, not a systematic review or a priority certificate) |
| Directional crossing probabilities | `diamond.py`, `verify_connector.py`, `values.py` and their `.txt` logs: arc enumeration, a first-event chain, the closed-cut recursion, rational interpolation, root brackets |
| Household graphs | `household-sources.md`, `extract.py`, `survey_check.txt`, `graphs.csv` (29 topologies with counts; upper triangle as a binary string with leading zeros) |
| Size of directional effects | `households.py`, `asymmetry.csv`; `all_rates.py`, `all_rates.csv`; `rate_maxima.py`; `sensitivity.py` |
| Moment claims on data | `moment_check.py`, `moment_comparison.csv` |
| Timing (sign) comparisons | `profile-sources.md`, `profile_grid.py`, `grid_test.csv`, `profile_grid.csv` (29 topologies × 40 settings; `?` marks an interval straddling zero) |
| The 2,146 published networks | `corpus.py`, `topology_counts.csv`, `corpus.csv` (`positive_through` is the last consecutive order d ≥ 2 with positive change; 1 means the change at 2 is negative) |
| Network 89 and the 200-step deadline | `paths.py`, `network89_polynomial.csv` (aggregate signed path polynomial), `network89_exact.csv` (exact enclosures and loss bounds), `network89.csv` (derived distances of the archived estimates from the exact values, in standard errors) |

## Data and licences

- Household contacts: Goeyvaerts et al. (2018), distributed in the R package ergm.multi (GPL-3, Statnet project), curated by Pietro Coletti. Only the histogram of 29 graph isomorphism classes is included, with no demographics, household labels or individual records. Please cite the original study and the package.
- Published networks and simulation summaries: Burchard et al. (2026) replication package at Duke GitLab (pinned commit in `profile-sources.md`). The package states no licence, so none of its files or extracted values are redistributed; only statistics we derived are included.
- Code in this folder: MIT licence (`../LICENSE`). Text and derived tables: CC0-1.0 (`../LICENSE-TEXT.md`).

Text logs include some platform-dependent floating-point formatting; the proofs and the integer interval bounds do not depend on exact floating-point reproduction.
