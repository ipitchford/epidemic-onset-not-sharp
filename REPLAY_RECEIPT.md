# Replay receipt

Release 0.1.0-candidate, DOI 10.5281/zenodo.25133920. One replay of the frozen candidate bytes from a fresh extraction, 12 December 2026,
before the DOI was added. After the replay only the title-page version and DOI line of `manuscript.tex`, the rebuilt
`manuscript.pdf`, the DOI paragraph of `README.md`, the release sections of `AI_INDEX.md`, `SHA256SUMS` and the release
records (`CITATION.cff`, `.zenodo.json`, `ENVIRONMENT.txt`, `REPLAY_RECEIPT.md`, `RESEARCH_GATES.json`,
`.github/workflows/verify.yml`) changed. Every program, table and log is byte-identical to the replayed copy.

Interpreter: CPython 3.12.11, `-B`, assertions enabled, no `-I`; one thread; macOS on Apple silicon.

| Command (from the package root) | Result | Wall time |
|---|---|---|
| `cd supplement && python3 -B verify.py` | exit 0; every PASS line; "All requested calculations match. Raw diary input: False Raw study inputs: False" | 14.17 s |
| `cd supplement && python3 -B verify.py --diaries Goeyvaerts.rda --original compiled_pub_els.rds combined_empirical_diff_fs.csv` | exit 0; standard output plus the one diagnostic line on standard error ("Reconstructed ordered pairs by path multiplicity ...") equal `supplement/verification.txt` | 29.41 s |
| `cd independent-checks && python3 -B independent_check.py --selfcheck graphs.csv` | exit 0; output equals `independent-checks/independent_check_output.txt` | 20.65 s |
| `cd independent-checks && python3 -B queue_check.py` | exit 0; output equals `independent-checks/output.txt` | 0.77 s |
| `python3 -B independent-checks/grid/check.py supplement` | exit 0; output equals `independent-checks/grid/output.txt` | 8.75 s |

The three pinned public input files of the full replay were downloaded from the URLs in `supplement/household-sources.md`
and `supplement/profile-sources.md`; their SHA-256 digests equal the pinned values (listed in `ENVIRONMENT.txt`). They are
not redistributed.

## Negative controls (on separate copies)

- `verify.py` under `-O` refuses ("Leave Python assertions enabled."), exit 1.
- `queue_check.py` under `-O` refuses ("Assertions are required."), exit 1.
- One exact value changed in a copy of `supplement/diamond.txt` (gap 1/144 to 1/143): `verify.py` fails with "Outputs differ: diamond.txt", exit 1.
- One household multiplicity changed in a copy of `supplement/graphs.csv` (3,111,62 to 3,111,63): `verify.py` fails in `households.py`, exit 1.

Note: `independent-checks/grid/check.py` (a 52-digit decimal cross-check of the profile grid) has no guard against `-O`
and its internal assertions are skipped under `-O`; run it without `-O` as documented. `independent_check.py` uses
explicit comparisons rather than assertions. The rigorous enclosures are produced by `supplement/profile_grid.py`, run
by `verify.py`, which refuses `-O`.

Not re-run for this release: the C++ corpus audit in `independent-checks/corpus/` (its recorded output is included as
supplied). Continuous integration on Linux reruns the default replay and the three independent checks on every push.
