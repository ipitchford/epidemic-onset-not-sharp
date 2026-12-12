# When epidemic onset is not sharp

A four-regular counterexample to Aldous's SIR conjecture, a degree-three boundary in the Markov model, and finite tests for network models.

Anonymous · 12 December 2026 · text CC0-1.0, code MIT

Version 0.1.0-candidate. DOI [10.5281/zenodo.25133920](https://doi.org/10.5281/zenodo.25133920) (all versions: [10.5281/zenodo.25133919](https://doi.org/10.5281/zenodo.25133919)). Repository: https://github.com/ipitchford/epidemic-onset-not-sharp

## What is here

- [manuscript.pdf](manuscript.pdf) and its source [manuscript.tex](manuscript.tex): the paper. Start with Section 1, which explains the question, what is new and what is not claimed, and Table 1, which lists every claim with its evidence and scope.
- [supplement/](supplement/): the exact rational calculations, interval certificates, aggregate data tables, source notes with checksums, a targeted search record, and the command-line tool `network_test.py` for the moment requirement D_j and the two-contact sign test. See [supplement/README.md](supplement/README.md).
- [independent-checks/](independent-checks/): checks written separately from the main calculations, including an exploration-based exact re-derivation of the key values and a tool for the two-moment bracket on small graphs. See [independent-checks/README.md](independent-checks/README.md).

## In one paragraph

Aldous (2017) conjectured that on any network, in a very general SIR model, a slowly growing number of random initial cases produces a deterministic epidemic threshold. The printed statement fails for a simple reason of quantifier order (Proposition 1). The main result (Theorem 2) is that it also fails after that loophole is closed: on four-regular graphs with identical people and exponential infectious periods, a fixed interval of infection rates gives either a negligible outbreak or one reaching about 43% of the population, each with fixed positive probability. The mechanism is that one recovery clock is shared by all of a person's contacts, which creates a directional bias on small undirected graphs. Maximum degree three rules this out in the same model (Theorem 4), as do many disjoint routes across large cuts (Theorem 8). For finite networks the paper gives the exact number of transmissibility moments that matter (Theorem 10), a two-contact sign test (Theorem 12) and a two-moment bracket for mean outbreak size (Corollary 11). The construction is an existence proof at astronomical size, not a model of a population; no observed infection data are used.

## Status

AI-assisted research; internally checked by independent exact computation and adversarial review; not peer reviewed; not formalised in a proof assistant.

## Quick replay

```sh
cd supplement && python3 -B verify.py                                  # ~20 s
cd ../independent-checks && python3 -B independent_check.py --selfcheck graphs.csv   # ~30 s
python3 -B queue_check.py                                              # ~1 s
```

Python 3.10+, standard library only. The full replay from the original public data sources is described in `supplement/README.md`.

## Integrity

`SHA256SUMS` lists every file in this package except itself. Check with `shasum -a 256 -c SHA256SUMS` from this folder.
