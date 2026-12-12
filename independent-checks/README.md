# Independent checks

These checks were written separately from the main calculations in `../supplement/`. They use different algorithms and share no code with the main programme except where stated. Python 3.10 or later, standard library only; leave assertions enabled (no `-O`). Finite checks cannot establish the asymptotic theorems, which rest on the proofs in the manuscript.

## 1. Exploration-based exact check (`independent_check.py`)

An exact exploration recursion: reached vertices are explored one at a time, branching on which currently unreached neighbours each one transmits to, with exact rational weights. It does not use the closed-cut recursion of the manuscript.

```sh
python3 -B independent_check.py --selfcheck graphs.csv
```

It re-derives: the diamond probabilities 29/48 and 43/72 and identity (4); the toast means 95/36 and 137/48; the connector values 22326/41472 and 22319/41472; the amplification base 165888/44645; the brackets 0.99987 < r_L < 0.99988 and 1.00012 < r_R < 1.00013; the connector gap identity at three further rates; the tree constants at r = 1; the household means 2.87504 (exponential), 3.12647 (bond) and 2.82921 (site–bond); and the two-moment bracket of Corollary 11 on all 29 household topologies. Expected output: `independent_check_output.txt` (about 30 s on one thread).

The same script computes the bracket of Corollary 11 for a small graph supplied by the user (at most 12 people):

```sh
python3 -B independent_check.py --graph edges.csv --T 0.5 --m2 0.3333
python3 -B independent_check.py --graph edges.csv --rate 1
```

`edges.csv` has header `source,target`, one undirected edge per row; a blank target declares an isolated vertex.

## 2. Queue check (`queue_check.py`)

```sh
python3 -B queue_check.py
```

The two printed counters should match `output.txt`. The first covers every labelled simple graph on one to five vertices (1,099 graphs). For a uniform single seed a queue recursion computes the first four raw moments of the unreached count; with n vertices each integer result is scaled by n × (40 × 4⁴)ⁿ. The baseline law gives mass 8/40 to each i/4 for i from 0 to 4; perturbation k adds (−1)ⁱ C(k, i)/40 at i from 0 to k. For each outbreak order j the script compares the baseline with perturbations k from 1 to n−1, checking equality when k exceeds D_j and strict increase of the unreached moment when k equals D_j (Theorem 10). Direct cycle enumeration checks the forest and cactus criteria. The second counter groups the 316 households by D₁ using the aggregate table `graphs.csv` (vertex count, strict upper triangle of the adjacency matrix read row by row, household multiplicity).

## 3. Profile-grid check (`grid/`)

Floating-point re-derivation of the 40-setting profile comparison by an infection-queue integration, plus the forest and calendar-limit counts. Run from the package root: `python3 -B independent-checks/grid/check.py supplement`. Output: `grid/output.txt`. See `grid/README.md`.

## 4. Corpus check (`corpus/`)

A C++ vertex-deletion audit of all 2,146 networks and a separate cactus calculation for network 89. It needs the two pinned public input files of Burchard et al. (see `corpus/README.md`) and about 0.8 GB of temporary disk. Saved outputs: `corpus/output.txt`, `corpus/cactus.txt`. This check was not re-run for the present release; its recorded output is included as supplied.
