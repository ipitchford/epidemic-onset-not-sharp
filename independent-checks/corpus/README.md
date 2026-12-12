# Independent verification of the Burchard network calculations

The checks use standard Python 3.10 or later and a C++17 compiler on little-endian Linux. They do not export contact graphs. The published data and R scripts are separate inputs. Use the same pinned source revision as the main calculation. The archive and grid must have the following SHA-256 digests.

| File | SHA-256 |
|---|---|
| compiled_pub_els.rds | 496a96b264100ea6120c449c8d0d12df4ab5c8eadb176d6799d150458fc9417a |
| combined_empirical_diff_fs.csv | 80447f064ad42800373e82eb5191abeb78bde4fde6361a6eeeaf55fa4ac9501f |

## Rerun

From a working directory containing the main scripts and aggregate CSV files in `supplement/`, these checks under `independent-checks/corpus/`, and the two R data inputs named with the prefix `rep-`, run the following commands. The XZ stream expands to 822,811,289 bytes. Use a temporary working directory with adequate space. Existing `tmp_rds` should be byte-checked against the decompressed archive before use.

```sh
sha256sum rep-compiled_pub_els.rds rep-combined_empirical_diff_fs.csv
xz -dc rep-compiled_pub_els.rds > tmp_rds
g++ -std=c++17 -Wall -O3 independent-checks/corpus/direct.cc -o independent-checks/corpus/direct
python -B independent-checks/corpus/compare.py
python -B independent-checks/corpus/cactus.py tmp_rds rep-combined_empirical_diff_fs.csv
```

The first Python script requires `corpus.py`, `profile_grid.py`, `corpus.csv` and `topology_counts.csv` under `supplement/`. It does not call the main programme's file-writing function. The cactus script is standalone. The saved outputs are `output.txt` and `cactus.txt`.

## Structural and numerical checks

The simulation script `empirical_net_sims.R` selects network IDs at line 136. Lines 225–257 form unique unordered weighted triples, keep the largest undirected component when it has at least 40 vertices, and simplify it before assigning unit weights. The descriptive script `reproduce_empirical_results.R` lines 55–96 computes degrees before simplification. The independent calculation reproduces both conventions. All 1,335 excess records on 368 retained components are self-loops. A loop contributes two incidences to the original degree.

The C++ programme uses disjoint sets for the initial partition. It computes the maximum number of neighbours remaining together after deleting a vertex by deleting candidate vertices and using breadth-first search. It visits vertices in descending degree and stops when the remaining degrees cannot exceed the current maximum. This gives exact answers on all 2,146 components. The Python comparison checks both degree histograms and all structural statistics by network against the separate low-link algorithm, then checks the aggregate table. Per-network summaries travel only through a pipe.

For the grid, the Python check integrates the probability of a first transmission at each age, sums the terms forward, and fits the scale by bisection. These floating-point sums supply a numerical check of the main interval programme. All 40 rows match, including the sensitivity counts. The smallest absolute network escape gap is above 7 × 10⁻⁷. Differences and standard deviations in the archive are paired across profiles, with 10,000 replicates. Parameter cells within a network share random draws. The six wrong-sign positive estimates above two standard errors all belong to one network.

## Network 89

The cactus calculation removes edges individually to recover bridges and the cyclic order on each cycle. It checks that vertex and block incidences form a tree. For each ordered seed and target, the unique block route supplies a factor T for a bridge. A cycle with two route lengths j and k contributes T^j + T^k − m₂ T^(j+k−2), where T denotes marginal transmissibility and m₂ its second conditional-transmissibility moment. Different blocks along a route use disjoint sets of transmitting vertices. Summing the products over ordered pairs and dividing by 60 gives the uniform-seed mean, including the seed.

The first 199 transmission ages use geometric recovery with a fair choice of event ordering on the last round. The constant profile's moments follow from geometric sums. For the varying profile, correctly rounded decimal exponentials with adjacent representable values, integer square roots and rational arithmetic enclose the normalised profile. Bisection encloses its exactly matched scale and second moment. Integer bounds on block factors propagate to the reported intervals. Means and standardised differences are shown rounded. This calculation assumes ideal matching, independent of the original root solver tolerance.

The separate calendar check bounds the expected number omitted at day 200. It sums over possible simple paths, counting both routes around each cycle. Distinct edge tails along one path give independent first-success delays. For a path of length h, with defective first-success generating function M and z = 4/3, the late success probability is at most M(z)^h / z^201. Summing over paths and dividing by 60 gives a union bound for each profile. These bounds apply to the ideal model. The paired simulations are estimates and share draws across parameter cells.
