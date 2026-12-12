# Belgian household contacts

## Scope and checks

In 2010–2011 the survey team asked members of households in Flanders and Brussels with at least one child aged 12 or younger to record contacts on an assigned day. The team excluded 24 of 342 participating households for missing data. The archive contains 318 symmetrised networks of physical contacts among 1,266 people. It records 1,861 undirected ties. The researchers excluded two further households when assigning family roles. We use the same inclusion flag to match their Table 1. The resulting 316 networks contain 1,259 people and 1,852 ties. We include people with no recorded ties.

Each selected network contributes one count to a graph isomorphism class. For a household of size n the code orders candidate vertex labels from 0 to n−1, reads the strict upper triangle of the adjacency matrix row by row and chooses the lexicographically smallest binary string across all permutations. Read the column `upper` as text to keep leading zeroes. The file records no demographics, household labels or order of observation.

Of 159 four-person households, 18 have five of six possible edges, giving exactly the diamond graph. The corresponding weekday and weekend counts are 14/111 and 4/48. Among all included households, 36 contain one or more induced diamonds and there are 74 four-person subsets of that form. Subsets of the same household can overlap. Including both excluded networks leaves those numerators unchanged, with denominators of 160 four-person and 318 total households.

These are observations about one day's reported contacts. The diaries do not measure infections, transmission probabilities, the duration of any epidemic or the organisation of connections between households. Ties have been treated as unweighted and time-independent. The survey cannot establish how often a directional transmission effect occurs in practice.

## Reproduction

Download [Goeyvaerts.rda](https://github.com/statnet/ergm.multi/blob/3b7f2504732ab5b24052f1d6b84e798de68f8d7f/data/Goeyvaerts.rda) from the Statnet repository. The Git blob identifier is `8efc0404094733d6ae872172fb7d26aa62d44a2d`. The SHA-256 digest is `8f6d46a34a8963ec79f507d0094c8c54a003b2a4c8a1dd1128a76887acad93c6`.

Run the following in the directory containing the derived CSV and Python script. The standard-library Python reader accepts only the pinned file.

```sh
python3 extract.py Goeyvaerts.rda > regenerated.csv
diff -u graphs.csv regenerated.csv
```

The Python script was run against that file. It reproduces all seven decimal places in the four-person rows of Krivitsky's independent tabulation. The weekday complete fraction and mean density are 0.7747748 and 0.9279279. At weekends they are 0.8541667 and 0.9618056.

## Sources

- Goeyvaerts, N., Santermans, E., Potter, G., Torneri, A., Van Kerckhove, K., Willem, L., Aerts, M., Beutels, P., & Hens, N. (2018). Household members do not contact each other at random: Implications for infectious disease modelling. *Proceedings of the Royal Society B: Biological Sciences, 285*(1893), 20182201. https://doi.org/10.1098/rspb.2018.2201
- Krivitsky, P. N. (2025). *ergm.multi: Fit, simulate and diagnose exponential-family models for multiple or multilayer networks* (Version 0.3.0) [R package]. The Statnet Project. https://cran.r-project.org/package=ergm.multi . Pietro Coletti curated the [Goeyvaerts data](https://search.r-project.org/CRAN/refmans/ergm.multi/html/Goeyvaerts.html). We read the pinned data file directly.
- Krivitsky, P. N. (2025). *Reproducing Goeyvaerts et al. (2018) using ergm.multi*. https://cran.r-project.org/web/packages/ergm.multi/vignettes/Goeyvaerts_reproduction.html
