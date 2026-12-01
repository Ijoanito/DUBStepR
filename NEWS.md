# DUBStepR 2.0.0

* Compatible with Seurat 5; `DUBStepR()` also accepts a Seurat object directly.
* Correlation-range z-scores are computed within mean-expression bins, as described in Ranjan et al. (2021).
* Stepwise regression selects each gene at most once.
* Faster stepwise regression and feature expansion.
* Supports datasets with fewer than 30 candidate genes; clearer errors when too few genes pass filtering.
* Results may differ from version 1.2.0. Version 1.2.0 remains available (see README).

# DUBStepR 1.2.0

* Initial CRAN release accompanying Ranjan et al., Nat Commun 12, 5849 (2021).
