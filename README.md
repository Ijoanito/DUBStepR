# DUBStepR

DUBStepR (Determining the Underlying Basis using Step-wise Regression) is a feature selection algorithm for cell type identification in single-cell RNA-sequencing data.

![](man/figures/Overview_cartoon.png){ width=50% }

Feature selection, i.e. determining the optimal subset of genes to cluster cells into cell types, is a critical step in the unsupervised clustering of scRNA-seq data.

DUBStepR is based on the intuition that cell-type-specific marker genes tend to be well correlated with each other, i.e. they typically have strong positive and negative correlations with other marker genes. After filtering genes based on a correlation range score, DUBStepR exploits structure in the gene-gene correlation matrix to prioritize genes as features for clustering.

The methodology is described in [Ranjan et al., *Nat Commun* 12, 5849 (2021)](https://doi.org/10.1038/s41467-021-26085-2):

![](man/figures/methodology_compressed.png){ width=50% }

## Installation

```r
# install.packages("remotes")
remotes::install_github("prabhakarlab/DUBStepR")
```

Version 1.2.0:

```r
remotes::install_github("prabhakarlab/DUBStepR@v1.2.0")
```

## Usage

```r
library(Seurat)
library(DUBStepR)

seuratObj <- NormalizeData(seuratObj)
res <- DUBStepR(input.data = seuratObj, min.cells = 0.05 * ncol(seuratObj))
VariableFeatures(seuratObj) <- res$optimal.feature.genes
```

`input.data` can also be a log-normalised genes x cells matrix. A full tutorial is available with `browseVignettes("DUBStepR")`.

## Citation

Ranjan B, Sun W, Park J, *et al.* DUBStepR is a scalable correlation-based feature selection method for accurately clustering single-cell data. *Nat Commun* **12**, 5849 (2021). https://doi.org/10.1038/s41467-021-26085-2
