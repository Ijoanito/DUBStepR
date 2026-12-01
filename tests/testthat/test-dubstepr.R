simulate_data <- function(n_cells = 300, n_genes = 120, n_types = 3, n_markers = 10, seed = 1) {
  set.seed(seed)
  labels <- sample(seq_len(n_types), n_cells, replace = TRUE)
  mu <- matrix(rgamma(n_genes, 0.6, 2), n_genes, n_cells)
  for (t in seq_len(n_types)) {
    genes <- ((t - 1) * n_markers + 1):(t * n_markers)
    mu[genes, labels == t] <- mu[genes, labels == t] * 8
  }
  counts <- matrix(rpois(length(mu), mu), n_genes, n_cells,
                   dimnames = list(paste0("GENE", seq_len(n_genes)), paste0("cell", seq_len(n_cells))))
  norm <- log1p(t(t(counts) / pmax(colSums(counts), 1)) * 1e4)
  Matrix::Matrix(norm, sparse = TRUE)
}

run_quiet <- function(...) suppressMessages(suppressWarnings(DUBStepR(...)))

test_that("example data returns a consistent result", {
  res <- run_quiet(input.data = pbmc_norm_small_data)
  genes <- res$corr.info$feature.genes
  expect_named(res, c("corr.info", "elbow.pt", "optimal.feature.genes", "density.index"))
  expect_false(anyDuplicated(genes) > 0)
  expect_true(res$elbow.pt <= length(genes))
  expect_true(all(res$optimal.feature.genes %in% genes))
  expect_identical(res$optimal.feature.genes, genes[seq_along(res$optimal.feature.genes)])
})

test_that("marker genes are recovered", {
  data <- simulate_data(n_cells = 600, n_genes = 600, n_types = 5, n_markers = 15)
  res <- run_quiet(input.data = data)
  expect_true(mean(res$optimal.feature.genes %in% paste0("GENE", 1:75)) > 0.8)
})

test_that("Seurat objects give the same result as matrices", {
  data <- simulate_data()
  obj <- suppressWarnings(Seurat::CreateSeuratObject(counts = data))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  mat <- if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    SeuratObject::LayerData(obj, layer = "data")
  } else {
    SeuratObject::GetAssayData(obj, slot = "data")
  }
  expect_identical(run_quiet(input.data = obj), run_quiet(input.data = mat))
})

test_that("small candidate sets are handled", {
  data <- simulate_data(n_genes = 40, n_types = 2, n_markers = 5)
  res <- run_quiet(input.data = data)
  expect_true(length(res$corr.info$feature.genes) < 30)
  expect_true(length(res$optimal.feature.genes) >= 2)
})

test_that("too few genes gives an informative error", {
  data <- simulate_data()[1:2, ]
  expect_error(run_quiet(input.data = data), "Fewer than 3 genes")
})

test_that("official gene symbols are not removed as synonyms", {
  data <- simulate_data()
  rownames(data)[1:3] <- c("XBP1", "LILRA5", "MT-CO1")
  filt <- suppressMessages(DUBStepR:::getFilteredData(data, min.cells = 0))
  expect_true(all(c("XBP1", "LILRA5") %in% rownames(filt)))
  expect_false("MT-CO1" %in% rownames(filt))
})
