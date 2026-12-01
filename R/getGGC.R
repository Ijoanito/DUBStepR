#' @title Compute the correlation range values for all genes in the gene-gene correlation matrix
#' @param data log-transformed gene-expression matrix
#' @return list of genes with their z-transformed correlation range values
#'
#'
getGGC <- function(data) {
    message(" ")
    message("Computing GGC...")
    
    # Bin genes by mean expression
    num.bins = min(20, (nrow(data)-1))
    gene.mean <- Matrix::rowMeans(data)
    
    gene.bins <- cut(x = gene.mean, breaks = num.bins)
    names(gene.bins) <- names(gene.mean)
    
    # Compute correlation matrix
    t_data <- Matrix::t(data)
    correlation_matrix <- qlcMatrix::corSparse(X = t_data, Y = NULL)
    dimnames(correlation_matrix) <- list(rownames(data), rownames(data))
    
    message("Done.")
    
    # Obtain correlation range
    rangeObj <- getCorrelationRange(correlation_matrix = correlation_matrix)
    
    logRange <- log(1+rangeObj$range)[names(gene.mean)]
    
    # Z-transform correlation range within each mean-expression bin
    zRange <- stats::ave(x = logRange, gene.bins, FUN = function(x) {
        if (length(x) < 2) return(0 * x)
        s <- stats::sd(x)
        if (!is.finite(s) || s == 0) return(0 * x)
        (x - mean(x)) / s
    })
    names(zRange) <- names(gene.mean)
    
    if(all(zRange == 0)) {
        stop("Feature correlation range could not be obtained.")
    }
    
    # Obtain geneset with zRange > 0.7
    topGenes <- names(which(zRange > 0.7))
    
    if (length(topGenes) < 3) {
        stop("Fewer than 3 genes passed the correlation range threshold.")
    }
    
    # Reduce the GGC to use only these genes
    ggc <- correlation_matrix[topGenes, topGenes, drop = FALSE]
    
    # Return as matrix
    return(list("corr.range" = zRange, "ggc" = methods::as(ggc, "dgCMatrix")))
}
