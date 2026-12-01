#' @title Run step-wise regression to order the features
#' @param ggc gene-gene correlation matrix
#' @return optimal feature set
#'
#'
runStepwiseReg <- function(ggc) {

    # Initialize variables
    ggc <- as.matrix(ggc)
    genes <- colnames(ggc)
    ggc.rows <- nrow(ggc)
    ggc_centered <- sweep(ggc, 2, colMeans(ggc))
    num_steps = 100
    num_regressions = min(30, ncol(ggc))
    scree_values <- c(norm(ggc_centered, type = "F"))
    names(scree_values) <- c("0")
    feature_genes <- c()
    
    message(" ")
    message("Running Stepwise Regression...")
    
    # X = G'G is computed once and updated exactly after each regression:
    # regressing out gene g gives X <- X - x x' / X[g, g], with x = X[, g]
    ggc_ggc <- crossprod(ggc_centered)
    dimnames(ggc_ggc) <- list(genes, genes)
    tol <- .Machine$double.eps * max(1, abs(diag(ggc_ggc)))
    
    for(i in seq_len(num_steps)) {
        if(i < num_regressions) {
            
            # Variance explained by each gene not yet regressed out
            gNormVec <- sqrt(abs(diag(ggc_ggc)))
            varExpVec <- sqrt(rowSums(ggc_ggc^2)) / gNormVec
            varExpVec[gNormVec^2 <= tol | !is.finite(varExpVec)] <- NA
            varExpVec[feature_genes] <- NA
            
            if (all(is.na(varExpVec))) {
                num_regressions <- i
                scree_values[paste0(i)] <- scree_values[length(scree_values)]
                next
            }
            
            # Select gene to regress out
            regressed.gene <- names(which.max(varExpVec))
            feature_genes <- c(feature_genes, regressed.gene)
            scree_values[paste0(i)] <- varExpVec[regressed.gene]
            
            # Update G'G to the residual after regressing out this gene
            x <- ggc_ggc[, regressed.gene]
            ggc_ggc <- ggc_ggc - tcrossprod(x) / x[regressed.gene]
            
        } else {
            scree_values[paste0(i)] <- scree_values[length(scree_values)]
        }
    }
    message("Done.")
    
    # Find elbow point
    scree_values <- scree_values[which(scree_values != 0)]
    elbow_id <- findElbow(y = log(scree_values)[1:min(num_steps, length(scree_values))], ylab = "Log Variance Explained", plot = FALSE)
    
    # In case elbow is beyond set of feature genes
    if(elbow_id > length(feature_genes))
        elbow_id = length(feature_genes)
    
    # Guilt-by-association: repeatedly add the gene with the highest
    # correlation to any gene already in the feature set
    message(" ")
    message("Adding correlated features...")
    neighbour_feature_genes <- feature_genes[1:elbow_id]
    in.set <- genes %in% neighbour_feature_genes
    best <- apply(ggc[neighbour_feature_genes, , drop = FALSE], 2, max)
    best[in.set] <- -Inf
    for (i in seq_len(ggc.rows - length(neighbour_feature_genes))) {
        j <- which.max(best)
        neighbour_feature_genes <- c(neighbour_feature_genes, genes[j])
        in.set[j] <- TRUE
        best <- pmax(best, ggc[j, ])
        best[in.set] <- -Inf
    }
    message("Done.")
    
    # Return
    return(list("feature.genes" = neighbour_feature_genes, "elbow.pt" = elbow_id))
}
