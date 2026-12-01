#' @title Filter the dataset by removing lowly expressed genes and mitochondrial, spike-in and ribosomal genes
#' @param data gene expression matrix
#' @param min.cells gene expression matrix
#' @param species species to use for gene filtering: "human" (default), "mouse" and "rat"
#' @return filtered gene-expression matrix
#'
#'
getFilteredData <- function(data, min.cells = 0.05*ncol(data), species = "human") {
    
    # Print data dimensions
    message(paste("Dimensions of input data:", dim(data)[[1]], "x", dim(data)[[2]]))
    
    # Filter data by gene expression
    filt.data <- data[Matrix::rowSums(data > 0) > min.cells, , drop = FALSE]
    
    # Remove genes with constant expression
    gene.var <- Matrix::rowSums(filt.data^2) / ncol(filt.data) - Matrix::rowMeans(filt.data)^2
    filt.data <- filt.data[gene.var > 0, , drop = FALSE]
    
    message(" ")
    message("Expression Filtering Done.")
    
    # Remove mitochondrial, spike-in and ribosomal genes as they do not assist in cell type separation
    
    # Spike-in genes
    filt.data <- filt.data[!grepl(pattern = "^ERCC-", x = rownames(filt.data), ignore.case = TRUE), , drop = FALSE]
    
    # Mitochondrial genes
    mito_table <- subset(allgene_list[[species]], grepl(pattern = "^MT-", x = allgene_list[[species]]$Gene.name, ignore.case = TRUE))
    mito_filter <- matchGeneTable(rownames(filt.data), mito_table, species)
    
    # Ribosomal genes
    ribo_table <- subset(allgene_list[[species]], grepl(pattern = "^RPS|^RPL", x = allgene_list[[species]]$Gene.name, ignore.case = TRUE))
    ribo_filter <- matchGeneTable(rownames(filt.data), ribo_table, species)
      
    filt.data <- filt.data[!(mito_filter | ribo_filter), , drop = FALSE]
    
    # Remove pseudogenes
    ps_table <- subset(allgene_list[[species]], allgene_list[[species]]$Pseudogene.Status == "Pseudogene")
    
    ps_filter <- matchGeneTable(rownames(filt.data), ps_table, species)
    filt.data <- filt.data[!ps_filter, , drop = FALSE]
    
    message("Mitochondrial, Ribosomal and Pseudo Genes Filtering Done.")
    
    
    # Print filtered data dimensions
    message(paste("Dimensions of filtered data: ",  dim(filt.data)[[1]], " x ", dim(filt.data)[[2]]))
    
    return(filt.data)
}

#' @title Match gene identifiers against a gene table
#' @param genes gene identifiers (Ensembl IDs or symbols)
#' @param table gene table with Gene.stable.ID, Gene.name and Gene.Synonym columns
#' @param species species of the table
#' @return logical vector; synonyms do not match genes that are official symbols of other genes
#'
matchGeneTable <- function(genes, table, species) {
    genes %in% table$Gene.stable.ID |
        genes %in% table$Gene.name |
        (genes %in% table$Gene.Synonym & !(genes %in% official_names[[species]]))
}
