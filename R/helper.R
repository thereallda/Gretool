#' Differential modification by linear model test
#'
#' @param object A Gretool object containing counts and enrichment results.
#' @param col.data \code{data.frame} with at least three columns (indicate condition, enrich and biological groups). 
#'   Rows of \code{col.data} correspond to columns of \code{data}. 
#' @param contrast.df Data frame of contrast, where extracting results as 
#'   first column vs. second column. 
#' @param norm.method Normalization methods to use 
#' @param test.gene.id List of gene ids to be tested 
#' @param assay.colname Name of the assay column in \code{col.data}, e.g., "enrich". 
#' @param biology.colname Name of the biological column in \code{col.data}, e.g., "bio". 
#' @param input.id Input library id, must be consistent with the enrich column of \code{col.data}, e.g., "Input". 
#' @param enrich.id Enrich library id, must be consistent with the enrich column of \code{col.data}, e.g., "Enrich".  
#' @param norm Reserved for compatibility; currently unused. Select normalization
#'   using \code{norm.method}.
#' @param adjust Whether to perform adjustment based on input expression levels.
#' @param p.cutoff P values Cutoff for significant differential modification genes. 
#' @param pseudo.count Minimal offset to prevent negative values. 
#' @param eps Threshold to prevent negative values, default: 1e-4
#' @param shrink_lambda Factor to control the shrinkage of expression size factor from input, default: 0. 
#' @param lfc.thresh Log2 fold-change threshold for significant differential modification, default: log2(1.3).
#'
#' @return Named list of differential modification tables, in the order of
#'   \code{contrast.df}, named \code{Group1_vs_Group2} (made unique if necessary).
#'   Each table contains group-specific enrichment logFC and FDR, their logFC
#'   difference (Group1 minus Group2), and \code{mod.logFC} and \code{mod.FDR}
#'   from the differential modification test. Tested genes without enrichment
#'   estimates are retained with missing enrichment values and classification.
#' @export
#'
DiffModification <- function(object,
                             col.data,
                             contrast.df,
                             norm.method=NULL,
                             test.gene.id=NULL,
                             assay.colname = 'assay',
                             biology.colname = 'bio',  
                             input.id = "Input",
                             enrich.id = "Enrich",
                             norm = FALSE,
                             adjust = TRUE,
                             p.cutoff = 0.05,
                             pseudo.count = 0.125,
                             eps = 1e-4,
                             shrink_lambda=0,
                             lfc.thresh = log2(1.3)
) {
  required <- c("condition", assay.colname, biology.colname)
  if (!all(required %in% colnames(col.data))) {
    stop("col.data must contain: ", paste(required, collapse = ", "), ".")
  }
  if (!is.data.frame(contrast.df) || ncol(contrast.df) != 2L || nrow(contrast.df) == 0L) {
    stop("contrast.df must be a non-empty data frame with two columns: Group1 and Group2.")
  }
  contrast.df[] <- lapply(contrast.df, as.character)
  colnames(contrast.df) <- c("Group1", "Group2")
  if (anyNA(contrast.df) || any(!nzchar(as.matrix(contrast.df))) ||
      any(contrast.df$Group1 == contrast.df$Group2)) {
    stop("Each contrast must specify two distinct, non-missing biological groups.")
  }

  if (!is.null(norm.method)) {
    data <- Gretool::Counts(object, slot='sample', method=norm.method)
  } else {
    data <- Gretool::Counts(object, slot='sample', method='Raw')
  }
  
  if (!is.null(test.gene.id)) {
    data <- data[rownames(data) %in% test.gene.id, , drop = FALSE]
  }

  if (nrow(col.data) != ncol(data) ||
      !identical(as.character(col.data$condition), as.character(object$condition))) {
    stop("Rows of col.data must correspond to the count columns in the same sample order.")
  }
  bio_groups <- as.character(col.data[[biology.colname]])
  groups <- unique(c(contrast.df$Group1, contrast.df$Group2))
  if (!all(groups %in% bio_groups)) {
    stop("Contrast groups are missing from col.data: ",
         paste(setdiff(groups, bio_groups), collapse = ", "), ".")
  }
  res.ls <- getEnrichment(object, slot = "sample", filter = FALSE)
  if (!length(res.ls)) {
    stop("Run FindEnrichment before DiffModification.")
  }
  enrichment.map <- .enrichmentMap(col.data, assay.colname, biology.colname,
                                   input.id, enrich.id)
  enrichment.map <- .resolveEnrichmentMap(
    enrichment.map, res.ls, object@parameter$enrichment_map$sample
  )

  # split data
  enrich.idx <- as.character(col.data[[assay.colname]]) == enrich.id
  input.idx <- as.character(col.data[[assay.colname]]) == input.id
  data_enrich <- data[, enrich.idx, drop = FALSE]
  data_input <- data[, input.idx, drop = FALSE]
  
  # adjust enrich data by normalized input data
  if (adjust) {
    if (!identical(bio_groups[enrich.idx], bio_groups[input.idx])) {
      stop("Input and enrichment samples must be paired in the same biological group order for adjustment.")
    }
    # compute gene-wise size factor
    sizeF <- .expressionFactor(data_input, eps=eps)
    sizeF <- .shrinkClip(sizeF, shrink_lambda = shrink_lambda)
    data_enrich <- data_enrich / sizeF
  }
  # design matrix
  bio_group <- bio_groups[enrich.idx]
  
  # differential test based on linear model
  deg <- edgeRDE(round(data_enrich),
                 group = bio_group,
                 contrast.df = contrast.df,
                 design.formula = ~0+condition,
                 norm.factors = rep(1, ncol(data_enrich)), # no normalization during testing
                 only.pos = F)
  
  if (length(deg$res.ls) != nrow(contrast.df)) {
    stop("The differential result count does not match the rows of contrast.df.")
  }

  merged <- lapply(seq_len(nrow(contrast.df)), function(i) {
    group1 <- contrast.df$Group1[i]
    group2 <- contrast.df$Group2[i]
    df1 <- .mergeDiffModWithEnrich(
      diffmod_res = deg$res.ls[[i]],
      enrich1 = res.ls[[enrichment.map$result.name[match(group1, enrichment.map$bio)]]],
      enrich2 = res.ls[[enrichment.map$result.name[match(group2, enrichment.map$bio)]]],
      group1 = group1,
      group2 = group2,
      lfc.thresh = lfc.thresh,
      p.thresh = p.cutoff
    )
    df1$logCPM <- NULL
    return(df1)
  })
  names(merged) <- make.unique(paste(contrast.df$Group1, contrast.df$Group2, sep = "_vs_"))
  return(merged)
}

#' Size factor based on input expression
#'
#' @param data_input Input count matrix with genes in rows and samples in columns.
#' @param eps see description in \code{DiffModification}
#'
#' @return vector of expression factors
#'
.expressionFactor <- function(data_input, eps = 1e-4) {
  t(apply(data_input, 1, function(x) {
    x2 <- .rmzero(x, eps)
    size <- x2 / mean(x2)
    size
  }))
}

#' Shrink factors toward 1 and clip bounds
#'
#' @param size_factor from \code{.expressionFactor}.
#' @param shrink_lambda see description in \code{DiffModification}.
#' @param min_factor minimum factor to clip, default: 1e-6.
#' @param max_factor maximum factor to clip, default: 1e6.
#'
#' @return shrunk expression factors
.shrinkClip <- function(size_factor, 
                       shrink_lambda = 0, 
                       min_factor = 1e-6, 
                       max_factor = 1e6) {
  # shrink_lambda in [0,1], 0=no shrink, 1=full shrink to 1
  size_factor2 <- as.matrix(size_factor)
  size_factor2 <- (1 - shrink_lambda) * size_factor2 + shrink_lambda * 1
  size_factor2[size_factor2 < min_factor] <- min_factor
  size_factor2[size_factor2 > max_factor] <- max_factor
  size_factor2
}

#' Remove 0 from vector
#'
#' @param x Numeric vector of counts to make strictly positive.
#' @param eps see description in \code{DiffModification}
#'
#' @return vector
.rmzero <- function(x, eps = 1e-4) {
  # replace zero or negative values by eps
  x[is.na(x) | x <= 0] <- eps
  x
}

#' Merge differential modification data with enrichment data
#'
#' @param diffmod_res Table of differential modification results from \code{DiffModification}.
#' @param enrich1,enrich2 Enrichment result tables for Group1 and Group2.
#' @param group1,group2 Explicit biological group labels; these are never split.
#' @param lfc.thresh Log2 fold-change threshold for significant differential modification.
#' @param p.thresh P values threshold for significant differential modification. 
#'
#' @return A merged data frame retaining all tested genes.
.mergeDiffModWithEnrich <- function(
    diffmod_res,
    enrich1,
    enrich2,
    group1,
    group2,
    lfc.thresh = log2(1.2),
    p.thresh = 0.05
) {
  tables <- list(diffmod_res = diffmod_res, enrich1 = enrich1, enrich2 = enrich2)
  for (label in names(tables)) {
    tab <- tables[[label]]
    if (!is.data.frame(tab) || !all(c("GeneID", "logFC", "FDR") %in% names(tab))) {
      stop(label, " must contain GeneID, logFC, and FDR columns.")
    }
    if (anyNA(tab$GeneID) || anyDuplicated(tab$GeneID)) {
      stop(label, " must contain unique, non-missing GeneID values.")
    }
  }

  enr1 <- enrich1[, c("GeneID", "logFC", "FDR"), drop = FALSE]
  enr2 <- enrich2[, c("GeneID", "logFC", "FDR"), drop = FALSE]

  # rename for clarity
  colnames(enr1)[2:3] <- paste0(group1, c(".logFC", ".FDR"))
  colnames(enr2)[2:3] <- paste0(group2, c(".logFC", ".FDR"))
  names(diffmod_res)[names(diffmod_res) == "logFC"] <- "mod.logFC"
  names(diffmod_res)[names(diffmod_res) == "FDR"] <- "mod.FDR"
  enrichment.cols <- c(names(enr1)[-1], names(enr2)[-1])
  if (anyDuplicated(enrichment.cols) || any(enrichment.cols %in% names(diffmod_res))) {
    stop("Group labels produce overlapping result column names.")
  }
  
  # Merge everything
  merged <- diffmod_res %>%
    left_join(enr1, by = "GeneID") %>%
    left_join(enr2, by = "GeneID")
  
  # Compute enrichment FC difference
  merged$logFC.diff <- merged[[paste0(group1, ".logFC")]] -
    merged[[paste0(group2, ".logFC")]]
  
  # Classify Up / Down / NS
  merged$mod.type <- "NS"
  merged$mod.type[is.na(merged$logFC.diff) | is.na(merged$mod.FDR)] <- NA_character_
  merged$mod.type[which(merged$logFC.diff >= lfc.thresh & merged$mod.FDR < p.thresh)] <- "Up"
  merged$mod.type[which(merged$logFC.diff <= -lfc.thresh & merged$mod.FDR < p.thresh)] <- "Down"
  merged$mod.type <- factor(merged$mod.type, levels=c('Up','Down','NS'))
  merged <- merged[order(merged$mod.type, decreasing = T),]
  return(merged)
}

#' Perform total count normalization
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features. 
#'
#' @return List containing normalized counts and normalized factors for library size. 
#' @export
#'
normTC <- function(data) {
  
  normFactor <- rep(1,ncol(data))
  sizeFactor <- normFactor*colSums(data)/1e6
  dataNorm <- t(t(data)/sizeFactor)
  
  return(list(
    dataNorm = dataNorm,
    normFactor = normFactor
  ))
}

#' Perform upper-quartile normalization
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features. 
#'
#' @return List containing normalized counts and normalized factors for library size. 
#' @export
#'
#' @importFrom edgeR calcNormFactors
normUQ <- function(data) {
  
  normFactor <- edgeR::calcNormFactors(data, method = "upperquartile")
  sizeFactor <- normFactor*colSums(data)/1e6
  dataNorm <- t(t(data)/sizeFactor)
  
  return(list(
    dataNorm = dataNorm,
    normFactor = normFactor
  ))
}

#' Perform TMM normalization
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features.
#'
#' @return List containing normalized counts and normalized factors for library size. 
#' @export
#'
#' @importFrom edgeR calcNormFactors
normTMM <- function(data) {
  
  normFactor <- edgeR::calcNormFactors(data, method = "TMM")
  sizeFactor <- normFactor*colSums(data)/1e6
  dataNorm <- t(t(data)/sizeFactor)
  
  return(list(
    dataNorm = dataNorm,
    normFactor = normFactor
  ))
}

#' Perform DESeq normalization
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features.
#'
#' @return List containing normalized counts and normalized factors for library size. 
#' @export
#'
#' @importFrom edgeR calcNormFactors
normDESeq <- function(data) {
  
  normFactor <- edgeR::calcNormFactors(data, method = "RLE")
  sizeFactor <- normFactor*colSums(data)/1e6
  dataNorm <- t(t(data)/sizeFactor)
  
  return(list(
    dataNorm = dataNorm,
    normFactor = normFactor
  ))
}

#' Perform PossionSeq normalization
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features.
#' @param ... Additional parameters can be passed to \code{PS.Est.Depth}. 
#'
#' @return List containing normalized counts and normalized factors for library size. 
#' @export
#'
normPossionSeq <- function(data, ...) {
  
  sizeFactor <- PS.Est.Depth(data, ...)
  normFactor <- sizeFactor*1e6/colSums(data)
  dataNorm <- t(t(data)/sizeFactor)
  
  return(list(
    dataNorm = dataNorm,
    normFactor = normFactor
  ))
}

#' Perform RUV normalization 
#'
#' @param data A un-normalized count data matrix of shape n x p, where n is 
#' the number of samples and p is the number of features.
#' @param control.idx Vector of control genes' id. 
#' @param sc.idx A numeric matrix specifying the replicate samples for which to 
#' compute the count differences used to estimate the factors of unwanted variation.
#' @param method Perform RUVg or RUVs normalization. 
#' @param k The number of factors of unwanted variation to be estimated from the data.
#' @param drop The number of singular values to drop in the estimation of 
#' unwanted variation, default drop the first singular value that represent the 
#' difference between enrichment and input. 
#' @param log Whether to perform log2-transformation with 1 offset on data 
#' matrix (default: TRUE), while normalized counts are returned in non-log format.  
#'
#' @return List containing normalized counts and adjust factors for adjusting unwanted variation. 
#' @export
#'
normRUV <- function(data, 
                    control.idx = NULL, 
                    sc.idx = NULL, 
                    method = c("RUVg", "RUVs", "RUVse"),
                    k = 1,
                    drop = 0,
                    log = TRUE) {
  
  if (is.null(control.idx)) {
    control.idx <- rownames(data)
  }
  
  # index for all zero
  zero.idx <- data == 0
  
  if (log) {
    dataNorm <- log2(data + 1)
  } else {
    dataNorm <- data
  }
  
  if (method == "RUVg") {
    ruv.set <- enRUVg(dataNorm, control.idx=control.idx, k=k, drop=drop, log=FALSE)
  }
  
  if (method %in% c("RUVs","RUVse")) {
    ruv.set <- enRUVs(dataNorm, control.idx=control.idx, k=k, drop=drop, sc.idx=sc.idx, log=FALSE)
  }
  
  # return natural values
  dataNorm <- 2^(ruv.set$normalizedCounts)
  # restore zero
  dataNorm[zero.idx] <- 0
  
  return(list(
    dataNorm = dataNorm,
    adjustFactor = ruv.set$W,
    alpha = ruv.set$alpha
  ))
}

# Build one explicit enrichment/input condition pair per biological group.
.enrichmentMap <- function(col.data, assay.colname, biology.colname = NULL,
                           input.id = "Input", enrich.id = "Enrich") {
  if (!all(c("condition", assay.colname) %in% colnames(col.data))) {
    stop("Metadata must contain condition and ", assay.colname, " columns.")
  }
  if (is.null(biology.colname) && "bio" %in% colnames(col.data)) {
    biology.colname <- "bio"
  }
  if (!is.null(biology.colname) && !biology.colname %in% colnames(col.data)) {
    stop("Biological group column not found: ", biology.colname, ".")
  }
  assay <- as.character(col.data[[assay.colname]])
  condition <- as.character(col.data$condition)
  if (anyNA(assay) || anyNA(condition) || any(!nzchar(condition))) {
    stop("Assay and condition labels must be non-missing and non-empty.")
  }
  keep <- assay %in% c(input.id, enrich.id)
  assay <- assay[keep]
  condition <- condition[keep]
  if (!length(condition)) {
    stop("No input or enrichment samples match the supplied assay labels.")
  }
  if (is.null(biology.colname)) {
    # Support older objects using the documented '<group>.<assay>' convention.
    suffix <- paste0(".", assay)
    if (!all(endsWith(condition, suffix))) {
      stop("Provide a biological group column through biology.colname; ",
           "otherwise condition labels must end with .<assay>.")
    }
    bio <- substr(condition, 1L, nchar(condition) - nchar(suffix))
  } else {
    bio <- as.character(col.data[[biology.colname]])[keep]
  }
  if (anyNA(bio) || any(!nzchar(bio))) {
    stop("Biological group labels must be non-missing and non-empty.")
  }
  annotation <- unique(data.frame(condition, assay, bio, stringsAsFactors = FALSE))
  if (anyDuplicated(annotation$condition)) {
    stop("Each condition must identify exactly one assay and biological group.")
  }
  groups <- unique(bio)
  rows <- lapply(groups, function(group) {
    input <- unique(condition[bio == group & assay == input.id])
    enrich <- unique(condition[bio == group & assay == enrich.id])
    if (length(input) != 1L || length(enrich) != 1L) {
      stop("Biological group '", group,
           "' must have exactly one input condition and one enrichment condition.")
    }
    data.frame(bio = group, enrich.condition = enrich, input.condition = input,
               result.name = paste(enrich, input, sep = "_"), stringsAsFactors = FALSE)
  })
  mapping <- do.call(rbind, rows)
  if (anyDuplicated(mapping$result.name)) {
    stop("Enrichment condition pairs produce duplicate result names.")
  }
  mapping
}

# Resolve exact result keys, using saved contrast metadata when available.
.resolveEnrichmentMap <- function(mapping, results, stored = NULL) {
  keys <- names(results)
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
    stop("Enrichment results must have unique, non-empty names; rerun FindEnrichment.")
  }
  if (!is.null(stored)) {
    required <- c("enrich.condition", "input.condition", "result.name")
    if (!is.data.frame(stored) || !all(required %in% names(stored)) ||
        anyNA(stored[, required, drop = FALSE])) {
      stop("Saved enrichment mapping is invalid; rerun FindEnrichment.")
    }
    mapping$result.name <- vapply(seq_len(nrow(mapping)), function(i) {
      hit <- which(stored$enrich.condition == mapping$enrich.condition[i] &
                   stored$input.condition == mapping$input.condition[i])
      if (length(hit) != 1L) {
        stop("Missing or ambiguous saved enrichment mapping for biological group '",
             mapping$bio[i], "'; rerun FindEnrichment.")
      }
      as.character(stored$result.name[hit])
    }, character(1))
  } else {
    # Reconstruct keys generated by older edgeRDE versions, without splitting them.
    legacy <- gsub("-", "_", gsub("condition", "", paste0(
      "condition", mapping$enrich.condition, "-condition", mapping$input.condition
    )))
    mapping$result.name <- vapply(seq_len(nrow(mapping)), function(i) {
      candidates <- unique(c(mapping$result.name[i], legacy[i]))
      hit <- candidates[candidates %in% keys]
      if (length(hit) != 1L) {
        stop("Missing or ambiguous enrichment result for biological group '",
             mapping$bio[i], "'. Expected '", mapping$result.name[i],
             "'; rerun FindEnrichment with matching biological metadata.")
      }
      hit
    }, character(1))
  }
  if (any(!mapping$result.name %in% keys) || anyDuplicated(mapping$result.name)) {
    stop("Enrichment mapping must identify one distinct, existing result per biological group.")
  }
  mapping
}

#' Find enriched genes between enrich and input samples
#'
#' @param object object.
#' @param slot Which slot, one of \code{sample} or \code{spike_in}.  
#' @param norm.method Which normalization method to use for differential analysis, 
#' must be one of the methods presented in the selected slot.  
#' @param logfc.cutoff Filter genes by at least X-fold difference (log2-scale) 
#' between the two groups of samples, default: 1. 
#' @param p.cutoff Filter genes by no more than \code{p.cutoff} adjusted p-value, default: 0.05. 
#' @param only.pos Whether significant differential genes only consider genes with positive fold-change.
#' @param biology.colname Optional biological group column in the object's sample
#'   metadata. By default, use \code{bio} if present; otherwise infer the group
#'   by removing the exact terminal \code{.<assay>} from each condition label.
#'   Each biological group must have one input condition and one enrichment condition.
#' @param ... Additional parameters can be passed to \code{edgeRDE}. 
#' 
#' @name FindEnrichment 
#' @aliases FindEnrichment  FindEnrichment,Gretool,character,character,numeric,numeric-method
#' 
#' @return Updated object, with enrichment result names preserved and an explicit
#'   condition-to-result mapping saved in \code{parameter$enrichment_map[[slot]]}.
#'   Enrichment tables include \code{logFC.SE}; see \code{edgeRDE} for its
#'   approximation and interpretation when logFC shrinkage is enabled.
#' @export
#'
FindEnrichment <- function(object, slot=c("sample","spike_in"), norm.method, 
                            logfc.cutoff=1, p.cutoff=0.05, only.pos=TRUE, ...,
                            biology.colname = NULL) {

  enrichment.map <- .enrichmentMap(
    as.data.frame(SummarizedExperiment::colData(object)),
    assay.colname = "enrich", biology.colname = biology.colname,
    input.id = object@parameter$input.id, enrich.id = object@parameter$enrich.id
  )
  contrast_df <- data.frame(Group1 = enrichment.map$enrich.condition,
                            Group2 = enrichment.map$input.condition)
  # extract sample or spike-in counts
  slot <- match.arg(slot, choices = c("sample","spike_in"))
  
  # test if chosen method in object 
  if (is.null(names(object@norm_factors[[slot]]))) {
    stop("Normalizations for ", slot, " not found. At least one normalization should be performed.")
  }
  norm.method <- match.arg(norm.method, choices = names(object@norm_factors[[slot]]))
  
  if (slot == "spike_in") {
    counts_df <- SummarizedExperiment::assay(object)[SummarizedExperiment::rowData(object)$SpikeIn,]
  } 
  else if (slot == "sample" & any(SummarizedExperiment::rowData(object)$Synthetic)) {
    counts_df <- SummarizedExperiment::assay(object)[!SummarizedExperiment::rowData(object)$SpikeIn & !SummarizedExperiment::rowData(object)$Synthetic,]
  } 
  else {
    counts_df <- SummarizedExperiment::assay(object)[!SummarizedExperiment::rowData(object)$SpikeIn,]
  }
  
  # get list of factors 
  factor.ls <- getFactor(object, slot=slot, method=norm.method)
  if ( !is.null(factor.ls[["normFactor"]]) ) {
    if ( !is.null(factor.ls[["adjustFactor"]]) ) {
      # if norm factors and adjust factors were both provided
      de <- edgeRDE(counts = counts_df,
                    group = object$condition,
                    contrast.df = contrast_df,
                    norm.factors = factor.ls$normFactor,
                    adjust.factors = factor.ls$adjustFactor,
                    logfc.cutoff = logfc.cutoff, p.cutoff = p.cutoff,
                    only.pos = only.pos, ...)
    } else {
      # if only norm factors were provided
      de <- edgeRDE(counts = counts_df,
                    group = object$condition,
                    contrast.df = contrast_df,
                    norm.factors = factor.ls$normFactor,
                    design.formula = as.formula("~0+condition"),
                    logfc.cutoff = logfc.cutoff, p.cutoff = p.cutoff,
                    only.pos = only.pos, ...)
    }
  } else {
    stop("One or both of \"normFactor\" and \"adjustFacotr\" should be provided.")
  }
  # save enrichment in object
  enrichment.map$result.name <- names(de$res.ls)
  enrichment.map <- .resolveEnrichmentMap(enrichment.map, de$res.ls, enrichment.map)
  object@enrichment[[slot]] <- de$res.ls
  object@enrichment_filtered[[slot]] <- de$res.sig.ls
  object@parameter$enrichment_map[[slot]] <- enrichment.map
  
  return(object)
}

#' Apply specific normalization method
#'
#' @param object object. 
#' @param slot Which slot, one of \code{sample} or \code{spike_in}.  
#' @param method Which normalization methods to perform. 
#'
#' @return updated object
#' @export
#' 
#' @importFrom SummarizedExperiment assay rowData
#' @importFrom stringr str_extract
UseNormalization <- function(object, slot=c("sample","spike_in"), method) {
  
  # sample or spike-in 
  slot <- match.arg(slot, choices = c("sample","spike_in"))
  
  # get raw counts
  if (slot == "spike_in") {
    # only spike-in counts
    counts_df <- SummarizedExperiment::assay(object)[SummarizedExperiment::rowData(object)$SpikeIn,]
  } 
  else {
    # All counts
    counts_df <- SummarizedExperiment::assay(object)
  }
  
  # method.curr[1]: scaling; method.curr[2]: RUV; method.curr[3]: number of k
  method.curr <- unlist(strsplit(method, split = "_"))
  
  # check whether selected method can be provided
  if (!method.curr[1] %in% c("Raw","TC","UQ","DESeq","TMM","PossionSeq")) {
    stop("Scaling method: ", method.curr[1], " is not provided. It should be one of ", c("Raw","TC","UQ","DESeq","TMM","PossionSeq"))
  }
  if (length(method.curr) > 1 & !method.curr[2] %in% c("RUVg","RUVs","RUVse")) {
    stop("RUV method: ", method.curr[2], " is not provided. It should be one of ", c("RUVg","RUVs","RUVse"))
  }
  if (length(method.curr) > 2 & is.na(stringr::str_extract(method.curr[3],"k"))) {
    stop("Use x number of factors to estimate unwanted variation as \"kx\", but not ", method.curr[3])
  }  
  if (length(method.curr) > 2 & as.numeric(stringr::str_extract(method.curr[3],"\\d")) > ncol(object)) {
    stop("Number of required factors exceed, try least.")
  } 
  
  # scaling
  neg.control <- getGeneSet(object, "NegControl")
  if (method.curr[1] == "Raw") {
    counts_scale <- list(dataNorm=counts_df, normFactor=rep(1, ncol(counts_df)))
  } 
  else {
    normScaling <- get(paste0("norm", method.curr[1]))
    
    if (slot == "spike_in") {
      counts_scale <- normScaling(counts_df)
    } 
    else {
      counts_sp_scale <- normScaling(counts_df[SummarizedExperiment::rowData(object)$SpikeIn,])
      counts_nsp_scale <- normScaling(counts_df[!SummarizedExperiment::rowData(object)$SpikeIn,])
      dataNorm <- rbind(counts_nsp_scale$dataNorm, counts_sp_scale$dataNorm[neg.control,])
      # counts_scale contain both normalized data and normalization factors
      counts_scale <- list(dataNorm = dataNorm, 
                           normFactor = counts_nsp_scale$normFactor)
    }
  }
  
  # RUV
  sc_idx <- CreateGroupMatrix(object$condition)
  enrich_idx <- CreateGroupMatrix(object$enrich)
  if (method.curr[2] %in% c("RUVg", "RUVs", "RUVse")) {
    
    sc.idx <- switch(method.curr[2],
                     "RUVg" = NULL,
                     "RUVs" = sc_idx,
                     "RUVse" = enrich_idx)
    
    if (slot == "spike_in") {
      counts_norm <- normRUV(counts_scale$dataNorm,
                             control.idx = neg.control,
                             sc.idx = sc.idx,
                             method = method.curr[2],
                             k = as.numeric(gsub("k", "", method.curr[3])))
    } 
    else {
      counts_norm <- normRUV(counts_scale$dataNorm,
                             control.idx = neg.control,
                             sc.idx = sc.idx,
                             method = method.curr[2],
                             k = as.numeric(gsub("k", "", method.curr[3])))
      # return only non-spike-in counts
      counts_norm$dataNorm <- counts_norm$dataNorm[!rownames(counts_norm$dataNorm) %in% neg.control,]
    }
    
  } 
  else {
    counts_norm <- counts_scale
  }
  
  Counts(object, slot=slot, method=method) <- counts_norm$dataNorm
  
  object@norm_factors[[slot]][[method]] <- list(normFactor=counts_scale$normFactor,
                                                adjustFactor=counts_norm$adjustFactor)
  return(object)
}

#' Enrichment level of synthetic RNA
#'
#' @param object A Gretool object with synthetic RNA IDs supplied at construction.
#' @param method Normalization method, such as \code{Raw}, \code{TC}, or
#'   \code{TC_RUVs_k1}.
#' @param log Whether to return enrichment and its standard error on the log2
#'   scale (default: TRUE); otherwise return the fold-change scale.
#' @param pseudo.count Positive offset added to each library's mean normalized
#'   count before calculating the ratio, default: 1.
#' @param biology.colname Optional biological group column in \code{colData}.
#'   Use \code{bio} if present; otherwise infer groups from the exact terminal
#'   \code{.<assay>} in condition labels.
#' @param pair.colname Optional column identifying matched input/enrichment pairs
#'   within each biological group. Each ID must occur once in each library.
#'   NULL (default) treats libraries as independent, even if sizes are equal.
#'
#' @details Libraries are identified by exact matches between the \code{enrich}
#'   column in \code{colData} and the object's \code{input.id}/\code{enrich.id}.
#'   Enrichment is calculated separately for each synthetic RNA and biological
#'   group as \code{(mean_enrich + pseudo.count) / (mean_input + pseudo.count)}.
#'   Unequal sample sizes are supported for independent libraries.
#'
#'   The standard error is a first-order (delta-method) approximation. Let E and
#'   I be the library means, vE and vI their sample variances, nE and nI their
#'   sizes, and p the pseudocount. For independent libraries, relative variance
#'   is \code{vE / (nE * (E+p)^2) + vI / (nI * (I+p)^2)}. Its square root is
#'   divided by \code{log(2)} for the log2 standard error, or multiplied by the
#'   fold change for the fold-change standard error. Explicitly paired libraries
#'   additionally subtract \code{2 * cEI / (n * (E+p) * (I+p))}, where cEI is
#'   the sample covariance of paired replicate counts.
#'   Uncertainty treats fitted normalization factors as fixed. If either library
#'   has fewer than two samples, \code{se} is NA. This is the standard error of
#'   the estimated enrichment, not the standard deviation of individual ratios.
#'
#' @return A data frame with one row per synthetic RNA and biological group:
#'   \code{GeneID}, \code{bio}, \code{n_input}, \code{n_enrich}, \code{mean_input},
#'   \code{mean_enrich}, \code{enrichment}, and \code{se}. The last two columns
#'   use the scale selected by \code{log}. This replaces the sample-level matrix
#'   returned before version 1.1.0.
#' @export
#'
#' @importFrom SummarizedExperiment assay rowData
#' @importFrom stringr str_extract
synEnrichment <- function(object, method="TC", log=TRUE, pseudo.count=1,
                          biology.colname=NULL, pair.colname=NULL) {
  syn_id <- SummarizedExperiment::rowData(object)$Synthetic
  if (is.null(syn_id) || anyNA(syn_id) || !any(syn_id)) {
    stop("Synthetic RNA id not provided in the object")
  }
  if (!is.logical(log) || length(log) != 1L || is.na(log)) {
    stop("log must be TRUE or FALSE.")
  }
  if (!is.numeric(pseudo.count) || length(pseudo.count) != 1L ||
      !is.finite(pseudo.count) || pseudo.count <= 0) {
    stop("pseudo.count must be a positive, finite number.")
  }
  if (!is.character(method) || length(method) != 1L || is.na(method)) {
    stop("method must be a single normalization method name.")
  }
  metadata <- as.data.frame(SummarizedExperiment::colData(object))
  mapping <- .enrichmentMap(metadata, "enrich", biology.colname,
                            object@parameter$input.id, object@parameter$enrich.id)
  if (!is.null(pair.colname) &&
      (!is.character(pair.colname) || length(pair.colname) != 1L ||
       is.na(pair.colname) || !pair.colname %in% names(metadata))) {
    stop("pair.colname must name a column in colData(object).")
  }

  # get raw counts
  counts_df <- SummarizedExperiment::assay(object)
  if (any(!is.finite(counts_df)) || any(counts_df < 0)) {
    stop("Counts must be finite and non-negative.")
  }

  method.curr <- strsplit(method, split = "_", fixed = TRUE)[[1]]
  if (!method.curr[1] %in% c("Raw","TC","UQ","DESeq","TMM","PossionSeq")) {
    stop("Unknown scaling method: ", method.curr[1], ".")
  }
  use.ruv <- length(method.curr) == 3L
  if (!length(method.curr) %in% c(1L, 3L) ||
      (use.ruv && (!method.curr[2] %in% c("RUVg", "RUVs", "RUVse") ||
                   !grepl("^k[1-9][0-9]*$", method.curr[3])))) {
    stop("method must be a scaling method or '<scaling>_<RUVg|RUVs|RUVse>_k<number>'.")
  }
  if (use.ruv) {
    ruv.k <- as.numeric(sub("^k", "", method.curr[3]))
    if (!is.finite(ruv.k) || ruv.k >= ncol(object)) {
      stop("The number of RUV factors must be less than the sample size.")
    }
  }

  # scaling
  if (method.curr[1] == "Raw") {
    counts_scale <- list(dataNorm=counts_df, normFactor=rep(1,ncol(counts_df)))
  } else {
    normScaling <- get(paste0("norm", method.curr[1]))
    counts_scale <- normScaling(counts_df)
  }
  
  if (use.ruv) {
    if (!"NegControl" %in% colnames(SummarizedExperiment::rowData(object))) {
      stop("Define negative control genes with Gretool before RUV normalization.")
    }
    controls <- getGeneSet(object, "NegControl")
    if (!length(controls)) stop("RUV normalization requires negative control genes.")
    sc_idx <- CreateGroupMatrix(object$condition)
    enrich_idx <- CreateGroupMatrix(metadata$enrich)
    sc.idx <- switch(method.curr[2],
                     "RUVg" = NULL,
                     "RUVs" = sc_idx,
                     "RUVse" = enrich_idx)
    counts_norm <- normRUV(counts_scale$dataNorm,
                           control.idx = controls,
                           sc.idx = sc.idx,
                           method = method.curr[2],
                           k = ruv.k)
    
  } else {
    counts_norm <- counts_scale
  }
  
  counts_norm <- counts_norm$dataNorm
  if (!identical(dimnames(counts_norm), dimnames(counts_df)) ||
      any(!is.finite(counts_norm)) || any(counts_norm < 0)) {
    stop("Normalization must return finite, non-negative counts with unchanged row and column names.")
  }
  synthetic <- counts_norm[syn_id, , drop = FALSE]
  summaries <- lapply(seq_len(nrow(mapping)), function(i) {
    input.idx <- which(metadata$enrich == object@parameter$input.id &
                       metadata$condition == mapping$input.condition[i])
    enrich.idx <- which(metadata$enrich == object@parameter$enrich.id &
                        metadata$condition == mapping$enrich.condition[i])
    if (!is.null(pair.colname)) {
      input.pair <- as.character(metadata[[pair.colname]][input.idx])
      enrich.pair <- as.character(metadata[[pair.colname]][enrich.idx])
      if (anyNA(c(input.pair, enrich.pair)) || any(!nzchar(c(input.pair, enrich.pair))) ||
          anyDuplicated(input.pair) || anyDuplicated(enrich.pair) ||
          !setequal(input.pair, enrich.pair)) {
        stop("Each pair ID must identify one input and one enrichment sample in group '",
             mapping$bio[i], "'. Use pair.colname = NULL for independent libraries.")
      }
      input.idx <- input.idx[match(enrich.pair, input.pair)]
    }
    input <- synthetic[, input.idx, drop = FALSE]
    enrich <- synthetic[, enrich.idx, drop = FALSE]
    n_input <- ncol(input)
    n_enrich <- ncol(enrich)
    mean_input <- rowMeans(input)
    mean_enrich <- rowMeans(enrich)
    fold_change <- (mean_enrich + pseudo.count) / (mean_input + pseudo.count)
    relative_variance <- rep(NA_real_, nrow(synthetic))
    if (n_input >= 2L && n_enrich >= 2L) {
      relative_variance <- apply(enrich, 1, stats::var) /
        (n_enrich * (mean_enrich + pseudo.count)^2) +
        apply(input, 1, stats::var) / (n_input * (mean_input + pseudo.count)^2)
      if (!is.null(pair.colname)) {
        covariance <- vapply(seq_len(nrow(synthetic)), function(j) {
          stats::cov(enrich[j, ], input[j, ])
        }, numeric(1))
        relative_variance <- relative_variance - 2 * covariance /
          (n_input * (mean_enrich + pseudo.count) * (mean_input + pseudo.count))
      }
      relative_variance <- pmax(relative_variance, 0)
    }
    data.frame(
      GeneID = rownames(synthetic), bio = mapping$bio[i],
      n_input = n_input, n_enrich = n_enrich,
      mean_input = mean_input, mean_enrich = mean_enrich,
      enrichment = if (log) log2(fold_change) else fold_change,
      se = if (log) sqrt(relative_variance) / base::log(2) else
        fold_change * sqrt(relative_variance),
      row.names = NULL, stringsAsFactors = FALSE
    )
  })
  return(do.call(rbind, summaries))
}

# Approximate log2 contrast SE, conditional on fitted dispersion and offsets.
.logFCSE <- function(fit, contrast) {
  design <- as.matrix(fit$design)
  means <- as.matrix(fit$fitted.values)
  contrast <- as.numeric(contrast)
  if (nrow(design) != ncol(means) || length(contrast) != ncol(design) ||
      any(!is.finite(contrast))) {
    stop("The contrast and fitted design dimensions must agree.")
  }
  dispersion <- edgeR::expandAsMatrix(fit$dispersion, dim(means), byrow = FALSE)
  weights <- means / (1 + dispersion * means)
  if (!is.null(fit$weights)) {
    weights <- weights * edgeR::expandAsMatrix(fit$weights, dim(means), byrow = TRUE)
  }
  se <- vapply(seq_len(nrow(means)), function(i) {
    w <- weights[i, ]
    if (any(!is.finite(w)) || any(w < 0)) return(NA_real_)
    tryCatch({
      information <- crossprod(design, design * w)
      factor <- chol(information)
      # ||R^(-T) c||^2 = c^T (X^T W X)^(-1) c, without explicit inversion.
      z <- backsolve(factor, contrast, transpose = TRUE)
      value <- sqrt(sum(z^2)) / log(2)
      if (is.finite(value)) value else NA_real_
    }, error = function(e) NA_real_)
  }, numeric(1))
  names(se) <- rownames(means)
  se
}

#' Wrapper of edgeR procedure
#'
#' @param counts A un-normalized counts data matrix. 
#' @param group Vector of length p mapping the columns of \code{counts} to 
#'   corresponding samples group. 
#' @param norm.factors Vector of normalization factors with p length. 
#' @param adjust.factors Matrix with each column indicates the adjusting factors 
#'   that estimated from RUV. 
#' @param design.formula Formula
#' @param contrast.df Data frame of contrast, where extracting results as 
#'   first column vs. second column. 
#' @param coef Integer or character vector indicating which coefficients of the 
#'   linear model are to be tested equal to zero. Values must be columns or column names of design. 
#' @param logfc.cutoff Filter genes by at least X-fold difference (log2-scale) 
#'   between the two groups of samples, default: 1. 
#' @param p.cutoff Filter genes by no more than Y adjusted p-value, default: 0.05. 
#' @param prior.count Average prior count to be added to observation to shrink the estimated log-fold-changes towards zero, default: 0.125.
#' @param only.pos Only return positive genes in filtered results \code{res.sig.ls}, default: TRUE.
#' 
#' @return List containing differential analysis object, result table and filtered
#'   result table. Tables produced with \code{contrast.df} also contain
#'   \code{logFC.SE}, the approximate model-based standard error of the
#'   underlying unshrunk log2 contrast. It is NA when the fitted information
#'   matrix is singular or the estimate is non-finite.
#'
#' @details For each gene and contrast vector c, \code{logFC.SE} is
#'   \code{sqrt(t(c) \%*\% solve(t(X) \%*\% W \%*\% X) \%*\% c) / log(2)}, where X is
#'   the fitted design and W has diagonal entries \code{mu / (1 + dispersion * mu)}
#'   (multiplied by observation weights, if supplied in the fit). Fitted means
#'   are denoted by mu. The calculation treats estimated dispersions, normalization
#'   offsets, and adjustment factors as fixed.
#'
#'   Existing \code{logFC} values retain the shrinkage controlled by
#'   \code{prior.count}. Thus, when \code{prior.count > 0}, \code{logFC.SE} is
#'   not the exact standard error of that shrunken estimate and should not be
#'   used directly to form a confidence interval centered on it. With
#'   \code{prior.count = 0}, the estimate and standard error refer to the same
#'   unshrunk contrast. Tests specified through \code{coef} are unchanged.
#' @export
#'
#' @import edgeR
#' @import dplyr
#' @importFrom stats model.matrix
#' @importFrom limma makeContrasts
#' @importFrom tibble rownames_to_column
#' @importFrom pbapply pblapply
edgeRDE <- function(counts, 
                    group,  
                    norm.factors = NULL, 
                    adjust.factors = NULL, 
                    design.formula = NULL, 
                    contrast.df = NULL,
                    coef = NULL,
                    logfc.cutoff = 1, 
                    p.cutoff = 0.05, 
                    prior.count = 0.125,
                    only.pos = TRUE) {
  
  degs <- edgeR::DGEList(counts, group = group)
  
  if (is.null(norm.factors)) {
    degs <- edgeR::calcNormFactors(degs, method = "RLE") # Default: perform RLE normalization
  } else {
    degs$samples$norm.factors <- norm.factors
  }
  
  if (is.null(adjust.factors)) {
    design.df <- data.frame(condition = group, row.names = colnames(counts))
    design.mat <- stats::model.matrix(design.formula, data = design.df)
  } else {
    design.df <- data.frame(condition = group, adjust.factors, row.names = colnames(counts))
    design.mat <- stats::model.matrix(as.formula(paste("~0+", paste(colnames(design.df), collapse = "+"))), data = design.df)
  }
  
  # estimate dispersion and fit GLM with progress bar
  cat("- Estimate dispersion & Fit GLM... \n")
  
  de.ls1 <- pbapply::pblapply(1, function(i) {
    degs <- edgeR::estimateDisp(degs, design = design.mat)
    fit.glm <- edgeR::glmFit(degs, design = design.mat, prior.count = prior.count)
    return(list(degs=degs, fit.glm=fit.glm))
  })
  # unlist
  degs <- de.ls1[[1]]$degs
  fit.glm <- de.ls1[[1]]$fit.glm
  
  # Testing DEGs 
  cat("- Testing differential genes... \n")
  if (is.null(coef) & !is.null(contrast.df)) {
    # construct contrast
    contrast.vec <- apply(contrast.df, 1, function(x) { paste(paste0("condition",x), collapse="-") })
    # progress bar
    de.ls2 <- pbapply::pblapply(1:length(contrast.vec), function(i) {
      contrast.mat <- limma::makeContrasts(contrasts = contrast.vec[i], levels=design.mat)
      # LRT 
      lrt.glm <- edgeR::glmLRT(fit.glm, contrast = contrast.mat)
      lrt.glm$table$logFC.SE <- .logFCSE(fit.glm, drop(contrast.mat))
      
      # extract DE results
      res1 <- edgeR::topTags(lrt.glm, n = Inf, adjust.method = "BH")
      res.tab <- res1$table %>% tibble::rownames_to_column(var = "GeneID")
      
      # filter significant DEGs
      if (only.pos) {
        res.sig.tab <- res.tab[res.tab$logFC >= logfc.cutoff & res.tab$FDR < p.cutoff,]
      } else {
        res.sig.tab <- res.tab[abs(res.tab$logFC) >= logfc.cutoff & res.tab$FDR < p.cutoff,]
      }
      return(list(res.tab = res.tab, res.sig.tab = res.sig.tab))
    })
    # unlist 
    res.ls <- lapply(de.ls2, function(x) x$res.tab)
    res.sig.ls <- lapply(de.ls2, function(x) x$res.sig.tab)
    names(res.ls) <- names(res.sig.ls) <- gsub("-","_",gsub("condition","",contrast.vec))
  } 
  if (!is.null(coef) & is.null(contrast.df)) { 
    de.ls2 <- pbapply::pblapply(1, function(i) {
      lrt.glm <- edgeR::glmLRT(fit.glm, coef = coef)
      res1 <- edgeR::topTags(lrt.glm, n = Inf, adjust.method = "BH")
      res.tab <- res1$table %>% tibble::rownames_to_column(var = "GeneID")
      # filter significant DEGs
      if (only.pos) {
        res.sig.tab <- res.tab[res.tab$logFC >= logfc.cutoff & res.tab$FDR < p.cutoff,]
      } else {
        res.sig.tab <- res.tab[abs(res.tab$logFC) >= logfc.cutoff & res.tab$FDR < p.cutoff,]
      }
      return(list(res.tab = res.tab, res.sig.tab = res.sig.tab))
    })
    res.ls <- lapply(de.ls2, function(x) x$res.tab)
    res.sig.ls <- lapply(de.ls2, function(x) x$res.sig.tab)
  }
  
  return(list(de.obj = degs, res.ls = res.ls, res.sig.ls = res.sig.ls))
}

#' Create a matrix for RUVSeq
#'
#' @param group.vec A vector indicating membership in a group.
#'
#' @return A matrix. 
#' @export
#'
#' @examples 
#' CreateGroupMatrix(c('a','b','b','c','c','c','a','d','d'))
CreateGroupMatrix <- function(group.vec) {
  group.vec <- factor(group.vec)
  group.mat <- matrix(-1, nrow = length(levels(group.vec)), ncol = max(table(group.vec)))
  for (i in 1:length(levels(group.vec))) {
    idxs <- which(group.vec == levels(group.vec)[i])
    group.mat[i, 1:length(idxs)] <- idxs
  }
  group.mat
}

#' Count numbers of each members
#'
#' @param group.vec Vector of members. 
#'
#' @return vector
#' @export
#'
#' @examples 
#' countReplicate(c('a','b','b','c','c','c','a','d','d'))
countReplicate <- function(group.vec) {
  group.vec <- factor(group.vec, levels = unique(group.vec)) # keep factor levels input order
  rep.vec <- vector("double")
  for (i in levels(group.vec)) {
    curr.group <- grep(i, group.vec, value = TRUE)
    curr.idx <- grep(i, group.vec)
    curr.reps <- which(curr.group == i)
    names(curr.reps) <- curr.idx
    rep.vec <- c(rep.vec, curr.reps)
  }
  rep.vec <- rep.vec[as.character(sort(as.integer(names(rep.vec))))] # sort as input order
  names(rep.vec) <- NULL
  return(rep.vec)
}


#' Combine list of DE results
#'
#' @param res.ls Named list of differential analysis results tables. 
#' Each elements in the list correspond to a table of differential analysis 
#' results between two groups of samples. 
#' @param logfc.col Column name of the log fold-change. 
#' @param levels Factor levels of the groups, default order by the element order of \code{res.ls}. 
#'
#' @return data.frame
#' @export
#'
#' @import dplyr
reduceRes <- function(res.ls, logfc.col, levels=names(res.ls)) {
  df <- data.frame()
  for (id in names(res.ls)) {
    curr <- res.ls[[grep(id, names(res.ls), value=TRUE)]] 
    df1 <- curr %>% 
      dplyr::mutate(Group = factor(rep(id, nrow(curr)), levels = levels)) %>% 
      dplyr::select(GeneID, !!sym(logfc.col), Group)
    df <- rbind(df, df1)
  }
  return(df)
}

#' Filter Low Expressed Genes
#'
#' @param x Input data, can be counts matrix or object.
#' @param group Vector or factor giving group membership for a oneway layout,
#' if appropriate, default: NULL.
#' @param min.count Minimum count required for at least some samples, default: 10.
#'
#' @return Filtered count matrix or updated object.
#' @export
#'
FilterLowExprGene <- function(x, group=NULL, min.count=10) {
  
  # get counts
  if (is.matrix(x) | is.data.frame(x)) { 
    data <- as.matrix(x)
  } else if ("Gretool" %in% as.character(class(x))) {
    data <- x@assays@data@listData[[1]]
  }
  
  # size of minimum samples
  if (is.null(group)) {
    min_sample <- ncol(data)
  } else {
    group <- as.factor(group)
    n_sample <- tabulate(group)
    min_sample <- min(n_sample[n_sample > 0])
  }
  
  # filter low genes
  keep <- rowSums(data >= min.count) >= min_sample
  x <- x[keep, ]
  
  if ("Gretool" %in% as.character(class(x))) {
    x <- .keepConsRows(x)
  }
  
  return(x)
}

#' Outlier Test
#' 
#' @description Rosner’s outlier test on principal component 1 to assess and 
#' remove potential outliers.
#'
#' @param x object
#' @param return Whether to return object or simply perform test, default FALSE
#' @param remove Whether to remove outliers. If TRUE, must be paired with 
#' "return=TRUE", default: FALSE
#'
#' @return updated object
#' @export
#'
#' @importFrom DESeq2 vst
#' @importFrom EnvStats rosnerTest
OutlierTest <- function(x, return=FALSE, remove=FALSE) {
  # get counts
  data <- as.matrix(x@assays@data@listData[[1]])
  
  # variance stabilizing transformation
  vt <- DESeq2::vst(data)
  
  # pricipal component analysis
  pc <- prcomp(t(vt))
  
  # Rosner’s outlier test on principal component 1
  test <- EnvStats::rosnerTest(pc$x[,1])$all.stats
  
  if (sum(test$Outlier) > 0 & return & remove) {
    outlier.idx <- test[test$Outlier == TRUE, ]$Obs.Num
    x <- x[, -outlier.idx]
  }
  
  # print test message
  cat("Rosner's outlier test\n")
  print(test)
  
  if (return) {
    return(x)
  }
}

#' Keep Consistent Rows in Object
#' 
#' @description Make sure the rows in `counts` slot and `assay` are consistent.
#' 
#' @param object object
#'
#' @return Updated object
#'
.keepConsRows <- function(object) {
  # get parameters
  spike.in.prefix <- object@parameter$spike.in.prefix
  synthetic.id <- object@parameter$synthetic.id
  
  # get counts
  data <- SummarizedExperiment::assay(object)
  data_nsp <- data[grep(paste(c(spike.in.prefix, synthetic.id), collapse = "|"), rownames(data), invert = TRUE),] # data from samples
  data_sp <- data[.safe_grep(spike.in.prefix, rownames(data)),] # data from spike-in
  
  # keep consistent rows in `counts` slot and assay
  if (!all(rownames(data_sp) %in% rownames(data))) {
    data_sp <- data_sp[intersect(rownames(data_sp), rownames(data)), ]
  }
  
  if (!all(rownames(data_nsp) %in% rownames(data))) {
    data_nsp <- data_nsp[intersect(rownames(data_nsp), rownames(data)), ]
  }
  
  object@counts$sample[["Raw"]] <- data_nsp
  object@counts$spike_in[["Raw"]] <- data_sp
  
  validObject(object)
  return(object)
}

##--Visualization--##

#' PCA plot from counts matrix
#' 
#' @details Perform PCA based on matrix using \code{prcomp}, and visualized with scatter plot.
#' 
#' @param object A count matrix.
#' @param use.pc Which two PCs to be used, default PC1 in x-axis and PC2 in y-axis.
#' @param color Vector indicates the color mapping of samples, default NULL.
#' @param label Vector of sample names or labels, default NULL.
#' @param shape Vector indicates the shape mapping of samples, default NULL.
#' @param title Plot title, default NULL. 
#' @param vst.norm Whether to perform \code{vst} transformation, default FALSE.
#' @param palette The color palette for different groups.
#' @param repel Whether to use \code{ggrepel} to avoid overlapping text labels or not, default TRUE.
#'
#' @return ggplot2 object
#' @export
#'
#' @import dplyr
#' @import ggplot2
#' @importFrom DESeq2 vst
#' @importFrom ggrepel geom_text_repel
#' @importFrom stats prcomp
#' @importFrom paintingr paint_palette
PCAplot <- function(object, use.pc=c(1,2),
                  color=NULL, label=NULL, shape=NULL, title=NULL,
                  vst.norm=FALSE, palette=NULL, repel=TRUE) {
  if (vst.norm) {
    counts_norm <- DESeq2::vst(as.matrix(object))
  } else {
    counts_norm <- object
  }
  # perform PCA
  pca <- prcomp(t(counts_norm))
  pc.var <- round(summary(pca)$importance[2,], 3)
  pca_dat <- as.data.frame(pca$x)
  
  # check if use.pc exceed the range of pcs
  use.pc <- paste0("PC", use.pc)
  if (!all(use.pc %in% colnames(pca_dat))) {
    stop(use.pc, "exceed the range of PCs.")
  }
  # mapping data
  var.ls <- list(color = color,
                 shape = shape
  )
  var.length <- unlist(lapply(var.ls, length))
  var.ls <- var.ls[var.length == max(var.length)]
  map_df <- as.data.frame(Reduce(cbind, var.ls))
  # combine with pca_dat if not empty
  if (!any(dim(map_df) == 0)) {
    colnames(map_df) <- names(var.ls)
    # re-assign class
    for (i in 1:ncol(map_df)) {
      class(map_df[,i]) <- class(var.ls[[i]])
    }
    pca_dat <- cbind(pca_dat, map_df)
  }
  
  # generate color palette
  if (!is.null(color) & is.null(palette)) {
    palette <- paintingr::paint_palette("Spring", length(unique(pca_dat$color)), "continuous")
  } 
  
  # create aes mapping
  map_ls <- list(x = use.pc[1],
                 y = use.pc[2],
                 color = "color",
                 shape = "shape")
  mapping <- do.call(ggplot2::aes_string, map_ls)
  
  p <- ggplot(pca_dat, mapping) +
    geom_vline(xintercept=0, color="grey80", lty=2) +
    geom_hline(yintercept=0, color="grey80", lty=2) +
    geom_point(size=3) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          legend.position = "top",
          axis.text = element_text(color="black")) +
    labs(x=paste0(use.pc[1], ": ", pc.var[ use.pc[1] ]*100, "%"),
         y=paste0(use.pc[2], ": ", pc.var[ use.pc[2] ]*100, "%"),
         title=title)
  
  # tune color
  if (is.character(color)) {
    p <- p + scale_color_manual(values = palette)
  } else if (is.numeric(color)) {
    p <- p + scale_color_gradientn(colors = palette)
  }

  # add text label
  if (!is.null(label)) {
    if (repel) {
      p <- p + ggrepel::geom_text_repel(label=label, max.overlaps = 20, color="black")
    } else {
      p <- p + geom_text(label=label, color="black")
    }
  }
  return(p)
}


#' Biplot of individuals and variables
#'
#' @param object PCA object returned by \code{prcomp}. 
#' @param score Vector of performance scores from normalization score. 
#' @param pt.label Whether to plot the point labels, default: TRUE. 
#' @param interactive Whether to demonstrate the plot interactively, default: FALSE. 
#'
#' @return plot
#' @export
#'
#' @import ggplot2
#' @importFrom paintingr paint_palette
#' @importFrom ggrepel geom_text_repel
#' @importFrom plotly ggplotly
PCA_Biplot <- function(object, score, pt.label=TRUE, interactive=FALSE) {
  
  # get data matrix 
  X <- object$x %*% solve(object$rotation)
  
  pc.var <- round(summary(object)$importance[2,], 3)
  pc.score <- as.data.frame(object$x)
  pc.score$method.id <- rownames(pc.score)
  pc.score$Performance <- score
  
  p <- ggplot(pc.score, aes(PC1, PC2, color=Performance, text=method.id)) +
    geom_point(size=3) +
    theme_bw() +
    theme(panel.border = element_blank(),
          axis.text = element_text(color="black")) +
    geom_hline(yintercept=0, lty="dashed") +
    geom_vline(xintercept=0, lty="dashed") +
    scale_color_gradientn(colors = paint_palette("Vesuvius", 100, "continuous")) +
    labs(x=paste0("Dim1: ", pc.var[1]*100, "%"),
         y=paste0("Dim2: ", pc.var[2]*100, "%"))
  
  # add arrow, inspired by: 
  # https://stats.stackexchange.com/questions/276645/arrows-of-underlying-variables-in-pca-biplot-in-r
  for (i in 1:ncol(X)) {
    x.cord <- cor(X[,i], object$x[,1]) * sqrt(nrow(X)-1) * 0.4
    y.cord <- cor(X[,i], object$x[,2]) * sqrt(nrow(X)-1) * 0.4
    p <- p +   
      annotate("segment", x=0, y=0,
               xend=x.cord*0.9, 
               yend=y.cord*0.9, 
               arrow=arrow(), color="#4F99B4") +
      annotate("text", x=x.cord, y=y.cord, 
               label=colnames(X)[i], color="#4F99B4") 
  }
  
  if (pt.label) {
    p <- p + ggrepel::geom_text_repel(aes(label=method.id), max.overlaps = 20, color="black")
  }
  
  if (interactive) {
    p <- plotly::ggplotly(p)
  }
  
  return(p)
}

#' Box-violin plot comparing values between groups
#'
#' @param data A data frame (or a tibble).
#' @param x The grouping variable from the \code{data}.
#' @param y The value variable from the \code{data}.
#' @param color The color variable from the \code{data}.
#' @param palette The color palette for different groups.
#' @param test Perform wilcoxon rank sum test or t-test or no test, must be one of c("wilcox.test", "t.test", "none").
#' @param add.p Label p-value or adjusted p-value, must be one of c("p", "p.adj").
#' @param step.increase Numeric vector with the increase in fraction of total height for every additional comparison to minimize overlap.
#' @param comparisons	A list of length-2 vectors specifying the groups of interest to be compared. For example to compare groups "A" vs "B" and "B" vs "C", the argument is as follow: comparisons = list(c("A", "B"), c("B", "C"))
#' @param title Plot title, default NULL. 
#' @return ggplot2 object
#' @export
#'
#' @import dplyr
#' @import ggplot2
#' @importFrom rstatix wilcox_test t_test adjust_pvalue p_format add_xy_position
#' @importFrom paintingr paint_palette
#' @importFrom ggpubr stat_pvalue_manual
#' @importFrom stats as.formula
BetweenStatPlot <- function(data, x, y, color, palette = NULL,
                            test = c("wilcox.test", "t.test", "none"),
                            add.p = c("p", "p.adj"),
                            comparisons = NULL,
                            step.increase = 0.3,
                            title = NULL) {
  stat.formula <- stats::as.formula(paste(y, "~", x))

  test <- match.arg(test, choices = c("wilcox.test", "t.test", "none"))
  if (test != "none") {
    if (test == "wilcox.test") {
      stat_dat <- rstatix::wilcox_test(data, stat.formula, comparisons = comparisons)
    }
    if (test == "t.test") {
      stat_dat <- rstatix::t_test(data, stat.formula, comparisons = comparisons)
    }
    add.p <- match.arg(add.p, choices = c("p", "p.adj"))
    stat_dat <- stat_dat %>%
      rstatix::adjust_pvalue() %>%
      rstatix::p_format(!!dplyr::sym(add.p), digits = 2, leading.zero = FALSE,
               trailing.zero = TRUE, add.p = TRUE, accuracy = 2e-16) %>%
      rstatix::add_xy_position(x = x, dodge=0.8, step.increase=step.increase)
  }
  data[,x] <- as.factor(data[,x])
  x.labs <- paste0(levels(data[,x]), "\n(n=", tabulate(data[,x]),")")
  x.num <- length(unique(data[,color])) # number of x types
  if (is.null(palette)) palette <- paintingr::paint_palette("Spring", x.num, "continuous")

  p <- ggplot(data, aes(.data[[x]], .data[[y]], color = .data[[color]])) +
    geom_violin(width = 0.8) +
    geom_boxplot(width = 0.3, outlier.shape = NA) +
    theme_classic() +
    theme(legend.position = "none",
          axis.text = element_text(color="black")) +
    scale_color_manual(values = palette) +
    scale_x_discrete(labels = x.labs) +
    labs(x="", title=title)

  if (exists("stat_dat")) {
    p <- p + ggpubr::stat_pvalue_manual(data = stat_dat, label = add.p, tip.length = 0, size = 3)
  }

  return(p)
}

#' Dot-plot with mean_sd bar
#'
#' @param data A data.frame (or a tibble).
#' @param x The grouping variable from the \code{data}.
#' @param y The value variable from the \code{data}.
#' @param fill The fill variable from the \code{data}.  
#' @param palette The fill palette for different groups.
#'
#' @return ggplot2 object
#' @export
#' 
#' @import ggplot2
#' @importFrom paintingr paint_palette
DotPlot <- function(data, x, y, fill = NULL, palette = NULL) {
  
  if (!is.null(fill) & is.null(palette)) {
    palette <- paintingr::paint_palette("Splash",length(unique(data[[fill]])),"continuous")
  }
  
  if (!is.null(fill)) {
    dp <- ggplot(data, aes_string(x, y, fill = fill)) +
      scale_fill_manual(values = palette)
  } else {
    dp <- ggplot(data, aes_string(x, y))
  }
  
  dp <- dp +
    geom_dotplot(binaxis = "y", stackdir = "center", color = NA, 
                 dotsize = 0.6, position = "dodge") +
    stat_summary(fun = mean, geom = "crossbar", width = 0.3, size = 0.3,
                 position = position_dodge(width=0.9), show.legend = FALSE) +
    stat_summary(fun.data = .mean_sd, width = 0.15, geom = "errorbar", size = 0.8,
                 position = position_dodge(width=0.9), show.legend = FALSE) +
    theme_classic() +
    theme(strip.background = element_blank()) +
    theme(axis.text = element_text(color = 'black')) +
    labs(x="")
  return(dp)
}

#' Statistics summary (mean and +/- sd)
#'
#' @param x Value
#'
#' @return Vector of mean and mean +/- sd 
#'
#' @importFrom stats sd
.mean_sd <- function(x) {
  m <- mean(x)
  ymin <- m - stats::sd(x)
  ymax <- m + stats::sd(x)
  return(c(y=m, ymin=ymin, ymax=ymax))
}

#' Safe grep
#'
#' @param pattern Same as \code{grep}. character string containing a regular expression (or character string for fixed = TRUE) to be matched in the given character vector. 
#' @param x Same as \code{grep}. a character vector where matches are sought, or an object which can be coerced by as.character to a character vector. 
#' @param ... Other parameters passed to \code{grep}
#'
#' @return matched value
#'
.safe_grep <- function(pattern, x, ...) {
  if (isTRUE(nzchar(pattern))) grep(pattern, x, ...) else NULL
}

# For adjusting no visible binding
## reduceRes
utils::globalVariables(c("GeneID", "Group"))
## PCAplot
utils::globalVariables(c("PC1", "PC2", "group"))
## PCA_Biplot
utils::globalVariables(c("Performance", "method.id"))
## edgeRDE
utils::globalVariables(c("rowname"))
