library(Gretool)

local({
  logfc_se <- get(".logFCSE", asNamespace("Gretool"))

  # Unequal group sizes have a closed-form contrast variance for a one-way fit.
  group <- c("Input", "Input", "Enrich", "Enrich", "Enrich")
  design <- model.matrix(~ 0 + condition, data.frame(condition = group))
  contrast <- as.numeric(colnames(design) == "conditionEnrich") -
    as.numeric(colnames(design) == "conditionInput")
  means <- rbind(gene1 = c(10, 14, 20, 24, 28), gene2 = c(4, 8, 12, 16, 20))
  dispersion <- c(0.1, 0.3)
  fit <- list(design = design, fitted.values = means, dispersion = dispersion)
  w <- means / (1 + means * dispersion)
  expected <- sqrt(1 / rowSums(w[, group == "Input", drop = FALSE]) +
                     1 / rowSums(w[, group == "Enrich", drop = FALSE])) / log(2)
  stopifnot(isTRUE(all.equal(logfc_se(fit, contrast), expected)))
  fit$dispersion <- matrix(dispersion, nrow = 2, ncol = 5)
  stopifnot(isTRUE(all.equal(logfc_se(fit, contrast), expected)))
  fit$weights <- matrix(c(0.5, 1, 0.7, 1.2, 2, 0.8, 1, 2, 0.4, 0.9), nrow = 2)
  weighted <- w * fit$weights
  expected_weighted <- sqrt(1 / rowSums(weighted[, group == "Input", drop = FALSE]) +
                              1 / rowSums(weighted[, group == "Enrich", drop = FALSE])) / log(2)
  stopifnot(isTRUE(all.equal(logfc_se(fit, contrast), expected_weighted)))
  fit$weights <- NULL
  perm <- c(5, 2, 4, 1, 3)
  permuted <- fit
  permuted$design <- fit$design[perm, , drop = FALSE]
  permuted$fitted.values <- means[, perm, drop = FALSE]
  permuted$dispersion <- fit$dispersion[, perm, drop = FALSE]
  stopifnot(isTRUE(all.equal(logfc_se(permuted, contrast), expected)))
  singular <- fit
  singular$fitted.values[1, ] <- 0
  stopifnot(is.na(logfc_se(singular, contrast)[1]))

  # Compare an adjusted design to the independent stats::glm implementation
  # in the Poisson limit, where negative-binomial dispersion is zero.
  adjustment <- c(-1, 1, -1, 0, 1)
  poisson_fit <- glm(c(12, 18, 22, 26, 35) ~ 0 + condition + adjustment,
                     data = data.frame(condition = group), family = poisson())
  poisson_design <- model.matrix(poisson_fit)
  poisson_contrast <- c(contrast, 0)
  poisson_model <- list(design = poisson_design,
                        fitted.values = matrix(fitted(poisson_fit), nrow = 1,
                                                dimnames = list("gene", NULL)),
                        dispersion = 0)
  reference <- sqrt(drop(t(poisson_contrast) %*% vcov(poisson_fit) %*%
                          poisson_contrast)) / log(2)
  stopifnot(isTRUE(all.equal(unname(logfc_se(poisson_model, poisson_contrast)),
                             reference, tolerance = 1e-5)))

  # Check real edgeR output, sorting, filtering, and prior-count independence.
  set.seed(19)
  group <- c(rep("Input", 3), rep("Enrich", 5))
  counts <- matrix(rnbinom(150 * 8, mu = 50, size = 5), nrow = 150,
                   dimnames = list(paste0("gene", 1:150), paste0("sample", 1:8)))
  counts[1:15, group == "Enrich"] <- counts[1:15, group == "Enrich"] * 4
  comparisons <- data.frame(Group1 = "Enrich", Group2 = "Input")
  run <- function(prior.count = 0.125, adjust.factors = NULL) edgeRDE(
    counts, group, norm.factors = rep(1, 8), adjust.factors = adjust.factors,
    design.formula = ~ 0 + condition, contrast.df = comparisons,
    prior.count = prior.count, only.pos = FALSE, logfc.cutoff = 0, p.cutoff = 1
  )
  result <- run()
  design <- model.matrix(~ 0 + condition, data.frame(condition = group))
  reference_fit <- edgeR::glmFit(result$de.obj, design = design, prior.count = 0.125)
  reference_contrast <- limma::makeContrasts(conditionEnrich - conditionInput, levels = design)
  reference_table <- edgeR::topTags(
    edgeR::glmLRT(reference_fit, contrast = reference_contrast), n = Inf
  )$table
  table <- result$res.ls[[1]]
  stopifnot(identical(table$GeneID, rownames(reference_table)),
            isTRUE(all.equal(table[, names(reference_table)], reference_table,
                             check.attributes = FALSE)),
            all(is.finite(table$logFC.SE)), all(table$logFC.SE > 0))
  mu <- reference_fit$fitted.values
  weights <- mu / (1 + mu * reference_fit$dispersion)
  reference_se <- sqrt(1 / rowSums(weights[, group == "Input", drop = FALSE]) +
                         1 / rowSums(weights[, group == "Enrich", drop = FALSE])) / log(2)
  stopifnot(isTRUE(all.equal(table$logFC.SE, unname(reference_se[table$GeneID]))))
  filtered <- result$res.sig.ls[[1]]
  stopifnot(nrow(filtered) > 0L,
            identical(filtered$logFC.SE, table$logFC.SE[match(filtered$GeneID, table$GeneID)]))
  no_prior <- run(prior.count = 0)$res.ls[[1]]
  stopifnot(isTRUE(all.equal(table$logFC.SE,
                             no_prior$logFC.SE[match(table$GeneID, no_prior$GeneID)])))
  adjusted <- run(adjust.factors = data.frame(W1 = c(-1, 0, 1, -1, 0, 1, -0.5, 0.5)))
  stopifnot(all(is.finite(adjusted$res.ls[[1]]$logFC.SE)))

  # FindEnrichment retains the complete result table, including the new column.
  meta <- data.frame(condition = paste("A", group, sep = "."), enrich = group,
                     bio = "A", row.names = colnames(counts))
  object <- createGretool(rbind(counts, syn = rep(1, 8)), meta, synthetic.id = "syn")
  object@norm_factors$sample$TC <- list(normFactor = rep(1, 8))
  object <- FindEnrichment(object, slot = "sample", norm.method = "TC",
                           logfc.cutoff = 0, p.cutoff = 1, only.pos = FALSE)
  stopifnot("logFC.SE" %in% names(getEnrichment(object, slot = "sample")[[1]]),
            "logFC.SE" %in% names(getEnrichment(object, slot = "sample", filter = TRUE)[[1]]))
})
