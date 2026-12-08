library(Gretool)

local({
  namespace <- asNamespace("Gretool")
  build_map <- get(".enrichmentMap", namespace)
  resolve_map <- get(".resolveEnrichmentMap", namespace)
  merge_results <- get(".mergeDiffModWithEnrich", namespace)
  expect_error <- function(expr, text) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(error, "error"), grepl(text, conditionMessage(error), fixed = TRUE))
  }

  groups <- c("A", "A_WTOE", "A_KOOE")
  meta <- data.frame(
    bio = rep(rep(groups, each = 3), 2),
    enrich = rep(c("Input", "Enrich"), each = 9),
    replicate = rep(1:3, 6), stringsAsFactors = FALSE
  )
  meta$condition <- paste(meta$bio, meta$enrich, sep = ".")
  rownames(meta) <- paste0("sample", seq_len(nrow(meta)))
  contrasts <- data.frame(
    Group1 = c("A", "A", "A_WTOE"),
    Group2 = c("A_WTOE", "A_KOOE", "A_KOOE")
  )
  expected_names <- paste(contrasts$Group1, contrasts$Group2, sep = "_vs_")
  mapping <- build_map(meta, "enrich", "bio")
  stopifnot(identical(mapping$bio, groups),
            identical(mapping$result.name,
                      paste0(groups, ".Enrich_", groups, ".Input")))

  # Input and enrichment condition orders need not agree when building pairs.
  reordered <- meta[c(1:9, 16:18, 10:15), ]
  stopifnot(identical(build_map(reordered, "enrich", "bio"), mapping))
  without_bio <- meta[, c("condition", "enrich")]
  stopifnot(identical(build_map(without_bio, "enrich"), mapping))
  dotted <- meta
  dotted$bio <- paste0("prefix.", dotted$bio)
  dotted$condition <- paste(dotted$bio, dotted$enrich, sep = ".")
  stopifnot(identical(build_map(dotted, "enrich")$bio, paste0("prefix.", groups)))

  ids <- paste0("gene", 1:4)
  diff <- data.frame(GeneID = ids, logFC = c(0.3, -0.3, 0.1, 0),
                     logCPM = 3, FDR = c(0.01, 0.01, 0.1, 0.01))
  enrichment <- lapply(c(0.8, 0.2, -0.2), function(offset) {
    data.frame(GeneID = ids[1:3], logFC = c(offset, -offset, offset), FDR = 0.01)
  })
  names(enrichment) <- mapping$result.name
  # List order is irrelevant, including for objects with no saved mapping.
  enrichment <- enrichment[c(3, 1, 2)]
  stopifnot(identical(resolve_map(mapping, enrichment), mapping))
  renamed <- enrichment
  names(renamed) <- paste0("result", seq_along(renamed))
  saved <- mapping
  saved$result.name <- names(renamed)[match(mapping$result.name, names(enrichment))]
  stopifnot(identical(resolve_map(mapping, renamed, saved)$result.name, saved$result.name))

  merged <- merge_results(diff, enrichment[[mapping$result.name[1]]],
                         enrichment[[mapping$result.name[2]]], groups[1], groups[2],
                         lfc.thresh = 0.5)
  merged <- merged[match(ids, merged$GeneID), ]
  stopifnot(identical(merged$GeneID, ids),
            isTRUE(all.equal(merged$logFC.diff[1:3], c(0.6, -0.6, 0.6))),
            identical(merged$mod.logFC, diff$logFC),
            identical(as.character(merged$mod.type), c("Up", "Down", "NS", NA_character_)),
            is.na(merged$logFC.diff[4]))
  strict <- merge_results(diff, enrichment[[mapping$result.name[1]]],
                         enrichment[[mapping$result.name[2]]], groups[1], groups[2],
                         lfc.thresh = 0.7)
  stopifnot(all(as.character(strict$mod.type[!is.na(strict$mod.type)]) == "NS"))
  expect_error(merge_results(diff, rbind(enrichment[[1]], enrichment[[1]][1, ]),
                            enrichment[[2]], "A", "B"), "unique, non-missing GeneID")
  expect_error(resolve_map(mapping, enrichment[-1]), "Missing or ambiguous enrichment result")
  duplicated_names <- enrichment
  names(duplicated_names)[2] <- names(duplicated_names)[1]
  expect_error(resolve_map(mapping, duplicated_names), "unique, non-empty names")
  ambiguous <- meta
  ambiguous$condition[1] <- "extra.Input"
  expect_error(build_map(ambiguous, "enrich", "bio"), "exactly one input condition")

  # Test orchestration independently of fitted values and result display names.
  set.seed(17)
  counts <- matrix(rnbinom(121 * 18, mu = 50, size = 5), nrow = 121,
                   dimnames = list(c(paste0("gene", 1:120), "syn"), rownames(meta)))
  object <- createGretool(counts, meta, synthetic.id = "syn")
  object@norm_factors$sample$TC <- list(normFactor = rep(1, 18))
  object@counts$sample$TC <- object@counts$sample$Raw
  object@enrichment$sample <- enrichment
  mock_env <- new.env(parent = namespace)
  mock_env$edgeRDE <- function(...) {
    results <- rep(list(diff), 3)
    names(results) <- c("arbitrary", "unused", "labels")
    list(res.ls = results)
  }
  mock_diff <- get("DiffModification", namespace)
  environment(mock_diff) <- mock_env
  result <- mock_diff(object, meta, contrasts, norm.method = "TC",
                      assay.colname = "enrich", shrink_lambda = 0.6)
  stopifnot(identical(names(result), expected_names),
            all(vapply(result, nrow, integer(1)) == 4L),
            all(vapply(result, function(x) "mod.logFC" %in% names(x), logical(1))))
  for (i in seq_len(nrow(contrasts))) {
    tab <- result[[i]]
    g1 <- contrasts$Group1[i]
    g2 <- contrasts$Group2[i]
    stopifnot(isTRUE(all.equal(tab$logFC.diff,
                              tab[[paste0(g1, ".logFC")]] - tab[[paste0(g2, ".logFC")]])))
  }
  tighter_p <- mock_diff(object, meta, contrasts, assay.colname = "enrich", p.cutoff = 0.001)
  stopifnot(all(vapply(tighter_p, function(x) all(
    as.character(x$mod.type[!is.na(x$mod.type)]) == "NS"), logical(1))))
  expect_error(mock_diff(object, meta, data.frame(Group1 = "absent", Group2 = groups[1]),
                         assay.colname = "enrich"), "Contrast groups are missing")

  # Full edgeR fits for an 18-sample layout and three contrasts.
  fitted_object <- FindEnrichment(object, slot = "sample", norm.method = "TC")
  stopifnot(identical(names(getEnrichment(fitted_object, slot = "sample")), mapping$result.name),
            identical(names(getEnrichment(fitted_object, slot = "sample", filter = TRUE)),
                      mapping$result.name),
            identical(fitted_object@parameter$enrichment_map$sample, mapping))
  fitted <- DiffModification(fitted_object, meta, contrasts, norm.method = "TC",
                             assay.colname = "enrich", shrink_lambda = 0.6)
  stopifnot(identical(names(fitted), expected_names),
            all(vapply(fitted, nrow, integer(1)) == 120L))
  legacy_object <- fitted_object
  legacy_object@parameter$enrichment_map <- NULL
  legacy_object@enrichment$sample <- rev(legacy_object@enrichment$sample)
  legacy_result <- DiffModification(legacy_object, meta, contrasts, norm.method = "TC",
                                    assay.colname = "enrich", shrink_lambda = 0.6)
  stopifnot(isTRUE(all.equal(fitted, legacy_result)))
  shuffled_object <- createGretool(counts[, rownames(reordered)], reordered, synthetic.id = "syn")
  shuffled_object@norm_factors$sample$TC <- list(normFactor = rep(1, 18))
  shuffled_object <- FindEnrichment(shuffled_object, slot = "sample", norm.method = "TC")
  stopifnot(identical(shuffled_object@parameter$enrichment_map$sample, mapping))
})
