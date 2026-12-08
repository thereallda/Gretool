library(Gretool)

local({
  expect_error <- function(expr, text) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(error, "error"), grepl(text, conditionMessage(error), fixed = TRUE))
  }
  metadata <- data.frame(
    bio = c(rep("A_WT", 5), rep("A_KO", 5)),
    enrich = c(rep("Base", 2), rep("Pulldown", 3),
               rep("Base", 3), rep("Pulldown", 2))
  )
  metadata$condition <- paste(metadata$bio, metadata$enrich, sep = ".")
  rownames(metadata) <- paste0("sample", seq_len(nrow(metadata)))
  counts <- rbind(Gene1 = rep(100, 10),
                   Syn1 = c(10, 14, 20, 24, 28, 4, 8, 12, 16, 20),
                   Syn2 = rep(0, 10))
  colnames(counts) <- rownames(metadata)
  make_object <- function(counts, meta) createGretool(
    counts, meta, input.id = "Base", enrich.id = "Pulldown",
    synthetic.id = intersect(c("Syn1", "Syn2"), rownames(counts))
  )
  object <- make_object(counts, metadata)
  result <- synEnrichment(object, method = "Raw")
  stopifnot(identical(names(result), c("GeneID", "bio", "n_input", "n_enrich",
                                     "mean_input", "mean_enrich", "enrichment", "se")),
            nrow(result) == 4L)
  first <- result[result$GeneID == "Syn1" & result$bio == "A_WT", ]
  expected_fc <- 25 / 13
  relative_variance <- var(c(20, 24, 28)) / (3 * 25^2) + var(c(10, 14)) / (2 * 13^2)
  stopifnot(first$n_input == 2L, first$n_enrich == 3L,
            first$mean_input == 12, first$mean_enrich == 24,
            isTRUE(all.equal(first$enrichment, log2(expected_fc))),
            isTRUE(all.equal(first$se, sqrt(relative_variance) / log(2))))
  second <- result[result$GeneID == "Syn1" & result$bio == "A_KO", ]
  stopifnot(second$mean_input == 8, second$mean_enrich == 18,
            isTRUE(all.equal(second$enrichment, log2(19 / 9))))
  zeros <- result[result$GeneID == "Syn2", ]
  stopifnot(all(zeros$enrichment == 0), all(zeros$se == 0))
  natural <- synEnrichment(object, method = "Raw", log = FALSE)
  natural_first <- natural[natural$GeneID == "Syn1" & natural$bio == "A_WT", ]
  stopifnot(isTRUE(all.equal(natural_first$enrichment, expected_fc)),
            isTRUE(all.equal(natural_first$se, expected_fc * sqrt(relative_variance))))
  offset <- synEnrichment(object, method = "Raw", pseudo.count = 2)
  stopifnot(isTRUE(all.equal(offset$enrichment[1], log2(26 / 14))))

  # Both sample order and biological labels containing periods are supported.
  permutation <- c(10, 5, 2, 7, 1, 3, 6, 8, 4, 9)
  shuffled <- make_object(counts[, permutation], metadata[permutation, ])
  reordered <- synEnrichment(shuffled, method = "Raw")
  key <- function(x) paste(x$bio, x$GeneID, sep = "/")
  reordered <- reordered[match(key(result), key(reordered)), ]
  rownames(reordered) <- NULL
  stopifnot(isTRUE(all.equal(result, reordered)))
  dotted_meta <- metadata
  dotted_meta$bio <- paste0("prefix.", dotted_meta$bio)
  dotted_meta$condition <- paste(dotted_meta$bio, dotted_meta$enrich, sep = ".")
  dotted_meta$bio <- NULL
  dotted <- synEnrichment(make_object(counts, dotted_meta), method = "Raw")
  stopifnot(identical(unique(dotted$bio), c("prefix.A_WT", "prefix.A_KO")))
  custom_meta <- metadata
  names(custom_meta)[names(custom_meta) == "bio"] <- "biology"
  custom <- synEnrichment(make_object(counts, custom_meta), method = "Raw",
                          biology.colname = "biology")
  stopifnot(isTRUE(all.equal(custom, result)))
  single_gene <- synEnrichment(make_object(counts[c("Gene1", "Syn1"), ], metadata), method = "Raw")
  stopifnot(nrow(single_gene) == 2L)

  singleton <- synEnrichment(make_object(counts[, c(1, 3:5)], metadata[c(1, 3:5), ]), method = "Raw")
  stopifnot(all(is.na(singleton$se)), all(is.finite(singleton$enrichment)))
  incomplete <- metadata
  incomplete$enrich[1:2] <- "Other"
  expect_error(synEnrichment(make_object(counts, incomplete), method = "Raw"),
               "exactly one input condition")
  expect_error(synEnrichment(object, method = "Raw", pseudo.count = 0), "positive, finite")
  expect_error(synEnrichment(object, method = "TC_RUVs"), "method must be")
  expect_error(synEnrichment(object, method = "TC_RUVs_k0"), "method must be")
  expect_error(synEnrichment(object, method = "TC_RUVs_k10"), "less than the sample size")

  # Equal library sizes are independent unless real pair IDs are supplied.
  paired_metadata <- data.frame(
    bio = "A", enrich = c("Base", "Base", "Pulldown", "Pulldown"),
    pair_id = c("p1", "p2", "p2", "p1"), row.names = paste0("pair_sample", 1:4)
  )
  paired_metadata$condition <- paste(paired_metadata$bio, paired_metadata$enrich, sep = ".")
  paired_counts <- rbind(Gene1 = rep(100, 4), Syn1 = c(10, 20, 41, 21))
  colnames(paired_counts) <- rownames(paired_metadata)
  paired_object <- make_object(paired_counts, paired_metadata)
  independent <- synEnrichment(paired_object, method = "Raw")
  paired <- synEnrichment(paired_object, method = "Raw", pair.colname = "pair_id")
  stopifnot(isTRUE(all.equal(paired$enrichment, 1)),
            paired$se < 1e-8, independent$se > 0)
  paired_shuffle <- make_object(paired_counts[, c(4, 1, 3, 2)], paired_metadata[c(4, 1, 3, 2), ])
  stopifnot(isTRUE(all.equal(paired, synEnrichment(paired_shuffle, method = "Raw",
                                                  pair.colname = "pair_id"))))
  bad_pairs <- paired_metadata
  bad_pairs$pair_id[2] <- "p1"
  expect_error(synEnrichment(make_object(paired_counts, bad_pairs), method = "Raw",
                             pair.colname = "pair_id"), "Each pair ID")

  # Exercise real scaling and RUVg normalization, keeping synthetic rows intact.
  scaled <- synEnrichment(object, method = "TC")
  scaled_counts <- normTC(counts)$dataNorm
  expected_scaled <- log2((mean(scaled_counts["Syn1", 3:5]) + 1) /
                           (mean(scaled_counts["Syn1", 1:2]) + 1))
  stopifnot(isTRUE(all.equal(scaled$enrichment[1], expected_scaled)))
  set.seed(18)
  ruv_counts <- matrix(rnbinom(41 * 10, mu = 50, size = 5), nrow = 41,
                       dimnames = list(c(paste0("control", 1:40), "Syn1"), rownames(metadata)))
  ruv_object <- make_object(ruv_counts, metadata)
  SummarizedExperiment::rowData(ruv_object)$NegControl <- rownames(ruv_counts) != "Syn1"
  ruv <- synEnrichment(ruv_object, method = "TC_RUVg_k1")
  stopifnot(nrow(ruv) == 2L, all(is.finite(ruv$enrichment)), all(is.finite(ruv$se)))
})
