# Enrichment level of synthetic RNA

Enrichment level of synthetic RNA

## Usage

``` r
synEnrichment(
  object,
  method = "TC",
  log = TRUE,
  pseudo.count = 1,
  biology.colname = NULL,
  pair.colname = NULL
)
```

## Arguments

- object:

  A Gretool object with synthetic RNA IDs supplied at construction.

- method:

  Normalization method, such as `Raw`, `TC`, or `TC_RUVs_k1`.

- log:

  Whether to return enrichment and its standard error on the log2 scale
  (default: TRUE); otherwise return the fold-change scale.

- pseudo.count:

  Positive offset added to each library's mean normalized count before
  calculating the ratio, default: 1.

- biology.colname:

  Optional biological group column in `colData`. Use `bio` if present;
  otherwise infer groups from the exact terminal `.<assay>` in condition
  labels.

- pair.colname:

  Optional column identifying matched input/enrichment pairs within each
  biological group. Each ID must occur once in each library. NULL
  (default) treats libraries as independent, even if sizes are equal.

## Value

A data frame with one row per synthetic RNA and biological group:
`GeneID`, `bio`, `n_input`, `n_enrich`, `mean_input`, `mean_enrich`,
`enrichment`, and `se`. The last two columns use the scale selected by
`log`. This replaces the sample-level matrix returned before version
1.1.0.

## Details

Libraries are identified by exact matches between the `enrich` column in
`colData` and the object's `input.id`/`enrich.id`. Enrichment is
calculated separately for each synthetic RNA and biological group as
`(mean_enrich + pseudo.count) / (mean_input + pseudo.count)`. Unequal
sample sizes are supported for independent libraries.

The standard error is a first-order (delta-method) approximation. Let E
and I be the library means, vE and vI their sample variances, nE and nI
their sizes, and p the pseudocount. For independent libraries, relative
variance is `vE / (nE * (E+p)^2) + vI / (nI * (I+p)^2)`. Its square root
is divided by `log(2)` for the log2 standard error, or multiplied by the
fold change for the fold-change standard error. Explicitly paired
libraries additionally subtract `2 * cEI / (n * (E+p) * (I+p))`, where
cEI is the sample covariance of paired replicate counts. Uncertainty
treats fitted normalization factors as fixed. If either library has
fewer than two samples, `se` is NA. This is the standard error of the
estimated enrichment, not the standard deviation of individual ratios.
