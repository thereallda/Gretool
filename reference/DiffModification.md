# Differential modification by linear model test

Differential modification by linear model test

## Usage

``` r
DiffModification(
  object,
  col.data,
  contrast.df,
  norm.method = NULL,
  test.gene.id = NULL,
  assay.colname = "assay",
  biology.colname = "bio",
  input.id = "Input",
  enrich.id = "Enrich",
  norm = FALSE,
  adjust = TRUE,
  p.cutoff = 0.05,
  pseudo.count = 0.125,
  eps = 1e-04,
  shrink_lambda = 0,
  lfc.thresh = log2(1.3)
)
```

## Arguments

- object:

  A Gretool object containing counts and enrichment results.

- col.data:

  `data.frame` with at least three columns (indicate condition, enrich
  and biological groups). Rows of `col.data` correspond to columns of
  `data`.

- contrast.df:

  Data frame of contrast, where extracting results as first column vs.
  second column.

- norm.method:

  Normalization methods to use

- test.gene.id:

  List of gene ids to be tested

- assay.colname:

  Name of the assay column in `col.data`, e.g., "enrich".

- biology.colname:

  Name of the biological column in `col.data`, e.g., "bio".

- input.id:

  Input library id, must be consistent with the enrich column of
  `col.data`, e.g., "Input".

- enrich.id:

  Enrich library id, must be consistent with the enrich column of
  `col.data`, e.g., "Enrich".

- norm:

  Reserved for compatibility; currently unused. Select normalization
  using `norm.method`.

- adjust:

  Whether to perform adjustment based on input expression levels.

- p.cutoff:

  P values Cutoff for significant differential modification genes.

- pseudo.count:

  Minimal offset to prevent negative values.

- eps:

  Threshold to prevent negative values, default: 1e-4

- shrink_lambda:

  Factor to control the shrinkage of expression size factor from input,
  default: 0.

- lfc.thresh:

  Log2 fold-change threshold for significant differential modification,
  default: log2(1.3).

## Value

Named list of differential modification tables, in the order of
`contrast.df`, named `Group1_vs_Group2` (made unique if necessary). Each
table contains group-specific enrichment logFC and FDR, their logFC
difference (Group1 minus Group2), and `mod.logFC` and `mod.FDR` from the
differential modification test. Tested genes without enrichment
estimates are retained with missing enrichment values and
classification.
