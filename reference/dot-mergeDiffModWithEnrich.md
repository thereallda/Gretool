# Merge differential modification data with enrichment data

Merge differential modification data with enrichment data

## Usage

``` r
.mergeDiffModWithEnrich(
  diffmod_res,
  enrich1,
  enrich2,
  group1,
  group2,
  lfc.thresh = log2(1.2),
  p.thresh = 0.05
)
```

## Arguments

- diffmod_res:

  Table of differential modification results from `DiffModification`.

- enrich1, enrich2:

  Enrichment result tables for Group1 and Group2.

- group1, group2:

  Explicit biological group labels; these are never split.

- lfc.thresh:

  Log2 fold-change threshold for significant differential modification.

- p.thresh:

  P values threshold for significant differential modification.

## Value

A merged data frame retaining all tested genes.
