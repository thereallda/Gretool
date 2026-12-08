# Find enriched genes between enrich and input samples

Find enriched genes between enrich and input samples

## Usage

``` r
FindEnrichment(
  object,
  slot = c("sample", "spike_in"),
  norm.method,
  logfc.cutoff = 1,
  p.cutoff = 0.05,
  only.pos = TRUE,
  ...,
  biology.colname = NULL
)
```

## Arguments

- object:

  object.

- slot:

  Which slot, one of `sample` or `spike_in`.

- norm.method:

  Which normalization method to use for differential analysis, must be
  one of the methods presented in the selected slot.

- logfc.cutoff:

  Filter genes by at least X-fold difference (log2-scale) between the
  two groups of samples, default: 1.

- p.cutoff:

  Filter genes by no more than `p.cutoff` adjusted p-value, default:
  0.05.

- only.pos:

  Whether significant differential genes only consider genes with
  positive fold-change.

- ...:

  Additional parameters can be passed to `edgeRDE`.

- biology.colname:

  Optional biological group column in the object's sample metadata. By
  default, use `bio` if present; otherwise infer the group by removing
  the exact terminal `.<assay>` from each condition label. Each
  biological group must have one input condition and one enrichment
  condition.

## Value

Updated object, with enrichment result names preserved and an explicit
condition-to-result mapping saved in `parameter$enrichment_map[[slot]]`.
Enrichment tables include `logFC.SE`; see `edgeRDE` for its
approximation and interpretation when logFC shrinkage is enabled.
