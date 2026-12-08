# Gretool 1.1.0

- Added a configurable `lfc.thresh` argument to `DiffModification()`.
- Added approximate model-based `logFC.SE` to `edgeRDE()` contrast results and enrichment tables, conditional on fitted dispersion and normalization.
- Fixed enrichment merging for biological group names containing underscores or periods, including support for existing objects.
- Named differential modification results `Group1_vs_Group2` and retained differential modification and enrichment statistics.
- Fixed `synEnrichment()` library identification and biological grouping; unequal library sizes now use mean counts, with approximate standard errors and optional explicit pairing.
- Changed `synEnrichment()` output from a sample-level matrix to a labeled summary data frame; added configurable pseudocounts.
- Updated documentation and added regression tests.

# Gretool 1.0.0

First release

