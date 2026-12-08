# Example sample metadata

Sample annotations bundled as a comma-separated CSV file with Gretool.

## Usage

``` r
data(metadata)
```

## Format

When loaded with `data(metadata)`, a data frame with 62 rows and one
factor column:

- id.sample.id.condition.batch.enrich:

  Comma-separated sample records.

## Details

The raw file contains five fields: `id`, `sample.id`, `condition`,
`batch`, and `enrich`. The standard R data loader treats CSV datasets as
semicolon-separated, so use
[`read.csv()`](https://rdrr.io/r/utils/read.table.html) to obtain the
intended five-column table, as shown below. The source CSV file and its
existing [`data()`](https://rdrr.io/r/utils/data.html) loading behavior
are preserved.

## Examples

``` r
metadata_file <- system.file("data", "metadata.csv.gz", package = "Gretool")
if (!nzchar(metadata_file)) {
  metadata_file <- system.file("data", "metadata.csv", package = "Gretool")
}
metadata_table <- read.csv(metadata_file)
head(metadata_table)
#>   id sample.id condition batch enrich
#> 1 D1        Y2   Y.Input     D  Input
#> 2 D2       Y10   Y.Input     D  Input
#> 3 D3       Y14   Y.Input     D  Input
#> 4 D4       Y16   Y.Input     D  Input
#> 5 D5       M13   M.Input     D  Input
#> 6 D6       M14   M.Input     D  Input
```
