#' Example sample metadata
#'
#' Sample annotations bundled as a comma-separated CSV file with Gretool.
#'
#' @format When loaded with \code{data(metadata)}, a data frame with 62 rows
#'   and one factor column:
#' \describe{
#'   \item{id.sample.id.condition.batch.enrich}{Comma-separated sample records.}
#' }
#' @details The raw file contains five fields: \code{id}, \code{sample.id},
#'   \code{condition}, \code{batch}, and \code{enrich}. The standard R data loader
#'   treats CSV datasets as semicolon-separated, so use \code{read.csv()} to
#'   obtain the intended five-column table, as shown below. The source CSV file
#'   and its existing \code{data()} loading behavior are preserved.
#' @examples
#' metadata_file <- system.file("data", "metadata.csv.gz", package = "Gretool")
#' if (!nzchar(metadata_file)) {
#'   metadata_file <- system.file("data", "metadata.csv", package = "Gretool")
#' }
#' metadata_table <- read.csv(metadata_file)
#' head(metadata_table)
#' @keywords datasets
#' @name metadata
#' @docType data
#' @usage data(metadata)
NULL
