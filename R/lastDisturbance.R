#' Update each pixel's last disturbance year from applied disturbance rows
#'
#' Reads the applied rows of a disturbance table (columns `year`, `pixelIndex`
#' and `severity`; one row per cohort hit) and, for each pixel with at least one
#' row of `severity >= severityMin`, keeps the latest such year. Years listed in
#' `absorbedYears` were counted already and are skipped, so the same applied
#' table seen at two build events is counted once. Rows after `year` are left
#' for a later build and their year is not marked as counted.
#'
#' @param lastDisturbance `data.table(pixelIndex, year)` or `NULL` (no record).
#' @param applied Applied disturbance rows, or `NULL`.
#' @param severityMin Rows with `severity >= severityMin` count.
#' @param year The build year.
#' @param absorbedYears Integer years already counted.
#' @return A list with `lastDisturbance` (`data.table(pixelIndex, year)`, both
#'   integer, one row per pixel, ordered by pixelIndex) and `absorbedYears`
#'   (sorted integer vector).
#' @keywords internal
updateLastDisturbance <- function(lastDisturbance, applied, severityMin, year,
                                  absorbedYears = integer(0)) {
  rec <- if (is.null(lastDisturbance)) {
    data.table::data.table(pixelIndex = integer(0), year = integer(0))
  } else {
    data.table::as.data.table(lastDisturbance)[
      , list(pixelIndex = as.integer(pixelIndex), year = as.integer(year))]
  }
  absorbedYears <- as.integer(absorbedYears)
  upTo <- as.integer(year)
  if (!is.null(applied) && NROW(applied) > 0L) {
    miss <- setdiff(c("year", "pixelIndex", "severity"), names(applied))
    if (length(miss))
      stop("appliedDisturbances lacks column(s): ", paste(miss, collapse = ", "))
    a <- data.table::as.data.table(applied)[
      , list(year = as.integer(year), pixelIndex = as.integer(pixelIndex),
             severity = as.numeric(severity))]
    a <- a[year <= upTo & !year %in% absorbedYears]
    absorbedYears <- sort(unique(c(absorbedYears, a$year)))
    hit <- a[!is.na(severity) & severity >= severityMin]
    if (nrow(hit) > 0L) {
      rec <- data.table::rbindlist(list(rec, hit[, list(pixelIndex, year)]), use.names = TRUE)[
        , list(year = max(year)), by = pixelIndex]
    }
  }
  data.table::setorderv(rec, "pixelIndex")
  list(lastDisturbance = rec, absorbedYears = absorbedYears)
}
