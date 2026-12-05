#' Total live biomass of each pixel
#'
#' @param cohortData LandR cohort table with pixelGroup and B (g/m2).
#' @param pixelGroupMap SpatRaster of pixel groups.
#' @return A numeric vector of length `ncell(pixelGroupMap)`: the summed `B` of
#'   the pixel's group; 0 where the group is NA, 0 or absent from `cohortData`.
#' @keywords internal
pixelBiomass <- function(cohortData, pixelGroupMap) {
  cd <- data.table::as.data.table(cohortData)
  grp <- cd[, list(B = sum(as.numeric(B))), by = pixelGroup]
  pg <- as.integer(terra::values(pixelGroupMap, mat = FALSE))
  b <- grp$B[match(pg, grp$pixelGroup)]
  b[is.na(b)] <- 0
  b
}

#' Update each pixel's last disturbance year from applied disturbance rows
#'
#' Severity is judged per pixel: a pixel counts as disturbed in year `y` when
#' the biomass removed from it in `y` (the sum of `removedB` over its applied
#' rows of that year; one row per cohort hit) divided by its total biomass
#' before the disturbance (`pixelB`) is at least `severityMin` (within 1e-9).
#' Pixels with no biomass in `pixelB` do not count. A pixel also counts, whatever
#' the ratio and its biomass, when it has a row whose `type` is in
#' `standReplacingTypes` and whose `severity` is at least `severityMin`
#' (within 1e-9). The record keeps the latest
#' counted year per pixel, so reading the same rows again with the same
#' `pixelB` changes nothing.
#'
#' @param lastDisturbance `data.table(pixelIndex, year)` or `NULL` (no record).
#' @param applied Applied disturbance rows (columns `year`, `pixelIndex`,
#'   `removedB`), or `NULL`.
#' @param pixelB Total biomass (g/m2) of each pixel before these disturbances,
#'   as from `pixelBiomass()`.
#' @param severityMin Share of the pixel's biomass, in (0, 1].
#' @param year Optional: judge only the rows of this year (others are ignored);
#'   `NULL` judges all rows against the same `pixelB`.
#' @param standReplacingTypes Disturbance types whose rows count by their
#'   `severity` rather than by the biomass ratio (the rows then need columns
#'   `type` and `severity`). Default `character(0)`: none.
#' @return `data.table(pixelIndex, year)`, both integer, one row per pixel,
#'   ordered by pixelIndex.
#' @keywords internal
updateLastDisturbance <- function(lastDisturbance, applied, pixelB, severityMin,
                                  year = NULL, standReplacingTypes = character(0)) {
  rec <- if (is.null(lastDisturbance)) {
    data.table::data.table(pixelIndex = integer(0), year = integer(0))
  } else {
    data.table::as.data.table(lastDisturbance)[
      , list(pixelIndex = as.integer(pixelIndex), year = as.integer(year))]
  }
  if (!is.null(applied) && NROW(applied) > 0L) {
    miss <- setdiff(c("year", "pixelIndex", "removedB"), names(applied))
    if (length(miss))
      stop("appliedDisturbances lacks column(s): ", paste(miss, collapse = ", "))
    useTypes <- length(standReplacingTypes) > 0L
    if (useTypes) {
      missT <- setdiff(c("type", "severity"), names(applied))
      if (length(missT))
        stop("appliedDisturbances lacks column(s): ", paste(missT, collapse = ", "))
    }
    a <- data.table::as.data.table(applied)[
      , list(year = as.integer(year), pixelIndex = as.integer(pixelIndex),
             removedB = as.numeric(removedB),
             replacing = if (useTypes) type %in% standReplacingTypes &
               !is.na(severity) & severity >= severityMin - 1e-9 else FALSE)]
    if (anyNA(a$year) || anyNA(a$pixelIndex))
      stop("appliedDisturbances has NA in year or pixelIndex")
    if (any(a$pixelIndex < 1L | a$pixelIndex > length(pixelB)))
      stop("appliedDisturbances has a pixelIndex outside the map")
    if (!is.null(year)) {
      onlyYear <- as.integer(year)
      a <- a[a$year == onlyYear]
    }
    px <- a[, list(removedB = sum(removedB, na.rm = TRUE)), by = list(year, pixelIndex)]
    px[, B := pixelB[pixelIndex]]
    hit <- px[B > 0 & removedB / B >= severityMin - 1e-9, list(pixelIndex, year)]
    if (any(a$replacing))
      hit <- unique(data.table::rbindlist(list(hit, a[a$replacing, list(pixelIndex, year)])))
    if (nrow(hit) > 0L) {
      rec <- data.table::rbindlist(list(rec, hit), use.names = TRUE)[
        , list(year = max(year)), by = pixelIndex]
    }
  }
  data.table::setorderv(rec, "pixelIndex")
  rec
}
