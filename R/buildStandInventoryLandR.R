#' Build the shared stand inventory from LandR cohorts
#'
#' One row per forest pixel (pixel group not NA, not 0 and present in
#' `cohortData`), in the `standInventory` schema of the integrationSchemas package.
#'
#' @param cohortData LandR cohort table with pixelGroup, speciesCode, age and B.
#' @param pixelGroupMap SpatRaster of pixel groups.
#' @param year The current year (stored as integer).
#' @param lastDisturbance Optional `data.table(pixelIndex, year)` of each
#'   pixel's last counted disturbance year (see `updateLastDisturbance()`).
#'   `yearsSinceDisturbance` is `year` minus that year; NA for pixels without a
#'   record, and for all pixels when `NULL`.
#' @return A data.table ordered by pixelIndex, validated with
#'   `integrationSchemas::validateStandInventory()`.
#' @keywords internal
buildStandInventoryLandR <- function(cohortData, pixelGroupMap, year, lastDisturbance = NULL) {
  if (length(year) != 1L || is.na(year) || year != round(year))
    stop("year must be a whole number, got ", format(year))
  # speciesCode is a factor in LandR: use the character codes so ties follow
  # C-locale order and not the factor's level order.
  cd <- data.table::as.data.table(cohortData)[
    , list(pixelGroup, speciesCode = as.character(speciesCode), age, B)]
  if (anyNA(cd$B) || anyNA(cd$age))
    stop("NA in cohortData B or age: cannot build the stand inventory")
  # per species within a pixel group, then the leader: largest summed B, ties to
  # the first code in C-locale order (setorderv sorts characters in the C
  # locale); no random numbers.
  sp <- cd[, list(B = sum(as.numeric(B))), by = list(pixelGroup, speciesCode)]
  data.table::setorderv(sp, c("pixelGroup", "B", "speciesCode"), c(1L, -1L, 1L))
  lead <- sp[, list(leadingSpecies = speciesCode[1L]), by = pixelGroup]
  grp <- cd[, list(totB = sum(as.numeric(B)),
                   wAge = sum(as.numeric(B) * age)), by = pixelGroup]
  grp <- lead[grp, on = "pixelGroup"]
  grp[, age := ifelse(totB > 0, wAge / totB, NA_real_)]
  grp[totB <= 0, leadingSpecies := NA_character_]

  pg <- terra::values(pixelGroupMap, mat = FALSE)
  pix <- data.table::data.table(pixelIndex = seq_along(pg), pixelGroup = as.integer(pg))
  pix <- pix[!is.na(pixelGroup) & pixelGroup != 0L]
  out <- grp[pix, on = "pixelGroup", nomatch = NULL]
  out <- out[, list(
    pixelIndex = as.integer(pixelIndex),
    standID = as.integer(pixelGroup),
    year = as.integer(year),
    age = as.numeric(age),
    leadingSpecies = as.character(leadingSpecies)
  )]
  out[, yearsSinceDisturbance := NA_integer_]
  if (!is.null(lastDisturbance) && NROW(lastDisturbance) > 0L) {
    rec <- data.table::as.data.table(lastDisturbance)[
      , list(pixelIndex = as.integer(pixelIndex), lastYear = as.integer(year))]
    buildYear <- as.integer(year)
    if (any(rec$lastYear > buildYear, na.rm = TRUE))
      stop("lastDisturbance has a year after the build year ", buildYear)
    out[rec, yearsSinceDisturbance := buildYear - i.lastYear, on = "pixelIndex"]
  }
  # the schema (column order and types) comes from integrationSchemas; the
  # stratum, curveID and volume columns are filled with NA
  out <- data.table::rbindlist(list(integrationSchemas::newStandInventory(), out),
                               use.names = TRUE, fill = TRUE)
  data.table::setorderv(out, "pixelIndex")
  integrationSchemas::validateStandInventory(out, pixelGroupMap)
}
