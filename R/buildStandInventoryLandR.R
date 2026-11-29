#' Build the shared stand inventory from LandR cohorts
#'
#' One row per forest pixel (pixel group not NA, not 0 and present in
#' `cohortData`), in the `standInventory` schema of the integrationSchemas package.
#'
#' @param cohortData LandR cohort table with pixelGroup, speciesCode, age and B.
#' @param pixelGroupMap SpatRaster of pixel groups.
#' @param year The current year (stored as integer).
#' @return A data.table ordered by pixelIndex, validated with
#'   `integrationSchemas::validateStandInventory()`.
#' @keywords internal
buildStandInventoryLandR <- function(cohortData, pixelGroupMap, year) {
  cd <- data.table::as.data.table(cohortData)[, list(pixelGroup, speciesCode, age, B)]
  # per species within a pixel group, then the leader: largest summed B, ties to
  # the first code in C-locale order (setorderv sorts characters in the C
  # locale); no random numbers.
  sp <- cd[, list(B = sum(B)), by = list(pixelGroup, speciesCode)]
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
    leadingSpecies = as.character(leadingSpecies),
    stratum = NA_character_,
    curveID = NA_character_,
    volume = NA_real_
  )]
  data.table::setorderv(out, "pixelIndex")
  integrationSchemas::validateStandInventory(out, pixelGroupMap)
}
