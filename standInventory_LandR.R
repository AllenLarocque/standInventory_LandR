defineModule(sim, list(
  name = "standInventory_LandR",
  description = paste(
    "Builds the shared stand inventory (one row per forest pixel: stand ID, age,",
    "years since disturbance, leading species) from LandR cohortData and",
    "pixelGroupMap, and the applied disturbance rows, at each build event",
    "(every inventoryInterval years), before",
    "harvest planners run, in the standInventory schema of integrationSchemas.",
    "With classifyStands = TRUE it also fills the stand's stratum and curveID",
    "(speciesCode|siteQuality|ecoregion of the leading species' largest cohort) with",
    "integrationSchemas::classifyStandsLandR(), or with a classifier function another",
    "module supplies as standClassifier; by default both stay NA."
  ),
  keywords = c("stand inventory", "LandR", "cohorts", "harvest planning"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(standInventory_LandR = "0.4.0"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  # init after the LandR modules that make cohortData and pixelGroupMap.
  loadOrder = list(after = c("Biomass_borealDataPrep", "Biomass_core")),
  reqdPkgs = list("data.table", "terra", "SpaDES.core",
                  "AllenLarocque/integrationSchemas@10e542c34c326820d4dd20d374f117730c82744a (>= 0.5.0)"),
  parameters = bindrows(
    defineParameter("inventoryPriority", "numeric", 2, NA, NA,
                    paste("Event priority of the yearly build event. It must run before",
                          "the harvest planners (for example 2.5).")),
    defineParameter("inventoryInterval", "numeric", 1, 1, NA,
                    "Years between builds (the first build is at the start year)."),
    defineParameter("disturbanceSeverityMin", "numeric", 1, 0, 1,
                    paste("A pixel's yearsSinceDisturbance resets in a year when the biomass",
                          "removed from it that year is at least this share of its total",
                          "biomass before the disturbance. Must be > 0 and <= 1; the default 1",
                          "counts stand-replacing disturbances only.")),
    defineParameter("standReplacingTypes", "character", character(0), NA, NA,
                    paste("Disturbance types whose applied rows reset yearsSinceDisturbance",
                          "by their severity (>= disturbanceSeverityMin) instead of the",
                          "removed share of the pixel's biomass, e.g. 'wildfire' rows that",
                          "remove every cohort of a pixel after that year's growth and",
                          "mortality, when the removed biomass can be less than the",
                          "biomass at the inventory. Default: none.")),
    defineParameter("classifyStands", "logical", FALSE, NA, NA,
                    paste("TRUE fills the inventory's stratum and curveID with",
                          "the supplied standClassifier or, when there is none,",
                          "integrationSchemas::classifyStandsLandR() (NA where age or",
                          "leadingSpecies is NA; needs speciesEcoregion). The default",
                          "FALSE leaves both columns NA and does not read speciesEcoregion,",
                          "so the inventory is the same as before version 0.2.0.")),
    defineParameter("siteQualityBins", "numeric", c(0.33, 0.67), 0, 1,
                    paste("Two increasing thresholds for the site quality of a cohort: its",
                          "speciesEcoregion maxANPP as a share of the species' largest maxANPP",
                          "is 'low' below the first, 'med' below the second, else 'high'.",
                          "Only used when classifyStands is TRUE and no standClassifier is supplied.")),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should caching of events or .inputObjects be used? Not used by events.")
  ),
  inputObjects = bindrows(
    expectsInput("cohortData", "data.table",
                 desc = "LandR cohort table with at least pixelGroup, speciesCode, age and B (g/m2).",
                 sourceURL = NA),
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = "Map of pixel groups (cells key into cohortData$pixelGroup).",
                 sourceURL = NA),
    expectsInput("speciesEcoregion", "data.table",
                 desc = paste("LandR species-by-ecoregion table with at least speciesCode,",
                              "ecoregionGroup and maxANPP. Required when classifyStands is",
                              "TRUE and no standClassifier is supplied; not used otherwise."),
                 sourceURL = NA),
    expectsInput("standClassifier", "function",
                 desc = paste("Optional, used when classifyStands is TRUE. A function",
                              "standClassifier(standInventory, cohortData, pixelGroupMap) that",
                              "returns the same inventory (same rows, same order, every column",
                              "unchanged) with stratum and curveID filled (character). The result",
                              "is validated; every pixel with age and leadingSpecies needs a non-blank curveID.",
                              "It must not modify cohortData or pixelGroupMap in place (they are",
                              "the simulation's own objects). When NULL, classifyStandsLandR() is used."),
                 sourceURL = NA),
    expectsInput("appliedDisturbances", "data.table",
                 desc = paste("Optional. The latest year's applied disturbance rows (at least",
                              "year, pixelIndex and removedB, g/m2), as written by an apply",
                              "module. Read every year to keep each pixel's last disturbance",
                              "year; when absent, yearsSinceDisturbance stays NA."),
                 sourceURL = NA)
  ),
  outputObjects = bindrows(
    createsOutput("standInventory", "data.table",
                  desc = paste("Stand inventory (integrationSchemas::standInventoryColumns()):",
                               "one row per forest pixel, replaced at each build event."))
  )
))

doEvent.standInventory_LandR <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      sm <- P(sim)$disturbanceSeverityMin
      if (length(sm) != 1L || is.na(sm) || sm <= 0 || sm > 1)
        stop("disturbanceSeverityMin must be in (0, 1], got ", format(sm))
      bins <- P(sim)$siteQualityBins
      if (!is.logical(P(sim)$classifyStands) || length(P(sim)$classifyStands) != 1L ||
          is.na(P(sim)$classifyStands))
        stop("classifyStands must be TRUE or FALSE")
      if (!is.numeric(bins) || length(bins) != 2L || !all(is.finite(bins)) ||
          bins[1] < 0 || bins[1] >= bins[2] || bins[2] > 1)
        stop("siteQualityBins must be two numbers with 0 <= first < second <= 1, got ", paste(format(bins), collapse = ", "))
      mod$lastDisturbance <- NULL
      mod$classifierAnnounced <- FALSE
      mod$pixelBSnapshot <- NULL
      mod$recordedYear <- NA_integer_
      iv <- P(sim)$inventoryInterval
      if (length(iv) != 1L || is.na(iv) || iv < 1 || iv != round(iv))
        stop("inventoryInterval must be a whole number >= 1, got ", format(iv))
      sim <- scheduleEvent(sim, start(sim), "standInventory_LandR", "recordDisturbance",
                           eventPriority = P(sim)$inventoryPriority)
      sim <- scheduleEvent(sim, start(sim), "standInventory_LandR", "build",
                           eventPriority = P(sim)$inventoryPriority)
    },
    recordDisturbance = {
      sim <- RecordDisturbance(sim)
      sim <- scheduleEvent(sim, time(sim) + 1, "standInventory_LandR", "recordDisturbance",
                           eventPriority = P(sim)$inventoryPriority)
    },
    build = {
      if (time(sim) != round(time(sim)))
        stop("time(sim) must be a whole number at a build event, got ", format(time(sim)))
      sim <- RecordDisturbance(sim)  # a no-op when this year's recordDisturbance ran first
      sim$standInventory <- buildStandInventoryLandR(sim$cohortData, sim$pixelGroupMap,
                                                     time(sim),
                                                     lastDisturbance = mod$lastDisturbance)
      if (isTRUE(P(sim)$classifyStands)) {
        if (!isTRUE(mod$classifierAnnounced)) {
          message("standInventory_LandR: classifying stands with the ",
                  if (is.null(sim$standClassifier)) "LandR rule (integrationSchemas::classifyStandsLandR)"
                  else "supplied standClassifier")
          mod$classifierAnnounced <- TRUE
        }
        if (!is.null(sim$standClassifier)) {
          if (!is.function(sim$standClassifier))
            stop("standInventory_LandR: standClassifier must be a function, got ",
                 class(sim$standClassifier)[1])
          sim$standInventory <- applyStandClassifier(sim$standClassifier, sim$standInventory,
                                                     sim$cohortData, sim$pixelGroupMap)
        } else {
          if (is.null(sim$speciesEcoregion))
            stop("standInventory_LandR: classifyStands is TRUE but sim$speciesEcoregion is missing; ",
                 "supply it (for example from Biomass_borealDataPrep), supply a standClassifier, ",
                 "or set classifyStands = FALSE")
          sim$standInventory <- integrationSchemas::classifyStandsLandR(
            sim$standInventory, sim$cohortData, sim$speciesEcoregion, sim$pixelGroupMap,
            P(sim)$siteQualityBins)
        }
      }
      sim <- scheduleEvent(sim, time(sim) + P(sim)$inventoryInterval,
                           "standInventory_LandR", "build",
                           eventPriority = P(sim)$inventoryPriority)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

# Updates the module's record of each pixel's last disturbance year from
# sim$appliedDisturbances, once per year (the build and recordDisturbance events
# share a priority, so either may come first). Rows of the previous year are
# judged against the pixel biomass kept at the previous year's call (taken before
# that year's apply step), and only when that snapshot exists; rows of this year
# against the biomass now (before this year's apply step). Older and later rows
# are ignored, so a table still present in later years cannot be re-judged
# against post-cut biomass.
RecordDisturbance <- function(sim) {
  yr <- as.integer(time(sim))
  if (identical(mod$recordedYear, yr)) return(invisible(sim))
  bNow <- pixelBiomass(sim$cohortData, sim$pixelGroupMap)
  a <- sim$appliedDisturbances
  if (!is.null(a) && NROW(a) > 0L) {
    sev <- P(sim)$disturbanceSeverityMin
    srt <- P(sim)$standReplacingTypes
    snap <- mod$pixelBSnapshot
    if (!is.null(snap) && identical(snap$year, yr - 1L))
      mod$lastDisturbance <- updateLastDisturbance(mod$lastDisturbance, a, snap$B, sev,
                                                   year = yr - 1L, standReplacingTypes = srt)
    mod$lastDisturbance <- updateLastDisturbance(mod$lastDisturbance, a, bNow, sev, year = yr,
                                                 standReplacingTypes = srt)
  }
  mod$pixelBSnapshot <- list(year = yr, B = bNow)
  mod$recordedYear <- yr
  invisible(sim)
}
