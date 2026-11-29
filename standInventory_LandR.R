defineModule(sim, list(
  name = "standInventory_LandR",
  description = paste(
    "Builds the shared stand inventory (one row per forest pixel: stand ID, age,",
    "leading species) from LandR cohortData and pixelGroupMap at each build event",
    "(every inventoryInterval years), before",
    "harvest planners run, in the standInventory schema of integrationSchemas."
  ),
  keywords = c("stand inventory", "LandR", "cohorts", "harvest planning"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(standInventory_LandR = "0.0.1"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  # init after the LandR modules that make cohortData and pixelGroupMap.
  loadOrder = list(after = c("Biomass_borealDataPrep", "Biomass_core")),
  reqdPkgs = list("data.table", "terra", "SpaDES.core",
                  "AllenLarocque/integrationSchemas@36550efbcc55660da17089c56a44509da4b50535 (>= 0.2.0)"),
  parameters = bindrows(
    defineParameter("inventoryPriority", "numeric", 2, NA, NA,
                    paste("Event priority of the yearly build event. It must run before",
                          "the harvest planners (for example 2.5).")),
    defineParameter("inventoryInterval", "numeric", 1, 1, NA,
                    "Years between builds (the first build is at the start year)."),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should caching of events or .inputObjects be used? Not used by events.")
  ),
  inputObjects = bindrows(
    expectsInput("cohortData", "data.table",
                 desc = "LandR cohort table with at least pixelGroup, speciesCode, age and B (g/m2).",
                 sourceURL = NA),
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = "Map of pixel groups (cells key into cohortData$pixelGroup).",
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
      iv <- P(sim)$inventoryInterval
      if (length(iv) != 1L || is.na(iv) || iv < 1 || iv != round(iv))
        stop("inventoryInterval must be a whole number >= 1, got ", format(iv))
      sim <- scheduleEvent(sim, start(sim), "standInventory_LandR", "build",
                           eventPriority = P(sim)$inventoryPriority)
    },
    build = {
      if (time(sim) != round(time(sim)))
        stop("time(sim) must be a whole number at a build event, got ", format(time(sim)))
      sim$standInventory <- buildStandInventoryLandR(sim$cohortData, sim$pixelGroupMap,
                                                     time(sim))
      sim <- scheduleEvent(sim, time(sim) + P(sim)$inventoryInterval,
                           "standInventory_LandR", "build",
                           eventPriority = P(sim)$inventoryPriority)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}
