# A 4 x 4 map: pg 1 = Pinu_con 60/6000 + Pice_gla 30/2000 on pixels 1-8;
# pg 2 = Pinu_con 100/9000 on 9-12; pg 3 = Pice_gla 20/0 on 13; pixel 14 = pg 0;
# pixel 15 NA; pixel 16 = pg 4, absent from cohortData.
landscape <- function() {
  vals <- c(rep(1, 8), rep(2, 4), 3, 0, NA, 4)
  pixelGroupMap <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400,
                               ymin = 0, ymax = 400, vals = vals, names = "pixelGroup")
  cohortData <- data.table::data.table(
    pixelGroup = c(1L, 1L, 2L, 3L),
    ecoregionGroup = factor(rep("1_01", 4L)),
    speciesCode = factor(c("Pinu_con", "Pice_gla", "Pinu_con", "Pice_gla")),
    age = c(60L, 30L, 100L, 20L),
    B = c(6000L, 2000L, 9000L, 0L)
  )
  # maxANPP: Pinu_con 50 in 1_01 and 100 in 1_02 (ratio 0.5 in 1_01: "med" at the default bins)
  speciesEcoregion <- data.table::data.table(
    ecoregionGroup = factor(c("1_01", "1_01", "1_02", "1_02"), levels = c("1_01", "1_02")),
    speciesCode = factor(c("Pinu_con", "Pice_gla", "Pinu_con", "Pice_gla"),
                         levels = c("Pinu_con", "Pice_gla")),
    maxANPP = c(50L, 50L, 100L, 100L))
  list(pixelGroupMap = pixelGroupMap, cohortData = cohortData,
       speciesEcoregion = speciesEcoregion)
}

moduleParent <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  stopifnot(file.exists(file.path(root, "standInventory_LandR.R")))
  dirname(root)
}

makeSim <- function(params = list(), end = 3) {
  ls <- landscape()
  SpaDES.core::simInit(
    times = list(start = 1, end = end),
    modules = "standInventory_LandR",
    params = list(standInventory_LandR = params, .globals = list(verbose = FALSE)),
    paths = list(modulePath = moduleParent(), outputPath = tempfile("inv_")),
    objects = list(cohortData = ls$cohortData, pixelGroupMap = ls$pixelGroupMap,
                   speciesEcoregion = ls$speciesEcoregion)
  )
}

# Make the module's helpers available to unit tests (SpaDES sources R/ itself in a run).
local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  source(file.path(root, "R", "buildStandInventoryLandR.R"), local = FALSE)
  source(file.path(root, "R", "lastDisturbance.R"), local = FALSE)
})

# Applied disturbance rows (the columns read here: year, pixelIndex, removedB in g/m2).
appliedRows <- function(year, pixelIndex, removedB, severity = NA_real_) {
  data.table::data.table(year = as.integer(year), pixelIndex = as.integer(pixelIndex),
                         severity = as.numeric(severity), stage = "applied",
                         removedB = as.numeric(removedB))
}

# Total B (g/m2) of each pixel of landscape(): pg 1 = 8000 (pixels 1-8),
# pg 2 = 9000 (9-12), pg 3 = 0 (13), others 0.
landscapeB <- function() c(rep(8000, 8), rep(9000, 4), 0, 0, 0, 0)

# A module that writes `rows[[year]]` (or zero rows) into sim$appliedDisturbances
# at priority 3 each year, as an apply module does after the build at 2.
writeFakeApply <- function(dir) {
  dir.create(file.path(dir, "fakeApply"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    'defineModule(sim, list(name = "fakeApply", description = "test", keywords = "test",',
    '  authors = person("A", "B"), childModules = character(0), version = list(fakeApply = "0.0.1"),',
    '  timeframe = as.POSIXlt(c(NA, NA)), timeunit = "year", citation = list(), documentation = list(),',
    '  reqdPkgs = list("data.table"),',
    '  parameters = bindrows(defineParameter("rows", "list", list(), NA, NA, "rows by year")),',
    '  inputObjects = bindrows(), outputObjects = bindrows(',
    '    createsOutput("appliedDisturbances", "data.table", "applied rows"))))',
    'doEvent.fakeApply <- function(sim, eventTime, eventType) {',
    '  switch(eventType,',
    '    init = { sim <- scheduleEvent(sim, start(sim), "fakeApply", "apply", eventPriority = 3) },',
    '    apply = {',
    '      r <- P(sim)$rows[[as.character(time(sim))]]',
    '      sim$appliedDisturbances <- if (is.null(r)) r0 else r',
    '      sim <- scheduleEvent(sim, time(sim) + 1, "fakeApply", "apply", eventPriority = 3)',
    '    })',
    '  invisible(sim)',
    '}',
    'r0 <- data.table::data.table(year = integer(0), pixelIndex = integer(0), severity = numeric(0),',
    '  stage = character(0), removedB = numeric(0))'
  ), file.path(dir, "fakeApply", "fakeApply.R"))
  dir
}

# A run of this module with fakeApply writing `rows` (named by year) after each build.
makeProductionSim <- function(rows, params = list(), end = 4) {
  mp <- tempfile("mp_")
  dir.create(mp)
  file.symlink(normalizePath(testthat::test_path("..", "..")), file.path(mp, "standInventory_LandR"))
  writeFakeApply(mp)
  ls <- landscape()
  SpaDES.core::simInit(
    times = list(start = 1, end = end),
    modules = c("standInventory_LandR", "fakeApply"),
    params = list(standInventory_LandR = params, fakeApply = list(rows = rows),
                  .globals = list(verbose = FALSE)),
    paths = list(modulePath = mp, outputPath = tempfile("inv_")),
    objects = list(cohortData = ls$cohortData, pixelGroupMap = ls$pixelGroupMap,
                   speciesEcoregion = ls$speciesEcoregion)
  )
}
