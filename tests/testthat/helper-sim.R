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
  list(pixelGroupMap = pixelGroupMap, cohortData = cohortData)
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
    objects = list(cohortData = ls$cohortData, pixelGroupMap = ls$pixelGroupMap)
  )
}

# Make the module's helper available to unit tests (SpaDES sources R/ itself in a run).
local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  source(file.path(root, "R", "buildStandInventoryLandR.R"), local = FALSE)
})

# Applied disturbance rows (the columns read here: year, pixelIndex, severity).
appliedRows <- function(year, pixelIndex, severity) {
  data.table::data.table(year = as.integer(year), pixelIndex = as.integer(pixelIndex),
                         severity = as.numeric(severity), stage = "applied")
}

local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  f <- file.path(root, "R", "lastDisturbance.R")
  if (file.exists(f)) source(f, local = FALSE)
})
