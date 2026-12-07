suppressPackageStartupMessages(library(SpaDES.core))

test_that("curveID and stratum equal classifyStandsLandR() on the same inputs", {
  ls <- landscape()
  sim <- spades(makeSim(), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expected <- integrationSchemas::classifyStandsLandR(alone, ls$cohortData, ls$speciesEcoregion,
                                                      ls$pixelGroupMap)
  cols <- setdiff(names(expected), "yearsSinceDisturbance")
  expect_identical(sim$standInventory[, ..cols], expected[, ..cols])
  expect_equal(unique(sim$standInventory[pixelIndex %in% 1:8, curveID]), "Pinu_con|high|1_01")
})

test_that("NA leadingSpecies gives NA curveID and stratum", {
  sim <- spades(makeSim(), debug = FALSE)
  expect_true(sim$standInventory[pixelIndex == 13, is.na(curveID) && is.na(stratum)])
  expect_false(anyNA(sim$standInventory[pixelIndex != 13, curveID]))
})

test_that("siteQualityBins changes the site quality", {
  # Pinu_con ratio is 1: high under any bins; bins above 1 make it low/med
  sim <- spades(makeSim(list(siteQualityBins = c(1.5, 2))), debug = FALSE)
  expect_equal(unique(sim$standInventory[pixelIndex == 1, curveID]), "Pinu_con|low|1_01")
})

test_that("classifyStands = FALSE is identical to buildStandInventoryLandR() alone", {
  ls <- landscape()
  sim <- spades(makeSim(list(classifyStands = FALSE)), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expect_identical(sim$standInventory, alone)
  expect_true(all(is.na(sim$standInventory$curveID)))
})

test_that("a missing speciesEcoregion stops when classifyStands is TRUE only", {
  noSE <- function(params) {
    sim <- makeSim(params)
    sim$speciesEcoregion <- NULL
    sim
  }
  expect_error(spades(noSE(list()), debug = FALSE), "speciesEcoregion")
  expect_no_error(spades(noSE(list(classifyStands = FALSE)), debug = FALSE))
})

test_that("bad classifyStands or siteQualityBins stop in init", {
  expect_error(spades(makeSim(list(siteQualityBins = c(0.7, 0.3))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = 0.5)), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(classifyStands = NA)), debug = FALSE), "classifyStands")
})
