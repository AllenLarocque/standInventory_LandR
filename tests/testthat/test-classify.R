suppressPackageStartupMessages(library(SpaDES.core))

test_that("classifyStands = TRUE: curveID and stratum equal classifyStandsLandR() on the same inputs", {
  ls <- landscape()
  sim <- spades(makeSim(list(classifyStands = TRUE)), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expected <- integrationSchemas::classifyStandsLandR(alone, ls$cohortData, ls$speciesEcoregion,
                                                      ls$pixelGroupMap)
  cols <- setdiff(names(expected), "yearsSinceDisturbance")
  expect_identical(sim$standInventory[, ..cols], expected[, ..cols])
  expect_equal(unique(sim$standInventory[pixelIndex %in% 1:8, curveID]), "Pinu_con|med|1_01")
})

test_that("NA leadingSpecies gives NA curveID and stratum", {
  sim <- spades(makeSim(list(classifyStands = TRUE)), debug = FALSE)
  expect_true(sim$standInventory[pixelIndex == 13, is.na(curveID) && is.na(stratum)])
  expect_false(anyNA(sim$standInventory[pixelIndex != 13, curveID]))
})

test_that("siteQualityBins changes the site quality", {
  # Pinu_con's ratio in 1_01 is 0.5
  sim <- spades(makeSim(list(classifyStands = TRUE, siteQualityBins = c(0.6, 0.9))), debug = FALSE)
  expect_equal(unique(sim$standInventory[pixelIndex == 1, curveID]), "Pinu_con|low|1_01")
  sim <- spades(makeSim(list(classifyStands = TRUE, siteQualityBins = c(0.1, 0.4))), debug = FALSE)
  expect_equal(unique(sim$standInventory[pixelIndex == 1, curveID]), "Pinu_con|high|1_01")
})

test_that("classifyStands = FALSE is identical to buildStandInventoryLandR() alone", {
  ls <- landscape()
  sim <- spades(makeSim(list(classifyStands = FALSE)), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expect_identical(sim$standInventory, alone)
  expect_true(all(is.na(sim$standInventory$curveID)))
})

test_that("the default (classifyStands = FALSE) is identical to buildStandInventoryLandR() alone", {
  ls <- landscape()
  sim <- spades(makeSim(), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expect_false(P(sim, module = "standInventory_LandR")$classifyStands)
  expect_identical(sim$standInventory, alone)
  expect_true(all(is.na(sim$standInventory$stratum)))
  expect_true(all(is.na(sim$standInventory$curveID)))
})

test_that("a missing speciesEcoregion stops when classifyStands is TRUE only", {
  noSE <- function(params) {
    sim <- makeSim(params)
    sim$speciesEcoregion <- NULL
    sim
  }
  expect_error(spades(noSE(list(classifyStands = TRUE)), debug = FALSE), "speciesEcoregion")
  expect_no_error(spades(noSE(list(classifyStands = FALSE)), debug = FALSE))
  expect_no_error(spades(noSE(list()), debug = FALSE))
})

test_that("bad classifyStands or siteQualityBins stop in init", {
  expect_error(spades(makeSim(list(siteQualityBins = c(0.7, 0.3))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = 0.5)), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c("0.2", "0.8"))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c("2e-1", "8e-1"))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c(-0.1, 0.5))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c(0.5, 1.5))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c(0.5, Inf))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(siteQualityBins = c(0.5, NA))), debug = FALSE), "siteQualityBins")
  expect_error(spades(makeSim(list(classifyStands = NA)), debug = FALSE), "classifyStands")
})

# standClassifier input
toyClassifier <- function(inv, cohortData, pixelGroupMap) {
  inv[, `:=`(stratum = ifelse(is.na(age), NA_character_, "X|1|a"),
             curveID = ifelse(is.na(age), NA_character_, "X|1|a"))]
  inv[]
}
simWithClassifier <- function(f, params = list(classifyStands = TRUE), dropSE = FALSE) {
  sim <- makeSim(params)
  # a closure over the test environment would trip SpaDES' memory-leak warning
  if (is.function(f)) environment(f) <- globalenv()
  sim$standClassifier <- f
  if (dropSE) sim$speciesEcoregion <- NULL
  sim
}

test_that("a supplied standClassifier is used, validated, and needs no speciesEcoregion", {
  sim <- spades(simWithClassifier(toyClassifier, dropSE = TRUE), debug = FALSE)
  inv <- sim$standInventory
  expect_no_error(integrationSchemas::validateStandInventory(inv))
  expect_equal(unique(inv[!is.na(age), curveID]), "X|1|a")
  expect_equal(unique(inv[!is.na(age), stratum]), "X|1|a")
  ls <- landscape()
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expect_identical(inv$pixelIndex, alone$pixelIndex)
})

test_that("a standClassifier is ignored when classifyStands is FALSE", {
  sim <- spades(simWithClassifier(toyClassifier, list(classifyStands = FALSE)), debug = FALSE)
  expect_true(all(is.na(sim$standInventory$curveID)))
})

test_that("a classifier that drops a row stops", {
  f <- function(inv, cd, pgm) { inv[, `:=`(stratum = "a", curveID = "a")]; inv[-1L] }
  expect_error(spades(simWithClassifier(f), debug = FALSE), "rows")
})

test_that("a classifier that changes pixelIndex stops", {
  f <- function(inv, cd, pgm) { r <- inv[, `:=`(stratum = "a", curveID = "a")]; r[, pixelIndex := rev(pixelIndex)]; r[] }
  expect_error(spades(simWithClassifier(f), debug = FALSE), "pixelIndex")
})

test_that("a classifier that changes another column, or returns the wrong type, stops", {
  f <- function(inv, cd, pgm) { r <- inv[, `:=`(stratum = "a", curveID = "a")]; r[, age := age + 1]; r[] }
  expect_error(spades(simWithClassifier(f), debug = FALSE), "age")
  g <- function(inv, cd, pgm) { r <- inv[, `:=`(stratum = "a", curveID = "a")]; r[, curveID := NULL]; r[, curveID := 1L]; r[] }
  expect_error(spades(simWithClassifier(g), debug = FALSE), "curveID must be of class character")
  h <- function(inv, cd, pgm) as.data.frame(inv)
  expect_error(spades(simWithClassifier(h), debug = FALSE), "data.table")
  k <- function(inv, cd, pgm) { r <- inv[, `:=`(stratum = "a", curveID = "a")]; r[, year := NA_integer_]; r[] }
  expect_error(spades(simWithClassifier(k), debug = FALSE), "not a valid stand inventory")
})

test_that("a non-function standClassifier stops; NULL keeps classifyStandsLandR output", {
  expect_error(spades(simWithClassifier("nope"), debug = FALSE), "must be a function")
  ls <- landscape()
  sim <- spades(simWithClassifier(NULL), debug = FALSE)
  alone <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expected <- integrationSchemas::classifyStandsLandR(alone, ls$cohortData, ls$speciesEcoregion,
                                                      ls$pixelGroupMap)
  cols <- setdiff(names(expected), "yearsSinceDisturbance")
  expect_identical(sim$standInventory[, ..cols], expected[, ..cols])
})

test_that("a classifier leaving curveID NA or blank on a plannable pixel stops", {
  f <- function(inv, cd, pgm) { inv[, `:=`(stratum = "a", curveID = "a")]; inv[pixelIndex %in% c(2L, 3L), curveID := NA_character_]; inv[] }
  expect_error(spades(simWithClassifier(f), debug = FALSE), "NA or blank on 2 pixel.*pixelIndex 2, 3")
  g <- function(inv, cd, pgm) { inv[, `:=`(stratum = "a", curveID = "a")]; inv[pixelIndex == 4L, curveID := " "]; inv[] }
  expect_error(spades(simWithClassifier(g), debug = FALSE), "NA or blank on 1 pixel")
})

test_that("the build logs which classifier is in use", {
  expect_message(spades(simWithClassifier(toyClassifier), debug = FALSE), "supplied standClassifier")
  expect_message(spades(simWithClassifier(NULL), debug = FALSE), "LandR rule")
  msgs <- testthat::capture_messages(spades(simWithClassifier(toyClassifier), debug = FALSE))
  expect_equal(sum(grepl("classifying stands", msgs)), 1L)
})
