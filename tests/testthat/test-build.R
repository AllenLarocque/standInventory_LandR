library(data.table)

# Run the build in a pixelGroupMap where every cell is pixel group 1.
oneGroup <- function(cd, year = 5L) {
  m <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 2,
                   vals = 1, names = "pixelGroup")
  cd <- data.table::copy(cd)
  cd[, pixelGroup := 1L]
  buildStandInventoryLandR(cd, m, year)
}

test_that("the 4 x 4 landscape gives the expected inventory", {
  ls <- landscape()
  inv <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 7)
  expect_s3_class(inv, "data.table")
  expect_equal(nrow(inv), 13L)
  expect_equal(inv$pixelIndex, c(1:13))
  expect_named(inv, names(integrationSchemas::standInventoryColumns()))
  expect_equal(inv[pixelIndex %in% 1:8, unique(age)], 52.5)
  expect_equal(inv[pixelIndex %in% 1:8, unique(leadingSpecies)], "Pinu_con")
  expect_equal(inv[pixelIndex %in% 9:12, unique(age)], 100)
  expect_true(inv[pixelIndex == 13, is.na(age) && is.na(leadingSpecies)])
  expect_equal(inv$standID, c(rep(1L, 8), rep(2L, 4), 3L))
  expect_true(all(inv$year == 7L))
  expect_type(inv$year, "integer")
  expect_true(all(is.na(inv$volume)))
  expect_true(all(is.na(inv$stratum)))
  expect_true(all(is.na(inv$curveID)))
})

test_that("the leading species is by summed biomass, not the largest cohort", {
  cd <- data.table(speciesCode = c("Pice_gla", "Pice_gla", "Pinu_con"),
                   age = c(40L, 80L, 90L), B = c(3000L, 3000L, 5000L))
  expect_equal(unique(oneGroup(cd)$leadingSpecies), "Pice_gla")
})

test_that("ties go to the first code in C-locale order and use no random numbers", {
  set.seed(1)
  seed <- .Random.seed
  cd <- data.table(speciesCode = c("Pinu_con", "Abie_las"), age = c(50L, 50L),
                   B = c(1000L, 1000L))
  inv <- oneGroup(cd)
  expect_equal(unique(inv$leadingSpecies), "Abie_las")
  expect_identical(.Random.seed, seed)
})

test_that("a factor speciesCode with non-alphabetical levels ties in C-locale order", {
  cd <- data.table(speciesCode = factor(c("Pinu_con", "Abie_las"),
                                        levels = c("Pinu_con", "Abie_las")),
                   age = c(50L, 50L), B = c(1000L, 1000L))
  inv <- oneGroup(cd)
  expect_equal(unique(inv$leadingSpecies), "Abie_las")
  expect_type(inv$leadingSpecies, "character")
})

test_that("NA in B or age stops with a clear message", {
  cd <- data.table(speciesCode = c("Pinu_con", "Abie_las"), age = c(50L, 50L),
                   B = c(1000L, NA))
  expect_error(oneGroup(cd), "NA in cohortData")
  cd <- data.table(speciesCode = c("Pinu_con", "Abie_las"), age = c(50L, NA),
                   B = c(1000L, 10L))
  expect_error(oneGroup(cd), "NA in cohortData")
})

test_that("a fractional year stops", {
  cd <- data.table(speciesCode = "Pinu_con", age = 50L, B = 1000L)
  expect_error(oneGroup(cd, year = 1.5), "whole number")
})

test_that("yearsSinceDisturbance is NA for every row without a record", {
  ls <- landscape()
  inv <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 7)
  expect_type(inv$yearsSinceDisturbance, "integer")
  expect_true(all(is.na(inv$yearsSinceDisturbance)))
  inv0 <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 7, lastDisturbance = NULL)
  expect_identical(inv0, inv)
})

test_that("yearsSinceDisturbance is the build year minus the recorded year", {
  ls <- landscape()
  rec <- data.table(pixelIndex = c(1L, 9L, 13L, 16L), year = c(7L, 3L, 6L, 2L))
  inv <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 7, lastDisturbance = rec)
  expect_type(inv$yearsSinceDisturbance, "integer")
  expect_equal(inv[pixelIndex == 1, yearsSinceDisturbance], 0L)
  expect_equal(inv[pixelIndex == 9, yearsSinceDisturbance], 4L)
  expect_equal(inv[pixelIndex == 13, yearsSinceDisturbance], 1L)
  expect_true(all(is.na(inv[!pixelIndex %in% c(1, 9, 13), yearsSinceDisturbance])))
  # pixel 16 has no inventory row: the record adds none
  expect_equal(nrow(inv), 13L)
})

test_that("a record after the build year stops", {
  ls <- landscape()
  rec <- data.table(pixelIndex = 1L, year = 8L)
  expect_error(buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 7, lastDisturbance = rec),
               "after the build year")
})

test_that("pixelBiomass sums B per pixel, 0 where there are no cohorts", {
  ls <- landscape()
  expect_equal(pixelBiomass(ls$cohortData, ls$pixelGroupMap), landscapeB())
})

test_that("a pixel counts when the B removed from it reaches disturbanceSeverityMin", {
  B <- landscapeB()
  # pixel 1 (8000): Pinu_con 6000 thinned 0.5 (3000) + Pice_gla 2000 removed whole (a
  # severity-1 row): 5000 / 8000; pixel 2: all pine removed by a severity-1 row
  # (6000 / 8000); pixel 3: whole-pixel clearcut (6000 + 2000); pixel 9: 9000 of 9000
  a <- appliedRows(3, c(1, 1, 2, 3, 3, 9), c(3000, 2000, 6000, 6000, 2000, 9000),
                   c(0.5, 1, 1, 1, 1, 1))
  rec <- updateLastDisturbance(NULL, a, B, severityMin = 1)
  expect_equal(rec, data.table(pixelIndex = c(3L, 9L), year = c(3L, 3L)))
  rec <- updateLastDisturbance(NULL, a, B, severityMin = 0.6)
  expect_equal(rec$pixelIndex, c(1L, 2L, 3L, 9L))
  # tolerance: removed B a hair under the total still counts as 1
  rec <- updateLastDisturbance(NULL, appliedRows(3, 9, 9000 * (1 - 1e-12)), B, 1)
  expect_equal(rec$pixelIndex, 9L)
})

test_that("the record keeps each pixel's latest counted year; reading a table twice is harmless", {
  B <- landscapeB()
  rec <- updateLastDisturbance(NULL, appliedRows(3, 1, 8000), B, 1)
  expect_identical(updateLastDisturbance(rec, appliedRows(3, 1, 8000), B, 1), rec)
  rec2 <- updateLastDisturbance(rec, appliedRows(5, c(1, 9), c(4000, 9000)), B, 1)
  expect_equal(rec2, data.table(pixelIndex = c(1L, 9L), year = c(3L, 5L)))
  rec3 <- updateLastDisturbance(rec2, appliedRows(6, 1, 8000), B, 1)
  expect_equal(rec3, data.table(pixelIndex = c(1L, 9L), year = c(6L, 5L)))
})

test_that("updateLastDisturbance with NULL or zero rows changes nothing; bad rows stop", {
  B <- landscapeB()
  expect_equal(nrow(updateLastDisturbance(NULL, NULL, B, 1)), 0L)
  expect_equal(nrow(updateLastDisturbance(NULL, appliedRows(integer(0), integer(0), numeric(0)),
                                          B, 1)), 0L)
  expect_error(updateLastDisturbance(NULL, data.table(year = 1L, pixelIndex = 1L), B, 1),
               "removedB")
  expect_error(updateLastDisturbance(NULL, appliedRows(NA, 1, 10), B, 1), "NA")
  expect_error(updateLastDisturbance(NULL, appliedRows(1, NA, 10), B, 1), "NA")
  expect_error(updateLastDisturbance(NULL, appliedRows(1, 17, 10), B, 1), "pixelIndex")
})

test_that("updateLastDisturbance with year judges only that year's rows", {
  a <- appliedRows(c(2, 3), c(1, 9), c(8000, 9000))
  expect_equal(updateLastDisturbance(NULL, a, landscapeB(), 1, year = 3),
               data.table(pixelIndex = 9L, year = 3L))
})

test_that("updateLastDisturbance: standReplacingTypes counts by severity, also with no biomass", {
  B <- c(8000, 0)
  a <- appliedRows(3, c(1, 2), c(100, 0), severity = 1)
  a[, type := "wildfire"]
  expect_identical(nrow(updateLastDisturbance(NULL, a, B, 1)), 0L)
  rec <- updateLastDisturbance(NULL, a, B, 1, standReplacingTypes = "wildfire")
  expect_identical(rec$pixelIndex, 1:2)
  expect_identical(rec$year, c(3L, 3L))
  expect_error(updateLastDisturbance(NULL, a[, -"type"], B, 1, standReplacingTypes = "wildfire"),
               "type")
})
