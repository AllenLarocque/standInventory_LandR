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
