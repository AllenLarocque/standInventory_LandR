suppressPackageStartupMessages(library(SpaDES.core))

buildYears <- function(sim) {
  cd <- as.data.frame(completed(sim))
  b <- cd[cd$eventType == "build", ]
  list(years = b$eventTime, priority = b$eventPriority)
}

test_that("build runs every year at priority 2 and replaces standInventory", {
  sim <- spades(makeSim(), debug = FALSE)
  expect_true(all(sim$standInventory$year == 3L))
  expect_equal(nrow(sim$standInventory), 13L)
  b <- buildYears(sim)
  expect_equal(b$years, 1:3)
  expect_true(all(b$priority == 2))
})

test_that("inventoryInterval = 2 builds in years 1 and 3", {
  sim <- spades(makeSim(list(inventoryInterval = 2)), debug = FALSE)
  expect_equal(buildYears(sim)$years, c(1, 3))
})

test_that("a fractional inventoryInterval stops in init", {
  expect_error(spades(makeSim(list(inventoryInterval = 1.5)), debug = FALSE), "whole number")
})

test_that("a fractional build time stops", {
  sim <- makeSim()
  start(sim) <- 1.5
  end(sim) <- 3
  expect_error(spades(sim, debug = FALSE), "whole number")
})

# Steps the run one year at a time, putting `applied[[year]]` (when given) into
# sim$appliedDisturbances before that year's build; returns the inventory of each year.
stepRun <- function(applied, params = list(), end = 4) {
  sim <- makeSim(params, end = 1)
  invs <- list()
  for (yr in 1:end) {
    a <- applied[[as.character(yr)]]
    if (!is.null(a)) sim$appliedDisturbances <- a
    end(sim) <- yr
    sim <- spades(sim, debug = FALSE)
    invs[[as.character(yr)]] <- data.table::copy(sim$standInventory)
  }
  invs
}
ysd <- function(invs, pix) vapply(invs, function(i) i[pixelIndex == pix, yearsSinceDisturbance],
                                  integer(1))

test_that("without appliedDisturbances, yearsSinceDisturbance is NA (defaults unchanged)", {
  sim <- spades(makeSim(), debug = FALSE)
  expect_true(all(is.na(sim$standInventory$yearsSinceDisturbance)))
  ls <- landscape()
  ref <- buildStandInventoryLandR(ls$cohortData, ls$pixelGroupMap, 3)
  expect_identical(sim$standInventory, ref)
})

test_that("a severity-1 row sets 0 that year and counts up after; seen twice counts once", {
  # the year-2 table stays in the simList (not replaced) through years 3 and 4
  invs <- stepRun(list("2" = appliedRows(2, c(1, 9), c(1, 0.5))))
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 2L))
  expect_true(all(is.na(ysd(invs, 9))))     # partial: no reset at the default
  invs <- stepRun(list("2" = appliedRows(2, c(1, 9), c(1, 0.5)),
                       "3" = appliedRows(2, 1, 1)))  # year-2 rows again: not counted twice
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 2L))
  for (i in invs) integrationSchemas::validateStandInventory(i, landscape()$pixelGroupMap)
})

test_that("disturbanceSeverityMin = 0.4 lets a severity-0.5 row reset", {
  invs <- stepRun(list("2" = appliedRows(2, c(1, 9), c(1, 0.5)),
                       "4" = appliedRows(4, 1, 1)),
                  params = list(disturbanceSeverityMin = 0.4))
  expect_equal(unname(ysd(invs, 9)), c(NA, 0L, 1L, 2L))
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 0L))
})

test_that("a pixel without cohorts keeps its record until it re-enters", {
  ls <- landscape()
  sim <- makeSim(end = 1)
  sim$appliedDisturbances <- appliedRows(1, 16, 1)
  end(sim) <- 2
  sim <- spades(sim, debug = FALSE)
  expect_false(16L %in% sim$standInventory$pixelIndex)
  cd <- data.table::copy(sim$cohortData)
  sim$cohortData <- rbind(cd, cd[pixelGroup == 2L][, pixelGroup := 4L])
  end(sim) <- 4
  sim <- spades(sim, debug = FALSE)
  expect_equal(sim$standInventory[pixelIndex == 16, yearsSinceDisturbance], 3L)
})

test_that("disturbanceSeverityMin outside (0, 1] stops in init", {
  expect_error(spades(makeSim(list(disturbanceSeverityMin = 0)), debug = FALSE), "disturbanceSeverityMin")
  expect_error(spades(makeSim(list(disturbanceSeverityMin = 1.2)), debug = FALSE), "disturbanceSeverityMin")
})
