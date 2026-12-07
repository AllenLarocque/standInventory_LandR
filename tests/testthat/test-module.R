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

test_that("defaults: the columns equal a fixed table, with stratum and curveID NA", {
  sim <- spades(makeSim(), debug = FALSE)
  expected <- data.table(
    pixelIndex = 1:13, standID = c(rep(1L, 8), rep(2L, 4), 3L), year = 3L,
    age = c(rep(52.5, 8), rep(100, 4), NA), leadingSpecies = c(rep("Pinu_con", 12), NA),
    stratum = NA_character_, curveID = NA_character_, volume = NA_real_)
  cols <- setdiff(names(sim$standInventory), "yearsSinceDisturbance")
  expect_equal(sim$standInventory[, ..cols], expected[, ..cols])
  expect_true(all(is.na(sim$standInventory$yearsSinceDisturbance)))
})

test_that("classifyStands = TRUE: the same table with stratum and curveID filled", {
  sim <- spades(makeSim(list(classifyStands = TRUE)), debug = FALSE)
  expected <- data.table(
    pixelIndex = 1:13, standID = c(rep(1L, 8), rep(2L, 4), 3L), year = 3L,
    age = c(rep(52.5, 8), rep(100, 4), NA), leadingSpecies = c(rep("Pinu_con", 12), NA),
    stratum = c(rep("Pinu_con|med|1_01", 12), NA), curveID = c(rep("Pinu_con|med|1_01", 12), NA),
    volume = NA_real_)
  cols <- setdiff(names(sim$standInventory), "yearsSinceDisturbance")
  expect_equal(sim$standInventory[, ..cols], expected[, ..cols])
  expect_true(all(is.na(sim$standInventory$yearsSinceDisturbance)))
})

test_that("recordDisturbance runs every year at the inventory priority", {
  sim <- spades(makeSim(list(inventoryInterval = 2)), debug = FALSE)
  cd <- as.data.frame(completed(sim))
  r <- cd[cd$eventType == "recordDisturbance", ]
  expect_equal(r$eventTime, 1:3)
  expect_true(all(r$eventPriority == 2))
})

test_that("production order: a clearcut applied after the build of year 2 shows 1 in year 3", {
  sim <- makeProductionSim(list("2" = appliedRows(2, c(1, 9), c(8000, 4500))), end = 1)
  invs <- list()
  for (yr in 1:5) {
    end(sim) <- yr
    sim <- spades(sim, debug = FALSE)
    invs[[as.character(yr)]] <- data.table::copy(sim$standInventory)
    integrationSchemas::validateStandInventory(invs[[as.character(yr)]],
                                               landscape()$pixelGroupMap)
  }
  expect_equal(unname(ysd(invs, 1)), c(NA, NA, 1L, 2L, 3L))
  expect_true(all(is.na(ysd(invs, 9))))     # half the B removed: no reset at the default
})

test_that("inventoryInterval = 2: a cut whose table is replaced before the next build counts", {
  # year 1's rows are replaced by year 2's (empty) table before the build of year 3
  sim <- spades(makeProductionSim(list("1" = appliedRows(1, 1, 8000)),
                                  params = list(inventoryInterval = 2), end = 3), debug = FALSE)
  expect_equal(nrow(sim$appliedDisturbances), 0L)
  expect_equal(sim$standInventory[pixelIndex == 1, yearsSinceDisturbance], 2L)
})

test_that("a whole-pixel cut sets 0 that year and counts up; seen twice counts once", {
  invs <- stepRun(list("2" = appliedRows(2, c(1, 1, 9), c(6000, 2000, 4500))))
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 2L))
  expect_true(all(is.na(ysd(invs, 9))))     # half the B: no reset at the default
  invs <- stepRun(list("2" = appliedRows(2, c(1, 1), c(6000, 2000)),
                       "3" = appliedRows(2, c(1, 1), c(6000, 2000))))  # year-2 rows again
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 2L))
  for (i in invs) integrationSchemas::validateStandInventory(i, landscape()$pixelGroupMap)
})

test_that("a stale table is judged against the biomass before its cut, not after", {
  # a 5000/8000 cut on pixel 1 in year 2 (no reset); the table stays in the simList
  # while pixel 1's B drops to 3000, so 5000/3000 would wrongly reset it
  sim <- makeSim(end = 1)
  sim <- spades(sim, debug = FALSE)
  sim$appliedDisturbances <- appliedRows(2, c(1, 1), c(3000, 2000))
  end(sim) <- 2
  sim <- spades(sim, debug = FALSE)
  expect_true(is.na(sim$standInventory[pixelIndex == 1, yearsSinceDisturbance]))
  # pixel 1 gets its own group 5 with 3000 of B
  pgm <- sim$pixelGroupMap
  v <- terra::values(pgm, mat = FALSE); v[1] <- 5; terra::values(pgm) <- v
  sim$pixelGroupMap <- pgm
  sim$cohortData <- rbind(sim$cohortData,
                          data.table(pixelGroup = 5L, ecoregionGroup = factor("1_01"),
                                     speciesCode = factor("Pinu_con"), age = 60L, B = 3000L))
  for (yr in 3:5) {
    end(sim) <- yr
    sim <- spades(sim, debug = FALSE)
    expect_true(is.na(sim$standInventory[pixelIndex == 1, yearsSinceDisturbance]), info = paste("year", yr))
  }
})

test_that("mixed pixel: a thinning plus one small cohort removed, or all pine removed, do not reset", {
  invs <- stepRun(list("2" = appliedRows(2, c(1, 1, 2), c(3000, 2000, 6000), c(0.5, 1, 1))))
  expect_true(all(is.na(ysd(invs, 1))))
  expect_true(all(is.na(ysd(invs, 2))))
})

test_that("disturbanceSeverityMin = 0.4 lets a half-B cut reset", {
  invs <- stepRun(list("2" = appliedRows(2, c(1, 9), c(8000, 4500)),
                       "4" = appliedRows(4, 1, 8000)),
                  params = list(disturbanceSeverityMin = 0.4))
  expect_equal(unname(ysd(invs, 9)), c(NA, 0L, 1L, 2L))
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 0L))
})

test_that("a later partial cut on a clearcut pixel keeps the clock counting", {
  invs <- stepRun(list("2" = appliedRows(2, 1, 8000), "4" = appliedRows(4, 1, 2000)))
  expect_equal(unname(ysd(invs, 1)), c(NA, 0L, 1L, 2L))
})

test_that("a pixel without cohorts keeps its record until it re-enters", {
  sim <- makeSim(end = 1)
  sim$appliedDisturbances <- appliedRows(1, 1, 8000)
  end(sim) <- 2
  sim <- spades(sim, debug = FALSE)
  # pixel 1 leaves the inventory (pixel group 0), then comes back as group 1
  pgm <- sim$pixelGroupMap
  v <- terra::values(pgm, mat = FALSE); v[1] <- 0; terra::values(pgm) <- v
  sim$pixelGroupMap <- pgm
  end(sim) <- 3
  sim <- spades(sim, debug = FALSE)
  expect_false(1L %in% sim$standInventory$pixelIndex)
  v[1] <- 1; terra::values(pgm) <- v
  sim$pixelGroupMap <- pgm
  end(sim) <- 4
  sim <- spades(sim, debug = FALSE)
  expect_equal(sim$standInventory[pixelIndex == 1, yearsSinceDisturbance], 3L)
})

test_that("disturbanceSeverityMin outside (0, 1] stops in init", {
  expect_error(spades(makeSim(list(disturbanceSeverityMin = 0)), debug = FALSE), "disturbanceSeverityMin")
  expect_error(spades(makeSim(list(disturbanceSeverityMin = 1.2)), debug = FALSE), "disturbanceSeverityMin")
})

test_that("standReplacingTypes: a fire after the year's biomass fell still resets", {
  # pixel 9 had 9000 at the year-2 inventory; the fire (after growth and
  # mortality) removed 8500, all that was left, read at year 3
  fire <- appliedRows(2, 9, 8500, severity = 1)
  fire[, type := "wildfire"]
  invs <- stepRun(list("3" = fire))
  expect_true(all(is.na(ysd(invs, 9))))          # default: the ratio rule, no reset
  invs <- stepRun(list("3" = fire), params = list(standReplacingTypes = "wildfire"))
  expect_equal(unname(ysd(invs, 9)), c(NA, NA, 1L, 2L))
  # another type, or a partial severity, does not count by type
  invs <- stepRun(list("3" = fire), params = list(standReplacingTypes = "MPB"))
  expect_true(all(is.na(ysd(invs, 9))))
  part <- data.table::copy(fire)[, severity := 0.5]
  invs <- stepRun(list("3" = part), params = list(standReplacingTypes = "wildfire"))
  expect_true(all(is.na(ysd(invs, 9))))
})
