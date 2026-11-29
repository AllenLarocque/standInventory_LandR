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
