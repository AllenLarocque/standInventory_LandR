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
