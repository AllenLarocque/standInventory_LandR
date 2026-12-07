# standInventory_LandR

A [SpaDES](https://spades.predictiveecology.org) module that builds the shared
stand inventory from LandR `cohortData` and `pixelGroupMap`, so harvest planners
can read one common object. The columns are those of
`integrationSchemas::standInventoryColumns()`.

## What it does

Every `inventoryInterval` years (default 1), starting at the start year, the
`build` event (priority `inventoryPriority`, default 2, so before planners at
2.5) replaces `sim$standInventory`. It has one row per forest pixel, ordered by
`pixelIndex`; pixels whose pixel group is NA, 0 or absent from `cohortData` have
no row. The result is validated with `integrationSchemas::validateStandInventory()`.

| Column | Value |
|---|---|
| `standID` | the pixel group |
| `year` | the current year (integer) |
| `age` | biomass-weighted age, `sum(B * age) / sum(B)` over the group's cohorts (unrounded); NA when `sum(B) == 0` |
| `yearsSinceDisturbance` | build year minus the pixel's last counted disturbance year (integer); NA when none has been recorded since the run started (see below) |
| `leadingSpecies` | species with the largest summed `B` in the group; ties go to the first code in C-locale order (no random numbers; factor `speciesCode` is read as its character codes); NA when `sum(B) == 0` |
| `stratum`, `curveID` | when `classifyStands` is TRUE: `speciesCode\|siteQuality\|ecoregion` of the leading species' largest cohort in the pixel group, from `integrationSchemas::classifyStandsLandR()` (needs `sim$speciesEcoregion`); NA where `age` or `leadingSpecies` is NA, and always NA with `classifyStands = FALSE` (default) |
| `volume` | NA |

### Years since disturbance

Every year, in a `recordDisturbance` event at `inventoryPriority`, the module
reads `sim$appliedDisturbances` when it exists: the latest year's applied rows of
a disturbance table (columns `year`, `pixelIndex`, `removedB`; one row per cohort
hit), as written by an apply module such as `disturbanceApply_LandR`. This runs
every year whatever `inventoryInterval` is, so no year's table is missed; the
build event only reads the record.

Severity is judged per pixel. A pixel counts as disturbed in year `t` when the
biomass removed from it in `t` (the sum of `removedB` over its rows) divided by
its total biomass before the disturbance is at least `disturbanceSeverityMin`
(within 1e-9). The total biomass is the pixel's summed cohort `B` kept at the
`recordDisturbance` event of year `t`, which runs before the apply step. The
apply step must therefore run after `inventoryPriority`; otherwise this year's rows
are judged against post-cut biomass. With the
default, 1, only stand-replacing disturbances count: a thinning, or a cut that
removes one species or one cohort but leaves others, does not reset the clock.
Pixels with no biomass do not count.

`standReplacingTypes` (default: none) names disturbance types whose rows count
by their `severity` instead: a pixel with such a row of severity at least
`disturbanceSeverityMin` counts as disturbed that year, whatever the biomass
ratio. Use it for rows that remove a whole pixel at a time other than the
apply step, for example `"wildfire"` rows from `disturbanceApply_LandR`'s fire
event: that event runs after the year's growth and mortality, so a stand whose
biomass fell during the year loses less biomass in the fire than it had at
the inventory, and the ratio rule would not count the fire.

The module keeps each pixel's latest counted year between events. At the
`recordDisturbance` event of year `t` only rows of year `t - 1` (judged against
the biomass kept at year `t - 1`) and of year `t` (against the biomass now) are
read; older rows are ignored, so a table that stays in the simList is not judged
again against post-cut biomass. Pixels with no inventory row (no cohorts) keep
their record, which applies when they re-enter the inventory.

The apply step runs after the build in the same year (priority 3 > 2), so a
stand-replacing disturbance applied in year `t` first shows at the build of year
`t + 1`, as `1`, and counts up by one each year after that.

Partial years are not supported: the inventory always covers the whole map at the
build year.

The module loads after `Biomass_borealDataPrep` and `Biomass_core` when they are
in the run.

## Supplied classifier

With `classifyStands = TRUE`, another module may put a function in `sim$standClassifier` (input, class `function`, default NULL):

`standClassifier(standInventory, cohortData, pixelGroupMap)` returns the same inventory with `stratum` and `curveID` filled (character). Same rows in the same order, every other column unchanged. Every pixel with `age` and `leadingSpecies` must get a non-NA, non-blank `curveID`. The classifier must not modify `cohortData` or `pixelGroupMap` in place (they are the simulation's own objects). The result must pass `integrationSchemas::validateStandInventory()`; otherwise the build stops with a message naming what is wrong. The first build logs which classifier is in use. When NULL, `classifyStandsLandR()` with `siteQualityBins` is used, which needs `speciesEcoregion` (not needed when a classifier is supplied).

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `inventoryPriority` | 2 | event priority of the build event |
| `inventoryInterval` | 1 | years between builds |
| `standReplacingTypes` | `character(0)` | disturbance types whose rows reset `yearsSinceDisturbance` by their `severity` (see above) |
| `disturbanceSeverityMin` | 1 | share of a pixel's biomass that must be removed in one year to reset its `yearsSinceDisturbance`; must be > 0 and <= 1 |
| `classifyStands` | FALSE | TRUE fills `stratum` and `curveID` (needs the `speciesEcoregion` input); FALSE leaves them NA and does not read `speciesEcoregion`, as before version 0.2.0 |
| `siteQualityBins` | `c(0.33, 0.67)` | cohort maxANPP as a share of the species' largest maxANPP: `low` below the first, `med` below the second, else `high`; only used when `classifyStands` is TRUE and no `standClassifier` is supplied |
| `.useCache` | FALSE | not used by events |

## Tests

`Rscript -e 'testthat::test_dir("tests/testthat")'`
