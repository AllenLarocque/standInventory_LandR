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
| `yearsSinceDisturbance` | build year minus the pixel's last counted disturbance year (integer, so 0 in the year of the disturbance); NA when none has been recorded since the run started (see below) |
| `leadingSpecies` | species with the largest summed `B` in the group; ties go to the first code in C-locale order (no random numbers; factor `speciesCode` is read as its character codes); NA when `sum(B) == 0` |
| `stratum`, `curveID`, `volume` | NA |

### Years since disturbance

At each build event the module reads `sim$appliedDisturbances` when it exists:
the latest year's applied rows of a disturbance table (columns `year`,
`pixelIndex`, `severity`; one row per cohort hit), as written by an apply module
such as `disturbanceApply_LandR`. A pixel with at least one row of
`severity >= disturbanceSeverityMin` gets that row's year as its last disturbance
year. The default, 1, counts stand-replacing disturbances only, so a partial cut
does not reset the clock. The module keeps this record between builds:

- a year already counted is not counted again, so an applied table that is still
  in the simList at the next build is read once;
- rows dated after the build year are left for a later build;
- pixels with no inventory row (no cohorts) keep their record, which applies when
  they re-enter the inventory.

The apply step usually runs after the build in the same year (priority 3 > 2), so
a disturbance applied in year `t` first shows at the build of year `t + 1`, as
`1`. The applied table is replaced every year, so with `inventoryInterval > 1` the
tables of years without a build are not seen.

Partial years are not supported: the inventory always covers the whole map at the
build year.

The module loads after `Biomass_borealDataPrep` and `Biomass_core` when they are
in the run.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `inventoryPriority` | 2 | event priority of the build event |
| `inventoryInterval` | 1 | years between builds |
| `disturbanceSeverityMin` | 1 | applied rows with `severity` at or above this value (in (0, 1]) reset `yearsSinceDisturbance` |
| `.useCache` | FALSE | not used by events |

## Tests

`Rscript -e 'testthat::test_dir("tests/testthat")'`
