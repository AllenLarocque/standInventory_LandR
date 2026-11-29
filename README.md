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
| `leadingSpecies` | species with the largest summed `B` in the group; ties go to the first code in C-locale order (no random numbers; factor `speciesCode` is read as its character codes); NA when `sum(B) == 0` |
| `stratum`, `curveID`, `volume` | NA |

Partial years are not supported: the inventory always covers the whole map at the
build year.

The module loads after `Biomass_borealDataPrep` and `Biomass_core` when they are
in the run.

## Parameters

`inventoryPriority` (2), `inventoryInterval` (1), `.useCache` (FALSE).

## Tests

`Rscript -e 'testthat::test_dir("tests/testthat")'`
