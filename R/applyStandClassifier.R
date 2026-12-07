# Runs a classifier supplied by another module and checks what it returns.
# classifier(standInventory, cohortData, pixelGroupMap) must return the same
# inventory with stratum and curveID (character) filled: a data.table that passes
# integrationSchemas::validateStandInventory(), with the same rows in the same order
# (identical pixelIndex), every other schema column unchanged, and a non-NA, non-blank
# curveID on every pixel with non-NA age and leadingSpecies. It must not modify
# cohortData or pixelGroupMap in place (they are the simulation's own objects).
applyStandClassifier <- function(classifier, standInventory, cohortData, pixelGroupMap) {
  res <- classifier(data.table::copy(standInventory), cohortData, pixelGroupMap)
  pre <- "standInventory_LandR: standClassifier result "
  if (!data.table::is.data.table(res))
    stop(pre, "must be a data.table, got ", class(res)[1])
  tryCatch(integrationSchemas::validateStandInventory(res),
           error = function(e) stop(pre, "is not a valid stand inventory: ",
                                    conditionMessage(e), call. = FALSE))
  if (nrow(res) != nrow(standInventory))
    stop(pre, "has ", nrow(res), " rows but the inventory has ", nrow(standInventory),
         "; it must keep every row")
  if (!identical(res$pixelIndex, standInventory$pixelIndex))
    stop(pre, "changed pixelIndex (values or order); it must keep the rows as given")
  for (nm in c("stratum", "curveID"))
    if (!is.character(res[[nm]]))
      stop(pre, "column ", nm, " must be character, got ", class(res[[nm]])[1])
  others <- setdiff(integrationSchemas::standInventoryColumns() |> names(),
                    c("stratum", "curveID"))
  changed <- others[!vapply(others, function(nm)
    identical(res[[nm]], standInventory[[nm]]), logical(1))]
  if (length(changed))
    stop(pre, "changed column(s) ", paste(changed, collapse = ", "),
         "; only stratum and curveID may change")
  plannable <- !is.na(res$age) & !is.na(res$leadingSpecies)
  bad <- plannable & (is.na(res$curveID) | !nzchar(trimws(res$curveID)))
  if (any(bad))
    stop(pre, "left curveID NA or blank on ", sum(bad),
         " pixel(s) with age and leadingSpecies (pixelIndex ",
         paste(utils::head(res$pixelIndex[bad], 5L), collapse = ", "),
         if (sum(bad) > 5L) ", ..." else "", "); every such pixel needs a curveID")
  res
}
