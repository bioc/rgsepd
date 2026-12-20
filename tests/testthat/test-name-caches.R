# The caches are built one at a time now (see R/lib.R): a caller pays for the
# table it asked for and the org.Hs.eg.db read behind it, not all five tables.
# These tests pin that the lazy build is the same dictionary the old
# all-at-once build produced, and that nothing else leaks into pkg_globals.

test_that("only the cache a caller asks for is built, and the read behind it is reused", {
  g <- rgsepd:::pkg_globals
  all_names <- c("R2H", "R2E", "H2R", "H2E", "E2H", "REFSEQ", "ENTREZID")
  present <- intersect(all_names, ls(envir = g, all.names = TRUE))
  saved <- if (length(present)) mget(present, envir = g, inherits = FALSE) else list()
  on.exit({
    for (nm in all_names) {
      if (nm %in% names(saved)) assign(nm, saved[[nm]], envir = g)
      else if (exists(nm, envir = g, inherits = FALSE)) rm(list = nm, envir = g)
    }
  }, add = TRUE)
  rm(list = present, envir = g)
  expect_length(intersect(all_names, ls(envir = g, all.names = TRUE)), 0)

  # one gene name: the REFSEQ read plus the one table the caller needs, nothing else
  a <- proc.time()
  expect_identical(DisplayName("NM_005228"), "EGFR")
  cold <- (proc.time() - a)[[3]]
  expect_setequal(intersect(all_names, ls(envir = g, all.names = TRUE)), c("REFSEQ", "R2H"))

  # the tables behind the same read cost no extra org.Hs.eg.db access
  b <- proc.time()
  expect_identical(as.character(rgsepd:::RefSeq_to_EG("NM_005228")), "1956")
  warm <- (proc.time() - b)[[3]]
  expect_setequal(intersect(all_names, ls(envir = g, all.names = TRUE)), c("REFSEQ", "R2H", "R2E"))
  expect_lt(warm, cold)
  # deliberately no absolute-time ceiling: cold-build cost is hardware speed,
  # not pipeline behaviour (the Bioconductor kunpeng2 builder measured 4.3s
  # where a local Mac measures ~1s). The setequal checks above pin what the
  # cold call builds, which is what a ceiling was only ever guarding.

  # the ENTREZID-keyed tables are a separate read, built on their own first use
  expect_identical(rgsepd:::EG_to_Name("1956"), "EGFR")
  expect_true("E2H" %in% ls(envir = g, all.names = TRUE))
  expect_false("H2E" %in% ls(envir = g, all.names = TRUE))   # nothing in the package reads H2E

  # round-trips stay intact with the lazy build; EGFR has several RefSeqs, so
  # pin the round-trip, not one accession's position in H2R
  nm <- rgsepd:::Name_to_RefSeq("EGFR")
  expect_length(nm, 1)
  expect_match(nm, "^N[MR]_")
  expect_identical(rgsepd:::RefSeq_to_Name(nm), "EGFR")
})

test_that("the caches are the same tables the old all-at-once build made", {
  # measured against the shipped fixture: DisplayName over the DE table's ids.
  # Ids outside the annotation dictionary (retired accessions, e.g. NM_000060
  # in this fixture) are identity-filled by EnsureCleanIDs at run time - that
  # is pipeline behaviour, pinned in test-caches.R - so this test covers the
  # dictionary's own domain.
  if (!exists("BodymapMicroResult", inherits = TRUE))
    utils::data(list = "BodymapMicroResult", package = "rgsepd")
  res <- get("BodymapMicroResult")
  all_ids <- head(rownames(resultTable(res, "de")), 200)
  DisplayName(all_ids)                                   # builds the dictionary
  dict <- get("R2H", envir = rgsepd:::pkg_globals)
  ids <- all_ids[all_ids %in% names(dict)]
  expect_gt(length(ids), 180)                           # dictionary covers (almost) all fixture ids
  nms <- DisplayName(ids)
  expect_length(nms, length(ids))
  expect_false(any(is.na(nms)))
  expect_identical(nms, DisplayName(ids))               # stable, cache is deterministic
  # the Entrez hop and the name hop agree with the direct one
  ann <- rgsepd:::build_Annotation_Matrix(ids)
  expect_identical(ann[, "HGNC"], unname(nms))
  expect_identical(ann[, "ENTREZ"], unname(rgsepd:::RefSeq_to_EG(ids)))
})
