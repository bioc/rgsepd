# Characterization + regression tests for the identifier layer.
# These pin CURRENT miss semantics deliberately (including the string-"NA"
# quirk); Phase 1 will update them together with a unified NA policy.

# The package caches are a namespace-level singleton shared across test files,
# and EnsureCleanIDs *registers* unknown ids (by design). Use ids that no other
# test has registered, or the miss is gone. (This coupling is a TF-3 argument.)

test_that("vectorized cache lookups preserve input length (bugfix 4a44ac8)", {
  ids <- c("NM_000014", "NM_777777.5", "NM_000016")
  eg <- RefSeq_to_EG(ids)
  expect_length(eg, 3)
  expect_identical(as.character(eg[1]), as.character(RefSeq_to_EG("NM_000014")))
  expect_true(is.na(eg[2]))

  nm <- Name_to_RefSeq(c("A2M", "NOTAGENE_XYZ"))
  expect_length(nm, 2)
  expect_true(is.na(nm[2]))
})

test_that("build_Annotation_Matrix survives fully unannotated input", {
  ann <- build_Annotation_Matrix(c("NM_666660.1", "NM_666661.2"))
  expect_equal(dim(ann), c(2, 3))
  expect_equal(colnames(ann), c("REFSEQ", "HGNC", "ENTREZ"))
  expect_true(all(is.na(ann[, "HGNC"])))
  expect_true(all(is.na(ann[, "ENTREZ"])))
})

test_that("RefSeq_to_Name / DisplayName miss quirks are pinned", {
  expect_identical(RefSeq_to_Name("NM_555555.1"), "NA")   # string, not NA -- Phase 1 decision
  # DisplayName miss now answers "NA" too: the old NULL return silently
  # stripped rownames() at figure call sites (heatmap labels became 1..n).
  expect_identical(DisplayName("NM_555555.2"), "NA")
  expect_identical(DisplayName("NM_000014"), "A2M")
})

test_that("EnsureCleanIDs makes unknown ids self-resolve instead of crashing", {
  bogus <- c("NM_888888.1", "NM_888888.2")
  EnsureCleanIDs(bogus)
  expect_identical(unname(RefSeq_to_Name(bogus[1])), bogus[1])
  expect_identical(as.character(RefSeq_to_EG(bogus[2])), bogus[2])
})
