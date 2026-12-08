test_that("gene name caches build lazily and map consistently", {
  # single lookups through the lazy caches
  expect_identical(RefSeq_to_Name("NM_000014"), "A2M")
  expect_identical(DisplayName("NM_000014"), "A2M")

  eg <- RefSeq_to_EG("NM_000014")
  expect_type(as.character(eg), "character")
  expect_identical(EG_to_Name(eg), "A2M")

  # round-trip like the old hand-written checks in namechange.R
  nm <- Name_to_RefSeq("A2M")
  expect_true(length(nm) >= 1)
  expect_identical(EG_to_Name(RefSeq_to_EG(nm[1])), "A2M")

  # vectorized paths
  v <- RefSeq_to_Name(c("NM_000014", "NM_000016"))
  expect_length(v, 2)
})

test_that("EnsureCleanIDs fills gaps instead of crashing", {
  bogus <- "NM_999999.9"
  EnsureCleanIDs(bogus)
  expect_identical(RefSeq_to_Name(bogus), bogus)
  expect_identical(RefSeq_to_EG(bogus), bogus)
})
