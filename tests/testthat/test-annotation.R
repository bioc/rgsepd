test_that("bundled micro fixture parses and annotates", {
  m <- read.csv("bodymap_small.csv", row.names = 1, check.names = FALSE)
  expect_equal(nrow(m), 300)
  expect_equal(ncol(m), 8)
  expect_true(all(rownames(m) == make.names(rownames(m), unique = TRUE)))
  expect_true(all(m >= 0))

  ann <- build_Annotation_Matrix(rownames(m)[1:50])
  expect_equal(colnames(ann), c("REFSEQ", "HGNC", "ENTREZ"))
  expect_equal(nrow(ann), 50)
  # annotation drift is possible across org.Hs.eg.db versions, so allow
  # a small tolerance but require the great majority to annotate
  expect_gte(sum(!is.na(ann[, "HGNC"])), 40)
  expect_identical(unname(ann[1, "REFSEQ"]), "NM_000014")
  expect_identical(unname(ann[1, "HGNC"]), "A2M")
})
