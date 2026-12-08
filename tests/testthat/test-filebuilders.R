test_that("output-file naming builders produce exact expected paths", {
  G <- list(Output_Folder = "OUT", C2T = c("adiposex4", "bloodx4"))
  expect_equal(DESEQ_RFile(G),    "OUT/DESEQ.RES.adiposex4.bloodx4.csv")
  expect_equal(DESEQ_AFile(G),    "OUT/DESEQ.RES.adiposex4.bloodx4.Annote.csv")
  expect_equal(DESEQ_AFFile(G),   "OUT/DESEQ.RES.adiposex4.bloodx4.Annote_Filter.csv")
  expect_equal(GSEPD_GOFile(G),   "OUT/GOSEQ.RES.adiposex4.bloodx4.GO.csv")
  expect_equal(GSEPD_GOUpFile(G), "OUT/GOSEQ.RES.adiposex4.bloodx4.GO-UP.csv")
  expect_equal(GSEPD_GODownFile(G), "OUT/GOSEQ.RES.adiposex4.bloodx4.GO-DOWN.csv")
  expect_equal(GSEPD_GO2File(G),  "OUT/GSEPD.RES.adiposex4.bloodx4.GO2.csv")
  expect_equal(GSEPD_MFile(G),    "OUT/GSEPD.RES.adiposex4.bloodx4.MERGE.csv")
  expect_equal(GSEPD_HMA_File(G),   "OUT/GSEPD.HMA.adiposex4.bloodx4.pdf")
  expect_equal(GSEPD_HMACSV_File(G),"OUT/GSEPD.HMA.adiposex4.bloodx4.csv")
  expect_equal(DESEQ_CountsFile(G), "OUT/DESEQ.counts.adiposex4.bloodx4.csv")
  expect_equal(GSEPD_Seg_File(G),   "OUT/GSEPD.Segregation_P.adiposex4.bloodx4.csv")
})

test_that("hash() builds an env-backed lookup with plain-list semantics", {
  h <- hash(c("a", "b", "c"), c("1", "2", "3"))
  expect_type(h, "environment")
  expect_identical(h[["b"]], "2")
  expect_null(h[["missing"]])
  expect_length(as.list(h), 3)
  expect_error(hash("a", c("1", "2")))  # keys/values length guard
  # KNOWN DEFECT (Phase 1): empty input crashes in the 1:length loop
  expect_error(hash(character(0), character(0)), "subassignment")
})
