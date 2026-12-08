# Smoke coverage for the display entries on the compatibility spine.
# GSEPD_Heatmap and GSEPD_Pairs_Plot are NOT part of the GSEPD_Process
# chain, so the golden test never touches them; without this file they
# sit at 0% executed while being public API (TF-3 must preserve them).

FIXTURE_CSV <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

test_that("spine display functions render against a completed run", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true")
  withr::local_dir(withr::local_tempdir())

  m <- read.csv(FIXTURE_CSV, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(G <- GSEPD_Process(G))

  genes <- head(rownames(m), 12)

  # GSEPD_Heatmap draws onto the active device
  hm <- file.path(tempdir(), "hm.pdf")
  grDevices::pdf(hm)
  expect_no_error(GSEPD_Heatmap(G, genes = genes))
  grDevices::dev.off()
  expect_gt(file.size(hm), 1000)

  # unknown-gene message path (keep >=2 valid: single valid gene hits KNOWN
  # DEFECT — fc<-normCounts[genes,samples] drops to a vector, then
  # fc[genes,] errors "incorrect number of dimensions"; Phase 1 fix = drop=FALSE)
  expect_message(GSEPD_Heatmap(G, genes = c(genes[1:2], "NM_000000.9")),
                 "not found in count data")
  expect_error(GSEPD_Heatmap(G, genes = c(genes[1], "NM_000000.9")),
               "incorrect number of dimensions")

  # GSEPD_Pairs_Plot writes its own PDF into Output_SCGO
  GSEPD_Pairs_Plot(G, txIDs = genes[1:4], GO_Term = "GO:1234567",
                   GO_P = 0.01, Seg_P = 0.02)
  expect_true(file.exists(file.path(G$Output_SCGO,
                 paste0("Pairs.", G$C2T[1], ".", G$C2T[2], ".GO1234567.pdf"))))
})
