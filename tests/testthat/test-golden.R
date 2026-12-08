# Golden pipeline test: the full GSEPD_INIT -> ChangeConditions -> Process
# flow on the bundled micro fixture, compared against numeric goldens in
# tests/testthat/golden/ (see MANIFEST.txt for generating versions).
# Runtime ~20s; output was verified deterministic across RNG seeds (permutation
# tests converge), but the seed is still pinned for reproducibility.

# resolved at source time (before any local_dir chdir inside tests)
FIXTURE_CSV <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)
GOLDEN_DIR  <- normalizePath(test_path("golden"), mustWork = TRUE)

test_that("full pipeline reproduces golden outputs", {
  # run under R CMD check (NOT_CRAN=true) AND under covr (R_COVR=true;
  # covr does NOT set NOT_CRAN, so plain skip_on_cran() would blindfold coverage)
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true to include the golden")
  withr::local_dir(withr::local_tempdir())

  m <- read.csv(FIXTURE_CSV, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  set.seed(42)
  suppressWarnings(G <- GSEPD_Process(G))

  pairs <- list(
    DESEQ.RES.csv      = "DESEQ.RES.adiposex4.bloodx4.csv",
    GOSEQ.GO.csv       = "GOSEQ.RES.adiposex4.bloodx4.GO.csv",
    Segregation_P.csv  = "GSEPD.Segregation_P.adiposex4.bloodx4.csv",
    Alpha.csv          = "GSEPD.Alpha.adiposex4.bloodx4.csv",
    MERGE.csv          = "GSEPD.RES.adiposex4.bloodx4.MERGE.csv"
  )
  for (gname in names(pairs)) {
    gold <- read.csv(file.path(GOLDEN_DIR, gname), as.is = TRUE)
    run  <- read.csv(file.path("OUT", pairs[[gname]]), as.is = TRUE)
    expect_equal(dim(run), dim(gold), info = gname)
    expect_equal(run, gold, tolerance = 1e-6, info = gname)
  }

  # the complete output-file inventory (row-count digits in HM*.pdf names
  # normalized away) -- this is also the contract exportGSEPD() must satisfy (TF-3)
  normalize <- function(x) gsub("\\.[0-9]+\\.pdf$", ".N.pdf", x)
  observed <- normalize(list.files("OUT", recursive = TRUE))
  expected <- normalize(c(
    "DESEQ.Volcano.adiposex4.bloodx4.png",
    "DESEQ.counts.adiposex4.bloodx4.csv",
    "DESEQ.RES.adiposex4.bloodx4.csv",
    "DESEQ.RES.adiposex4.bloodx4.Annote.csv",
    "DESEQ.RES.adiposex4.bloodx4.Annote_Filter.csv",
    "GOSEQ.PWF.adiposex4.bloodx4.pdf",
    "GOSEQ.RES.adiposex4.bloodx4.GO.csv",
    "GOSEQ.RES.adiposex4.bloodx4.GO-UP.csv",
    "GOSEQ.RES.adiposex4.bloodx4.GO-DOWN.csv",
    "GSEPD.RES.adiposex4.bloodx4.GO2.csv",
    "GSEPD.RES.adiposex4.bloodx4.MERGE.csv",
    "GSEPD.Alpha.adiposex4.bloodx4.csv",
    "GSEPD.Beta.adiposex4.bloodx4.csv",
    "GSEPD.HMG1.adiposex4.bloodx4.csv",
    "GSEPD.HMG2.adiposex4.bloodx4.csv",
    "GSEPD.Segregation_P.adiposex4.bloodx4.csv",
    "GSEPD.HMA.adiposex4.bloodx4.csv",
    "GSEPD.HMA.adiposex4.bloodx4.pdf",
    "GSEPD.HMG.adiposex4.bloodx4.pdf",
    "GSEPD.PCA_AG.adiposex4.bloodx4.pdf",
    "GSEPD.PCA_DEG.adiposex4.bloodx4.pdf",
    "HM-.adiposex4.bloodx4.139.pdf",
    "HM.adiposex4.bloodx4.139.pdf",
    "HMS-.adiposex4.bloodx4.139.pdf",
    "HMS.adiposex4.bloodx4.139.pdf",
    "SCA.GSEPD.adiposex4.bloodx4.pdf",
    "SCGO/GSEPD.adiposex4.bloodx4.GO0009607.pdf",
    "SCGO/GSEPD.adiposex4.bloodx4.GO0043207.pdf",
    "SCGO/GSEPD.adiposex4.bloodx4.GO0051707.pdf",
    "SCGO/Scatter.adiposex4.bloodx4.GO0009607.pdf",
    "SCGO/Scatter.adiposex4.bloodx4.GO0043207.pdf",
    "SCGO/Scatter.adiposex4.bloodx4.GO0051707.pdf"
  ))
  expect_setequal(observed, expected)
})
