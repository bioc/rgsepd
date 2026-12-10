# TF-4: CSV files are rounded renderings; G$mem and the GSEPDResult object
# keep full precision; intermediate stages consume memory, not parsed files.

FIXTURE_CSV3 <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

run_round <- function(sigfig, ...) {
  m <- read.csv(FIXTURE_CSV3, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm,
                  CSV_SIGFIG = sigfig, ...)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(G <- GSEPD_Process(G))
  G
}

# count significant digits in the numeric tokens of a CSV file
maxSig <- function(file) {
  ln <- readLines(file)
  toks <- unlist(strsplit(paste(ln, collapse = ","), ",", fixed = TRUE))
  toks <- unique(toks[nzchar(toks) & !is.na(suppressWarnings(as.numeric(toks)))])
  toks <- gsub("[eE][-+]?[0-9]+$", "", toks)          # drop exponent part
  strip <- gsub("[.]", "", toks)                       # no dot
  strip <- sub("^-?0*", "", strip)                     # sign + leading zeros (after dot removal)
  strip <- strip[grepl("[1-9]", strip)]
  if (length(strip) == 0) return(0L)
  max(nchar(sub("0+$", "", strip)))
}

test_that("CSV rendering is 6 sigfigs; memory and object are not rounded", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "full-pipeline rounding check; golden-class runtime")
  withr::local_dir(withr::local_tempdir())
  G <- run_round(6)
  files <- GSEPD_ResultFiles(G)

  # rendered stats tables carry at most 6 significant digits
  for (nm in c("de", "counts", "go", "go_up", "go_down", "merge", "hma", "seg")) {
    expect_lte(maxSig(files[[nm]]), 6L)   # info dropped: expect_lte has no info=
  }
  # GO2 cross product stays coarse (3) by design; Alpha is the 2014 convention (3)
  expect_lte(max(maxSig(files[["go2"]])), 3L)
  expect_lte(max(maxSig(files[["alpha"]])), 3L)

  # full precision survives: file is rounded, memory is not
  f <- suppressWarnings(read.csv(files[["de"]], check.names = FALSE))
  expect_equal(f$baseMean[1], signif(G$mem[["de"]]$baseMean[1], 6))
  expect_false(identical(f$padj, G$mem[["de"]]$padj))

  # the object collected from memory is bit-identical to memory
  expect_identical(resultTables(G$result)[["de"]], G$mem[["de"]])

  # memory copy of the Annote table mimics a read of its file exactly:
  # mangled header ((X/Y) -> X.Y.), dims, types -- and values as the
  # 6-sigfig RENDERING of the full-precision memory (file = presentation)
  a <- suppressWarnings(read.csv(files[["annote"]], as.is = TRUE, check.names = TRUE))
  expect_equal(names(a), names(G$mem[["annote"]]))
  expect_equal(dim(a), dim(G$mem[["annote"]]))
  expect_equal(a$LOG2.X.Y., signif(G$mem[["annote"]]$LOG2.X.Y., 6), tolerance = 1e-6)
  # the object restores the verbatim custom header for export fidelity
  expect_true("(X/Y)" %in% names(de <- resultTable(G$result, "annote")))
})

test_that("CSV_SIGFIG=NULL reproduces the legacy full-precision file set", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "full-pipeline rounding check; golden-class runtime")
  wa <- file.path(withr::local_tempdir(), "legacy")
  dir.create(wa)
  withr::local_dir(wa)
  G <- run_round(NULL)
  files <- GSEPD_ResultFiles(G)
  # legacy precision: tokens with far more than 6 significant digits present
  expect_gt(max(maxSig(files[["de"]])), 10L)
  # statistics identical to the rounded run's full-precision memory
  wb <- file.path(withr::local_tempdir(), "rounded")
  dir.create(wb)
  withr::local_dir(wb)
  G2 <- run_round(6)
  expect_equal(G$mem[["de"]], G2$mem[["de"]], tolerance = 1e-8)
  expect_equal(G$mem[["merge"]], G2$mem[["merge"]], tolerance = 1e-8)
  # and the rounded file is exactly the rendering of that truth
  f6 <- suppressWarnings(read.csv(GSEPD_ResultFiles(G2)[["de"]], check.names = FALSE))
  expect_equal(f6$padj, signif(G$mem[["de"]]$padj, 6))
})

test_that("exportGSEPD(sigfig=NULL) emits full precision on demand", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "full-pipeline rounding check; golden-class runtime")
  withr::local_dir(withr::local_tempdir())
  G <- run_round(6)
  out <- file.path(tempdir(), "FULL")
  exportGSEPD(G$result, out, sigfig = NULL)
  expect_gt(max(maxSig(file.path(out, basename(GSEPD_ResultFiles(G)[["de"]])))), 10L)
  # default export honors the config's 6
  out2 <- file.path(tempdir(), "SIX")
  exportGSEPD(G$result, out2)
  expect_lte(max(maxSig(file.path(out2, basename(GSEPD_ResultFiles(G)[["de"]])))), 6L)
})
