# TF-3: the GSEPDResult object must be a faithful mirror of the file set.

run_to_result <- function() {
  # assumes cwd is a private temp dir; returns list(G, result)
  m <- read.csv(FIXTURE_CSV2, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(G <- GSEPD_Process(G))
  list(G = G, result = GSEPD_Result(G))
}

FIXTURE_CSV2 <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

test_that("GSEPD_Result collects every CSV table of a completed run", {
  withr::local_dir(withr::local_tempdir())
  r <- run_to_result()
  res <- r$result
  expect_s4_class(res, "GSEPDResult")
  files <- GSEPD_ResultFiles(r$G)
  expect_setequal(names(resultTables(res)), names(files))
  de <- resultTable(res, "de")
  expect_true(all(c("id", "log2FoldChange", "padj", "baseMean") %in% names(de)))
  expect_gt(nrow(de), 100)
  expect_named(resultVersions(res),
               c("rgsepd", "DESeq2", "goseq", "org.Hs.eg.db", "GO.db", "R"))
  expect_output(show(res), "GSEPDResult")
})

test_that("exportGSEPD reproduces the CSV set from the object alone", {
  # TF-4 contract: files are the ROUNDED rendering of the object
  # (CSV_SIGFIG stats, 3 for the GO2 cross product), the object is full precision.
  render <- function(df, sf) {
    num <- vapply(df, is.numeric, logical(1))
    df[num] <- lapply(df[num], function(v) signif(v, digits = sf))
    df
  }
  withr::local_dir(withr::local_tempdir())
  r <- run_to_result()
  out2 <- file.path(tempdir(), "OUTX")
  exportGSEPD(r$result, out2)
  files1 <- GSEPD_ResultFiles(r$G)
  files2 <- GSEPD_ResultFiles(r$G, folder = out2)
  for (nm in names(files1)) {
    a <- suppressWarnings(read.csv(files1[[nm]], check.names = FALSE))
    b <- suppressWarnings(read.csv(files2[[nm]], check.names = FALSE))
    expect_equal(names(a), names(b), info = nm)         # headers incl custom ones
    expect_equal(dim(a), dim(b), info = nm)
    sf <- if (nm %in% c("go2", "alpha", "beta", "hmg1", "hmg2")) 3L else r$G$CSV_SIGFIG
    expect_equal(a, render(b, sf), tolerance = 1e-8, info = nm)  # same rendering, both sides
  }
})

test_that("post-run accessors answer from the object with no files in place", {
  # the shipped BodymapMicroResult pattern: examples hand the object to
  # display/pull functions in a folder that never saw the run.
  withr::local_dir(withr::local_tempdir())
  r <- run_to_result()
  G2 <- GSEPD_ChangeOutput(resultConfig(r$result), withr::local_tempdir())
  deg <- GSEPD_PullDEG(G2, PTHRESH = 0.025)
  expect_gt(length(deg), 0)
  expect_identical(deg, GSEPD_PullDEG(r$G, PTHRESH = 0.025))
  expect_false(any(grepl("DESEQ.RES", list.files(G2$Output_Folder), fixed = TRUE)))
})

test_that("saveGSEPD/loadGSEPD round-trips the object", {
  withr::local_dir(withr::local_tempdir())
  r <- run_to_result()
  f <- file.path(tempdir(), "result.rds")
  saveGSEPD(r$result, f)
  back <- loadGSEPD(f)
  expect_identical(resultTables(back), resultTables(r$result))
  saveRDS(list(1), "plain.rds")
  expect_error(loadGSEPD("plain.rds"), "not a GSEPDResult")
})

test_that("GSEPD_Result demands a set-up run", {
  withr::local_dir(withr::local_tempdir())
  m <- read.csv(FIXTURE_CSV2, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  expect_error(GSEPD_Result(G), "ChangeConditions")  # no conditions yet
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  expect_error(GSEPD_Result(G), "GSEPD_Process")   # C2T set but no run yet
})

test_that("write_files=FALSE hides all output and yields the same results", {
  withr::local_dir(withr::local_tempdir())
  m <- read.csv(FIXTURE_CSV2, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)

  set.seed(42)
  Ga <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  Ga$QUIET <- TRUE
  Ga <- GSEPD_ChangeConditions(Ga, c("adipose", "blood"))
  suppressWarnings(Ga <- GSEPD_Process(Ga))
  expect_true(dir.exists("OUT"))
  wdA <- normalizePath("OUT")             # remember before changing dirs

  setwd(withr::local_tempdir())
  set.seed(42)
  Gb <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm,
                   write_files = FALSE)
  Gb$QUIET <- TRUE
  Gb <- GSEPD_ChangeConditions(Gb, c("adipose", "blood"))
  suppressWarnings(Gb <- GSEPD_Process(Gb))
  expect_false(dir.exists("OUT"))          # nothing in the user's folder
  expect_false(dir.exists("OUT2"))
  expect_equal(list.files(), character(0)) # truly nothing, even later

  expect_setequal(names(resultTables(Gb$result)), names(resultTables(Ga$result)))
  expect_equal(resultTables(Gb$result), resultTables(Ga$result),
               tolerance = 1e-8)

  # the object alone can still produce the classic folder on demand
  exportGSEPD(Gb$result, "PICKED")
  fa <- GSEPD_ResultFiles(Ga, folder = wdA)
  fb <- GSEPD_ResultFiles(Gb, folder = "PICKED")
  for (nm in names(fa)) {
    # names differ only by folder; contents must match
    expect_equal(read.csv(fb[[nm]], check.names = FALSE, row.names = 1),
                 read.csv(fa[[nm]], check.names = FALSE, row.names = 1),
                 tolerance = 1e-8, info = nm)
  }
})
