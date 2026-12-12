# The shipped example datasets are tested artifacts, not hand-made ones:
# BodymapMicro / BodymapMicroMeta are the golden test fixture, and
# BodymapMicroResult is a completed run of it. The manual examples show real
# numbers from that object, so this pins the data against the goldens and
# against machine-specific paths baked into it at build time.

FIXTURE_CSV <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)
GOLDEN_DIR  <- normalizePath(test_path("golden"), mustWork = TRUE)

get_shipped <- function(name) {
  if (!exists(name, inherits = TRUE)) {
    utils::data(list = name, package = "rgsepd")
  }
  get(name)
}

test_that("BodymapMicro is the golden test fixture", {
  micro <- as.matrix(get_shipped("BodymapMicro"))
  fixture <- as.matrix(read.csv(FIXTURE_CSV, row.names = 1, check.names = FALSE))
  expect_identical(dim(micro), dim(fixture))
  expect_identical(dimnames(micro), dimnames(fixture))
  expect_identical(micro, fixture)

  meta <- get_shipped("BodymapMicroMeta")
  expect_identical(meta$Sample, colnames(micro))
  expect_setequal(unique(meta$Condition), c("adipose", "blood"))
  counts <- table(meta$Condition)
  expect_equal(names(counts), c("adipose", "blood"))
  expect_equal(as.integer(counts), c(4L, 4L))
})

test_that("BodymapMicroResult reproduces the golden run", {
  res <- get_shipped("BodymapMicroResult")
  expect_s4_class(res, "GSEPDResult")

  # same fixture, same design, same seed (see golden/MANIFEST.txt):
  # the shipped object holds the full-precision run, the goldens are its
  # significant-digit rendering, so the comparison is exact after rounding
  # with the same digit map the writers use (csvSigfig).
  pairs <- list(de = "DESEQ.RES.csv", go = "GOSEQ.GO.csv",
               merge = "MERGE.csv", alpha = "Alpha.csv",
               seg = "Segregation_P.csv")
  cf <- resultConfig(res)
  expect_equal(cf$CSV_SIGFIG, 6)
  for (key in names(pairs)) {
    gold <- read.csv(file.path(GOLDEN_DIR, pairs[[key]]), as.is = TRUE)
    # the writers emit the row-names column as an unnamed leading field, which
    # read.csv names "X"; that column IS the table's row names
    expect_identical(rownames(resultTable(res, key)), as.character(gold$X),
                     info = key)
    gold <- gold[, setdiff(names(gold), "X"), drop = FALSE]
    ship <- resultTable(res, key)
    expect_identical(colnames(ship), names(gold), info = key)
    digits <- csvSigfig(cf, key)
    num <- names(gold)[vapply(names(gold), function(n) is.numeric(ship[[n]]),
                                                      logical(1))]
    for (n in num) {
      expect_equal(signif(ship[[n]], digits), gold[[n]],
                   tolerance = 1e-9, info = paste(key, n, digits))
    }
  }
})

test_that("BodymapMicroResult carries no build-machine paths", {
  cf <- resultConfig(get_shipped("BodymapMicroResult"))
  expect_false(grepl("^/", cf$Output_Folder))
  expect_false(grepl("^/", cf$Output_SCGO))
  expect_equal(normalizePath(cf$Output_Folder, mustWork = FALSE), "OUT")
  home <- normalizePath("~", mustWork = FALSE)
  expect_false(grepl(home, cf$Output_Folder, fixed = TRUE))
})

test_that("the function value in the shipped config works in a fresh session", {
  # G$COLORFUNCTION is a colorRampPalette closure (it carries its own ramp data),
  # and it is serialized into the .rda: examples call it, so pin that it loads
  # and reproduces the documented scale (first and last color doubled).
  cf <- resultConfig(get_shipped("BodymapMicroResult"))
  fns <- names(cf)[vapply(cf, is.function, logical(1))]
  expect_identical(fns, "COLORFUNCTION")
  expect_identical(names(formals(cf$COLORFUNCTION)), "n")
  expect_identical(length(cf$COLORFUNCTION(100)), 100L)
  expect_equal(cf$COLORFUNCTION(5),
    grDevices::colorRampPalette(c("green", "green", "black", "red", "red"))(5))
})

test_that("the shipped object answers the accessor set without files", {
  res <- get_shipped("BodymapMicroResult")
  deg <- GSEPD_PullDEG(resultConfig(res), PTHRESH = 0.05)
  expect_gt(length(deg), 0)
  expect_true(all(deg %in% rownames(resultTable(res, "de"))))
  expect_gt(nrow(resultTable(res, "merge")), 0)
  expect_named(resultTables(res)[c("alpha", "beta", "seg")], c("alpha", "beta", "seg"))
})
