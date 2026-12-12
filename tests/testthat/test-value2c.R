# 2c: Process can return the object; consumers accept it anywhere a config
# list was accepted. Default stays "config" until the deprecation flip.

FIXTURE_CSV3 <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

test_that("value='result' returns a GSEPDResult with files still present", {
  withr::local_dir(withr::local_tempdir())
  m <- read.csv(FIXTURE_CSV3, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(R <- GSEPD_Process(G, value = "result"))

  expect_s4_class(R, "GSEPDResult")
  expect_true(dir.exists("OUT"))  # write_files default untouched
  cfg <- resultConfig(R)
  expect_equal(cfg$C2T, c("adiposex4", "bloodx4"))
  # TF-4 contract: the file is the 6-sigfig rendering of the object's truth
  de_file <- read.csv("OUT/DESEQ.RES.adiposex4.bloodx4.csv",
                      row.names = 1, as.is = TRUE)
  de_obj <- resultTable(R, "de")
  expect_equal(names(de_file), names(de_obj))
  expect_equal(dim(de_file), dim(de_obj))
  num <- vapply(de_obj, is.numeric, logical(1))
  de_obj[num] <- lapply(de_obj[num], function(v) signif(v, digits = 6))
  expect_equal(de_file, de_obj, tolerance = 1e-8)
})

test_that("post-run functions accept a GSEPDResult in place of the list", {
  withr::local_dir(withr::local_tempdir())
  m <- read.csv(FIXTURE_CSV3, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(G <- GSEPD_Process(G))          # default value="config"
  R <- G$result

  genes <- head(rownames(m), 10)

  # PullDEG parity list vs object
  a <- GSEPD_PullDEG(G, 0.5)
  b <- GSEPD_PullDEG(R, 0.5)
  expect_identical(a, b)

  # display consumers
  pdf(file.path(tempdir(), "hm2c.pdf"))
  expect_no_error(GSEPD_Heatmap(R, genes = genes))
  dev.off()
  expect_no_error(suppressWarnings(GSEPD_DEGHeatmap(R)))
  expect_no_error(suppressWarnings(GSEPD_PCA_Plot(R)))
  expect_no_error(suppressWarnings(ExtractProjection(R, txids = genes[1:5])))
})

test_that("default return type is unchanged (deprecation not yet flipped)", {
  withr::local_dir(withr::local_tempdir())
  m <- read.csv(FIXTURE_CSV3, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(Out <- GSEPD_Process(G))
  expect_type(Out, "list")            # classic contract holds for now
  expect_s4_class(Out$result, "GSEPDResult")
})
