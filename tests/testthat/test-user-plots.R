# User-plot mode: a GSEPDResult in hand means the caller owns the graphics
# device. The package must open no device, write no figure file, and leave the
# pipeline's own PDFs exactly as file mode produced them.

FIXTURE <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

# one real run in file mode, in its own folder, returning the config, the result
# object, and the set of PDFs the pipeline wrote
run_in_file_mode <- function(folder = "OUT") {
  m <- read.csv(FIXTURE, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(Output_Folder = folder, finalCounts = as.matrix(m), sampleMeta = sm)
  G$QUIET <- TRUE
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  suppressWarnings(G <- GSEPD_Process(G))
  list(G = G,
       res = G$result,
       pdfs = sort(list.files(folder, pattern = "\\.pdf$", recursive = TRUE)))
}

test_that("file mode keeps writing every PDF it always wrote", {
  withr::local_dir(withr::local_tempdir())
  run <- run_in_file_mode()
  expect_true(length(run$pdfs) >= 6)
  expect_true(any(grepl("GSEPD.HMA", run$pdfs)))
  expect_true(any(grepl("^HM[.]", run$pdfs)))
  expect_true(any(grepl("GSEPD.PCA", run$pdfs)))
  expect_true(any(grepl("SCA.GSEPD", run$pdfs)))
  expect_true(any(grepl("SCGO/Scatter", run$pdfs)))
  expect_true(all(file.size(file.path("OUT", run$pdfs)) > 0))
})

test_that("a GSEPDResult in hand draws on the caller's device and writes no figures", {
  withr::local_dir(withr::local_tempdir())
  run <- run_in_file_mode()
  expect_true(length(run$pdfs) >= 6) # mode check: file mode wrote the figures

  grDevices::pdf("user-device.pdf")
  on.exit(if (dev.cur() > 1L) invisible(grDevices::dev.off()), add = TRUE)

  genes <- head(rownames(resultTable(run$res, "de")), 4)
  before <- dev.cur()
  GSEPD_Heatmap(run$res, genes = genes)
  expect_identical(dev.cur(), before)          # the package opened no device
  GSEPD_PCA_Plot(run$res)
  expect_identical(dev.cur(), before)
  GSEPD_DEGHeatmap(run$res)
  expect_identical(dev.cur(), before)

  # nothing new on disk: the figures came out on our device, not as files
  expect_identical(sort(list.files("OUT", pattern = "\\.pdf$", recursive = TRUE)),
                   run$pdfs)
  expect_false(dir.exists("OUT/SCGO/new"))

  invisible(grDevices::dev.off())
  expect_true(file.size("user-device.pdf") > 0)  # the drawing went where the user asked
})

test_that("the user's own device file holds the figures they asked for", {
  withr::local_dir(withr::local_tempdir())
  run <- run_in_file_mode()

  # a user plotting on demand: they pick the device, the size, the format
  grDevices::pdf("my-plots.pdf", width = 9, height = 7)
  GSEPD_Heatmap(run$res, genes = head(rownames(resultTable(run$res, "de")), 3))
  GSEPD_PCA_Plot(run$res)
  invisible(grDevices::dev.off())
  expect_true(file.size("my-plots.pdf") > 0)

  # and PNG, because the device is theirs
  grDevices::png("my-plots-%d.png", width = 640, height = 480)
  GSEPD_PCA_Spec(run$res, resultTable(run$res, "merge")$category[1],
                 MDATA = resultTable(run$res, "merge"))
  invisible(grDevices::dev.off())
  expect_true(length(list.files(pattern = "^my-plots-[0-9]+\\.png$")) >= 1)

  # the pipeline folder is untouched by all of that
  expect_identical(sort(list.files("OUT", pattern = "\\.pdf$", recursive = TRUE)),
                   run$pdfs)
})

test_that("GSEPD_Projection_Plot draws one gene set page and guards the page number", {
  withr::local_dir(withr::local_tempdir())
  run <- run_in_file_mode()
  merge <- resultTable(run$res, "merge")
  go <- merge$category[1]
  ngenes <- length(unique(merge$REFSEQ[merge$category == go]))

  grDevices::pdf("proj.pdf")
  expect_identical(GSEPD_Projection_Plot(run$res, go, page = 1L), resultConfig(run$res))
  invisible(grDevices::dev.off())
  expect_true(file.size("proj.pdf") > 0)
  expect_identical(list.files(pattern = "\\.pdf$"), "proj.pdf") # the pipeline wrote none

  expect_error(GSEPD_Projection_Plot(run$res, go, page = ngenes %/% 2 + 1L), "pages")
  expect_error(GSEPD_Projection_Plot(run$res, "GO:00000000"), "at least 2")
})
