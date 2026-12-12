# A run whose gene list yields no enriched GO category used to die inside
# MergeResultsTables ("cannot open the connection" on the .Segregation_P file
# that GOCAT never wrote). The pipeline now reports it and keeps the DE tables.

FIXTURE_CSV <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)

tiny_config <- function(rows, tag) {
  m <- read.csv(FIXTURE_CSV, row.names = 1, check.names = FALSE)
  m <- round(as.matrix(m[seq_len(rows), ]))
  cols <- colnames(m)
  sm <- data.frame(Sample = cols,
                   Condition = sub("\\.[0-9]+$", "", cols),
                   SHORTNAME = sub("\\.[0-9]+$", "", cols),
                   stringsAsFactors = FALSE)
  set.seed(42)
  G <- GSEPD_INIT(Output_Folder = file.path(tempdir(), paste0("nogo-", tag)),
                  finalCounts = m, sampleMeta = sm)
  G$QUIET <- TRUE
  GSEPD_ChangeConditions(G, c("adipose", "blood"))
}

test_that("MergeResultsTables skips the HMA when no projections were made", {
  withr::local_dir(withr::local_tempdir())
  G <- tiny_config(120, "unit")
  dir.create(G$Output_Folder, recursive = TRUE, showWarnings = FALSE)
  G$mem$go <- data.frame(category = "GO:0000001",
                         over_represented_pvalue = 0.5,
                         over_represented_padj = 0.9,
                         stringsAsFactors = FALSE)

  expect_warning(M <- MergeResultsTables(G), "No enriched GO category")
  expect_false(file.exists(GSEPD_HMACSV_File(M)))   # nothing half-written
})

test_that("a zero-enrichment run completes with its DE tables", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true")
  withr::local_dir(withr::local_tempdir())
  G <- tiny_config(120, "run")

  res <- suppressWarnings(GSEPD_Process(G, value = "result"))
  expect_s4_class(res, "GSEPDResult")
  expect_true(all(c("de", "go", "merge") %in% names(resultTables(res))))
  expect_false("hma" %in% names(resultTables(res)))
  expect_equal(nrow(resultTable(res, "de")), nrow(resultTable(res, "counts")))
})
