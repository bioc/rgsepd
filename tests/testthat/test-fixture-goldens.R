# Golden tests for the three shipped species fixtures: the full import path
# (GSEPD_INIT(se=, idmap=, gene2cat=) -> Process) must reproduce the frozen
# GO tables and top-DE summaries in tests/testthat/golden/Fixture*.csv.
# Runtime ~2-3 min for all three; gated like test-golden.R.

GOLDEN_DIR <- normalizePath(test_path("golden"), mustWork = TRUE)

fixture_se <- function(fx, chr) {
  gr <- GenomicRanges::GRanges(
    seqnames = rep(chr, nrow(fx$counts)),
    ranges = IRanges::IRanges(seq_len(nrow(fx$counts)), width = 1L),
    exonic_length = fx$lengths[rownames(fx$counts)])
  SummarizedExperiment::SummarizedExperiment(
    fx$counts,
    colData = S4Vectors::DataFrame(Sample = fx$meta$Sample,
                                   Condition = fx$meta$Condition,
                                   row.names = fx$meta$Sample),
    rowRanges = gr)
}

run_fixture <- function(name, conds, chr) {
  data(list = name, package = "rgsepd")
  fx <- get(name)
  G <- GSEPD_INIT(se = fixture_se(fx, chr), idmap = fx$idmap,
                  gene2cat = fx$gene2cat, write_files = FALSE)
  G <- GSEPD_ChangeOutput(G, tempfile())
  G <- suppressWarnings(GSEPD_ChangeConditions(G, conds))
  G$QUIET <- TRUE
  set.seed(42)
  G <- suppressWarnings(suppressMessages(GSEPD_Process(G)))
  G
}

check_fixture_golden <- function(tag, G, conds) {
  go <- resultTable(G$result, "go")
  gold_go <- read.csv(file.path(GOLDEN_DIR, paste0("Fixture", tag, "_go.csv")),
                      as.is = TRUE)
  expect_equal(nrow(go), nrow(gold_go), info = tag)
  expect_equal(go$category, gold_go$category, info = tag)
  expect_equal(go$over_represented_padj, gold_go$over_represented_padj,
               tolerance = 1e-4, info = tag)
  expect_equal(go$numDEInCat, gold_go$numDEInCat, info = tag)

  de <- resultTable(G$result, "de")
  gold_de <- read.csv(file.path(GOLDEN_DIR, paste0("Fixture", tag, "_desum.csv")),
                      as.is = TRUE)
  o <- order(de$padj)[1:25]
  expect_equal(as.character(de$id[o]), gold_de$id, info = tag)
  expect_equal(de$padj[o], gold_de$padj, tolerance = 1e-4, info = tag)
}

test_that("FlyFixture golden: import path reproduces 3 enriched rows", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true to include the golden")
  withr::local_dir(withr::local_tempdir())
  G <- run_fixture("FlyFixture", c("treated", "untreated"), "chrF")
  check_fixture_golden("Fly", G, c("treated", "untreated"))
})

test_that("MouseFixture golden: import path reproduces 5 enriched rows", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true to include the golden")
  withr::local_dir(withr::local_tempdir())
  G <- run_fixture("MouseFixture", c("NLK", "wt"), "chrMm")
  check_fixture_golden("Mouse", G, c("NLK", "wt"))
})

test_that("ZebrafishFixture golden: import path reproduces 3 enriched rows", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true to include the golden")
  withr::local_dir(withr::local_tempdir())
  G <- run_fixture("ZebrafishFixture", c("Tnni3kOE", "WT"), "chrZ")
  check_fixture_golden("Zebrafish", G, c("Tnni3kOE", "WT"))
})
