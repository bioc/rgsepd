# GSEPD_INIT / API contract tests.
# All runs happen inside a temp dir because GSEPD_INIT creates Output_Folder
# relative to the working directory (legacy behavior tracked by TF-3).

# resolved at source time (before any local_dir chdir inside tests)
FIXTURE_CSV <- normalizePath(test_path("bodymap_small.csv"), mustWork = TRUE)
GOLDEN_DIR  <- normalizePath(test_path("golden"), mustWork = TRUE)

setup_micro <- function() {
  m <- read.csv(FIXTURE_CSV, row.names = 1, check.names = FALSE)
  sm <- data.frame(Sample = colnames(m),
                   Condition = sub("\\.[0-9]+$", "", colnames(m)),
                   stringsAsFactors = FALSE)
  list(m = m, sm = sm)
}

test_that("GSEPD_INIT enforces its input contract", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  expect_error(GSEPD_INIT(), "not enough data")
  expect_error(GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm,
                          DESeqDataSet = matrix(1)), "too much data")
})

test_that("GSEPD_INIT config defaults are the documented ones", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  expect_equal(G$Output_Folder, "OUT")
  expect_true(dir.exists(G$Output_Folder))
  expect_true(dir.exists(G$Output_SCGO))
  expect_equal(G$MinGenesInSet, 2)
  expect_equal(G$MaxGenesInSet, 30)
  expect_equal(G$LIMIT$baseMean, 20)
  expect_equal(G$LIMIT$LFC, 1)
  expect_equal(G$LIMIT$PADJ, 0.050)
  expect_equal(G$LIMIT$GO_PVAL, 0.050)
  expect_equal(G$LIMIT$Seg_P, 0.050)
  expect_true(G$LIMIT$HARD)
  expect_equal(G$LIMIT$goseq_padj_method, "BH")
  expect_equal(G$MAX_GOs_for_Heatmap, 40)
  expect_equal(G$MAX_Genes_for_Heatmap, 50)
  expect_equal(G$C2T_Delimiter, "x")
  # human assumptions tracked by TF-2; pinned so a refactor notices the change
  expect_equal(G$GOSEQ$genome, "hg19")
  expect_equal(G$GOSEQ$system, "knownGene")
  expect_equal(G$GeneIDSystem, list(Transcript = "REFSEQ", GeneID = "ENTREZ",
                                    GeneName = "HGNC"))
  # zero-count rows get dropped at init
  expect_true(all(rowSums(G$finalCounts) > 0))
})

test_that("GSEPD_ChangeConditions validates and labels counts", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  # SPEC (intended behavior): enable when Phase 1 fixes validation
  skip("known defect: ChangeConditions accepts a single condition and unknown condition names")
  expect_error(GSEPD_ChangeConditions(G, "adipose"), "two conditions")
  expect_error(GSEPD_ChangeConditions(G, c("adipose", "liver")), "no samples of type")
})

test_that("CHARACTERIZATION: ChangeConditions currently under-validates", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  # one condition silently yields a single-label C2T instead of erroring:
  G1 <- GSEPD_ChangeConditions(G, "adipose")
  expect_equal(G1$C2T, "adiposex4")
  # an unknown second condition is silently ignored (never appears in C2T):
  G2 <- GSEPD_ChangeConditions(G, c("adipose", "liver"))
  expect_equal(G2$C2T, "adiposex4")
  # happy path:
  G3 <- GSEPD_ChangeConditions(G, c("blood", "adipose"))
  expect_equal(G3$Conditions, c("adipose", "blood"))
  expect_equal(G3$C2T, c("adiposex4", "bloodx4"))
})

test_that("GSEPD_Process requires conditions first", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  expect_error(GSEPD_Process(G), "Must specify conditions")
})

test_that("GSEPD_ChangeOutput relocates folders", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  expect_error(GSEPD_ChangeOutput(G, c("a", "b")), "one output folder")
  G <- GSEPD_ChangeOutput(G, "OUT2")
  expect_equal(G$Output_Folder, "OUT2")
  expect_equal(G$Output_SCGO, "OUT2/SCGO")
  expect_true(dir.exists("OUT2/SCGO"))
})

test_that("GSEPD_PullDEG fails informatively before any run", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  expect_error(GSEPD_PullDEG(G, 0.05), "Failure accessing")
})
