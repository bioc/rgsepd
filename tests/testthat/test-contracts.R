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
  expect_equal(G$Output_Folder, normalizePath("OUT", winslash = "/"))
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

test_that("GSEPD_INIT accepts a DESeqDataSet (colData accessor path)", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  cnt <- as.matrix(d$m)[, 1:6]
  sm6 <- d$sm[1:6, ]
  sm6$Condition <- factor(sm6$Condition)  # pre-factor: no conversion warnings
  dds <- DESeq2::DESeqDataSetFromMatrix(cnt, sm6, ~ Condition)
  G <- GSEPD_INIT(DESeqDataSet = dds)
  expect_equal(ncol(G$finalCounts), 6)
  expect_true(all(c("Sample", "Condition") %in% names(G$sampleMeta)))
})

test_that("GSEPD_ChangeConditions validates and labels counts", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  # Phase 1 fix: validation is real now (was silently accepting both cases)
  expect_error(GSEPD_ChangeConditions(G, "adipose"), "two distinct conditions")
  expect_error(GSEPD_ChangeConditions(G, c("adipose", "adipose")), "two distinct conditions")
  expect_error(GSEPD_ChangeConditions(G, c("adipose", "liver")), "no samples of type")
  G <- GSEPD_ChangeConditions(G, c("blood", "adipose"))
  expect_equal(G$Conditions, c("blood", "adipose"))       # argument order kept
  expect_equal(G$C2T, c("bloodx4", "adiposex4"))          # Nx label form, same order
  # the contrast numerator is the first condition: log2FC = blood / adipose
  G2 <- GSEPD_ChangeConditions(GSEPD_INIT(finalCounts = as.matrix(d$m),
                                          sampleMeta = d$sm),
                               c("adipose", "blood"))
  expect_equal(G2$Conditions, c("adipose", "blood"))
  expect_equal(G2$C2T, c("adiposex4", "bloodx4"))
})

test_that("projection alpha axis labels read low to high (Group 1 first)", {
  # alpha is anchored at the Group 1 mean (0) and grows toward Group 2 (1);
  # the SCA axis label must read in the same order (regression: it was
  # written Group 2 first, appearing reversed against the plotted points)
  expect_identical(rgsepd:::.alphaAxisLabel("NLK", "plasma membrane", "wt"),
                   "NLK - plasma membrane - wt")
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
  expect_equal(G$Output_Folder, normalizePath("OUT2", winslash = "/"))
  expect_equal(G$Output_SCGO, file.path(normalizePath("OUT2", winslash = "/"), "SCGO"))
  expect_true(dir.exists("OUT2/SCGO"))
})

test_that("GSEPD_PullDEG fails informatively before any run", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  G <- GSEPD_INIT(finalCounts = as.matrix(d$m), sampleMeta = d$sm)
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  expect_error(GSEPD_PullDEG(G, 0.05), "Failure accessing")
})

test_that("Output_Folder input is canonicalized, not assumed slash-clean", {
  withr::local_dir(withr::local_tempdir())
  d <- setup_micro()
  # redundant relative segments must land on the same canonical folder
  G1 <- GSEPD_INIT(Output_Folder = "./sub/OUT", finalCounts = as.matrix(d$m),
                   sampleMeta = d$sm)
  expect_equal(basename(G1$Output_Folder), "OUT")
  expect_false(grepl("//|\\\\", G1$Output_Folder))  # no doubled separators
  # and a second INIT on the same path stays canonical + writable
  G2 <- GSEPD_INIT(Output_Folder = G1$Output_Folder, finalCounts = as.matrix(d$m),
                   sampleMeta = d$sm)
  expect_equal(G2$Output_Folder, G1$Output_Folder)
  expect_true(dir.exists(G2$Output_SCGO))
})
