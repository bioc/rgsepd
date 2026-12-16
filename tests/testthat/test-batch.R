# TF-1: optional batch column. sampleMeta may carry a batch column; when the
# caller declares it via GSEPD_INIT(batch = "<column>"), DESeq2 gets
# design = ~ Batch + Condition instead of ~ Condition. The undeclared path
# must stay bit-identical (test-golden.R proves that on the full pipeline);
# these tests pin the new opt-in path.

# 8 samples, 2 conditions. Condition effect on genes 31:60 (true DE),
# batch effect on genes 1:30. "skew" makes batch partially (not fully)
# confounded with condition, exactly the shape where ignoring a batch
# leaks batch genes into the DE list.
mk_counts <- function(batch, seed = 7) {
  set.seed(seed)
  n <- 200
  mu <- rep(100, n)
  lambda <- outer(mu, 1, `*`)
  m <- matrix(rnbinom(n * length(batch), mu = lambda, size = 10), nrow = n)
  rownames(m) <- sprintf("g%03d", seq_len(n))
  colnames(m) <- sprintf("s%d", seq_along(batch))
  cond <- rep(c("ctrl", "trt"), each = 4)
  # batch-driven genes: shifted only in b2, no condition effect
  m[1:30, batch == "b2"] <- rnbinom(30 * sum(batch == "b2"), mu = 800, size = 10)
  # true DE genes: shifted in trt, identical in both batches
  m[31:60, cond == "trt"] <- rnbinom(30 * 4, mu = 400, size = 10)
  m
}

mk_meta <- function(kind = c("crossed", "skew", "confound")) {
  kind <- match.arg(kind)
  cond <- rep(c("ctrl", "trt"), each = 4)
  batch <- switch(kind,
    crossed  = c("b1", "b1", "b2", "b2", "b1", "b1", "b2", "b2"),
    skew     = c("b1", "b1", "b1", "b2", "b2", "b2", "b2", "b1"),
    confound = c("b1", "b1", "b1", "b1", "b2", "b2", "b2", "b2"))
  data.frame(Sample = sprintf("s%d", 1:8), Condition = cond, Batch = batch,
             stringsAsFactors = FALSE)
}

mk_g <- function(batch_col, kind = "crossed") {
  sm <- mk_meta(kind)
  # write_files = FALSE: work in INIT's private temp workspace so the tests
  # never create an OUT/ next to the testthat cwd
  G <- suppressWarnings(GSEPD_INIT(finalCounts = mk_counts(sm$Batch),
                                   sampleMeta = sm, batch = batch_col,
                                   write_files = FALSE))
  GSEPD_ChangeConditions(G, c("ctrl", "trt"))
}

test_that("undeclared batch keeps the old design exactly", {
  G <- mk_g(NULL)
  expect_null(G$batch)
  dds <- rgsepd:::GSEPD_Export_DESeq(G)
  expect_equal(deparse(design(dds)), "~Condition")
  # reference level is still Conditions[1]
  expect_identical(levels(colData(dds)$Condition)[1], G$Conditions[1])
})

test_that("declared batch column becomes ~ Batch + Condition", {
  G <- mk_g("Batch")
  expect_identical(G$batch, "Batch")
  dds <- rgsepd:::GSEPD_Export_DESeq(G)
  expect_setequal(all.vars(design(dds)), c("Batch", "Condition"))
  # batch first: DESeq2 conventions want the coefficient of interest last
  expect_equal(deparse(design(dds)[[2]]), "Batch + Condition")
  expect_true(is.factor(colData(dds)$Batch))
  expect_setequal(levels(colData(dds)$Batch), c("b1", "b2"))
  expect_identical(levels(colData(dds)$Condition)[1], G$Conditions[1])
})

test_that("declaring a column that is not in sampleMeta errors clearly", {
  sm <- mk_meta()
  expect_error(
    suppressWarnings(GSEPD_INIT(finalCounts = mk_counts(sm$Batch),
                                sampleMeta = sm, batch = "Nope")),
    "Nope"
  )
})

test_that("a fully confounded batch is refused with a clear error", {
  sm <- mk_meta("confound")
  G <- suppressWarnings(GSEPD_INIT(finalCounts = mk_counts(sm$Batch),
                                   sampleMeta = sm, batch = "Batch",
                                   write_files = FALSE))
  # refused at the moment the contrast is declared, not deep inside the run
  expect_error(GSEPD_ChangeConditions(G, c("ctrl", "trt")), "confound")
})

test_that("the export backstop refuses a batch nested by hand-editing", {
  G <- mk_g("Batch", kind = "crossed")   # legal when declared
  # user later rewrites the labels so batch nests inside condition
  G$sampleMeta$Batch <- ifelse(G$sampleMeta$Condition == "ctrl", "b1", "b2")
  expect_error(rgsepd:::GSEPD_Export_DESeq(G), "confound")
})

test_that("an undeclared Batch-named column warns in GSEPD_INIT", {
  sm <- mk_meta()
  m <- mk_counts(sm$Batch)
  expect_warning(GSEPD_INIT(finalCounts = m, sampleMeta = sm,
                            write_files = FALSE), "[Bb]atch")
  # declaring it silences the warning
  expect_silent(GSEPD_INIT(finalCounts = m, sampleMeta = sm, batch = "Batch",
                           write_files = FALSE))
})

test_that("the batched fit adds the Batch coefficient and de-biases the contrast", {
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true") ||
              identical(Sys.getenv("R_COVR"), "true"),
              "fast local mode: set NOT_CRAN=true to include the batched fit")
  Gb <- mk_g("Batch", kind = "skew")
  Gu <- mk_g(NULL,    kind = "skew")
  contrast <- c("Condition", "ctrl", "trt")

  ddsb <- suppressWarnings(DESeq(rgsepd:::GSEPD_Export_DESeq(Gb), quiet = TRUE))
  resb <- suppressWarnings(results(ddsb, contrast = contrast))
  resu <- suppressWarnings(results(
    DESeq(suppressWarnings(rgsepd:::GSEPD_Export_DESeq(Gu)), quiet = TRUE),
    contrast = contrast))

  # the model carries the batch term and the contrast still resolves
  # (name shape kept version-tolerant: DESeq2 switched to *_vs_* coefficients)
  expect_true(any(grepl("Batch.*b2", resultsNames(ddsb))))
  expect_true(any(grepl("Condition.*trt", resultsNames(ddsb))))

  batch_genes <- sprintf("g%03d", 1:30)
  de_genes    <- sprintf("g%03d", 31:60)
  lfc <- function(res, rows) mean(abs(res[rows, "log2FoldChange"]), na.rm = TRUE)

  # batch genes have no true condition effect; ignoring the skewed batch
  # inflates their contrast magnitude (GLM ~log2(625/275) vs ~0 when modeled;
  # the contrast here is ctrl-over-trt, DESeq2's numerator-first order)
  expect_lt(lfc(resb, batch_genes), 0.7)
  expect_gt(lfc(resu, batch_genes) - lfc(resb, batch_genes), 0.3)
  # true DE genes survive the batched model
  expect_gte(sum(resb[de_genes, "padj"] < 0.05 &
                 abs(resb[de_genes, "log2FoldChange"]) > 1, na.rm = TRUE), 20)
})
