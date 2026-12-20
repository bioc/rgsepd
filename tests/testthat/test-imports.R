# TF-2: importer seams on GSEPD_INIT.
# Data in Bioconductor shapes: RangedSummarizedExperiment, tximport lists,
# and injected id maps so non-human ID systems work without org.Hs.eg.db.
# Written test-first (2026-12-17); all shapes built from the shipped
# BodymapMicro data, so these tests run offline at any size.

suppressMessages(library(SummarizedExperiment))

micro_inputs <- function() {
  e <- new.env(parent = emptyenv())
  data(BodymapMicro, BodymapMicroMeta, package = "rgsepd", envir = e)
  sm <- e$BodymapMicroMeta
  counts <- e$BodymapMicro[, sm$Sample]
  list(counts = counts, sm = sm)
}

fake_se <- function(counts, sm) {
  # one row per transcript, treated as a gene row: coordinates fabricated,
  # lengths carried in mcols like GSE330033's gene_length column
  gr <- GenomicRanges::GRanges(
    seqnames = rep("chr1", nrow(counts)),
    ranges = IRanges::IRanges(start = seq_len(nrow(counts)), width = 1000L),
    exonic_length = round(stats::runif(nrow(counts), 500, 9000)))
  colData <- data.frame(sm[match(colnames(counts), sm$Sample), , drop = FALSE],
                        row.names = colnames(counts))
  SummarizedExperiment(counts, colData = colData, rowRanges = gr)
}

test_that("an RangedSummarizedExperiment imports as the equivalent matrix run", {
  mi <- micro_inputs()
  se <- fake_se(mi$counts, mi$sm)
  set.seed(7)
  G1 <- GSEPD_INIT(se = se, write_files = FALSE)
  G2 <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm, write_files = FALSE)
  expect_equal(as.matrix(G1$finalCounts), as.matrix(G2$finalCounts), ignore_attr = TRUE)
  expect_equal(G1$sampleMeta$Sample, G2$sampleMeta$Sample)
  expect_equal(as.character(G1$sampleMeta$Condition),
               as.character(G2$sampleMeta$Condition))
  # exonic_length flows through as the gene-length vector for goseq
  expect_true(!is.null(G1$geneLengths))
  expect_equal(names(G1$geneLengths), rownames(G1$finalCounts))
  expect_true(all(G1$geneLengths > 0))
})

test_that("SE import keeps the DESeq design identical to the matrix path", {
  mi <- micro_inputs()
  se <- fake_se(mi$counts, mi$sm)
  G1 <- GSEPD_INIT(se = se, write_files = FALSE)
  G2 <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm, write_files = FALSE)
  G1 <- GSEPD_ChangeConditions(G1, c("adipose", "blood"))
  G2 <- GSEPD_ChangeConditions(G2, c("adipose", "blood"))
  dds1 <- rgsepd:::GSEPD_Export_DESeq(G1)
  dds2 <- rgsepd:::GSEPD_Export_DESeq(G2)
  expect_equal(paste0(deparse(DESeq2::design(dds1)), collapse = " "),
               paste0(deparse(DESeq2::design(dds2)), collapse = " "))
  expect_equal(dim(dds1), dim(dds2))
  expect_equal(rownames(dds1), rownames(dds2))
})

test_that("SE import composes with the optional batch column", {
  mi <- micro_inputs()
  sm <- mi$sm
  sm$Batch <- rep(c("day1", "day2"), 4)
  se <- fake_se(mi$counts, sm)
  G <- GSEPD_INIT(se = se, batch = "Batch", write_files = FALSE)
  expect_equal(G$batch, "Batch")
  G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
  dds <- rgsepd:::GSEPD_Export_DESeq(G)
  expect_equal(paste0(deparse(DESeq2::design(dds)), collapse = " "), "~Batch + Condition")
})

test_that("SE metadata errors name the missing column", {
  mi <- micro_inputs()
  se <- fake_se(mi$counts, mi$sm)
  colData(se)$Condition <- NULL
  expect_error(GSEPD_INIT(se = se, write_files = FALSE), "Condition")
})

test_that("a tximport list plus tx2gene imports as gene-level counts and lengths", {
  mi <- micro_inputs()
  tx <- mi$counts
  gene_id <- paste0("GENE", seq_len(nrow(tx)))
  t2g <- data.frame(TXNAME = rownames(tx), GENEID = gene_id)
  txi <- list(counts = tx, length = tx * 0 + 1234)
  G1 <- GSEPD_INIT(txi = txi, tx2gene = t2g, sampleMeta = mi$sm, write_files = FALSE)
  G2 <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm, write_files = FALSE)
  expect_equal(as.matrix(G1$finalCounts), as.matrix(G2$finalCounts), ignore_attr = TRUE)
  expect_equal(unname(G1$geneLengths), rep(1234, nrow(G1$finalCounts)))
  expect_equal(rownames(G1$finalCounts),
               paste0("GENE", match(rownames(G2$finalCounts), rownames(mi$counts))))
  # many-to-one: counts sum, gene length is the median of member mean lengths
  sub <- tx[1:2, , drop = FALSE]
  rownames(sub) <- c("tA", "tB")
  len <- sub * 0
  len["tA", ] <- 100
  len["tB", ] <- 200
  G3 <- GSEPD_INIT(txi = list(counts = sub, length = len),
                   tx2gene = data.frame(TXNAME = c("tA", "tB"), GENEID = c("Gx", "Gx")),
                   sampleMeta = mi$sm, write_files = FALSE)
  expected <- matrix(as.numeric(sub["tA", ]) + as.numeric(sub["tB", ]),
                     nrow = 1, dimnames = list("Gx", colnames(sub)))
  expect_equal(as.matrix(G3$finalCounts), expected, ignore_attr = TRUE)
  expect_equal(unname(G3$geneLengths), 150)
})

test_that("txi import needs a well-formed tx2gene", {
  mi <- micro_inputs()
  txi <- list(counts = mi$counts[1:4, ], length = mi$counts[1:4, ])
  expect_error(GSEPD_INIT(txi = txi, sampleMeta = mi$sm, write_files = FALSE),
               "tx2gene")
  bad <- data.frame(a = rownames(txi$counts)[1:3])
  expect_error(GSEPD_INIT(txi = txi, tx2gene = bad,
                          sampleMeta = mi$sm, write_files = FALSE), "TXNAME|GENEID")
})

test_that("an injected idmap replaces the human annotation caches", {
  mi <- micro_inputs()
  rows <- rownames(mi$counts)[1:40]
  idmap <- data.frame(transcript = rows,
                      gene = paste0("EG", 900000 + seq_along(rows)),
                      symbol = paste0("Fake", seq_along(rows)),
                      stringsAsFactors = FALSE)
  G <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm,
                  idmap = idmap, write_files = FALSE)
  expect_equal(G$hasInjectedAnnot, TRUE)
  # lookup path used by the display/annotation stages
  expect_equal(rgsepd:::DisplayName(rows[3], idmap = idmap), "Fake3")
  expect_equal(rgsepd:::RefSeq_to_EG(rows[5], idmap = idmap),
               paste0("EG", 900005))
  # transcripts outside the map resolve to NA like unknown human IDs
  expect_true(is.na(rgsepd:::RefSeq_to_EG("NM_999999", idmap = idmap)))
  # the reverse direction (gene -> symbol) keys on the gene column
  expect_equal(rgsepd:::EG_to_Name("EG900007", idmap = idmap), "Fake7")
})

test_that("an injected gene2cat replaces the GO.db map fetch", {
  mi <- micro_inputs()
  g2c <- list(EG900001 = c("GO:0006955", "GO:0006954"),
              EG900002 = "GO:0006955")
  G <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm,
                  idmap = data.frame(transcript = rownames(mi$counts)[1:2],
                                     gene = c("EG900001", "EG900002"),
                                     symbol = c("A", "B")),
                  gene2cat = g2c, write_files = FALSE)
  expect_equal(G$injectedGO, g2c)
})

test_that("default human construction is untouched by the new arguments", {
  mi <- micro_inputs()
  G <- GSEPD_INIT(finalCounts = mi$counts, sampleMeta = mi$sm, write_files = FALSE)
  expect_null(G$geneLengths)
  expect_equal(G$GOSEQ$genome, "hg19")      # legacy default retained
  expect_null(G$hasInjectedAnnot)
  keep <- rowSums(mi$counts) > 0 & !is.na(rowSums(mi$counts))
  expect_equal(rownames(G$finalCounts), rownames(mi$counts)[keep])
})

test_that("imported lengths re-key to gene IDs and survive row filtering", {
  mi <- micro_inputs()
  se <- fake_se(mi$counts, mi$sm)
  rows <- rownames(mi$counts)
  idmap <- data.frame(transcript = rows,
                      gene = paste0("EG", seq_along(rows)),
                      symbol = paste0("S", seq_along(rows)),
                      stringsAsFactors = FALSE)
  G <- GSEPD_INIT(se = se, idmap = idmap, write_files = FALSE)
  # keyed by gene IDs (not transcripts), no NA keys, one entry per kept row
  expect_false(any(is.na(names(G$geneLengths))))
  expect_true(all(names(G$geneLengths) %in% idmap$gene))
  expect_equal(length(G$geneLengths), nrow(G$finalCounts))
  expect_true(all(G$geneLengths > 0))
})

test_that("display labels answer NA strings, never NULL (rownames must survive)", {
  # a NULL return would silently strip rownames() and label heatmaps 1..n
  rows <- c("TX1", "TX2", "TX_MISSING")
  idmap <- data.frame(transcript = c("TX1", "TX2"), gene = c("G1", "G2"),
                      symbol = c("Alpha", "Beta"), stringsAsFactors = FALSE)
  lab <- rgsepd:::DisplayName(rows, idmap = idmap)
  expect_identical(length(lab), 3L)
  expect_identical(lab, c("Alpha", "Beta", "NA"))
  skip_if_not_installed("org.Hs.eg.db")
  expect_identical(rgsepd:::DisplayName("NM_000000000"), "NA")
})

test_that("figure labels replace missing names with unique row_ placeholders", {
  rows <- c("TX1", "TX_MISSING_A", "TX2", "TX_MISSING_B")
  idmap <- data.frame(transcript = c("TX1", "TX2"), gene = c("G1", "G2"),
                      symbol = c("Alpha", "Beta"), stringsAsFactors = FALSE)
  lab <- rgsepd:::.figLabels(rows, idmap = idmap)
  expect_identical(lab, c("Alpha", "row_2", "Beta", "row_4"))
  expect_false(any(lab == "NA"))
  expect_identical(length(unique(lab)), length(lab))
  # tables keep the plain NA-string semantics
  expect_identical(sum(rgsepd:::DisplayName(rows, idmap = idmap) == "NA"), 2L)
})
