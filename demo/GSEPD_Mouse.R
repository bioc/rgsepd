# rgsepd demonstration: importing a mouse dataset (TF-2).
# Run it with:  demo(GSEPD_Mouse)
# Needs nothing from the network: the shipped MouseFixture carries counts,
# metadata, per-gene lengths and the annotation maps.

library(rgsepd)
data("MouseFixture", package = "rgsepd")

# MouseFixture$counts are from GEO GSE330033: T cells from NLK-knockout and
# wild-type mice, four samples each. The source table includes a
# gene_length column; those lengths feed the GO length-bias model directly,
# so no genome database is consulted.

fx <- MouseFixture
gr <- GenomicRanges::GRanges(
  seqnames = rep("chrMm", nrow(fx$counts)),
  ranges = IRanges::IRanges(start = seq_len(nrow(fx$counts)), width = 1L),
  exonic_length = fx$lengths[rownames(fx$counts)])
se <- SummarizedExperiment::SummarizedExperiment(
  fx$counts,
  colData = S4Vectors::DataFrame(Sample = fx$meta$Sample,
                                 Condition = fx$meta$Condition,
                                 row.names = fx$meta$Sample),
  rowRanges = gr)

run_here <- file.path(tempdir(), "MouseDemo")
dir.create(run_here, showWarnings = FALSE)

cat("1) the import path: SummarizedExperiment in, results out. The idmap\n")
cat("   maps Ensembl gene IDs to Entrez IDs and symbols for the tables.\n")
G <- GSEPD_INIT(se = se, idmap = fx$idmap, gene2cat = fx$gene2cat,
                write_files = FALSE)
G <- GSEPD_ChangeOutput(G, run_here)
# Order matters: the first condition is the contrast numerator, so a
# positive log2 fold change means higher in NLK than in wt.
G <- suppressWarnings(GSEPD_ChangeConditions(G, c("NLK", "wt")))
G <- suppressWarnings(GSEPD_Process(G))

de <- resultTable(G$result, "de")
go <- resultTable(G$result, "go")
cat("   run complete:", nrow(de), "genes tested,",
    sum(de$padj < 0.05, na.rm = TRUE), "with padj < 0.05\n")

cat("2) enriched categories (the knockout's immune biology):\n")
if (nrow(go)) print(go[, c("category", "Term", "over_represented_padj",
                           "numDEInCat", "numInCat")])

cat("3) the heatmap and projection figures in the output folder carry the\n")
cat("   mouse gene symbols from the idmap, not human lookups.\n")
cat("\nOutput files (tables and figures) are in:", run_here, "\n")
cat("Further reading: the 'Importing count data' vignette explains each\n")
cat("argument; demo(GSEPD_Fly) and demo(GSEPD_Zebrafish) show the same\n")
cat("path for two more species.\n")
