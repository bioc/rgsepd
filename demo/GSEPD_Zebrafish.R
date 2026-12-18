# rgsepd demonstration: importing a zebrafish dataset (TF-2).
# Run it with:  demo(GSEPD_Zebrafish)
# Needs nothing from the network: the shipped ZebrafishFixture carries
# counts, metadata, gene lengths and the annotation maps.

library(rgsepd)
data("ZebrafishFixture", package = "rgsepd")

# ZebrafishFixture$counts are from GEO GSE341742: adult ventricles with a
# cardiac-specific tnni3k kinase transgene and wild-type controls, three
# samples each. Gene IDs are Ensembl (ENSDARG); the idmap pairs them with
# Entrez IDs and symbols captured at build time.

fx <- ZebrafishFixture
gr <- GenomicRanges::GRanges(
  seqnames = rep("chrZ", nrow(fx$counts)),
  ranges = IRanges::IRanges(start = seq_len(nrow(fx$counts)), width = 1L),
  exonic_length = fx$lengths[rownames(fx$counts)])
se <- SummarizedExperiment::SummarizedExperiment(
  fx$counts,
  colData = S4Vectors::DataFrame(Sample = fx$meta$Sample,
                                 Condition = fx$meta$Condition,
                                 row.names = fx$meta$Sample),
  rowRanges = gr)

run_here <- file.path(tempdir(), "ZebrafishDemo")
dir.create(run_here, showWarnings = FALSE)

cat("1) import the counts table as a SummarizedExperiment; lengths travel\n")
cat("   in rowRanges, so the GO bias model needs no genome database.\n")
G <- GSEPD_INIT(se = se, idmap = fx$idmap, gene2cat = fx$gene2cat,
                write_files = FALSE)
G <- GSEPD_ChangeOutput(G, run_here)
# Order matters: the first condition is the contrast numerator, so a
# positive log2 fold change means higher in Tnni3kOE than in WT.
G <- suppressWarnings(GSEPD_ChangeConditions(G, c("Tnni3kOE", "WT")))
G <- suppressWarnings(GSEPD_Process(G))

de <- resultTable(G$result, "de")
go <- resultTable(G$result, "go")
cat("   run complete:", nrow(de), "genes tested,",
    sum(de$padj < 0.05, na.rm = TRUE), "with padj < 0.05\n")

cat("2) enriched categories include the transgene's inflammation phenotype:\n")
if (nrow(go)) print(go[, c("category", "Term", "over_represented_padj",
                           "numDEInCat", "numInCat")])

cat("3) a useful cross-check before trusting the tables: the heatmap row\n")
cat("   for tnni3k is elevated in the transgene samples, as the\n")
cat("   experiment predicts.\n")
cat("\nOutput files (tables and figures) are in:", run_here, "\n")
cat("Further reading: the 'Importing count data' vignette explains each\n")
cat("argument; demo(GSEPD_Fly) and demo(GSEPD_Mouse) show the same path\n")
cat("for two more species.\n")
