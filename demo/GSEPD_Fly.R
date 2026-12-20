# rgsepd demonstration: importing a non-human dataset (fly, TF-2).
# Run it with:  demo(GSEPD_Fly)
# Needs nothing from the network and installs no annotation packages: the
# shipped FlyFixture carries counts, sample metadata, gene lengths and the
# gene-to-GO map, so the whole run works offline for any species.

library(rgsepd)
data("FlyFixture", package = "rgsepd")

# FlyFixture$counts are pasilla gene-level counts: three treated and four
# untreated Drosophila S2-DRSC samples. Gene lengths come from the pasilla
# exon annotation and ride along as rowRanges metadata.

fx <- FlyFixture
gr <- GenomicRanges::GRanges(
  seqnames = rep("chrF", nrow(fx$counts)),
  ranges = IRanges::IRanges(start = seq_len(nrow(fx$counts)), width = 1L),
  exonic_length = fx$lengths[rownames(fx$counts)])
se <- SummarizedExperiment::SummarizedExperiment(
  fx$counts,
  colData = S4Vectors::DataFrame(Sample = fx$meta$Sample,
                                 Condition = fx$meta$Condition,
                                 row.names = fx$meta$Sample),
  rowRanges = gr)

run_here <- file.path(tempdir(), "FlyDemo")
dir.create(run_here, showWarnings = FALSE)

cat("1) GSEPD_INIT accepts the SummarizedExperiment directly: counts from\n")
cat("   assay(), samples from colData(), gene lengths from rowRanges().\n")
G <- GSEPD_INIT(se = se, idmap = fx$idmap, gene2cat = fx$gene2cat,
                write_files = FALSE)
G <- GSEPD_ChangeOutput(G, run_here)
# Order matters: the first condition is the contrast numerator, so a
# positive log2 fold change means higher in treated than in untreated.
G <- suppressWarnings(GSEPD_ChangeConditions(G, c("treated", "untreated")))
G <- suppressWarnings(GSEPD_Process(G))

de <- resultTable(G$result, "de")
go <- resultTable(G$result, "go")
cat("   run complete:", nrow(de), "genes tested,",
    sum(de$padj < 0.05, na.rm = TRUE), "with padj < 0.05\n")

cat("2) the injected gene2cat drives the GO stage: enriched categories\n")
cat("   below are computed from the shipped map, with no organism package\n")
cat("   installed on this machine.\n")
if (nrow(go)) print(go[, c("category", "Term", "over_represented_padj",
                           "numDEInCat", "numInCat")])

cat("3) display names come from the idmap: the annotation table lists\n")
cat("   FlyBase-derived symbols instead of human HGNC lookups.\n")
an <- resultTable(G$result, "annote")
cat("   annotated rows:", nrow(an), "with symbols:",
    sum(!is.na(an$HGNC) & an$HGNC != "NA" & nzchar(an$HGNC)), "\n")

cat("\nOutput files (tables and figures) are in:", run_here, "\n")
cat("Further reading: the 'Importing count data' vignette explains each\n")
cat("argument; demo(GSEPD_Mouse) and demo(GSEPD_Zebrafish) repeat this run\n")
cat("for two more species.\n")
