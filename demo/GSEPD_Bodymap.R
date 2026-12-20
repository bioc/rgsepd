# rgsepd demonstration: the classic interface on the bundled human dataset.
# Run it with:  demo(GSEPD_Bodymap)
# Takes a few minutes. Uses the full IlluminaBodymap counts (37653
# transcripts, 16 samples) with the default human annotation route, so
# nothing here needs the network or an organism package beyond what
# rgsepd's dependencies provide.

library(rgsepd)
data("IlluminaBodymap", package = "rgsepd")
data("IlluminaBodymapMeta", package = "rgsepd")

# The original interface: a count matrix (transcripts x samples) and a
# sample-metadata table. Annotation is resolved from the human caches
# (org.Hs.eg.db, GO.db) -- the path every release has taken. Conditions
# here: A adipose, B heart and skeletal muscle, C blood.

run_here <- file.path(tempdir(), "BodymapDemo")
dir.create(run_here, showWarnings = FALSE)

cat("1) the classic call: finalCounts + sampleMeta, files written to the\n")
cat("   chosen output folder (here a temporary one).\n")
G <- GSEPD_INIT(finalCounts = IlluminaBodymap, sampleMeta = IlluminaBodymapMeta,
                Output_Folder = run_here)
# Order matters: the first condition is the contrast numerator, so a
# positive log2 fold change means higher in A than in C.
G <- suppressWarnings(GSEPD_ChangeConditions(G, c("A", "C")))
G <- suppressWarnings(GSEPD_Process(G))

de <- read.csv(file.path(run_here, "DESEQ.RES.Ax4.Cx4.csv"), row.names = 1)
go <- read.csv(file.path(run_here, "GOSEQ.RES.Ax4.Cx4.GO.csv"), row.names = 1)
cat("   run complete:", nrow(de), "genes tested,",
    sum(de$padj < 0.05, na.rm = TRUE), "with padj < 0.05,",
    nrow(go), "enriched GO categories\n")

cat("2) the tables are plain CSV files in the output folder; open them in\n")
cat("   any tool. A few of the figures:\n")
figs <- list.files(run_here, pattern = "\\.pdf$")
print(head(figs, 6))

cat("3) resume behavior: a second run pointed at the same folder reads\n")
cat("   the existing tables instead of recomputing them. This is why\n")
cat("   changing the input data calls for a fresh folder -- see the\n")
cat("   'Importing count data' vignette.\n")

cat("\nOutput files (tables and figures) are in:", run_here, "\n")
cat("Further reading: the main tutorial (vignette(\"rgsepd\")) walks this\n")
cat("dataset through every stage; demo(GSEPD_Fly) shows the newer import\n")
cat("interface for a non-human species.\n")
