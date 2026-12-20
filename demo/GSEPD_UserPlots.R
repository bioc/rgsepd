# rgsepd demonstration: plotting on demand, with your own graphics device.
# Run it with:  demo(GSEPD_UserPlots)
# Needs nothing from the network: it uses the shipped BodymapMicro data and the
# shipped GSEPDResult BodymapMicroResult.

library(rgsepd)
data("BodymapMicro", "BodymapMicroMeta", "BodymapMicroResult", package = "rgsepd")

# The files a run writes are a choice, not a side effect. write_files = FALSE
# keeps everything in memory; exportGSEPD() writes when you ask for it.
run_here <- file.path(tempdir(), "UserPlots")
dir.create(run_here, showWarnings = FALSE)
setwd(run_here)

counts <- as.matrix(BodymapMicro)
meta <- BodymapMicroMeta

cat("running the pipeline with write_files = FALSE (no OUT/ folder appears)\n")
set.seed(1000)
G <- GSEPD_INIT(finalCounts = counts, sampleMeta = meta, write_files = FALSE)
# Order matters: the first condition is the contrast numerator.
G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
suppressWarnings(G <- GSEPD_Process(G))
res <- G$result
show(res)
cat("files in this folder after the run:", length(list.files()), "\n")

# The tables are in the object the whole time:
print(head(resultTable(res, "de"), 3))
print(resultTables(res)[["seg"]])

# Figures are yours to ask for. The device is yours too - open one, then plot.
grDevices::pdf("my-summary-plots.pdf", width = 9, height = 7)
GSEPD_PCA_Plot(res)
GSEPD_Heatmap(res, genes = head(rownames(resultTable(res, "de")), 8))
GSEPD_DEGHeatmap(res)
invisible(grDevices::dev.off())

# A PNG of one gene set's scatter, at the size you chose:
grDevices::png("my-scatter.png", width = 720, height = 540)
merge <- resultTable(res, "merge")
GSEPD_PCA_Spec(res, merge$category[1], MDATA = merge)
invisible(grDevices::dev.off())

# One page of one gene set's projection figure (the pipeline writes these as
# multipage PDFs; here you pick the set and the page):
grDevices::pdf("my-projection.pdf", width = 7, height = 7)
GSEPD_Projection_Plot(res, merge$category[1], page = 1L)
invisible(grDevices::dev.off())

cat("figures written by me, into a folder rgsepd never touched:\n")
print(list.files(pattern = "\\.(pdf|png)$"))

# Want the classic run folder after all? Say so:
exportGSEPD(res, "OUT2")
cat("exportGSEPD wrote:", length(list.files("OUT2")), "tables into OUT2/\n")

cat("plots and tables are yours; rgsepd opened no device and wrote no figure.\n")
