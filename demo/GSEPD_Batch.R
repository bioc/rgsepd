# rgsepd demonstration: the optional batch column (TF-1, version 1.48).
# Run it with:  demo(GSEPD_Batch)
# Needs nothing from the network: it uses the shipped BodymapMicro data.

library(rgsepd)
data("BodymapMicro", "BodymapMicroMeta", package = "rgsepd")

# When samples are prepared or sequenced in separate batches, genes that
# track the batch rather than the treatment can enter the differential
# list, biased toward whichever condition the batch overrepresents. DESeq2
# can account for this: if the metadata records a batch column, declare
# it and rgsepd fits the design ~ Batch + Condition.

run_here <- file.path(tempdir(), "BatchDemo")
dir.create(run_here, showWarnings = FALSE)
setwd(run_here)

sm <- BodymapMicroMeta                       # 8 samples: 4 adipose, 4 blood
sm$Batch <- rep(c("day1", "day2"), 4)               # illustrative processing-day labels

cat("1) declaring the batch column: the run proceeds as before, but DESeq2\n")
cat("   fits ~ Batch + Condition and estimates the contrast accounting for it.\n")
set.seed(1000)
G <- GSEPD_INIT(finalCounts = BodymapMicro[, sm$Sample], sampleMeta = sm,
                batch = "Batch", write_files = FALSE)
# Order matters: the first condition is the contrast numerator.
G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
G <- suppressWarnings(GSEPD_Process(G))
de <- resultTable(G$result, "de")
cat("   batched run OK:", nrow(de), "DE rows,",
    sum(de$padj < 0.05, na.rm = TRUE), "with padj < 0.05\n")
print(head(de[, c("log2FoldChange", "pvalue", "padj")], 3))
cat("   the goseq/projection legs are unaffected: they consume the DE table.\n")

cat("\n2) an undeclared Batch column: GSEPD_INIT warns that it is not modeled.\n")
w <- withCallingHandlers(
  GSEPD_INIT(finalCounts = BodymapMicro[, sm$Sample], sampleMeta = sm,
             write_files = FALSE),
  warning = function(x) { cat("   warning:", conditionMessage(x), "\n")
                          invokeRestart("muffleWarning") })

cat("\n3) a batch nested within the condition is rejected: the two effects\n")
cat("   are not statistically separable in that layout.\n")
sm2 <- sm
sm2$Batch <- rep(c("day1", "day2"), each = 4)
Gbad <- suppressWarnings(GSEPD_INIT(finalCounts = BodymapMicro[, sm2$Sample],
                                    sampleMeta = sm2, batch = "Batch",
                                    write_files = FALSE))
cat("   error:", tryCatch(GSEPD_ChangeConditions(Gbad, c("adipose", "blood")),
                          error = function(e) conditionMessage(e)), "\n")

cat("\n4) a column absent from sampleMeta errors at initialization.\n")
cat("   error:", tryCatch(GSEPD_INIT(finalCounts = BodymapMicro[, sm$Sample],
                                     sampleMeta = sm, batch = "Run",
                                     write_files = FALSE),
                          error = function(e) conditionMessage(e)), "\n")

cat("\nBehavior without batch= is identical to earlier rgsepd versions.\n")
