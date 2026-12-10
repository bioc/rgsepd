# Builds the three small example datasets in data/ :
#   BodymapMicro        300 x 8 counts (adipose vs blood), from the test fixture
#   BodymapMicroMeta    its sampleMeta table
#   BodymapMicroResult  a completed GSEPD_Process run on the two above
#
# Run from the package root with the development version of rgsepd loaded:
#   source("data-raw/make_BodymapMicro.R")
#
# Provenance: tests/testthat/bodymap_small.csv (commit 968b838) is 300
# transcripts x 8 samples carved from the bundled IlluminaBodymap data, so
# the examples and the golden tests describe the same analysis.
# Not shipped: .Rbuildignore excludes data-raw/.

fixture <- "tests/testthat/bodymap_small.csv"
root    <- normalizePath(".")

BodymapMicro <- read.csv(fixture, row.names = 1, check.names = FALSE)

BodymapMicroMeta <- data.frame(
  Sample    = colnames(BodymapMicro),
  Condition = sub("\\.[0-9]+$", "", colnames(BodymapMicro)),
  SHORTNAME = sub("\\.[0-9]+$", "", colnames(BodymapMicro)),
  stringsAsFactors = FALSE)

save(BodymapMicro, file = "data/BodymapMicro.rda", compress = "xz")
save(BodymapMicroMeta, file = "data/BodymapMicroMeta.rda", compress = "xz")

# A completed run, so the manual examples demonstrate real results in
# milliseconds. DESeq2 and goseq sampling is random: the seed is fixed and
# the object records the package versions it was built with.
# The run happens in a temporary folder, and the config that ships points at
# a plain relative "OUT": the object carries no paths from the build machine.
workdir <- file.path(tempdir(), "BodymapMicroResult-build")
dir.create(workdir, recursive = TRUE, showWarnings = FALSE)

set.seed(42)
G <- GSEPD_INIT(
  Output_Folder = file.path(workdir, "OUT"),
  finalCounts   = as.matrix(BodymapMicro),
  sampleMeta    = BodymapMicroMeta,
  COLORS        = c("green", "black", "red"))
G <- GSEPD_ChangeConditions(G, c("adipose", "blood"))
res <- GSEPD_Process(G, value = "result")

shipped <- resultConfig(res)
shipped$Output_Folder <- "OUT"
shipped$Output_SCGO   <- "OUT/SCGO"
BodymapMicroResult <- new("GSEPDResult", config = shipped,
                          tables = resultTables(res),
                          created = res@created, versions = resultVersions(res))

save(BodymapMicroResult, file = file.path(root, "data/BodymapMicroResult.rda"),
     compress = "xz")
