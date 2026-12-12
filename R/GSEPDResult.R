## GSEPDResult: the in-memory face of a completed run (TF-3).
## Process still produces its file set; this collects it into one object,
## and exportGSEPD() can re-emit the CSV tables from the object so the
## write_files switch (Phase 2b) will be a one-line flip, not a rewrite.

setClass("GSEPDResult",
  representation(config   = "list",     # the GSEPD config list as-is
                 tables   = "list",     # named data.frames, one per CSV (full precision)
                 created  = "POSIXct",
                 versions = "list"))   # package versions at collection time

.rgsepdVersions <- function() {
  pv <- function(p) tryCatch(as.character(packageVersion(p)),
                             error = function(e) NA_character_)
  list(rgsepd = pv("rgsepd"), DESeq2 = pv("DESeq2"), goseq = pv("goseq"),
       org.Hs.eg.db = pv("org.Hs.eg.db"), GO.db = pv("GO.db"),
       R = paste(R.version$major, R.version$minor, sep = "."))
}

# the canonical CSV inventory of a run, keyed by table name
GSEPD_ResultFiles <- function(G, folder = G$Output_Folder) {
  if(is.null(G$C2T) || is.null(G$Conditions))
    stop("GSEPD_Result needs a run that has passed GSEPD_ChangeConditions")
  c1 <- G$C2T[1]; c2 <- G$C2T[2]
  gg <- function(prefix, ext="csv") file.path(folder, paste0(prefix, c1, ".", c2, ".", ext))
  list(
    counts        = gg("DESEQ.counts."),
    de            = gg("DESEQ.RES."),
    annote        = file.path(folder, paste0("DESEQ.RES.", c1, ".", c2, ".Annote.csv")),
    annote_filter = file.path(folder, paste0("DESEQ.RES.", c1, ".", c2, ".Annote_Filter.csv")),
    go            = gg("GOSEQ.RES.", "GO.csv"),
    go_up         = gg("GOSEQ.RES.", "GO-UP.csv"),
    go_down       = gg("GOSEQ.RES.", "GO-DOWN.csv"),
    go2           = gg("GSEPD.RES.", "GO2.csv"),
    merge         = gg("GSEPD.RES.", "MERGE.csv"),
    hma           = gg("GSEPD.HMA."),
    alpha         = gg("GSEPD.Alpha."),
    beta          = gg("GSEPD.Beta."),
    seg           = gg("GSEPD.Segregation_P."),
    hmg1          = gg("GSEPD.HMG1."),
    hmg2          = gg("GSEPD.HMG2.")
  )
}

# collect tables from a completed G (after GSEPD_Process)
GSEPD_Result <- function(G) {
  files <- GSEPD_ResultFiles(G)
  if (!hasGSEPD(G, "de", files[["de"]]))
    stop("GSEPD_Result needs a completed GSEPD_Process run (no DE results file yet)")
  tables <- list()
  missing <- character(0)
  # stash is keyed with Result-family names (go_up / hmg1 / counts...)
  mem <- if (!is.null(G$mem)) G$mem[names(files)] else list()
  for (nm in names(files)) {
    f <- files[[nm]]
    if (!is.null(mem[[nm]])) {
      tables[[nm]] <- mem[[nm]]
      if (nm %in% c("annote", "annote_filter"))
        colnames(tables[[nm]]) <- AnnoteColumns(G)  # restore verbatim header
      next                                          # full precision, in-run
    }
    if (!file.exists(f)) { missing <- c(missing, nm); tables[[nm]] <- NULL; next }
    if (nm %in% c("annote", "annote_filter")) {
      # written with row.names=FALSE and a custom header line
      tables[[nm]] <- read.csv(f, as.is = TRUE, check.names = FALSE,
                               row.names = NULL)
    } else {
      tables[[nm]] <- read.csv(f, as.is = TRUE, check.names = FALSE,
                               row.names = 1)
    }
  }
  if (length(missing) > 0)
    warning(sprintf("GSEPD_Result: no file for %s", paste(missing, collapse=", ")))
  new("GSEPDResult", config = G, tables = tables[setdiff(names(files), missing)],
      created = Sys.time(), versions = .rgsepdVersions())
}

# accept either a classic config list or a GSEPDResult (2c):
.as_config <- function(x) if (is(x, "GSEPDResult")) x@config else x

# The class of the first argument selects the figure mode: a config list keeps the
# pipeline's file mode (the package writes its PDFs as it always has), while a
# GSEPDResult in hand means the caller owns the graphics device and the package
# opens none - it paints on whatever device is current (see .fig_open).
.to_device <- function(x) is(x, "GSEPDResult")

## ---- accessors ----
resultTables <- function(x) x@tables
resultTable  <- function(x, name) {
  if (!name %in% names(x@tables))
    stop(sprintf("no table '%s'; available: %s", name,
                 paste(names(x@tables), collapse = ", ")))
  x@tables[[name]]
}
resultConfig   <- function(x) x@config
resultVersions <- function(x) x@versions
deTable   <- function(x) resultTable(x, "de")
goTables  <- function(x) x@tables[c("go", "go_up", "go_down")]
projections <- function(x) x@tables[c("alpha", "beta", "seg")]

setMethod("show", "GSEPDResult", function(object) {
  G <- object@config
  cat("GSEPDResult:", paste(G$Conditions, collapse = " vs "), "\n")
  cat("  tables:", length(object@tables), "|",
      paste(sapply(object@tables, function(d) nrow(d)), collapse = "/"), "rows\n")
  cat("  collected", format(object@created, tz = Sys.timezone()), "| rgsepd",
      object@versions$rgsepd, "| DESeq2", object@versions$DESeq2, "\n")
})

## ---- explicit file emission (the other half of the switch) ----
# rewrites the CSV set from the object into dir; plots are not part of this.
exportGSEPD <- function(result, dir, sigfig = "config") {
  G <- resultConfig(result)
  files <- GSEPD_ResultFiles(G, folder = dir)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(result@tables)) {
    # per-table digits (TF-4 map); NULL = full precision; a number = override
    sf <- if (identical(sigfig, "config")) csvSigfig(G, nm)
          else if (is.null(sigfig)) NULL
          else csvSigfig(list(CSV_SIGFIG = sigfig), nm)
    df <- roundSignif(result@tables[[nm]], sf)   # files = presentation layer
    if (nm %in% c("annote", "annote_filter")) {
      write.table(df, files[[nm]], row.names = FALSE, sep = ",",
                  col.names = names(df))   # custom header round-trips via names
    } else {
      write.csv(df, files[[nm]])
    }
  }
  invisible(files)
}

## ---- single-file persistence (the honest resume cache) ----
saveGSEPD <- function(result, file) { saveRDS(result, file); invisible(file) }
loadGSEPD <- function(file) {
  x <- readRDS(file)
  if (!is(x, "GSEPDResult")) stop("not a GSEPDResult: ", file)
  v0 <- x@versions; v1 <- .rgsepdVersions()
  diff <- names(v0)[mapply(function(a, b) !identical(a, b), v0, v1)]
  if (length(diff) > 0)
    message(sprintf("loadGSEPD: created under different versions (%s)",
                    paste(diff, collapse = ", ")))
  x
}
