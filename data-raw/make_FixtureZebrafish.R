# Builds data/ZebrafishFixture.rds : a curated GSE341742 mini-dataset
# (Danio rerio, WT vs Tnni3k kinase overexpression, uninjured ventricle,
# 3v3) for the importer examples and tests.
#
# Source data (build-time only; none ships in the tarball):
#   counts   GEO GSE341742 supplementary GSE341742_raw_counts_all_samples.csv.gz
#            https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/GSE341742/suppl/
#   annot.   org.Dr.eg.db (installed locally; NOTE: current releases key
#            ENSEMBL on the NEW ENSDARG0018... numbering while the GEO file
#            uses old ENSDARG00000... IDs, so the join runs through gene
#            SYMBOLS, case-insensitively)
#   lengths  Ensembl release 113 GRCz11 GTF (old IDs match the file):
#            https://ftp.ensembl.org/pub/release-113/gtf/danio_rerio/
#            Danio_rerio.GRCz11.113.gtf.gz
#
# Run from the package root:
#   Rscript data-raw/make_FixtureZebrafish.R
#
# Curation rules: see make_FixtureFly.R header (same two-stage design:
# specificity cap 900 keeps the generic cytoplasm/nucleus/membrane giants
# out so the real kinase/immune/synapse story surfaces; mid-p background
# keeps the DE baseline honest; final gate = real GSEPD_Process run with
# >= 3 enriched rows).
#
# Size policy: integer counts, integer lengths, no float tables, xz.

suppressMessages({library(DESeq2); library(goseq); library(org.Dr.eg.db);
                  library(AnnotationDbi)})
CACHE <- file.path(tempdir(), "zf_universe_cache.rds")
GTF <- file.path(tempdir(), "Danio_rerio.GRCz11.113.gtf.gz")
CSV <- file.path(tempdir(), "GSE341742_raw_counts_all_samples.csv.gz")

if (!file.exists(CSV))
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/",
                       "GSE341742/suppl/GSE341742_raw_counts_all_samples.csv.gz"),
                CSV, mode = "wb", quiet = TRUE)
if (!file.exists(GTF))
  download.file(paste0("https://ftp.ensembl.org/pub/release-113/gtf/",
                       "danio_rerio/Danio_rerio.GRCz11.113.gtf.gz"),
                GTF, mode = "wb", quiet = TRUE)

raw <- read.csv(CSV, row.names = 1)
sym_col <- setNames(as.character(raw$Gene.name), rownames(raw))  # names required!
cnt <- raw[, c("WT_UI_1","WT_UI_2","WT_UI_3","zfOE_UI_1","zfOE_UI_2","zfOE_UI_3")]
meta <- data.frame(Sample = colnames(cnt),
                   Condition = ifelse(grepl("^WT", colnames(cnt)), "WT", "Tnni3kOE"),
                   row.names = colnames(cnt))

if (file.exists(CACHE)) {
  cu <- readRDS(CACHE); res <- cu$res; egv <- cu$egv; gos <- cu$gos; len <- cu$len
} else {
  keep <- rowSums(cnt >= 5) >= 3
  dds <- DESeqDataSetFromMatrix(as.matrix(cnt[keep, ]), meta, design = ~ Condition)
  dds$Condition <- relevel(factor(dds$Condition), "WT")
  dds <- DESeq(dds, quiet = TRUE)
  res <- as.data.frame(results(dds, contrast = c("Condition", "Tnni3kOE", "WT")))
  res <- res[!is.na(res$padj), ]

  fsym <- tolower(as.character(sym_col[rownames(res)]))
  pkg_syms <- suppressMessages(keys(org.Dr.eg.db, "SYMBOL"))
  pmap <- setNames(pkg_syms, tolower(pkg_syms))
  bridge <- pmap[fsym]
  ann <- suppressMessages(AnnotationDbi::select(org.Dr.eg.db,
          keys = unique(na.omit(as.character(bridge))),
          keytype = "SYMBOL", columns = "ENTREZID"))
  ann <- ann[!duplicated(tolower(ann$SYMBOL)), ]
  sym2eg <- setNames(as.character(ann$ENTREZID), tolower(ann$SYMBOL))
  egv <- sym2eg[as.character(bridge)]
  names(egv) <- rownames(res)          # force gene-ID names, not symbol names
  egv[is.na(egv)] <- NA

  egs <- sort(unique(na.omit(egv)))
  gsel <- suppressMessages(AnnotationDbi::select(org.Dr.eg.db, keys = egs,
           keytype = "ENTREZID", columns = c("GO", "ONTOLOGY")))
  gsel <- gsel[!is.na(gsel$GO) & grepl("^GO:0", gsel$GO) &
               gsel$ONTOLOGY %in% c("BP","CC","MF"), ]
  gos <- split(gsel$GO, as.character(gsel$ENTREZID))

  gff <- read.table(gzfile(GTF), sep = "\t", stringsAsFactors = FALSE,
                    quote = "", comment.char = "#")
  ex <- gff[gff$V3 == "exon", ]
  pid <- sub('.*gene_id "([^"]+)".*', "\\1", ex$V9)
  lenTab <- tapply(ex$V5 - ex$V4 + 1, pid, sum)
  len <- setNames(as.numeric(lenTab[rownames(res)]), rownames(res))
  len[is.na(len) | len < 50] <- median(len, na.rm = TRUE)
  saveRDS(list(res = res, egv = egv, gos = gos, len = len), CACHE)
}

g2c <- gos[sort(unique(na.omit(egv)))]
g2c <- lapply(g2c, function(v) unique(v[nzchar(v) & grepl("^GO:", v)]))

DE <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 1 & res$baseMean >= 20, ]
DE$eg <- egv[rownames(DE)]
DE <- DE[!is.na(DE$eg) & !duplicated(DE$eg), ]
cat("universe DE pool (mapped, deduped):", nrow(DE), "\n")

pairsDE <- stack(lapply(g2c[DE$eg], function(v) v[nzchar(v) & grepl("^GO:", v)]))
pairsAll <- stack(g2c)
colnames(pairsDE) <- c("cat", "gene"); colnames(pairsAll) <- c("cat", "gene")
pairsDE$cat <- as.character(pairsDE$cat); pairsDE$gene <- as.character(pairsDE$gene)
pairsAll$cat <- as.character(pairsAll$cat); pairsAll$gene <- as.character(pairsAll$gene)
nDEcat <- table(pairsDE$cat); nAllcat <- table(pairsAll$cat)
common <- names(nDEcat)[names(nDEcat) %in% names(nAllcat)]
tab <- data.frame(cat = common, nDE = as.integer(nDEcat[common]),
                  nUniverse = as.integer(nAllcat[common]), stringsAsFactors = FALSE)
tab$ratio <- tab$nDE / tab$nUniverse
tab <- tab[tab$nDE >= 12, ]
tab <- tab[order(-tab$ratio, -tab$nDE), ]
idxAll <- split(pairsAll$gene, pairsAll$cat)
eg2row <- setNames(rownames(DE), DE$eg)

validate <- function(final) {
  cntF <- as.matrix(cnt[final, ])
  cntF <- cntF[rowSums(cntF) > 0, , drop = FALSE]
  ddsF <- DESeqDataSetFromMatrix(cntF, meta[colnames(cntF), , drop = FALSE], design = ~ Condition)
  ddsF$Condition <- relevel(factor(ddsF$Condition), "WT")
  ddsF <- DESeq(ddsF, quiet = TRUE)
  res0 <- results(ddsF, contrast = c("Condition", "Tnni3kOE", "WT"), lfcThreshold = 1)
  resF <- as.data.frame(lfcShrink(ddsF, type = "normal",
                                  contrast = c("Condition", "Tnni3kOE", "WT"), res = res0))
  resF$pvalue[is.na(resF$pvalue)] <- 1
  resF$padj[is.na(resF$padj)] <- 1
  resF
}

gate <- function(final) {
  suppressMessages(library(rgsepd)); suppressMessages(library(SummarizedExperiment))
  cntF <- as.matrix(cnt[final, ])
  gr <- GRanges(seqnames = rep("chrZ", nrow(cntF)),
                ranges = IRanges(start = seq_len(nrow(cntF)), width = 1L),
                exonic_length = as.numeric(len[final]))
  se <- SummarizedExperiment(cntF,
        colData = DataFrame(Sample = rownames(meta), Condition = meta$Condition,
                            row.names = rownames(meta)),
        rowRanges = gr)
  egf <- egv[final]
  idmap <- data.frame(transcript = final, gene = egf,
                      symbol = as.character(sym_col[final]), stringsAsFactors = FALSE)
  G <- GSEPD_INIT(se = se, idmap = idmap,
                  gene2cat = g2c[intersect(names(g2c), egf[!is.na(egf)])],
                  write_files = FALSE)
  G <- GSEPD_ChangeOutput(G, tempfile())
  G <- suppressWarnings(suppressMessages(GSEPD_ChangeConditions(G, c("WT", "Tnni3kOE"))))
  G$MaxGenesInSet <- 150
  G <- suppressWarnings(suppressMessages(GSEPD_Process(G)))
  go <- resultTable(G$result, "go")
  cat("PACKAGE GATE | GO rows:", nrow(go), "\n")
  if (nrow(go)) print(go[, c("category", "over_represented_padj", "numDEInCat", "numInCat")])
  go
}

# stage 1: universe-ratio candidate fixture
set.seed(43)
picks <- character(0); why <- character(0)
add <- function(ids, reason) { ids <- setdiff(ids, picks); picks <<- c(picks, ids); why <<- c(why, rep(reason, length(ids))) }
up <- DE[DE$log2FoldChange > 0, ]; dn <- DE[DE$log2FoldChange < 0, ]
add(head(rownames(up)[order(up$padj)], 30), "top-DE-up")
add(head(rownames(dn)[order(dn$padj)], 30), "top-DE-down")
picked <- character(0); pickedDE <- list()
for (g in tab$cat) {
  mem <- names(pairsDE$gene[pairsDE$cat == g])
  if (length(picked)) {
    ov <- max(vapply(pickedDE, function(p) length(intersect(p, mem)), integer(1)))
    if (ov / length(mem) > 0.7) next
  }
  picked <- c(picked, g); pickedDE[[length(picked) + 1L]] <- mem
  if (length(picked) == 5) break
}
for (g in picked) {
  rows <- eg2row[idxAll[[g]]]; rows <- rows[!is.na(rows)]
  add(head(rows[order(match(rows, rownames(DE)[order(DE$pvalue)]))], 30), paste0("GO-DE-member-", g))
}
add(head(rownames(res)[is.na(egv)], 10), "no-annotation-edge")
stable <- res[!(rownames(res) %in% rownames(DE)) & res$baseMean > 100, ]
add(head(rownames(stable)[order(-stable$baseMean)], 60), "stable-background")
if (length(picks) < 300)
  add(sample(setdiff(rownames(res), picks), min(300 - length(picks),
      length(setdiff(rownames(res), picks)))), "random-fill")
final <- picks[seq_len(min(300, length(picks)))]

# stage 2: pin specific categories; iterate seed -> package gate (max 3)
build_final <- function(picked2, picked2DE, catRows, rF) {
  picks <- character(0); why <- character(0)
  add <- function(ids, reason) { ids <- setdiff(ids, picks); picks <<- c(picks, ids); why <<- c(why, rep(reason, length(ids))) }
  mid <- rownames(rF)[rF$pvalue >= 0.10 & rF$pvalue <= 0.95 & rF$baseMean >= 25]
  mid <- setdiff(mid, catRows)
  add(head(mid[order(-res$baseMean[mid])], 140), "mid-p-background")
  add(head(setdiff(rownames(up)[order(up$padj)], catRows), 20), "top-DE-up")
  add(head(setdiff(rownames(dn)[order(dn$padj)], catRows), 20), "top-DE-down")
  for (i in seq_along(picked2)) {
    rows <- eg2row[picked2DE[[i]]]; rows <- rows[!is.na(rows)]
    add(head(rows[order(-res$baseMean[rows])], 30), paste0("GO-DE-member-", picked2[i]))
  }
  add(head(setdiff(rownames(res)[is.na(egv)], catRows), 10), "no-annotation-edge")
  st2 <- stable[!(rownames(stable) %in% catRows), ]
  add(head(rownames(st2)[order(-st2$baseMean)], 15), "stable-background")
  if (length(picks) < 300)
    add(sample(setdiff(rownames(res), c(picks, catRows)), min(300 - length(picks),
        length(setdiff(rownames(res), c(picks, catRows))))), "random-fill")
  list(rows = picks[seq_len(min(300, length(picks)))], why = why)
}

GOgate <- NULL
picked2 <- character(0); picked2DE <- list()
for (iter in 1:3) {
  rF <- validate(final)
  fixDE <- rownames(rF)[rF$padj < 0.05 & abs(rF$log2FoldChange) >= 1 &
                        rF$baseMean >= 20 & rF$pvalue <= 0.990]
  cat(sprintf("ITER %d | fixture DE: %d\n", iter, length(fixDE)))
  fixEG <- egv[fixDE]; fixEG <- fixEG[!is.na(fixEG)]
  pairsFix <- g2c[fixEG]
  if (iter == 1) {
    catSize <- table(unlist(g2c, use.names = FALSE))
    nFix <- sort(table(unlist(pairsFix)), decreasing = TRUE)
    candFix <- names(nFix)[nFix >= 6 & as.integer(catSize[names(nFix)]) <= 900]
    if (length(candFix) < 4) candFix <- names(nFix)[nFix >= 6]
    for (g in candFix) {
      mem <- names(pairsFix)[vapply(pairsFix, function(v) g %in% v, logical(1))]
      if (length(picked2)) {
        ov <- max(vapply(picked2DE, function(p) length(intersect(p, mem)), integer(1)))
        if (ov / length(mem) > 0.7) next
      }
      picked2 <- c(picked2, g); picked2DE[[length(picked2) + 1L]] <- mem
      if (length(picked2) == 4) break
    }
  } else {
    for (i in seq_along(picked2)) {
      mem <- names(pairsFix)[vapply(pairsFix, function(v) picked2[i] %in% v, logical(1))]
      if (length(mem) >= 5) picked2DE[[i]] <- mem
    }
  }
  cat("ITER", iter, "categories:", paste(picked2, collapse = " "), "\n")
  catEG <- unlist(lapply(picked2, function(g) idxAll[[g]]), use.names = FALSE)
  catRows <- rownames(res)[!is.na(egv) & egv %in% catEG]
  bf <- build_final(picked2, picked2DE, catRows, rF)
  final <- bf$rows; why <- bf$why
  GOgate <- gate(final)
  if (!is.null(GOgate) && nrow(GOgate) >= 3) break
}
if (is.null(GOgate) || nrow(GOgate) < 3)
  stop("gate failed: package produced fewer than 3 enriched GO rows")

# ship
egf <- egv[final]
ZebrafishFixture <- list(
  counts  = as.matrix(cnt[final, ]),
  meta    = meta,
  lengths = setNames(round(as.numeric(len[final])), final),
  idmap   = data.frame(transcript = final, gene = egf,
                       symbol = as.character(sym_col[final]), stringsAsFactors = FALSE),
  gene2cat = g2c[intersect(names(g2c), egf[!is.na(egf)])],
  why     = setNames(why[seq_len(min(length(why), length(final)))], final))
dir.create("data", showWarnings = FALSE)
save(ZebrafishFixture, file = "data/ZebrafishFixture.rda", compress = "xz")
cat("saved data/ZebrafishFixture.rda:", format(file.size("data/ZebrafishFixture.rda")/1024), "KB\n")
