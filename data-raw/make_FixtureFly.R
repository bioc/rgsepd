# Builds data/FlyFixture.rds : a curated pasilla mini-dataset (Drosophila
# melanogaster, treated vs untreated, 3v3) for the SummarizedExperiment /
# idmap / gene2cat importer examples and tests.
#
# Source data (all build-time only; none ships in the tarball):
#   counts   pasilla package extdata (pasilla_gene_counts.tsv,
#            pasilla_sample_annotation.csv)  [Bioconductor, GPL3]
#   symbols  mygene.info v3 query, scopes=flybase  (one-time HTTPS calls;
#            current org.Dr.eg.db is zebrafish, so no local FlyBase map)
#   lengths  pasilla extdata DEXSeq GFF, summed exonic bases per gene
#
# Run from the package root, after installing the development rgsepd into
# the build library:
#   Rscript data-raw/make_FixtureFly.R
#
# Curation rules (why these 300 rows):
#   - categories pinned by fixture-level DE density under the exact package
#     statistics (lfcThreshold + lfcShrink + Annote universe), specificity
#     cap 1700 members: pasilla's honest NMD story is the membrane
#     super-family, so membrane terms are admitted but cytoplasm/nucleus
#     giants are not
#   - DE members only per category; category members excluded from all
#     background so numInCat stays tight
#   - mid-p genes (0.10 <= pvalue <= 0.95, baseMean >= 25) are the only
#     non-DE class surviving the Annote writer's pval<=0.99 drop; they keep
#     the DE baseline honest
#   - final gate: a real GSEPD_Process run must yield >= 3 enriched GO rows
#
# Size policy: counts are integers, lengths rounded to whole bases, the
# float result tables stay out of the shipped object; saved with xz.
# Not shipped: .Rbuildignore excludes data-raw/.

suppressMessages({library(DESeq2); library(goseq); library(httr); library(jsonlite)})
root <- normalizePath(".")

E <- system.file("extdata", package = "pasilla")
cnt <- read.table(file.path(E, "pasilla_gene_counts.tsv"), header = TRUE,
                  row.names = 1, sep = "\t")
ann <- read.csv(file.path(E, "pasilla_sample_annotation.csv"), row.names = 1)
rownames(ann) <- sub("fb$", "", rownames(ann))
cnt <- cnt[, rownames(ann)]
grp <- sub("[0-9]+.*", "", rownames(ann))
meta <- data.frame(Sample = colnames(cnt), Condition = grp, row.names = colnames(cnt))

keep <- rowSums(cnt >= 5) >= 3
dds <- DESeqDataSetFromMatrix(as.matrix(cnt[keep, ]),
                              meta[colnames(cnt), , drop = FALSE], design = ~ Condition)
dds$Condition <- relevel(factor(dds$Condition), "untreated")
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds, contrast = c("Condition", "treated", "untreated")))
res <- res[!is.na(res$padj), ]
cat("universe genes:", nrow(res), " padj<0.05:", sum(res$padj < 0.05), "\n")

# ---- annotation: FBgn -> symbol + GO via mygene.info (chunked) ----
getmap <- function(fbgns) {
  chunks <- split(fbgns, ceiling(seq_along(fbgns) / 400))
  do.call(rbind, lapply(names(chunks), function(i) {
    ch <- chunks[[i]]
    r <- POST("https://mygene.info/v3/query",
              body = paste0("q=", paste(ch, collapse = ","),
                            "&scopes=flybase&fields=symbol,entrezgene,go&type=gene"),
              encode = "raw", content_type("application/x-www-form-urlencoded"))
    j <- fromJSON(content(r, as = "text", encoding = "UTF-8"), simplifyVector = FALSE)
    rows <- vapply(j, function(rec) {
      sy <- if (is.null(rec$symbol)) NA_character_ else rec$symbol
      g <- rec$go
      ids <- character(0)
      if (!is.null(g) && is.list(g)) for (ont in c("BP", "CC", "MF")) {
        d <- g[[ont]]
        if (length(d)) ids <- c(ids, vapply(d, function(e)
                     if (is.list(e) && length(e[["id"]])) as.character(e[["id"]]) else "",
                     character(1)))
      }
      paste(c(rec$query, sy, paste(ids[grepl("^GO:", ids)], collapse = ";")), collapse = "\t")
    }, character(1))
    tab <- do.call(rbind, strsplit(rows, "\t", fixed = TRUE))
    data.frame(FLYBASE = tab[, 1], SYMBOL = tab[, 2],
               GO = ifelse(nchar(tab[, 3]) > 0, tab[, 3], ""),
               stringsAsFactors = FALSE)
  }))
}
maps <- getmap(rownames(res))
maps <- maps[!duplicated(maps$FLYBASE), ]
maps$SYMBOL[maps$SYMBOL == "NA"] <- NA
sym <- maps$SYMBOL[match(rownames(res), maps$FLYBASE)]
gostr <- maps$GO[match(rownames(res), maps$FLYBASE)]
gostr[is.na(gostr)] <- ""

# ---- gene lengths: summed exon bases from the pasilla DEXSeq GFF ----
gff <- read.table(file.path(E, "Dmel.BDGP5.25.62.DEXSeq.chr.gff"),
                  sep = "\t", stringsAsFactors = FALSE, quote = "")
ex <- gff[gff$V3 == "exonic_part", ]
pid <- sub('.*gene_id +"([A-Za-z0-9._-]+)".*', "\\1", ex$V9)
lenTab <- tapply(ex$V5 - ex$V4 + 1, pid, sum)
len <- setNames(as.numeric(lenTab[rownames(res)]), rownames(res))
len[is.na(len) | len < 50] <- median(len, na.rm = TRUE)

g2c <- strsplit(gostr, ";"); names(g2c) <- rownames(res)
g2c <- lapply(g2c, function(v) v[nzchar(v) & grepl("^GO:", v)])

# ---- DE pool under the pipeline's own floors ----
DE <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 1 & res$baseMean >= 20, ]
cat("universe DE pool:", nrow(DE), "\n")

# ---- category ranking by DE density ----
pairsDE <- stack(setNames(g2c[rownames(DE)], rownames(DE)))
pairsAll <- stack(setNames(g2c, rownames(res)))
for (p in list(pairsDE, pairsAll)) { colnames(p) <- c("cat", "gene")
  p$cat <- as.character(p$cat); p$gene <- as.character(p$gene) }
colnames(pairsDE) <- c("cat", "gene"); pairsDE$cat <- as.character(pairsDE$cat); pairsDE$gene <- as.character(pairsDE$gene)
colnames(pairsAll) <- c("cat", "gene"); pairsAll$cat <- as.character(pairsAll$cat); pairsAll$gene <- as.character(pairsAll$gene)
nDEcat <- table(pairsDE$cat); nAllcat <- table(pairsAll$cat)
common <- names(nDEcat)[names(nDEcat) %in% names(nAllcat)]
tab <- data.frame(cat = common, nDE = as.integer(nDEcat[common]),
                  nUniverse = as.integer(nAllcat[common]), stringsAsFactors = FALSE)
tab$ratio <- tab$nDE / tab$nUniverse
tab <- tab[tab$nDE >= 12, ]
tab <- tab[order(-tab$ratio, -tab$nDE), ]
idxDE <- split(pairsDE$gene, pairsDE$cat)
idxAll <- split(pairsAll$gene, pairsAll$cat)

# ---- package-mirror DESeq on a candidate row set ----
validate <- function(final) {
  cntF <- as.matrix(cnt[final, ])
  cntF <- cntF[rowSums(cntF) > 0, , drop = FALSE]
  ddsF <- DESeqDataSetFromMatrix(cntF, meta[colnames(cntF), , drop = FALSE], design = ~ Condition)
  ddsF$Condition <- relevel(factor(ddsF$Condition), "untreated")
  ddsF <- DESeq(ddsF, quiet = TRUE)
  res0 <- results(ddsF, contrast = c("Condition", "treated", "untreated"), lfcThreshold = 1)
  resF <- as.data.frame(lfcShrink(ddsF, type = "normal",
                                  contrast = c("Condition", "treated", "untreated"), res = res0))
  resF$pvalue[is.na(resF$pvalue)] <- 1
  resF$padj[is.na(resF$padj)] <- 1
  resF
}

# ---- final gate: the real pipeline must produce >= 3 enriched rows ----
gate <- function(final) {
  suppressMessages(library(rgsepd)); suppressMessages(library(SummarizedExperiment))
  cntF <- as.matrix(cnt[final, ])
  gr <- GRanges(seqnames = rep("chrF", nrow(cntF)),
                ranges = IRanges(start = seq_len(nrow(cntF)), width = 1L),
                exonic_length = as.numeric(len[final]))
  se <- SummarizedExperiment(cntF,
        colData = DataFrame(Sample = rownames(meta), Condition = meta$Condition,
                            row.names = rownames(meta)),
        rowRanges = gr)
  idmap <- data.frame(transcript = final, gene = final,
                      symbol = sym[match(final, rownames(res))], stringsAsFactors = FALSE)
  G <- GSEPD_INIT(se = se, idmap = idmap, gene2cat = g2c[final], write_files = FALSE)
  G <- GSEPD_ChangeOutput(G, tempfile())
  G <- suppressWarnings(suppressMessages(GSEPD_ChangeConditions(G, c("untreated", "treated"))))
  G$MaxGenesInSet <- 150
  G <- suppressWarnings(suppressMessages(GSEPD_Process(G)))
  go <- resultTable(G$result, "go")
  cat("PACKAGE GATE | GO rows:", nrow(go), "\n")
  if (nrow(go)) print(go[, c("category", "over_represented_padj", "numDEInCat", "numInCat")])
  go
}

# ---- stage 1: universe-ratio candidate fixture ----
set.seed(43)
picks <- character(0); why <- character(0)
add <- function(ids, reason) { ids <- setdiff(ids, picks); picks <<- c(picks, ids); why <<- c(why, rep(reason, length(ids))) }
up <- DE[DE$log2FoldChange > 0, ]; dn <- DE[DE$log2FoldChange < 0, ]
add(head(rownames(up)[order(up$padj)], 30), "top-DE-up")
add(head(rownames(dn)[order(dn$padj)], 30), "top-DE-down")
picked <- character(0); pickedDE <- list()
for (g in tab$cat) {
  mem <- idxDE[[g]]
  if (length(picked)) {
    ov <- max(vapply(pickedDE, function(p) length(intersect(p, mem)), integer(1)))
    if (ov / length(mem) > 0.7) next
  }
  picked <- c(picked, g); pickedDE[[length(picked) + 1L]] <- mem
  if (length(picked) == 5) break
}
for (i in seq_along(picked)) {
  mem <- pickedDE[[i]]
  mem <- mem[order(match(mem, rownames(DE)[order(DE$pvalue)]))]
  add(head(mem, 30), paste0("GO-DE-member-", picked[i]))
}
add(head(rownames(res)[!nzchar(gostr)], 10), "no-annotation-edge")
stable <- res[!(rownames(res) %in% rownames(DE)) & res$baseMean > 100, ]
add(head(rownames(stable)[order(-stable$baseMean)], 60), "stable-background")
if (length(picks) < 300)
  add(sample(setdiff(rownames(res), picks), min(300 - length(picks),
      length(setdiff(rownames(res), picks)))), "random-fill")
final <- picks[seq_len(min(300, length(picks)))]

# ---- stage 2: pin categories from fixture-level density; iterate
# seed -> package gate (max 3), refreshing members to those that transfer ----
build_final <- function(picked2, picked2DE, catMembers, rF) {
  picks <- character(0); why <- character(0)
  add <- function(ids, reason) { ids <- setdiff(ids, picks); picks <<- c(picks, ids); why <<- c(why, rep(reason, length(ids))) }
  midp <- rownames(rF)[rF$pvalue >= 0.10 & rF$pvalue <= 0.95 & rF$baseMean >= 25]
  add(head(setdiff(midp, catMembers)[order(-rF$baseMean[setdiff(midp, catMembers)])], 140),
      "mid-p-background")
  add(head(setdiff(rownames(up)[order(up$padj)], catMembers), 20), "top-DE-up")
  add(head(setdiff(rownames(dn)[order(dn$padj)], catMembers), 20), "top-DE-down")
  for (i in seq_along(picked2)) {
    mem <- picked2DE[[i]]
    mem <- mem[order(-res$baseMean[mem])]
    add(head(mem, 30), paste0("GO-DE-member-", picked2[i]))
  }
  add(head(setdiff(rownames(res)[!nzchar(gostr)], catMembers), 10), "no-annotation-edge")
  st2 <- stable[!(rownames(stable) %in% catMembers), ]
  add(head(rownames(st2)[order(-st2$baseMean)], 15), "stable-background")
  if (length(picks) < 300)
    add(sample(setdiff(rownames(res), c(picks, catMembers)), min(300 - length(picks),
        length(setdiff(rownames(res), c(picks, catMembers))))), "random-fill")
  list(rows = picks[seq_len(min(300, length(picks)))], why = why)
}

GOgate <- NULL
picked2 <- character(0); picked2DE <- list()
for (iter in 1:3) {
  rF <- validate(final)
  fixDE <- rownames(rF)[rF$padj < 0.05 & abs(rF$log2FoldChange) >= 1 &
                        rF$baseMean >= 20 & rF$pvalue <= 0.990]
  cat(sprintf("ITER %d | fixture DE: %d\n", iter, length(fixDE)))
  pairsFix <- stack(setNames(g2c[fixDE], fixDE))
  colnames(pairsFix) <- c("cat", "gene")
  pairsFix$cat <- as.character(pairsFix$cat); pairsFix$gene <- as.character(pairsFix$gene)
  nFix <- sort(table(pairsFix$cat), decreasing = TRUE)
  if (iter == 1) {
    catSize <- table(unlist(g2c, use.names = FALSE))
    candFix <- names(nFix)[nFix >= 6 & as.integer(catSize[names(nFix)]) <= 1700]
    if (length(candFix) < 4) candFix <- names(nFix)[nFix >= 6]
    for (g in candFix) {
      mem <- as.character(pairsFix$gene[pairsFix$cat == g])
      if (length(picked2)) {
        ov <- max(vapply(picked2DE, function(p) length(intersect(p, mem)), integer(1)))
        if (ov / length(mem) > 0.7) next
      }
      picked2 <- c(picked2, g); picked2DE[[length(picked2) + 1L]] <- mem
      if (length(picked2) == 4) break
    }
  } else {
    for (i in seq_along(picked2)) {
      mem <- as.character(pairsFix$gene[pairsFix$cat == picked2[i]])
      if (length(mem) >= 5) picked2DE[[i]] <- mem
    }
  }
  cat("ITER", iter, "categories:", paste(picked2, collapse = " "), "\n")
  catMembers <- unlist(lapply(picked2, function(g) idxAll[[g]]), use.names = FALSE)
  bf <- build_final(picked2, picked2DE, catMembers, rF)
  final <- bf$rows; why <- bf$why
  GOgate <- gate(final)
  if (!is.null(GOgate) && nrow(GOgate) >= 3) break
}
if (is.null(GOgate) || nrow(GOgate) < 3)
  stop("gate failed: package produced fewer than 3 enriched GO rows")

# ---- ship: slim object only (no float tables), integer lengths, xz ----
FlyFixture <- list(
  counts   = as.matrix(cnt[final, ]),
  meta     = meta,
  lengths  = setNames(round(as.numeric(len[final])), final),
  idmap    = data.frame(transcript = final, gene = final,
                        symbol = sym[match(final, rownames(res))],
                        stringsAsFactors = FALSE),
  gene2cat = g2c[final],
  why      = setNames(why[seq_len(min(length(why), length(final)))], final))
dir.create("data", showWarnings = FALSE)
save(FlyFixture, file = "data/FlyFixture.rda", compress = "xz")
cat("saved data/FlyFixture.rda:", format(file.size("data/FlyFixture.rda")/1024), "KB\n")
