# Builds data/MouseFixture.rds : a curated GSE330033 mini-dataset (Mus
# musculus, NLK-knockout vs wild-type T cells, 4v4) for the importer
# examples and tests.
#
# Source data (build-time only; none ships in the tarball):
#   counts   GEO GSE330033 supplementary GSE330033_gene_count_NLK_TILs.csv.gz
#            https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330033/suppl/
#            (semicolon-separated; gene_id, gene_length and symbol columns;
#            sample columns V159_wt3/5/7/8 vs V159_NLK2/9/30/50)
#   annot.   org.Mm.eg.db (build-time; ENSEMBL -> ENTREZID -> GO)
#   lengths  the file's own gene_length column -- the no-genome-string
#            design: goseq bias comes from imported data, not a database
#
# Run from the package root:
#   Rscript data-raw/make_FixtureMouse.R
#
# Curation: 60 top-DE-up + 60 top-DE-down + 40 DE members for each of 4
# enriched categories (DE-only seeding keeps numInCat tight) + 10
# no-annotation edge rows + 90 stable high-expression background + fill.
# Final gate: a real GSEPD_Process run must yield >= 3 enriched GO rows
# (this fixture reaches 5).
#
# Size policy: integer counts, integer lengths, no float tables, xz.

suppressMessages({library(DESeq2); library(goseq); library(AnnotationDbi);
                  library(org.Mm.eg.db)})
CSV <- file.path(tempdir(), "GSE330033_gene_count_NLK_TILs.csv.gz")
if (!file.exists(CSV))
  download.file(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/",
                       "GSE330033/suppl/GSE330033_gene_count_NLK_TILs.csv.gz"),
                CSV, mode = "wb", quiet = TRUE)

raw <- read.csv(CSV, sep = ";", stringsAsFactors = FALSE, check.names = FALSE)
cnt.cols <- grep("^V159_", colnames(raw), value = TRUE)
wt  <- cnt.cols[grepl("_wt[0-9]+$", cnt.cols)]
nlk <- cnt.cols[grepl("_NLK[0-9]+$", cnt.cols)]
stopifnot(length(wt) == 4, length(nlk) == 4)
cnt <- as.matrix(raw[, c(wt, nlk)]); storage.mode(cnt) <- "integer"
rownames(cnt) <- raw$gene_id
meta <- data.frame(Sample = colnames(cnt),
                   Condition = c(rep("wt", 4), rep("NLK", 4)),
                   row.names = colnames(cnt))
gl <- setNames(as.numeric(raw$gene_length), raw$gene_id)

keep <- rowSums(cnt >= 5) >= 4
dds <- DESeqDataSetFromMatrix(cnt[keep, ], meta, design = ~ Condition)
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds, contrast = c("Condition", "NLK", "wt")))
res <- res[!is.na(res$padj), ]
cat("universe genes:", nrow(res), " DE both:", sum(res$padj < 0.05 & abs(res$log2FoldChange) > 1), "\n")

maps <- suppressMessages(select(org.Mm.eg.db, keys = rownames(res),
                                keytype = "ENSEMBL", columns = c("ENTREZID", "SYMBOL")))
maps <- maps[!duplicated(maps$ENSEMBL), ]
entrez <- maps$ENTREZID[match(rownames(res), maps$ENSEMBL)]
res$entrez <- entrez
res$symbol <- maps$SYMBOL[match(rownames(res), maps$ENSEMBL)]

# EG-keyed gene2cat (dedup: two ENSEMBL ids can share one Entrez gene)
gomap <- suppressMessages(select(org.Mm.eg.db, keys = sort(unique(na.omit(as.character(entrez)))),
                                 keytype = "ENTREZID", columns = c("GO", "ONTOLOGY")))
gomap <- gomap[gomap$ONTOLOGY %in% c("CC","BP","MF") & !is.na(gomap$GO), ]
g2c <- split(as.character(gomap$GO), as.character(gomap$ENTREZID))
g2c <- lapply(g2c, unique)

# universe goseq (for category selection), lengths from the data itself
ok <- !is.na(entrez)
deg <- setNames(as.integer(res$padj[ok] < 0.05 & abs(res$log2FoldChange[ok]) > 1),
                as.character(entrez[ok]))
ddup <- !duplicated(names(deg))
deg <- deg[ddup]
lenE <- setNames(as.numeric(gl[maps$ENSEMBL[ok]]), as.character(entrez[ok]))
names(lenE) <- as.character(entrez[ok])
lenE[is.na(lenE) | lenE < 1] <- median(lenE, na.rm = TRUE)
lenE <- lenE[names(deg)]
GOres <- goseq(nullp(deg, bias.data = lenE), gene2cat = g2c[names(deg)],
               use_genes_without_cat = TRUE, test.cats = c("GO:CC","GO:BP","GO:MF"))
GOres <- GOres[order(GOres$over_represented_pvalue), ]
GOsig <- head(GOres[GOres$over_represented_pvalue < 0.001 & GOres$numDEInCat >= 20, ], 4)
cat("seeded categories:", paste(GOsig$category, collapse = " "), "\n")

# ---- curation ----
set.seed(42)
DE <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 1, ]
picks <- character(0); why <- character(0)
add <- function(ids, reason) { ids <- setdiff(ids, picks); picks <<- c(picks, ids); why <<- c(why, rep(reason, length(ids))) }
up <- DE[DE$log2FoldChange > 0, ]; dn <- DE[DE$log2FoldChange < 0, ]
add(head(rownames(up)[order(up$padj)], 60), "top-DE-up")
add(head(rownames(dn)[order(dn$padj)], 60), "top-DE-down")
for (go in GOsig$category) {
  gids <- as.character(suppressMessages(select(org.Mm.eg.db, keys = go,
            keytype = "GOALL", columns = "ENTREZID"))$ENTREZID)
  members <- rownames(res)[res$entrez %in% gids]
  dem <- intersect(rownames(DE), members)
  dem <- dem[order(match(dem, rownames(res)[order(res$pvalue)]))]
  add(head(dem, 40), paste0("GO-DE-member-", go))
}
add(head(rownames(res)[is.na(res$entrez)], 10), "no-annotation-edge")
# the driver gene of the experiment, even though its symbol cell is blank in
# the GEO file and its own knockdown is modest: examples show it directly
add("ENSMUSG00000017376", "driver-gene-Nlk")
stable <- res[!(rownames(res) %in% rownames(DE)) & res$baseMean > 500, ]
add(head(rownames(stable)[order(-stable$baseMean)], 90), "stable-background")
if (length(picks) < 300)
  add(sample(setdiff(rownames(res), picks), min(300 - length(picks),
      length(setdiff(rownames(res), picks)))), "random-fill")
final <- picks[seq_len(min(300, length(picks)))]

# ---- final gate: the real pipeline must produce >= 3 enriched rows ----
gate <- function(final) {
  suppressMessages(library(rgsepd)); suppressMessages(library(SummarizedExperiment))
  cntF <- cnt[final, ]
  gr <- GRanges(seqnames = rep("chrMm", nrow(cntF)),
                ranges = IRanges(start = seq_len(nrow(cntF)), width = 1L),
                exonic_length = as.numeric(gl[final]))
  se <- SummarizedExperiment(cntF,
        colData = DataFrame(Sample = rownames(meta), Condition = meta$Condition,
                            row.names = rownames(meta)),
        rowRanges = gr)
  egf <- res$entrez[match(final, rownames(res))]
  idmap <- data.frame(transcript = final, gene = egf,
                      symbol = res$symbol[match(final, rownames(res))],
                      stringsAsFactors = FALSE)
  G <- GSEPD_INIT(se = se, idmap = idmap,
                  gene2cat = g2c[intersect(names(g2c), egf[!is.na(egf)])],
                  write_files = FALSE)
  G <- GSEPD_ChangeOutput(G, tempfile())
  G <- suppressWarnings(suppressMessages(GSEPD_ChangeConditions(G, c("NLK", "wt"))))
  G$MaxGenesInSet <- 150
  G <- suppressWarnings(suppressMessages(GSEPD_Process(G)))
  go <- resultTable(G$result, "go")
  cat("PACKAGE GATE | GO rows:", nrow(go), "\n")
  if (nrow(go)) print(go[, c("category", "over_represented_padj", "numDEInCat", "numInCat")])
  go
}
GOgate <- gate(final)
if (is.null(GOgate) || nrow(GOgate) < 3)
  stop("gate failed: package produced fewer than 3 enriched GO rows")

# ship
egf <- res$entrez[match(final, rownames(res))]
MouseFixture <- list(
  counts  = cnt[final, ],
  meta    = meta,
  lengths = setNames(round(as.numeric(gl[final])), final),
  idmap   = data.frame(transcript = final, gene = egf,
                       symbol = res$symbol[match(final, rownames(res))],
                       stringsAsFactors = FALSE),
  gene2cat = g2c[intersect(names(g2c), egf[!is.na(egf)])],
  why     = setNames(why[seq_len(min(length(why), length(final)))], final))
dir.create("data", showWarnings = FALSE)
save(MouseFixture, file = "data/MouseFixture.rda", compress = "xz")
cat("saved data/MouseFixture.rda:", format(file.size("data/MouseFixture.rda")/1024), "KB\n")
