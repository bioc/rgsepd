

#later when I want 'global' variables in the rgsepd code, theyll be stored under pkg_globals
pkg_globals <- new.env();


# the hash table package is going away in 2022 and we need to replace its functionality
# vectorized env fill: ~3x faster than the per-key loop (measured 0.96s vs 1.77s for
# the five caches), same contents; NA keys are dropped, as the loop's NA key was an error.
hash <- function(keys, values){
  ht1 <- new.env(hash=TRUE)
  stopifnot(length(keys) == length(values))
  keep <- !is.na(keys)
  list2env(setNames(as.list(values[keep]), keys[keep]), envir = ht1)
  ht1
}


# find the syntax for some kind of local/global variables here
# http://stackoverflow.com/questions/12598242/global-variables-in-packages-in-r

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(sprintf("Loading R/GSEPD %s",packageDescription("rgsepd")$Version))
}

# The human gene name caches used to be built by .onAttach on every
# library(rgsepd), which was slow and printed AnnotationDbi select()
# messages that R CMD check flagged as unsuppressable startup output.
# They are built lazily on first use instead.
#
# The org.Hs.eg.db read is the slow part, so it is cached separately from the
# tables built from it: REFSEQ rows back R2H/R2E/H2R, ENTREZID rows back E2H/H2E.
# A request pays for one table and the data behind it, not all five tables -
# DisplayName("NM_005228") alone went 3.74s -> 1.55s measured on this Mac.
.cacheData <- function(kind){
  if(!exists(kind, envir=pkg_globals, inherits=FALSE)){
    message("rgsepd: reading human gene names from org.Hs.eg.db (", kind, " keys)")
    if(kind == "REFSEQ"){
      RefSeqs <- grep("^N[MR]_",
                      AnnotationDbi::keys(org.Hs.eg.db,keytype="REFSEQ"),
                      value=TRUE)
      lookedup <- suppressMessages(select(org.Hs.eg.db,keytype="REFSEQ",
                          keys=RefSeqs, multiVals="first",
                          columns=c('SYMBOL','ENTREZID')))
      assign("REFSEQ", list(keys=RefSeqs, symbol=lookedup$SYMBOL,
                            entrez=lookedup$ENTREZID), pkg_globals)
    } else {
      Egs <- AnnotationDbi::keys(org.Hs.eg.db,keytype="ENTREZID")
      lookedup <- suppressMessages(select(org.Hs.eg.db,keytype="ENTREZID",
                          keys=Egs, multiVals="first",
                          columns=c('SYMBOL')))
      assign("ENTREZID", list(keys=Egs, symbol=lookedup$SYMBOL), pkg_globals)
    }
  }
  get(kind, envir=pkg_globals)
}

# get one named cache (R2H, R2E, H2R, E2H, H2E), building the one asked for on first use
.getCache <- function(name) {
  if(!exists(name, envir=pkg_globals, inherits=FALSE)){
    cache <- switch(name,
      "R2H" = { d <- .cacheData("REFSEQ");   hash(d$keys, d$symbol) },
      "R2E" = { d <- .cacheData("REFSEQ");   hash(d$keys, d$entrez) },
      "H2R" = { d <- .cacheData("REFSEQ");   hash(d$symbol, d$keys) },
      "E2H" = { d <- .cacheData("ENTREZID"); hash(d$keys, d$symbol) },
      "H2E" = { d <- .cacheData("ENTREZID"); hash(d$symbol, d$keys) },
      stop("rgsepd: no such gene name cache: ", name))
    assign(name, cache, pkg_globals)
  }
  get(name, envir=pkg_globals)
}


## function definitions for GSEPD
## will run DESEQ and will run GOSeq
##then merge results, and process into GeneSetEnrichmentProfileDisplay

DESEQ_RFile <- function(G)  
  file.path(G$Output_Folder, paste0("DESEQ.RES.",G$C2T[1],".",G$C2T[2],".csv"))
DESEQ_AFile <- function(G)  
  file.path(G$Output_Folder, paste0("DESEQ.RES.",G$C2T[1],".",G$C2T[2],".Annote.csv"))
DESEQ_AFFile <- function(G)  
  file.path(G$Output_Folder, paste0("DESEQ.RES.",G$C2T[1],".",G$C2T[2],".Annote_Filter.csv"))
GSEPD_GOFile <- function(G)  
  file.path(G$Output_Folder, paste0("GOSEQ.RES.",G$C2T[1],".",G$C2T[2],".GO.csv"))
GSEPD_GOUpFile <- function(G)  
  file.path(G$Output_Folder, paste0("GOSEQ.RES.",G$C2T[1],".",G$C2T[2],".GO-UP.csv"))
GSEPD_GODownFile <- function(G)  
  file.path(G$Output_Folder, paste0("GOSEQ.RES.",G$C2T[1],".",G$C2T[2],".GO-DOWN.csv"))
GSEPD_GO2File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.RES.",G$C2T[1],".",G$C2T[2],".GO2.csv"))
GSEPD_MFile <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.RES.",G$C2T[1],".",G$C2T[2],".MERGE.csv"))
GSEPD_HMA_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.HMA.",G$C2T[1],".",G$C2T[2],".pdf"))
DESEQ_CountsFile <- function(G)
  file.path(G$Output_Folder, paste0("DESEQ.counts.",G$C2T[1],".",G$C2T[2],".csv"))
GSEPD_Seg_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.Segregation_P.",G$C2T[1],".",G$C2T[2],".csv"))
GSEPD_HMACSV_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.HMA.",G$C2T[1],".",G$C2T[2],".csv"))
#new for 2016, let's calculate the distance to each centroid. 
GSEPD_HMG_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.HMG.",G$C2T[1],".",G$C2T[2],".pdf"))
GSEPD_HMG1CSV_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.HMG1.",G$C2T[1],".",G$C2T[2],".csv"))
GSEPD_HMG2CSV_File <- function(G)
  file.path(G$Output_Folder, paste0("GSEPD.HMG2.",G$C2T[1],".",G$C2T[2],".csv"))


FileMerge<-function(GSEPD){
  
  if(!GSEPD$QUIET)Message_Generate(GSEPD_MFile(GSEPD))
  
  data.GO <- readGSEPD(GSEPD,"go",GSEPD_GOFile(GSEPD),as.is=TRUE,header=TRUE)
  sGO1<-subset(data.GO[,c("category","over_represented_padj","Term")] , 
                   data.GO$over_represented_padj < (GSEPD$LIMIT$GO_PVAL * 1.25));
  sGO1$GOSEQ_DEG_Type <- rep("Mix", nrow(sGO1)) ; rm(data.GO)
  data.GO <- readGSEPD(GSEPD,"go_up",GSEPD_GOUpFile(GSEPD),as.is=TRUE,header=TRUE)
  sGO2<-subset(data.GO[,c("category","over_represented_padj","Term")] , 
               data.GO$over_represented_padj < (GSEPD$LIMIT$GO_PVAL * 1.25));
  sGO2$GOSEQ_DEG_Type <- rep("Up", nrow(sGO2)) ; rm(data.GO)
  data.GO <- readGSEPD(GSEPD,"go_down",GSEPD_GODownFile(GSEPD),as.is=TRUE,header=TRUE)
  sGO3<-subset(data.GO[,c("category","over_represented_padj","Term")] , 
               data.GO$over_represented_padj < (GSEPD$LIMIT$GO_PVAL * 1.25));
  sGO3$GOSEQ_DEG_Type <- rep("Down", nrow(sGO3)) ; rm(data.GO)
  
  sdata.GO <- rbind(sGO3,sGO2,sGO1) ; rm(sGO1,sGO2,sGO3)
  sdata.GO <- subset(sdata.GO, !duplicated(sdata.GO$category)) 
  
  data.GO2 <- readGSEPD(GSEPD,"go2",GSEPD_GO2File(GSEPD),as.is=TRUE,header=TRUE)
  
  tcats <- table(data.GO2$category)
  cats<-unique(data.GO2$category)
  cats=setdiff(cats,names(tcats)[tcats<GSEPD$MinGenesInSet | tcats>GSEPD$MaxGenesInSet])
  cats <- unique(c(cats,GSEPD$Force_GO_Include))

  mdata<-merge(sdata.GO, data.GO2, by.x="category",by.y="category")
  mdata<-subset(mdata, mdata$category %in% cats,
                select=c("category", "over_represented_padj.x","Term.x","GOSEQ_DEG_Type","HGNC", "LOG2.X.Y.","REFSEQ",
                         GSEPD$C2T[1],GSEPD$C2T[2], "PVAL","PADJ") )
  GSEPD <- writeGSEPDcsv(GSEPD,"merge",mdata,GSEPD_MFile(GSEPD))   # -> GSEPD with table stashed
}


# the custom header line of the .Annote / .Annote_Filter files, in one place:
# the writer emits it verbatim, the in-run memory copy carries it through
# check.names mangling (like any reader of the file sees), and the collector
# restores the verbatim form for exportGSEPD round-trip fidelity.
AnnoteColumns <- function(G)
  c("REFSEQ","baseMean",G$C2T[1],G$C2T[2],"(X/Y)","LOG2(X/Y)","lfcSE","PVAL","PADJ","HGNC","ENTREZ")

## ---- TF-4: rounded CSV rendering + full-precision in-memory tables ----
# Files are human presentation (significant digits); analysis truth lives in
# G$mem keyed by table name, carrying the SAME shape a downstream read.csv()
# of that file would produce (including check.names mangled column names),
# so memory-first readers are drop-in equivalent to file parsing.

roundSignif <- function(df, sigfig) {
  if (is.null(sigfig)) return(df)
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(v) signif(v, digits = sigfig))
  df
}

# per-table rendering digits (TF-4 decision menu): stats tables render at
# G$CSV_SIGFIG (NULL = full precision); the 3-digit projection/gene tables
# keep their 2014 convention at 3 even in full-precision mode.
csvSigfig <- function(G, key) {
  if (key %in% c("alpha", "beta", "hmg1", "hmg2", "go2")) return(3L)
  G$CSV_SIGFIG
}

# write rounded CSV and stash the full-precision table into G$mem.
# as.data.frame first: a matrix written by write.csv parses back as a
# data.frame (readers use $ semantics), and vapply/subset over a matrix
# iterates CELLS, not columns -- the frame form keeps rounding 2-D.
writeGSEPDcsv <- function(G, key, df, file, sigfig = csvSigfig(G, key), ...) {
  df <- as.data.frame(df)
  write.csv(roundSignif(df, sigfig), file, ...)
  G$mem[[key]] <- df
  invisible(G)
}

# same, for the custom-header write.table outputs (Annote files).
# The memory copy mimics exactly what a read.csv() of the emitted file
# yields: header names through check.names mangling ((X/Y) -> X.Y.),
# and no carried row names (the file discards them).
writeGSEPDtable <- function(G, key, df, file, col.names, sigfig = G$CSV_SIGFIG) {
  write.table(roundSignif(df, sigfig), file, row.names = FALSE, sep = ",",
              col.names = col.names)
  m <- df
  colnames(m) <- make.names(col.names)
  rownames(m) <- NULL
  G$mem[[key]] <- m
  invisible(G)
}

# memory-first read: exact in-run tables beat re-parsing (rounded) files;
# parsing remains the resume path for pre-existing output folders
readGSEPD <- function(G, key, file, ...) {
  if (!is.null(G$mem[[key]])) return(G$mem[[key]])
  read.csv(file, ...)
}

# a table is "available" when it is in memory (this run) or on disk (resume)
hasGSEPD <- function(G, key, file) {
  !is.null(G$mem[[key]]) || file.exists(file)
}

Message_Generate <- function(filename,overwrite=TRUE){
  if(file.exists(filename)){
    if(overwrite)
      message(sprintf("Generating %s, overwriting previous existing version.",filename))
    else
      message(sprintf("Would generate %s, but one is already present.",filename))
  }else{
    message(sprintf("Generating %s",filename))
  }
}

# Graphics devices are userland: in file mode the package opens the named PDF for
# one figure, exactly as it always has; in user-plot mode (a GSEPDResult in hand,
# see .to_device) it opens nothing and the drawing below lands on the device the
# caller has current. Call as a pair: .fig_open() then the drawing code, then
# .fig_close(). Only pipeline summary figures are drawn on device; per-geneset
# and small-variant figures stay PDF files.
.fig_open <- function(file, to_device, width = NULL, height = NULL) {
  if (to_device) return(invisible(NULL))
  # bg="white": R's pdf() default is transparent, which is unreadable in
  # dark-mode viewers; the figures are meant to be shared, not overlaid.
  if (is.null(width)) pdf(file, bg = "white") else pdf(file, width = width, height = height, bg = "white")
  invisible(NULL)
}

.fig_close <- function(to_device) if (!to_device) dev.off()

# The projection alpha scale is anchored at the Group 1 mean (0) and grows
# toward Group 2 (1); axis labels must read in that same order, low to high.
.alphaAxisLabel <- function(Type1, Name, Type2) paste(Type1, Name, Type2, sep=" - ")

#Restrict elements of x to be between two numbers. 
cap<-function(x,L,H){x[x>H]=H;x[x<L]=L;x}

#Volcano Plot:
plotDE <- function( res ) {
  plot( 
    cap(res$log2FoldChange,-7,7), 
    0-log(res$pval,base=10), 
    pch=20, cex=.33, 
    col = ifelse( res$padj < .10, "red", "black" ),
    main=sprintf("Volcano for %d Genes",nrow(res)),
    xlab="Log2 FoldChange",
    ylab="Log10 p-value",
    sub="red points are significant with FDR < 10%")
}


#res is the table prepopulated with $id and other fields NA
LocalDB_Lookup <- function(res, idmap = NULL) 
  merge(res , build_Annotation_Matrix(res$id, idmap = idmap),
        by.x="id", by.y="REFSEQ", all.x=TRUE)


biomaRt_Lookup <- function(res) {  
  message("Converting identifiers with biomart");
  #now subset the table to those we didn't know yet.
  gns=unique( subset(res,is.na(res$ENTREZ))$id)
  #listMarts(host="www.ensembl.org")
  ensembl = useMart("ENSEMBL_MART_ENSEMBL", host="https://www.ensembl.org")
  ensembl = useDataset("hsapiens_gene_ensembl",mart=ensembl)
  attrs=listAttributes(ensembl)
  aa=c("refseq_mrna" , "chromosome_name" , "start_position" ,  "end_position" ,
       "entrezgene_id" ,      "hgnc_symbol",      "description" );
  
  #well of those that start with NM we want to query refseq_mrna
  #and for those that start withj NR we want to query refseq_ncrna
  gnsNM=gns[grep("NM_",gns)]
  if(length(gnsNM)>0){
    message(sprintf("Querying for %d attributes from biomaRt on %d NM numbers", length(aa), length(gnsNM)));
    bmt_NM=getBM(attributes = aa, filters = "refseq_mrna",values=gns[grep("NM_",gns)], mart = ensembl)
    message(sprintf("We got back %d entries, which will be added to the local database.", length(bmt_NM$refseq_mrna)));
    if(nrow(bmt_NM)>0) {
    for(i in 1:length(bmt_NM$refseq_mrna)){
      rightrow=which(res$id==bmt_NM$refseq_mrna[i])[1];
      res$ENTREZ[rightrow] <- as.character(bmt_NM$entrezgene_id[i])
      res$HGNC[rightrow] <- as.character(bmt_NM$hgnc_symbol[i])
      res$LOCUS[rightrow] <- paste(bmt_NM$chromosome_name[i], ":",bmt_NM$start_position[i],"-",bmt_NM$end_position[i],sep="");
      res$DESC[rightrow] <- bmt_NM$description[i]
    } }
  }
  gnsNR=gns[grep("NR_",gns)]
  if(length(gnsNR)>0){
    message(sprintf("Querying for %d attributes from biomaRt on %d NR numbers", length(aa), length(gnsNR)));
    aa[1]="refseq_ncrna";
    bmt_NR=getBM(attributes = aa, filters = "refseq_ncrna",values=gns[grep("NR_",gns)], mart = ensembl)
    message(sprintf("We got back %d entries, which will be added to the local database.", length(bmt_NR$refseq_ncrna)));
    if(nrow(bmt_NR)>0) {
    for(i in 1:length(bmt_NR$refseq_ncrna)){
      rightrow=which(res$id==bmt_NR$refseq_ncrna[i])[1];
      res$ENTREZ[rightrow] <- as.character(bmt_NR$entrezgene[i])
      res$HGNC[rightrow] <- as.character(bmt_NR$hgnc_symbol[i])
      res$LOCUS[rightrow] <- paste(bmt_NR$chromosome_name[i], ":",bmt_NR$start_position[i],"-",bmt_NR$end_position[i],sep="");
      res$DESC[rightrow] <- bmt_NR$description[i]
    } }
  }
  res
}



AnnotateTable <- function(G){
  C2T<-G$C2T
  infile=DESEQ_RFile(G)
  outfile=DESEQ_AFile(G)
  
  res=readGSEPD(G,"de",infile,header=TRUE,as.is=TRUE)
  #res has got columns like
  #id	baseMean	baseMeanA	baseMeanB	foldChange	log2FoldChange	pval	padj
  # print("dumping rows with PADJ>0.90")
  # res=subset(res,padj <= 0.90)
  message("dropping rows with raw PVAL>0.990 OR baseMean < 1 OR on excludes list")
  res=subset(res,res$pval <= 0.990 & res$baseMean >= 1 & !(res$id %in% G$EXCLUDES))
  res$id = sub(" +$", "", res$id)
  message(sprintf("deseq txid rows remaining: %d", length(res$id)));
  if(length(unique(res$id)) < 1){
    warning("AnnotateTable : no rows significant enough to annotate.  Quitting table re-gen.");
    return();
  }
  
  message("Converting identifiers with local DB");
  res<-LocalDB_Lookup(res, idmap = G$idmap);
  #and the rest  #fix strings?
  res$ENTREZ <- as.character(res$ENTREZ)
  res$HGNC <- as.character(res$HGNC)
  
  # in 2022 Ensembl is giving warning messages about https
  # and https is giving error messages on ubuntu or cluster environments
  # we can omit the biomart calls and get our results more reliably. 
  if(FALSE){
   res = tryCatch({
     biomaRt_Lookup(res)
   }, warning = function(w) {
     warning(w)
     res
   }, error = function(e) {
     warning(e) #if bioMart is down, just keep moving.
     res
   })
  }
   
  res<-subset(res,select=c("id","baseMean","baseMeanA","baseMeanB","foldChange","log2FoldChange","lfcSE","pval","padj","HGNC","ENTREZ"))
  columns = AnnoteColumns(G);
  if(!G$QUIET)Message_Generate(outfile)
  G <- writeGSEPDtable(G,"annote",res,outfile,columns);
  ## and a post-filter for shortlisting
  writeGSEPDtable(G,"annote_filter",
                       subset(res, res$padj <= G$LIMIT$PADJ &
                         abs(res$log2FoldChange) >= G$LIMIT$LFC &
                         res$baseMean >= G$LIMIT$baseMean )
              ,DESEQ_AFFile(G),columns)   # -> G with both tables stashed
}

.go_null_model <- function(DEG, G){
  # TF-2: imported data carries its own gene lengths (SE rowRanges or txi),
  # so the bias model needs no genome database; human runs keep the old route.
  if(!is.null(G$geneLengths)){
    bias <- G$geneLengths[names(DEG)]
    bias[is.na(bias) | bias < 1] <- median(bias, na.rm = TRUE)
    return(nullp(DEG, bias.data = bias))
  }
  nullp(DEG, G$GOSEQ$genome, G$GOSEQ$system)
}


AnnotateTable.GO <- function(G){
  C2T<-G$C2T
  infile=DESEQ_AFile(G)
  outfile=GSEPD_GOFile(G)
  outfile2=GSEPD_GO2File(G)
  plotFile=file.path(G$Output_Folder, paste0("GOSEQ.PWF.",C2T[1],".",C2T[2],".pdf"))
  
  data=readGSEPD(G,"annote",infile,as.is=TRUE,header=TRUE)
  data=subset(data,!duplicated(data$ENTREZ))
  sdata=subset(data,data$ENTREZ != "NA")
  
  #default hard filtering:
  DEG=ifelse(  sdata$PADJ < G$LIMIT$PADJ  &
                sdata$baseMean >= G$LIMIT$baseMean &
                abs(sdata$LOG2.X.Y.) >= G$LIMIT$LFC,
               1,0)
  
  #but if we're not set to HARD mode, and we got only a handful of genes:
  if( !(G$LIMIT$HARD) && sum(DEG)<(0.075*length(DEG))){
    ToLevel = round((0.075*nrow(sdata)))
    PThresh = sort(sdata$PVAL,decreasing=FALSE)[ToLevel]
    DEG = ifelse(sdata$PVAL < PThresh , 1,0)
    message( sprintf(
"Not many genes found differentially expressed, (re)moving the filters to raw p=%g so we can use %d genes with GOSEQ.",
                    PThresh,sum(DEG)))
  }
  if(sum(DEG)<2){
    stop("I can't do pathways or GO terms when so few genes pass significance. Try changing your G$LIMIT parameters.")
  }
  
  DEG.up = ifelse(DEG & (sdata$LOG2.X.Y. > 0) , 1,0)
  DEG.dn = ifelse(DEG & (sdata$LOG2.X.Y. < 0) , 1,0)
  
  names(DEG) <- sdata$ENTREZ;
  names(DEG.up) <- sdata$ENTREZ;
  names(DEG.dn) <- sdata$ENTREZ;
  
  # pipeline QC: this diagnostic is a PDF file under Output_Folder, never on the
  # caller's device (GSEPD_Process always passes a config list)
  .fig_open(plotFile, FALSE)
  pwf <- .go_null_model(DEG, G)
  # one genome-wide map, same default fetch.cats goseq() uses internally,
  # reused for the three goseq legs and the GO2 reverse lookup below.
  # TF-2: an injected gene2cat (any species) skips the GO.db fetch entirely.
  if(!is.null(G$injectedGO)){
    # Injected map (TF-2): pass goseq the list in its native split() shape;
    # the manual-categories branch normalises internally. Pre-round-tripping
    # here silently shrinks the tested category set.
    gene2cat = G$injectedGO
    cat2gene = reverseMap(gene2cat)
  }else{
    test.cats = c("GO:CC", "GO:BP", "GO:MF")
    gene2cat = getgo(rownames(pwf), G$GOSEQ$genome, G$GOSEQ$system, fetch.cats = test.cats)
    names(gene2cat) = rownames(pwf)
    cat2gene = reverseMap(gene2cat)
    gene2cat = reverseMap(cat2gene)
  }
  #rownames(pwf)<-sdata$REFSEQ # we're calling goseq() with gene system 'refGene'
  #error. 
  GO.wall <- goseq(pwf, G$GOSEQ$genome,
   id=G$GOSEQ$system, use_genes_without_cat=G$GOSEQ$use_genes_without_cat, gene2cat=gene2cat)
  title(main="GOSeq pwf Allgenes")
  if(sum(DEG.up)>1) {
   pwf <- .go_null_model(DEG.up, G)
   #rownames(pwf)<-sdata$REFSEQ # we're calling goseq() with gene system 'refGene'
   GO.wall.Up <- goseq(pwf, G$GOSEQ$genome,
    id=G$GOSEQ$system, use_genes_without_cat=G$GOSEQ$use_genes_without_cat, gene2cat=gene2cat)
   title(main="GOSeq pwf Upreg")
  }else{
   GO.wall.Up <- GO.wall[FALSE,]
  }
  if(sum(DEG.dn)>1){
    pwf <- .go_null_model(DEG.dn, G)
    #rownames(pwf)<-sdata$REFSEQ # we're calling goseq() with gene system 'refGene'
    GO.wall.Dn <- goseq(pwf, genome=G$GOSEQ$genome,
    id=G$GOSEQ$system, use_genes_without_cat=G$GOSEQ$use_genes_without_cat, gene2cat=gene2cat)
    title(main="GOSeq pwf Downregulated genes.")
   }else{
    GO.wall.Dn <- GO.wall[FALSE,]
   }
  .fig_close(FALSE);
  
  ## here's a good place to send a warning if some whitelisted GO terms are not available
  igo <- setdiff(G$Force_GO_Include, "GO:0000000")
  Missing_GO_terms <- igo[!(igo%in%GO.wall$category)]
  if(length(Missing_GO_terms)>0) # allow one for the default GO:00000
    warning(sprintf("Some %d Whitelisted GO terms from Force_GO_Include.csv not found in database: %s",
     length(Missing_GO_terms),
     paste(Missing_GO_terms, collapse=" ")))
  
  FilterGOSEQ <- function(GOR, PLIM) {
    # do a Benjamini-Hochberg correction of p-values.
    GOR$over_represented_padj = p.adjust(GOR$over_represented_pvalue,
                                         method=as.character(G$LIMIT$goseq_padj_method))
    GOR$under_represented_padj = p.adjust(GOR$under_represented_pvalue,
                                          method=as.character(G$LIMIT$goseq_padj_method))
    #filter reported set to something with a pvalue:
    GOR$minp <- apply(cbind( 
      GOR$over_represented_padj , GOR$under_represented_padj),
                      1,min)
    GOR <- subset(GOR,GOR$minp <= PLIM | GOR$category %in% igo)
    gots = select(GO.db,keys=as.character(GOR$category),
                  columns=c("GOID","TERM","ONTOLOGY","DEFINITION"),
                  keytype="GOID")
    colnames(gots) <- c("GOID","Term","Ontology","Definition")
    merge(GOR, gots, by.x="category",by.y="GOID", all.x=TRUE)
  }
  GO.wall    <- FilterGOSEQ(GO.wall   , PLIM=G$LIMIT$GO_PVAL*1.5)
  GO.wall.Up <- FilterGOSEQ(GO.wall.Up, PLIM=G$LIMIT$GO_PVAL*1.5)
  GO.wall.Dn <- FilterGOSEQ(GO.wall.Dn, PLIM=G$LIMIT$GO_PVAL*1.5)
  
  Check_Missing_ForcedGO(GO.wall,igo)
  
  if(!G$QUIET)Message_Generate(outfile)
  G <- writeGSEPDcsv(G,"go"      ,GO.wall   ,outfile)
  G <- writeGSEPDcsv(G,"go_up"   ,GO.wall.Up,GSEPD_GOUpFile(G))
  G <- writeGSEPDcsv(G,"go_down" ,GO.wall.Dn,GSEPD_GODownFile(G))
  
  message("Written GO categories, now reverse mapping");
  
  GO.wall <- rbind(GO.wall.Dn, GO.wall.Up, GO.wall) ; rm(GO.wall.Dn, GO.wall.Up)
  GO.wall <- subset(GO.wall, !(duplicated(GO.wall$category)))
  #this will pick whoever was first, probably wall.Dn, in the case of duplications.

  #okay awesome, let's make a table of those genes in GO.wall with over_represented_pvalue and genes in sdata 
  AllCategories <- unique( unlist(GO.wall$category) )
  #collect per-category, join once: identical row order, no quadratic rbind growth
  OMparts <- lapply(AllCategories, function(gocat){
    GID=cat2gene[[gocat]] #as vector of strings, but numeric entrez ids
    GID=GID[GID %in% sdata$ENTREZ]
    if(length(GID)>0) cbind(rep(gocat,length(GID)), GID) else NULL
  })
  OMparts <- OMparts[!vapply(OMparts, is.null, logical(1))]
  OM <- if(length(OMparts)) do.call(rbind, OMparts) else matrix(character(0),nrow=0,ncol=2)
  colnames(OM) <- c("category","ENTREZ")
  
  merged=merge(OM,sdata,by="ENTREZ")
  #now making the GO2 file out of just the single GOseq. 
  merged <- merge(merged, GO.wall, by="category", all.x=TRUE)
  #count genes per category:
  Repetition <- table(merged$category)
  merged$GO_GCount <- Repetition[merged$category];
  if(!G$QUIET)Message_Generate(outfile2)
  keepCol=c("REFSEQ","HGNC",G$C2T[1],G$C2T[2], "LOG2.X.Y.",  "PVAL",
            "PADJ",	"category",	"over_represented_pvalue",	"under_represented_pvalue",
            "over_represented_padj",	"under_represented_padj",
            "numDEInCat",	"numInCat",	"Term",	"Ontology")
 #keepCol[ !(keepCol %in% colnames(merged))]
  merged=subset(merged,merged$numInCat<800 |  merged$category %in% igo, select=keepCol)
  G <- writeGSEPDcsv(G,"go2",merged,outfile2,sigfig=3)  # cross-product table: coarse by Karl's design
}

Check_Missing_ForcedGO <- function(go2, include_list){
  m <- include_list[  !(include_list%in% go2$category) ]
  if(length(m)>0)
    warning(sprintf("Trying to include some GO terms but they arent found by GO.db : %s",paste(m,collapse=" ")))
}


.check_batch_confounded <- function(batch, condition, colname){
  mm <- model.matrix(~ as.factor(batch) + as.factor(condition))
  if (qr(mm)$rank < ncol(mm)){
    confound_msg <- paste("batch column '%s' is confounded with Condition: the design",
                          "matrix is not full rank, so a condition effect cannot be",
                          "separated from a batch effect")
    stop(sprintf(confound_msg, colname))
  }
}


GSEPD_Export_DESeq<-function(G){
  colData<-G$sampleMeta
  rownames(colData)<-G$sampleMeta$Sample
  colData$Condition <- as.factor(colData$Condition)
  colData$Condition <- relevel(colData$Condition, G$Conditions[1])
  design <- ~ Condition
  if(!is.null(G$batch)){
    colData[[G$batch]] <- as.factor(colData[[G$batch]])
    design <- reformulate(c(G$batch, "Condition")) # coefficient of interest last
    # normally ChangeConditions already refused this; backstop for hand-edited G
    .check_batch_confounded(colData[[G$batch]], colData$Condition, G$batch)
  }
  dds <- DESeqDataSetFromMatrix(countData = G$finalCounts,
                                colData = colData,
                                design = design)
  return(dds)
}


GSEPD_CheckCounts <- function(GSEPD) {
  if(is.null(GSEPD$normCounts)) {
    #rld <- rlog()
    vsd <- DESeq2::varianceStabilizingTransformation(GSEPD_Export_DESeq(GSEPD), 
                                                     blind=GSEPD$vstBlind)
    #rlogMat <- assay(rld)
    vstMat <- assay(vsd)
    GSEPD$normCounts <- vstMat
  }
GSEPD
}

