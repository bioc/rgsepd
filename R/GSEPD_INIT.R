
GSEPD_INIT <- function( Output_Folder="OUT" ,finalCounts=NULL, sampleMeta=NULL,
                        DESeqDataSet = NULL, renormalize=TRUE, vstBlind=TRUE,
                        COLORS = c("green", "gray", "red"),
                        C2T = "x", write_files = TRUE,
                        CSV_SIGFIG = 6, batch = NULL,
                        se = NULL, txi = NULL, tx2gene = NULL,
                        idmap = NULL, gene2cat = NULL ){
  
  GSEPD=list(); #master object antipattern
  
  # TF-2: Bioconductor-shape inputs. Exactly one source: the legacy
  # matrix/DESeqDataSet pair, an assay-based SummarizedExperiment, or a
  # tximport list plus its tx2gene table.
  if(!(is.null(se) && is.null(txi))){
    if(!is.null(se) && !is.null(txi))
      stop(" specify either se or txi, not both")
    if(!is.null(finalCounts) || !is.null(DESeqDataSet))
      stop(" too much data given, se/txi inputs carry their own counts")
    if(!is.null(se) && !is.null(sampleMeta))
      stop(" too much data given, se carries its own sample metadata")
    if(!is.null(se)){
      GSEPD$finalCounts <- as.matrix(SummarizedExperiment::assays(se)[[1]])
      cd <- as.data.frame(SummarizedExperiment::colData(se))
      miss <- setdiff(c("Sample","Condition"), colnames(cd))
      if(length(miss))
        stop(sprintf("se colData is missing required column(s): %s", toString(miss)))
      GSEPD$sampleMeta <- cd
      rr <- SummarizedExperiment::rowRanges(se)
      mc <- S4Vectors::mcols(rr)
      gl_col <- intersect(colnames(mc), c("exonic_length","gene_length","tx_length"))
      if(length(gl_col))
        GSEPD$geneLengths <- setNames(as.numeric(mc[[gl_col[1]]]), rownames(se))
      else
        GSEPD$geneLengths <- setNames(as.numeric(BiocGenerics::width(rr)), rownames(se))
      GSEPD$geneLengths <- GSEPD$geneLengths[rownames(GSEPD$finalCounts)]
    }else{
      if(is.null(tx2gene))
        stop(" txi import needs its tx2gene table (columns TXNAME, GENEID)")
      t2g <- as.data.frame(tx2gene)
      if(!all(c("TXNAME","GENEID") %in% colnames(t2g)))
        stop(" tx2gene must have columns TXNAME and GENEID")
      cm <- as.matrix(txi$counts)
      if(!all(t2g$TXNAME %in% rownames(cm)))
        stop(" tx2gene TXNAMEs not found in txi$counts rows")
      gene_ord <- unique(t2g$GENEID)
      cm <- cm[t2g$TXNAME, , drop = FALSE]
      GSEPD$finalCounts <- rowsum(cm, group = t2g$GENEID)[gene_ord, , drop = FALSE]
      rownames(GSEPD$finalCounts) <- gene_ord
      if(!is.null(txi$length)){
        lm <- as.matrix(txi$length)[t2g$TXNAME, , drop = FALSE]
        tm <- rowMeans(lm)                       # per-transcript mean length
        GSEPD$geneLengths <- tapply(tm, t2g$GENEID, median)[gene_ord]
        GSEPD$geneLengths <- as.numeric(GSEPD$geneLengths)
        names(GSEPD$geneLengths) <- gene_ord
      }
      GSEPD$sampleMeta <- sampleMeta
      if(is.null(GSEPD$sampleMeta))
        stop(" txi import needs sampleMeta (Sample, Condition columns) for the runs")
    }
    GSEPD$finalCounts <- round(GSEPD$finalCounts)
  }else{
  if(is.null(DESeqDataSet)){
  #old interface, expect FC and SM.
    if(is.null(finalCounts) || is.null(sampleMeta)){
      stop(" not enough data given, you must specify either DESeqDataSet or finalCounts and sampleMeta")
    }else{#this would be a nice place to sanity check
      sampleMeta$Sample <- as.character(sampleMeta$Sample)
      sampleMeta$Condition <- as.character(sampleMeta$Condition)
      GSEPD$finalCounts <- finalCounts
      GSEPD$sampleMeta <- sampleMeta
    }
  }else{
    #new interface, DDS given.
    if(is.null(finalCounts) || is.null(sampleMeta)){
      GSEPD$finalCounts <- counts(DESeqDataSet)
      GSEPD$sampleMeta <- colData(DESeqDataSet)
    }else{
      stop(" too much data given, you must specify either DESeqDataSet or finalCounts and sampleMeta")
    }
  }
  }
  
  # TF-1: optional batch column name. When declared, GSEPD_Export_DESeq
  # models it (design = ~ batch + Condition) instead of leaving the batch
  # effect to confound the condition contrast.
  if(!is.null(batch)){
    if(!(batch %in% names(GSEPD$sampleMeta)))
      stop(sprintf("batch column '%s' is not in sampleMeta (columns: %s)",
                   batch, toString(names(GSEPD$sampleMeta))))
  }else{
    undeclared <- grep("^batch$", names(GSEPD$sampleMeta), ignore.case=TRUE, value=TRUE)
    if(length(undeclared) > 0){
      batch_hint <- paste("sampleMeta has a batch-like column '%s' that will not be",
                          "modeled; pass batch=\"%s\" to account for it")
      warning(sprintf(batch_hint, undeclared[1], undeclared[1]))
    }
  }
  GSEPD$batch <- batch

  KeepRows<-rowSums(GSEPD$finalCounts)>0  & !is.na(rowSums(GSEPD$finalCounts))
  if(sum(KeepRows) < nrow(GSEPD$finalCounts))
     message(sprintf("Keeping rows with counts (%d of %d)",sum(KeepRows),length(KeepRows))) 
  GSEPD$finalCounts <- GSEPD$finalCounts[KeepRows, , drop = FALSE] ;rm(KeepRows)
  if(!is.null(GSEPD$geneLengths))
    GSEPD$geneLengths <- GSEPD$geneLengths[rownames(GSEPD$finalCounts)]
  # TF-2: re-key imported lengths from transcript IDs to gene IDs AFTER
  # row filtering; doing it earlier breaks this transcript-keyed subset.
  if(!is.null(idmap) && !is.null(GSEPD$geneLengths) && !is.null(idmap$transcript)){
    g <- idmap$gene[match(names(GSEPD$geneLengths), idmap$transcript)]
    ok <- !is.na(g) & !duplicated(g)
    GSEPD$geneLengths <- setNames(GSEPD$geneLengths[ok], as.character(g[ok]))
  }

  # TF-2: injected annotation (any species) and the gene2cat slice it pairs with
  if(!is.null(idmap)){
    if(!all(c("transcript","gene") %in% colnames(idmap)))
      stop(" idmap needs columns transcript and gene (symbol optional)")
    GSEPD$idmap <- as.data.frame(idmap)
    GSEPD$hasInjectedAnnot <- TRUE
  }
  if(!is.null(gene2cat)) GSEPD$injectedGO <- gene2cat
     
  
  # if we do not pre-load G$normCounts, then GSEPD_CheckCounts() will run DESEQ's VST
  # but the user could ask to keep the input as given directly
  if(!renormalize){
   GSEPD$normCounts = GSEPD$finalCounts
  }
  
  
  GSEPD$write_files = write_files
  GSEPD$CSV_SIGFIG = CSV_SIGFIG   # significant digits for CSV output;
                                  # NULL keeps full double precision (legacy)
  GSEPD$mem <- list()             # full-precision tables of this run (TF-4)
  if(write_files){
    # canonicalize once, so Windows-style or relative input ("C:\\out", "./x")
    # never gets mixed with constructed separators
    GSEPD$Output_Folder = Output_Folder #new files are generated into this sub-folder
    if(!(file.exists(GSEPD$Output_Folder)))
      dir.create(GSEPD$Output_Folder, recursive = TRUE)
    GSEPD$Output_Folder = normalizePath(GSEPD$Output_Folder, winslash = "/")
  }else{
    # object-first mode: work in a private temp workspace that the caller
    # never sees; persist explicitly via exportGSEPD()/saveGSEPD() instead.
    workdir <- tempfile(pattern = "rgsepd-work-")
    dir.create(workdir, recursive = TRUE)
    GSEPD$Output_Folder = normalizePath(workdir, winslash = "/")
  }
  
  GSEPD$Output_SCGO <- file.path(GSEPD$Output_Folder,"SCGO")
  
  if(!(file.exists(GSEPD$Output_SCGO)))
    dir.create(GSEPD$Output_SCGO)
  
  GSEPD$MinGenesInSet <- 2  ## filters which GOTerm/GeneSets need to be displayed
  GSEPD$MaxGenesInSet <- 30 #preventing the analysis of enormous sets
  
  GSEPD$LIMIT <- list(HARD=TRUE,  # should I stick with the given thresholds, or let them vary, default: stick to it
                      baseMean=20,  # defines which genes are expressed
                      LFC=1, # defines which genes are differentially expressed for the purposes of gene set enrichment
                      PADJ=0.050,  # defines which genes are differentially expressed for the purposes of gene set enrichment
                      GO_PVAL=0.050, # defines which pathways are to be included in the heatmap figure (MERGE.over_represented_padj < x), using GOSeq's p value after p.adjust(BH)                  
                      goseq_padj_method="BH", # given to p.adjust(...,method=
                      Seg_P=0.050 ) #only PCA/Scatter plot those GOSets with segregating ability.
  
  GSEPD$Segregation_Precision <- 0.01 #about how certain do we have to be in the permuted kmeans. We'll empirically calculate between 1 and 4 times the reciprocal of this number. See GroupSignificance.R for permutation loops.

  GSEPD$MAX_GOs_for_Heatmap <- 40 #caps the size of the final heatmap to only the N most significant sets (by GOP+SegP)
  
  GSEPD$MAX_Genes_for_Heatmap <- 50 #caps the size of the DEG heatmap to only the N most significant Genes
          #in the event you have more than that you'll have to see the .Annote table
          #not applicable if LIMIT$HARD == TRUE, we'll report all of them
  
  GSEPD$COLORS <- COLORS #the heatmap (AND OTHER PLACES) will use this scale

  GSEPD$C2T_Delimiter <- C2T # five items of A versus four items of B is labeled Ax5.Bx4 . choose a symbol you don't use in condition names!
  
  #force the legend to appear in a vacant corner of the plot.
  #but I don't have a good way of choosing the vacant corner yet
  GSEPD$PCA_LEGEND <- "topright"
  
  GSEPD$QUIET <- FALSE #when true, most status and progress messages are suppressed.
  
  #for the heatmap and vector projection's color definition
  #this is a scale between group 1 and group2's profiles.
  #by default I double the first and last entry, so the center is squished.
  GSEPD$COLORFUNCTION <- colorRampPalette( c(GSEPD$COLORS[1],GSEPD$COLORS[1],
                                             GSEPD$COLORS[2],
                                             GSEPD$COLORS[3],GSEPD$COLORS[3] ))
  
  #we set a cutoff for how divergent a sample is before being marked on the heatmap.
  GSEPD$VECTOR_DISTANCE_ZTHRESH_Moderate <- 2
  GSEPD$VECTOR_DISTANCE_ZTHRESH_Severe <- 3
  #value is the z-score of the distance of all samples to the line
  
  #BY default empty
  GSEPD$EXCLUDES<-c("NM_0000000"); #vector of NM ids as strings
  GSEPD$Force_GO_Include<-c("GO:0000000"); #vector of GO ids as strings
  
  # allow user to change vstBlind setting
  GSEPD$vstBlind=vstBlind; # used during DESeq2::varianceStabilizingTransformation
  
  
  #theoretically you can change the background used for goseq
  #but i've only ever used/tested Entrez IDs on hg19
  GSEPD$GOSEQ <- list(genome="hg19" ,
                      system="knownGene",
                      use_genes_without_cat=TRUE)
  
  
  GSEPD$GeneIDSystem <- list(Transcript="REFSEQ",
                             GeneID="ENTREZ",
                             GeneName="HGNC")
  
  
  
  return(GSEPD)
}

