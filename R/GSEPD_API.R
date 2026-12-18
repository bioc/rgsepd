# setup the two test conditions, 'the contrast' we're going to test.
GSEPD_ChangeConditions <- function(GSEPD, newConditions){
  newConditions = as.character(newConditions[1:2]) # cleanup
  if(length(newConditions)!=2 || any(is.na(newConditions)) ||
     newConditions[1]==newConditions[2]){
    stop("must specify two distinct conditions")
  }
  known <- unique(as.character(GSEPD$sampleMeta$Condition))
  missingno <- setdiff(newConditions, known)
  if(length(missingno) > 0){
    om <- sprintf("cannot set the comparison conditions to '%s' vs '%s' because sampleMeta$Condition has no samples of type '%s'",
                  newConditions[1], newConditions[2], missingno[1])
    stop(om)
  }
  samples_conds <- as.character(GSEPD$sampleMeta$Condition[
                    GSEPD$sampleMeta$Condition %in% newConditions])
  # argument order is meaningful and preserved: Conditions[1] is the DESeq2
  # contrast numerator and the projection anchor. (An earlier release sorted
  # these alphabetically, silently overriding the caller's direction.)
  GSEPD$Conditions <- newConditions
  n1 <- sum(samples_conds == newConditions[1])
  n2 <- sum(samples_conds == newConditions[2])
  if(!is.null(GSEPD$batch))
    .check_batch_confounded(GSEPD$sampleMeta[[GSEPD$batch]],
                            GSEPD$sampleMeta$Condition, GSEPD$batch)
  GSEPD$C2T <- c(paste0(newConditions[1], GSEPD$C2T_Delimiter, n1),
                 paste0(newConditions[2], GSEPD$C2T_Delimiter, n2))
  GSEPD
}


GSEPD_ChangeOutput <- function(GSEPD, newFolder){
  if(length(newFolder)==1){
    
    if(!(file.exists(newFolder)))
      dir.create(newFolder, recursive = TRUE)
    GSEPD$Output_Folder <- normalizePath(newFolder, winslash = "/")
    GSEPD$Output_SCGO <- file.path(GSEPD$Output_Folder, "SCGO")
    
    if(!(file.exists(GSEPD$Output_SCGO)))
      dir.create(GSEPD$Output_SCGO)
    
    return(GSEPD)
  }else{
    stop("must specify one output folder name")
  }
}

GSEPD_PullDEG <- function(GSEPD, PTHRESH){
  GSEPD <- .as_config(GSEPD)   # 2c: accepts GSEPDResult too

  INF<-DESEQ_RFile(GSEPD)
  if(hasGSEPD(GSEPD,"de",INF)){
    DE.data<-readGSEPD(GSEPD,"de",INF,as.is=TRUE,header=TRUE)
    ids <- if("id" %in% names(DE.data)) DE.data$id else rownames(DE.data)
    return( unique(ids[DE.data$padj<=PTHRESH]) )
  }else{
    om<-sprintf("Failure accessing %s to get the gene list for you.", INF)
    stop(om)
  }
}

