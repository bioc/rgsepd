
GSEPD_Pairs_Plot <- function(GSEPD, txIDs, GO_Term, GO_P, Seg_P){
  to_device <- .to_device(GSEPD) # given a gene set explicitly: draw on the caller's device
  GSEPD <- .as_config(GSEPD)   # 2c: accepts GSEPDResult too

  
  fc <- GSEPD$normCounts[txIDs,]
  rownames(fc) <- DisplayName(txIDs, idmap = GSEPD$idmap)
  
  Sanitized_GOName <- strsplit(GO_Term,":")[[1]] #assuming this string ends with GO:NNNN, we cut at the colon
  outfile=file.path(GSEPD$Output_SCGO,
                  sprintf("Pairs.%s.%s.GO%s.pdf", GSEPD$C2T[1], GSEPD$C2T[2],
                          Sanitized_GOName[length(Sanitized_GOName)]))
  
  cols=rep(1,ncol(fc))
  cols[as.character(GSEPD$sampleMeta$Condition)==GSEPD$Conditions[1]]=GSEPD$COLORS[1]
  cols[as.character(GSEPD$sampleMeta$Condition)==GSEPD$Conditions[2]]=GSEPD$COLORS[3]
  pchs=rep(3,ncol(fc));
  pchs[as.character(GSEPD$sampleMeta$Condition)==GSEPD$Conditions[1]]=1
  pchs[as.character(GSEPD$sampleMeta$Condition)==GSEPD$Conditions[2]]=2
  
  square_dimension = length(txIDs)*1.55+2
  .fig_open(outfile, to_device, width = square_dimension, height = square_dimension)
  pairs( t(fc) , main=GO_Term,
        sub=sprintf("%d Genes / %d Samples / GOSeq p=%f / segregation p=%f",length(txIDs), ncol(fc), GO_P, Seg_P),
        pch=pchs, col=cols)
  .fig_close(to_device)
  
}

