##
## Some helper functions.


# TF-2: when an idmap (transcript/gene/symbol table) is supplied, the
# lookups answer from it instead of the human org.Hs.eg.db caches.
.id_lookup <- function(id, idmap, field, key = "transcript"){
  m <- match(id, idmap[[key]])
  ifelse(is.na(m), NA_character_, as.character(idmap[[field]][m]))
}


RefSeq_to_EG <- function(nm, idmap = NULL){
  if(!is.null(idmap))
    return(unname(vapply(as.character(nm), .id_lookup, character(1),
                         idmap = idmap, field = "gene")))
  if(length(nm)>1)
    return(unlist(lapply(nm,RefSeq_to_EG)))
  if(length(nm)==0)
    return(NA)
  #else; do one:
  #hash::values(get("R2E", pkg_globals)[nm])
  y <- .getCache("R2E")[[nm]]
  if(length(y)==0)
    return(NA)
  y
}

EG_to_Name <- function(eg, idmap = NULL){
  if(!is.null(idmap))
    return(unname(vapply(as.character(eg), .id_lookup, character(1),
                         idmap = idmap, field = "symbol", key = "gene")))
  if(length(eg)>1)
    return(unlist(lapply(eg,EG_to_Name)))
  if(length(eg)==0)
    return(NA)
  #else; do one:
  #hash::values(get("E2H", pkg_globals)[eg])
  y <- .getCache("E2H")[[eg]]
  if(length(y)==0)
    return(NA)
  y
}

Name_to_RefSeq <- function(x){
  if(length(x)>1)
    return(unlist(lapply(x,Name_to_RefSeq)))
  if(length(x)==0)
    return(NA)
  #else; do one:
  #hash::values(get("H2R", pkg_globals)[x])
  y <- .getCache("H2R")[[x]]
  if(length(y)==0)
    return(NA)
  y
}

RefSeq_to_Name <- function(x){
  if(length(x)>1)
    return(unlist(lapply(x,RefSeq_to_Name)))
  if(length(x)==0)
    return(NA)
  #else; do one:
  #hash::values(get("H2R", pkg_globals)[x])
  y = .getCache("R2H")[[x]]
  if(length(y)==0)
    return("NA")
  y
}


DisplayName <- function(txid, idmap = NULL){
  if(!is.null(idmap)){
    v <- unname(vapply(as.character(txid), .id_lookup, character(1),
                       idmap = idmap, field = "symbol"))
    return(ifelse(is.na(v), "NA", v))
  }
  if(length(txid)>1)
    return(unlist(lapply(txid,DisplayName)))
  if(length(txid)==0)
    return("NA")
  #else; do one:
  #hash::values(get("R2H", pkg_globals)[txid])
  y <- .getCache("R2H")[[txid]]
  if(length(y)==0)
    return("NA")
  y
}

# Figure labels: like DisplayName, but unmapped rows get a unique
# placeholder (row_<n>) instead of a repeated "NA". Tables keep the "NA"
# semantics; margins are presentation, where twelve identical labels are
# worse than an honest index.
.figLabels <- function(txid, idmap = NULL){
  lab <- DisplayName(txid, idmap = idmap)
  miss <- is.na(lab) | !nzchar(lab) | lab == "NA"
  if(any(miss)) lab[miss] <- paste0("row_", which(miss))
  lab
}









build_Annotation_Matrix <- function(nms, idmap = NULL){
  #from a list of NM refseq IDs, (and NR), we want a matrix of three columns
  O<-matrix(NA,nrow=length(nms),ncol=3)
  colnames(O)<-c("REFSEQ","HGNC","ENTREZ")
  O[,"REFSEQ"]<-nms;
  Es<-RefSeq_to_EG(nms, idmap = idmap)
  O[,"ENTREZ"]<-Es
  #EG to name doesnt like NAs.
  ROI <- !is.na(O[,"ENTREZ"])
  O[ROI,"HGNC"]<-EG_to_Name(O[ROI,"ENTREZ"], idmap = idmap)
  return(O)
}
  
#

EnsureCleanIDs <- function(NM){
 #make sure all NMs are available in R2E and R2H before it causes a crash
  hR2H <- .getCache("R2H")
  missingKeys <- NM[!(NM %in% names(hR2H))]
  if(length(missingKeys)>0) {
    for(j in seq_along(missingKeys))
      hR2H[[missingKeys[j]]] <- missingKeys[j]
    assign("R2H", hR2H, pkg_globals)
  }
  
  hR2E <- .getCache("R2E")
  missingKeys <- NM[!(NM %in% names(hR2E))]
  if(length(missingKeys)>0) {
    for(j in seq_along(missingKeys))
       hR2E[[missingKeys[j]]] <- missingKeys[j]
    assign("R2E", hR2E, pkg_globals)
  }
  
  hE2H <- .getCache("E2H")
  allEG <- as.character(unlist(as.list(hR2E)) )

  missingKeys <- allEG[!(allEG %in% names(hE2H))]
  if(length(missingKeys)>0) {
    for(j in seq_along(missingKeys))
      hE2H[[missingKeys[j]]] <- missingKeys[j]
    # their assigned HGNC is equal to their EntrezGeneID
    assign("E2H", hE2H, pkg_globals)
  }
  
}


