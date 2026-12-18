\name{GSEPD_INIT}
\alias{GSEPD_INIT}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Initialization}
\description{Initializes the system, here you will pass in the count dataset and the sample metadata, before any GSEPD processing. Return value is a named list holding configurable parameters. }
\usage{
GSEPD_INIT(Output_Folder = "OUT", finalCounts = NULL, sampleMeta = NULL,
DESeqDataSet = NULL, renormalize = TRUE, vstBlind=TRUE,
  COLORS = c("green", "gray", "red"),
  C2T = "x", write_files = TRUE, CSV_SIGFIG = 6, batch = NULL,
  se = NULL, txi = NULL, tx2gene = NULL, idmap = NULL, gene2cat = NULL )
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{Output_Folder}{ Specify the subdirectory to hold output/generated files. Defaults to "OUT".}
  \item{finalCounts}{This must be a matrix of count data, rows are transcript IDs and columns are samples.}
  \item{sampleMeta}{The sampleMeta matrix must be passed here. It is a data frame with a row for each sample in the finalCounts matrix. Some required columns are SHORTNAME= sample nicknames; Condition= treatment group for differential expression; and Sample are the column names of finalCounts. Other columns are permitted to facilitate subsetting (not automatically supported).}
  \item{DESeqDataSet}{Data may also be included in the format of a DESeqDataSet object, this is mutually exclusive of the finalCounts/sampleMeta scheme.}
  \item{renormalize}{Boolean performance flag. Default is TRUE, which causes a normalized counts table to be computed from your given raw reads 'finalCounts'. If you set this to FALSE, then the normCounts table is preloaded with the given finalCounts input matrix, short circuiting the built-in DESeq VST, and allowing the user to specify some sort of pre-normalized dataset.}
  \item{vstBlind}{Exposes the option from DESeq2 to change the way varianceStabilizingTransformation works. According to the DESeq manual: blind=TRUE should be used for comparing samples in an manner unbiased by prior information on samples ... If many of genes have large differences in counts due to the experimental design, it is important to set blind=FALSE for downstream analysis.}
  \item{COLORS}{A three element vector of colors to make the heatmaps, the first element is the under-expressed genes, and the third element is the over-expressed genes. Defaults to green-red through gray.}
  \item{C2T}{This symbol is used in the filenames to delimit sample groups.}
  \item{write_files}{Boolean, default TRUE. When TRUE the pipeline writes its tables and figures into Output_Folder, creating it in the working directory, exactly as before. When FALSE nothing is written to the working directory: the pipeline works in a private temporary folder and GSEPD_Process attaches the collected \code{\linkS4class{GSEPDResult}} to \code{G$result}; persist it deliberately with \code{\link{exportGSEPD}} or \code{\link{saveGSEPD}}. The temp workspace is not kept between sessions, so folder-based resumption of an interrupted run only applies when write_files=TRUE.}
  \item{CSV_SIGFIG}{Number of significant digits used when RENDERING CSV files, default 6. Files are presentation: numeric columns are rounded to this many significant digits (p-values keep their magnitude in scientific notation, e.g. \code{4.12346e-31}). Set \code{CSV_SIGFIG = NULL} for the legacy full double-precision files. The projection/gene tables (\code{.Alpha}, \code{.Beta}, \code{.HMG1/2}, \code{.GO2}) keep the 3-digit convention of earlier releases regardless. Rounding never affects results: downstream stages consume full-precision in-memory tables, and the \code{\linkS4class{GSEPDResult}} object always holds unrounded values.}
  \item{se}{Optional \code{SummarizedExperiment} (or \code{RangedSummarizedExperiment}) holding counts in \code{assays()}, sample metadata in \code{colData()} and, when available, gene lengths in \code{rowRanges()} (an \code{exonic_length} column, else the width of the ranges). An alternative to \code{finalCounts}/\code{sampleMeta}: exactly one input source may be given. Imported lengths are used for the GO length-bias model, so runs for non-human species need no genome database.}
  \item{txi}{Optional \code{tximport}-style list (elements \code{counts}, \code{length}, and optionally \code{abundance}): the output of \code{tximport()} on Salmon or kallisto quantifications. Used together with \code{tx2gene}; transcript-level counts are summed to genes and median effective length is taken per gene.}
  \item{tx2gene}{Two-column data frame (transcript ID, gene ID) pairing \code{txi} rows with genes. Required when \code{txi} is given.}
  \item{idmap}{Optional data frame with columns \code{transcript}, \code{gene} and (optionally) \code{symbol}, supplied by the user for any species. When given, identifier lookups (Entrez conversion and display names in the annotation tables, heatmaps and projections) answer from this table instead of the human annotation caches, and the human caches are not loaded.}
  \item{gene2cat}{Optional named list mapping gene IDs to character vectors of GO term IDs. When given, the GO stages use this map directly and do not consult \code{GO.db} or an organism package, which makes the analysis fully offline and species-agnostic. See \code{\link{FlyFixture}} for a shipped example.}
  \item{batch}{Optional name of a column in \code{sampleMeta} holding batch labels. When given, DESeq2 models it with \code{design = ~ batch + Condition} instead of \code{~ Condition}, estimating the condition contrast while accounting for that batch effect; the goseq/heatmap legs are unaffected. A fully confounded batch (one batch per condition) is refused with an error. When \code{batch = NULL} (default) and \code{sampleMeta} carries an undeclared column named \code{Batch} (any case), \code{GSEPD_INIT} warns that it will not be modeled. Behavior without \code{batch} is unchanged from earlier releases.}
}
\details{This function sets up the master parameter object, and therefore must be called first. This object includes all configurable parameters you can change before running the pipeline. Count data should be provided in the finalCounts matrix, with phenotype and sample data in the sampleMeta matrix. Optionally, these data may be packages in a DESeqDataSet instead. Rows with no expression are dropped at the point of loading.}
\value{Returns the GSEPD named list master object, to be used in subsequent function calls.}

\examples{
  data(BodymapMicro)
  data(BodymapMicroMeta)
  # files go in a folder you name, not in the working directory
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))   
  #now ready to run:
  # G<-GSEPD_ProcessAll(G);
  
}

\seealso{GSEPD_Process}

