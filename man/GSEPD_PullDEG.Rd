\name{GSEPD_PullDEG}
\alias{GSEPD_PullDEG}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{Pull Differentially Expressed Genes}
\description{
After processing, if you want to easily access the differentially expressed transcript listing, this function will read in the default generated files, and apply filters as specified by the GSEPD master object (default p-values). }
\usage{
GSEPD_PullDEG(GSEPD, PTHRESH)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{the master list from \code{\link{GSEPD_INIT}}/\code{\link{GSEPD_Process}}, or a \code{\linkS4class{GSEPDResult}}}
  \item{PTHRESH}{
Specify the degree of stringency.}
}
\examples{
  data(BodymapMicroResult)  # a small completed run: BodymapMicro, adipose vs blood
  G <- GSEPD_ChangeOutput(resultConfig(BodymapMicroResult),
                          file.path(tempdir(), "GSEPD_Example"))
  Significant_Genes <- GSEPD_PullDEG(G, PTHRESH=0.0250)
  #then do more with these identifiers:
  print(Significant_Genes)
  # GSEPD_Heatmap(G, genes= Significant_Genes )
  
}
\value{
Returns a vector of ID#, suitable to row-subsetting of the finalCounts table.
}

