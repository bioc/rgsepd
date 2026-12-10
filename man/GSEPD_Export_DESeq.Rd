\name{GSEPD_Export_DESeq}
\alias{GSEPD_Export_DESeq}
\title{
Export DESeqDataSet object}
\description{
Converts from the internal matrices to a DESeq standard object. 
}
\usage{
GSEPD_Export_DESeq(G)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{G}{
 The GSEPD list object to extract a DeseqDataSet from.}
}
\details{
 Using the given GSEPD object's finalCounts and sampleMeta, a simple DESeqDataSet object is created with the default design matrix. Provided for interoperability with other analysis packages.}
\value{
an object of class DESeqDataSet
}
\references{
DESeq2 }

\examples{
  data(BodymapMicro)
  data(BodymapMicroMeta)
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))    
  G <- GSEPD_ChangeConditions( G, c("adipose","blood")) #set testing groups first!           
  dds <- GSEPD_Export_DESeq(G)
  print(dds)
}

\keyword{ DESeq2 }
