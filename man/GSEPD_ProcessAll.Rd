\name{GSEPD_ProcessAll}
\alias{GSEPD_ProcessAll}

\title{GSEPD_ProcessAll}

\description{
 Runs each pairing within GSEPD$sampleMeta$Conditions. }
\usage{
GSEPD_ProcessAll(G)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{G}{ The GSEPD object from GSEPD_INIT() }
}
\details{ Set your GSEPD$LIMIT before running each pairwise comparison.}
\value{ Returns the last GSEPD object.}


\examples{
  data(BodymapMicro)
  data(BodymapMicroMeta)
  # files go in a folder you name, not in the working directory
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))    
                
#  G <- GSEPD_ProcessAll( G ) #would run across all pairs of G$Condition

}


\seealso{
GSEPD_Process

}
