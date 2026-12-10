\name{GSEPD_ChangeOutput}
\alias{GSEPD_ChangeOutput}

\title{GSEPD_ChangeOutput}
\description{
Update the stored output folder designation, and create it if necessary. This is useful if you want to change some LIMIT parameters and re-run the pipeline. Don't forget to GSEPD_Process() after changing settings.}
\usage{
GSEPD_ChangeOutput(GSEPD, newFolder)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{
The initial GSEPD parameter object to update the output folder of.}
  \item{newFolder}{
The new output folder to be created.}
}
\value{
Returns the updated GSEPD parameter object.
}

\examples{

  data(BodymapMicro)
  data(BodymapMicroMeta)
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))
  G <- GSEPD_ChangeConditions( G, c("adipose","blood")) #set testing groups first!           

  G<- GSEPD_ChangeOutput(G, file.path(tempdir(), "GSEPD_Example2"))
  #G <- GSEPD_Process( G ) #would output to that folder
  #now tweak some settings and re-do
  G$LIMIT$LFC <- 0.25 #lower than default log-fold-change limit
  G<- GSEPD_ChangeOutput(G, file.path(tempdir(), "GSEPD_Example-Low"))
  #G <- GSEPD_Process( G ) #would output to that folder

}


\author{
karl.stamm@gmail.com
}
