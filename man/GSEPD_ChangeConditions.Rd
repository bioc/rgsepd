\name{GSEPD_ChangeConditions}
\alias{GSEPD_ChangeConditions}

\title{GSEPD_ChangeConditions}
\description{
This function is an interface to set which samples are the test conditions. Don't forget to GSEPD_Process() after changing settings. If you want to systematically try each condition pairing, try GSEPD_ProcessAll() }
\usage{
GSEPD_ChangeConditions(GSEPD, newConditions)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{GSEPD}{Parameters object.}
  \item{newConditions}{ a two-item vector matching some of your sampleMeta$Conditions. Order is meaningful and preserved: the first condition is the DESeq2 contrast numerator (positive log2 fold changes are higher in it) and the anchor of the projection figures.}
}
\details{ Interface will check if the conditions are known, then set the C2T value. Up to and including version 1.47 the pair was silently sorted alphabetically, overriding the caller's contrast direction; argument order is now respected. }
\value{
  Returns the GSEPD parameter object with its mode set via the C2T and Conditions element of the named list. These tell later steps which sample conditions you intend on comparing.
}

\examples{
  data(BodymapMicro)
  data(BodymapMicroMeta)
  G <- GSEPD_INIT(Output_Folder=file.path(tempdir(), "GSEPD_Example"),
                finalCounts=as.matrix(BodymapMicro),
                sampleMeta=BodymapMicroMeta,
                COLORS=c("green","black","red"))
        ConditionsToTest <- c("adipose","blood")
  G <- GSEPD_ChangeConditions( G, ConditionsToTest  )
  #G <- GSEPD_Process( G ) #would test the adipose samples against the blood samples
  #add more rows to sampleMeta$Condition to test other pairs, e.g.:
  #G <- GSEPD_ChangeConditions( G, c("adipose","liver"))
}

\seealso{ GSEPD_Example }
