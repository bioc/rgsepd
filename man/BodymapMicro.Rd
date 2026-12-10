\name{BodymapMicro}
\alias{BodymapMicro}
\docType{data}
\title{
Small 'counts' table for examples
}
\description{
  A 300 by 8 subset of the Illumina Human Bodymap 2 count data (adipose and blood samples, four each), small enough that a full \code{\link{GSEPD_Process}} run finishes in about half a minute. Package examples use it (together with \code{\link{BodymapMicroMeta}}) so they stay fast and write nothing into your working directory. For the full included dataset see \code{\link{IlluminaBodymap}}.
}
\usage{data(BodymapMicro)}
\format{
  A data frame with 300 observations (transcript rows, RefSeq accession IDs as row names) on the following 8 variables (sample columns).
  \describe{
    \item{\code{adipose.1}}{Human Bodymap 2 'Adipose' sample, integer counts.}
    \item{\code{adipose.2}}{Human Bodymap 2 'Adipose' sample, integer counts.}
    \item{\code{adipose.3}}{Human Bodymap 2 'Adipose' sample, integer counts.}
    \item{\code{adipose.4}}{Human Bodymap 2 'Adipose' sample, integer counts.}
    \item{\code{blood.1}}{Human Bodymap 2 'Blood' sample, integer counts.}
    \item{\code{blood.2}}{Human Bodymap 2 'Blood' sample, integer counts.}
    \item{\code{blood.3}}{Human Bodymap 2 'Blood' sample, integer counts.}
    \item{\code{blood.4}}{Human Bodymap 2 'Blood' sample, integer counts.}
  }
}
\details{
  Rows are the first 300 transcripts of the downsampled Bodymap table used by the package test fixture, so results here are a subset of what \code{\link{IlluminaBodymap}} produces. See \code{\link{BodymapMicroResult}} for a completed run you can use without waiting on the pipeline.
}
\value{
 A dataframe of integer counts: rows are transcripts, columns are samples.
}
\references{
  Human Bodymap 2, \url{https://www.bodymap.org}
}
\examples{
data(BodymapMicro)
str(BodymapMicro)
}
\keyword{datasets}
