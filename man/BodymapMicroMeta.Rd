\name{BodymapMicroMeta}
\alias{BodymapMicroMeta}
\docType{data}
\title{
Metadata for the small example counts table
}
\description{
  The sample metadata for \code{\link{BodymapMicro}}, in the same structure \code{\link{GSEPD_INIT}} requires of your own table. Paired with \code{\link{BodymapMicro}} in the package examples.
}
\usage{data(BodymapMicroMeta)}
\format{
  A data frame with 8 observations on the following 3 variables.
  \describe{
    \item{\code{Sample}}{The column names of the \code{\link{BodymapMicro}} counts table.}
    \item{\code{Condition}}{Tissue group for differential expression, here \code{adipose} and \code{blood}, four samples each.}
    \item{\code{SHORTNAME}}{Abbreviated names for each sample to appear in plots.}
  }
}
\value{
 A dataframe of sample identifiers and conditions for \code{\link{BodymapMicro}}.
}
\examples{
data(BodymapMicroMeta)
str(BodymapMicroMeta)
}
\keyword{datasets}
