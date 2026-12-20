\name{FlyFixture}
\alias{FlyFixture}
\docType{data}
\title{
Drosophila example dataset for the import interface
}
\description{
A curated 300-row subset of the pasilla RNA-seq counts
(\code{pasilla_gene_counts.tsv}): three treated and four untreated samples
of \emph{Drosophila melanogaster} S2-DRSC cells treated with double-stranded
RNA against upframeshift. Like \code{\link{MouseFixture}}, it ships counts,
metadata, gene lengths and annotation maps as one list for
\code{\link{GSEPD_INIT}}, requiring no annotation packages at run time.
}
\usage{data(FlyFixture)}
\format{
A list with the following components.
\describe{
  \item{\code{counts}}{Integer matrix, 300 FlyBase gene rows by 7 samples.}
  \item{\code{meta}}{Sample metadata data frame (\code{Sample}, \code{Condition}).}
  \item{\code{lengths}}{Named numeric vector of summed exonic bases per gene,
    computed from the pasilla DEXSeq annotation.}
  \item{\code{idmap}}{Data frame mapping transcript to gene ID and display
    symbol (FlyBase IDs; symbols from mygene.info at build time).}
  \item{\code{gene2cat}}{Named list of GO term IDs per gene.}
  \item{\code{why}}{Named character vector recording the selection reason
    for each row.}
}
}
\details{
The treatment effect in this series is subtle; the selection concentrates
genes so that a full \code{\link{GSEPD_Process}} run still reports enriched
categories (membrane, extracellular region). The builder script is
\code{data-raw/make_FixtureFly.R} (development-only).
}
\value{
A named list of table components, described under Format.
}
\references{
Pasilla package, \url{https://bioconductor.org/packages/pasilla};
mygene.info, \url{https://mygene.info}
}
\examples{
data(FlyFixture)
str(FlyFixture$counts)
}
\keyword{datasets}
