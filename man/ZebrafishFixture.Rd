\name{ZebrafishFixture}
\alias{ZebrafishFixture}
\docType{data}
\title{
Zebrafish example dataset for the import interface
}
\description{
A curated 300-row subset of the GEO series GSE341742: ventricles of adult
zebrafish (\emph{Danio rerio}) with a cardiac-specific \code{tnni3k} kinase
transgene and wild-type controls, three samples each, uninjured. As for
\code{\link{MouseFixture}}, all tables a non-human run needs ship inside
the list, so \code{\link{GSEPD_INIT}} works offline.
}
\usage{data(ZebrafishFixture)}
\format{
A list with the following components.
\describe{
  \item{\code{counts}}{Integer matrix, 300 Ensembl gene rows by 6 samples
    (\code{WT_UI_*}, \code{zfOE_UI_*}).}
  \item{\code{meta}}{Sample metadata data frame (\code{Sample}, \code{Condition}).}
  \item{\code{lengths}}{Named numeric vector of summed exonic bases per gene,
    from the Ensembl GRCz11 annotation.}
  \item{\code{idmap}}{Data frame mapping transcript (Ensembl gene ID) to
    Entrez gene ID and display symbol.}
  \item{\code{gene2cat}}{Named list of GO term IDs per Entrez gene.}
  \item{\code{why}}{Named character vector recording the selection reason
    for each row.}
}
}
\details{
Selected rows concentrate the transgene's effect: a full
\code{\link{GSEPD_Process}} run reports enriched categories including
extracellular region and immune response, matching the inflammation
phenotype of the series. The builder script is
\code{data-raw/make_FixtureZebrafish.R} (development-only).
}
\value{
A named list of table components, described under Format.
}
\references{
GEO GSE341742, \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341742}
}
\examples{
data(ZebrafishFixture)
str(ZebrafishFixture$counts)
}
\keyword{datasets}
