\name{MouseFixture}
\alias{MouseFixture}
\docType{data}
\title{
Mouse example dataset for the import interface
}
\description{
A curated 300-row subset of the GEO series GSE330033 (NLK-knockout and
wild-type mouse T cells, four samples each). It ships as a list built for
\code{\link{GSEPD_INIT}}: integer counts, sample metadata, per-gene lengths
and precomputed annotation maps, so a non-human analysis runs offline with
no annotation packages installed. Together with \code{\link{FlyFixture}} and
\code{\link{ZebrafishFixture}} it demonstrates the
\code{se=}/\code{idmap=}/\code{gene2cat=} import paths.
}
\usage{data(MouseFixture)}
\format{
A list with the following components.
\describe{
  \item{\code{counts}}{Integer matrix, 300 Ensembl gene rows by 8 samples
    (\code{V159_wt*}, \code{V159_NLK*}).}
  \item{\code{meta}}{Sample metadata data frame (\code{Sample}, \code{Condition}).}
  \item{\code{lengths}}{Named numeric vector of gene lengths (bases), taken
    from the source table's \code{gene_length} column.}
  \item{\code{idmap}}{Data frame mapping transcript (Ensembl gene ID) to
    Entrez gene ID and display symbol.}
  \item{\code{gene2cat}}{Named list of GO term IDs per Entrez gene.}
  \item{\code{why}}{Named character vector recording why each row was
    selected (top differentially expressed, category member, background).}
}
}
\details{
Rows were selected so that a full \code{\link{GSEPD_Process}} run yields
several enriched GO categories: strongly differentially expressed genes,
members of enriched categories, a no-annotation edge group, and stable
high-expression background. The builder script is
\code{data-raw/make_FixtureMouse.R} (development-only).
}
\value{
A named list of table components, described under Format.
}
\references{
GEO GSE330033, \url{https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330033}
}
\examples{
data(MouseFixture)
str(MouseFixture$counts)
}
\keyword{datasets}
