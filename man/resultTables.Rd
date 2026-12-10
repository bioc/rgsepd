\name{resultTables}
\alias{resultTables}
\alias{resultTable}
\alias{resultConfig}
\alias{resultVersions}
\alias{deTable}
\alias{goTables}
\alias{projections}
\title{Accessors for GSEPDResult objects}
\usage{
resultTables(x)
resultTable(x, name)
resultConfig(x)
resultVersions(x)
deTable(x)
goTables(x)
projections(x)
}
\arguments{
  \item{x}{a \code{\linkS4class{GSEPDResult}}}
  \item{name}{one of: counts, de, annote, annote_filter, go, go_up,
    go_down, go2, merge, hma, alpha, beta, seg, hmg1, hmg2}
}
\value{
  data.frames or lists: the requested tables (\code{resultTables} all,
  \code{resultTable} one, \code{deTable} the DE results,
  \code{goTables} the three GO tables, \code{projections} alpha, beta
  and segregation p-values), the originating config, or the version stamp.
}
\description{Read-only access to the parts of a GSEPDResult.}

\examples{
res <- new("GSEPDResult", config = list(C2T = c("ax2","bx2"),
                                        Conditions = c("a","b")),
           tables = list(de = data.frame(id = "NM_1", padj = 0.05)),
           created = Sys.time(), versions = list(rgsepd = "1.47.0"))
names(resultTables(res)); deTable(res)
}
