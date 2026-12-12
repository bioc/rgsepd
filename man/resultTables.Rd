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
  \code{resultTable} one), the originating config, or the version stamp.
  \code{deTable}, \code{goTables} and \code{projections} are the internal
  forms of \code{resultTable(x, "de")},
  \code{resultTables(x)[c("go", "go_up", "go_down")} and
  \code{resultTables(x)[c("alpha", "beta", "seg")]}.
}
\description{Read-only access to the parts of a GSEPDResult. Only
  \code{resultTables}, \code{resultTable} and \code{resultConfig} are
  exported; the rest are documented here for reading the object.}

\examples{
res <- new("GSEPDResult", config = list(C2T = c("ax2","bx2"),
                                        Conditions = c("a","b")),
           tables = list(de = data.frame(id = "NM_1", padj = 0.05)),
           created = Sys.time(), versions = list(rgsepd = "1.47.0"))
names(resultTables(res)); resultTable(res, "de")
}
