\name{saveGSEPD}
\alias{saveGSEPD}
\alias{loadGSEPD}
\title{Persist a GSEPDResult to one RDS file}
\usage{
saveGSEPD(result, file)
loadGSEPD(file)
}
\arguments{
  \item{result}{a \code{\linkS4class{GSEPDResult}}}
  \item{file}{path of the .rds file}
}
\value{
  \code{saveGSEPD} returns the file path invisibly; \code{loadGSEPD}
  returns the GSEPDResult (warning-free only when versions match, in
  which case a message lists the differing ones).
}
\description{
  Single-file save/load replacing the folder-of-intermediates resume
  cache: the version manifest travels inside the object.
}

\examples{
res <- new("GSEPDResult", config = list(C2T = c("ax2","bx2"),
                                        Conditions = c("a","b")),
           tables = list(de = data.frame(id = "NM_1", padj = 0.05)),
           created = Sys.time(), versions = list(rgsepd = "1.47.0"))
f <- file.path(tempdir(), "res.rds")
saveGSEPD(res, f)
back <- loadGSEPD(f)   # messages if package versions differ from saved
}
