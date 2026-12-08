# Network-dependent checks. Skipped on CRAN/BioC builders by default
# (builders must never depend on Ensembl uptime); run locally with
# NOT_CRAN=true to see the live biomaRt surface that AnnotateTable no
# longer uses (its call is behind if(FALSE) since 2022, see lib.R).

test_that("biomaRt Ensembl lookups still work for the legacy annotation path", {
  skip_on_cran()
  skip_if_not(identical(Sys.getenv("NOT_CRAN"), "true"))
  suppressMessages(library(biomaRt))
  bm <- tryCatch(useEnsembl("hsapiens_gene_ensembl"),
                 error = function(e) NULL)
  skip_if(is.null(bm), "Ensembl not reachable")
  out <- suppressMessages(getBM(attributes = c("refseq_mrna", "hgnc_symbol"),
                                filters = "refseq_mrna",
                                values = "NM_000014",
                                mart = bm))
  expect_gt(nrow(out), 0)
  expect_true("A2M" %in% out$hgnc_symbol)
})
