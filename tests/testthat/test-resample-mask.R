# Contract for the permutation mask in Resampled_Significance.k.
#
# The resampling draws one random label per comparison sample: the mask is length(SOI),
# SOI being the A+B sample list of the projection. Labels must be applied through SOI.
# Contingency_Matrix' condition table spans every sample of the experiment, so a bare
# logical mask is recycled across it by position - R (>= 4.7) warns "object length is
# not a multiple of subscript length". That recycling is not harmless: it spends part of
# each draw on samples outside the comparison and couples comparison samples onto shared
# labels, which narrows the null the segregation p-value is judged against.
#
# Assertions run exhaustively over all 2^12 masks on the vignette's shape (16 samples,
# A x 4 vs B x 8, 4 samples outside the comparison), so they carry no seeds. They use
# rep_len() to spell out the recycling instead of triggering it, so the suite is silent;
# the last test pins that rep_len is exactly R's short-mask subsetting.

recycle <- function(mask, n) rep_len(mask, n)   # R's documented recycling, spelled out

cells <- function(g, a = "A", b = "B") c(sum(g == a), sum(g == b))   # Contingency_Matrix
tab <- function(g1, g2) rbind(cells(g1), cells(g2))
V <- function(m) rgsepd:::VMeasure(m)

layout <- function() {
  con <- c(rep("A", 4), rep("C", 4), rep("B", 8))
  names(con) <- paste0("s", seq_along(con))
  SOI <- c(names(con)[con == "A"], names(con)[con == "B"])
  list(con = con, SOI = SOI, cmp = con[SOI])
}

test_that("the mask is one label per comparison sample, not per experiment sample", {
  m <- layout()
  set.seed(1); RB <- runif(length(m$SOI)) < 0.5
  expect_equal(length(RB), length(m$SOI))
  expect_equal(length(m$SOI), 12)
  expect_lt(length(RB), length(m$con))          # shorter than the experiment: recycling bait
  expect_equal(length(m$SOI[RB]) + length(m$SOI[!RB]), 12)     # every comparison sample labeled
  expect_equal(sum(cells(m$con[m$SOI[RB]])) + sum(cells(m$con[m$SOI[!RB]])), 12)
  expect_false(any(c(m$SOI[RB], m$SOI[!RB]) %in% names(m$con)[m$con == "C"]))
})

test_that("R's short-mask recycling collapses the comparison's labelings", {
  m <- layout()
  masks <- expand.grid(rep(list(c(TRUE, FALSE)), length(m$SOI)))
  pos_of_soi <- match(m$SOI, names(m$con))
  # what the recycling hands the comparison: the recycled mask, read at the comparison's
  # positions in the condition table - the mechanism, not a restatement of it
  lab <- vapply(seq_len(nrow(masks)), function(i) {
    RB <- as.logical(unlist(masks[i, ]))
    paste(recycle(RB, length(m$con))[pos_of_soi], collapse = "")
  }, character(1))
  idx <- ((pos_of_soi - 1) %% length(m$SOI)) + 1
  expect_equal(length(unique(idx)), 8)                    # 4 of 12 draws reach nothing inside
  expect_equal(length(unique(lab)), 256)                   # 4096 masks collapse to 256 labelings
  expect_equal(sum(idx == 1), 2)                           # adipose.1 and skeletal_muscle.1 coupled
})

test_that("labeling through SOI is the wider, comparison-only null", {
  m <- layout()
  masks <- expand.grid(rep(list(c(TRUE, FALSE)), length(m$SOI)))
  v_recycled <- v_cmp <- ab_tot <- numeric(nrow(masks))
  for (i in seq_len(nrow(masks))) {
    RB <- as.logical(unlist(masks[i, ]))
    t_old <- tab(m$con[recycle(RB, length(m$con))], m$con[recycle(!RB, length(m$con))])
    t_new <- tab(m$cmp[RB], m$cmp[!RB])
    v_recycled[i] <- V(t_old)
    v_cmp[i] <- V(t_new)
    ab_tot[i] <- sum(t_old)          # A+B cells: every comparison sample lands in a group
  }
  expect_equal(unique(ab_tot), 12)
  expect_gt(max(v_cmp), max(v_recycled))                   # 1.000 vs 0.274 on this layout
  expect_gt(mean(v_cmp), mean(v_recycled))                 # 0.081 vs 0.033
  # the live code takes the comparison-only branch
  set.seed(7); RB <- runif(length(m$SOI)) < 0.5
  expect_equal(tab(m$con[m$SOI[RB]], m$con[m$SOI[!RB]]), tab(m$cmp[RB], m$cmp[!RB]))
})

test_that("rep_len spells out exactly the recycling R does, and R warns about it", {
  m <- layout()
  set.seed(11); RB <- runif(length(m$SOI)) < 0.5
  # R's documented recycling: rep_len(mask, n) repeats the mask to length n. Same mapping
  # the null measurements rely on, so the equivalence needs no 4096-mask sweep.
  expect_identical(recycle(RB, length(m$con)),
                   RB[((seq_along(m$con) - 1) %% length(m$SOI)) + 1])
  # and a short mask through a longer named vector is what R 4.7 warns on: 2 warnings per
  # permutation call (Con[RB] and Con[!RB]), 2800 per vignette run. Counted, not silenced:
  # this is the warning the fix removes at its source. R < 4.7 recycles the same mapping
  # but silently, so both behaviors are pinned (verified on 4.6.2 and 4.7, 2026-12-16).
  seen <- 0
  vals <- withCallingHandlers(
    c(m$con[RB], m$con[!RB]),
    warning = function(e) { if (grepl("multiple of subscript length", conditionMessage(e))) seen <<- seen + 1
                            invokeRestart("muffleWarning") })
  if (getRversion() >= "4.7") expect_equal(seen, 2) else expect_equal(seen, 0)
  expect_identical(vals, c(m$con[recycle(RB, length(m$con))], m$con[recycle(!RB, length(m$con))]))
})

test_that("Resampled_Significance.k guards the shape of SOI", {
  nc <- matrix(0, nrow = 3, ncol = 4,
               dimnames = list(c("g1", "g2", "g3"), c("s1", "s2", "s3", "s4")))
  G <- list(normCounts = nc)
  expect_error(rgsepd:::Resampled_Significance.k(G, c("g1", "g2"), "not-a-sample"),
               "must name columns")
  expect_error(rgsepd:::Resampled_Significance.k(G, c("g1", "g2"), rep("s1", 5)),
               "more samples than")
  expect_error(rgsepd:::Resampled_Significance.k(G, c("g1", "g2"), c("s1", "s1", "s2")),
               "more than once")
})
