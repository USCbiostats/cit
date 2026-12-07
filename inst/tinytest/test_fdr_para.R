## fdr.q.para (3.1.2): pi0 capped at 1 as in fdr.od, and confidence limits as in fdr.od without its permutation terms

## the 3.1.1 function, for comparison
old_para <- function(pvals) {
  m <- length(pvals); new.order <- order(pvals); po <- pvals[new.order]; qvals <- rep(NA, m)
  for (tst in 1:m) {
    thresh <- po[tst]
    if (thresh > .99) qvals[tst] <- 1
    if (thresh < 1) {
      S <- sum(pvals <= thresh); Sp <- m * thresh
      prod2 <- (1 - S / m) / (1 - Sp / m); prod2 <- ifelse(is.na(prod2), .5, prod2); prod2 <- ifelse(prod2 < .5, .5, prod2)
      qvals[tst] <- Sp / S * prod2
    }
    qvals[1:tst] <- ifelse(qvals[1:tst] > qvals[tst], qvals[tst], qvals[1:tst])
  }
  q <- qvals[order(new.order)]; ifelse(q > 1, 1, q)
}

set.seed(20261207)
m <- 200
p_null <- runif(m)                                              # pi0 > 1 at many thresholds
p_mix  <- c(runif(150), rbeta(50, 0.1, 1))
p_ties <- c(rep(0.01, 5), runif(m - 5))

## q-values unchanged: pi0 > 1 only when the FDR estimate is already above 1
for (p in list(p_null, p_mix, p_ties)) expect_equal(fdr.q.para(p), old_para(p))

## ci = TRUE: same q-values, ordered limits within [0, 1]
f <- fdr.q.para(p_mix, ci = TRUE)
expect_equal(names(f), c("q", "q.ll", "q.ul"))
expect_equal(f$q, fdr.q.para(p_mix))
expect_true(all(f$q.ll <= f$q & f$q <= f$q.ul & f$q.ul <= 1 & f$q.ll >= 0))

## limits by hand: FDR and limits at every threshold, then each p takes the triple at its minimising threshold >= p
hand <- function(p, cl = .95, od = 1) {
  m <- length(p); z <- qnorm(1 - (1 - cl) / 2)
  at <- t(sapply(p, function(t) {
    S <- sum(p <= t); pi0 <- min(max((m - S) / (m - m * t), .5), 1)
    fdr <- m * t / S * pi0; se <- sqrt(od * (1 / S + 1 / max(m - S, 1)))
    c(fdr, fdr * exp(-z * se), fdr * exp(z * se))
  }))
  out <- t(sapply(p, function(t) { k <- which(p >= t); at[k[which.min(at[k, 1])], ] }))
  out <- pmin(out, 1); dimnames(out) <- NULL; out
}
expect_equal(unname(as.matrix(f)), hand(p_mix))
expect_equal(unname(as.matrix(fdr.q.para(p_mix, ci = TRUE, cl = .9, od = 3))), hand(p_mix, cl = .9, od = 3))

## agrees with the permutation estimator, fdr.od, when the permuted p-values are uniform and numerous
B <- 2000
perml <- lapply(seq_len(B), function(b) data.frame(p = runif(m)))
for (t in sort(p_mix)[c(10, 25, 40)]) {
  r <- fdr.od(p_mix, perml, "p", m, t, od = 1)
  S <- sum(p_mix <= t)
  ## parametric estimate and limits at t, before the running minimum
  pi0 <- min(max((m - S) / (m - m * t), .5), 1); fdr <- m * t / S * pi0
  se <- sqrt(1 / S + 1 / (m - S))
  expect_equal(unname(r["fdr"]), fdr, tolerance = 0.05)
  expect_equal(unname(r["fdr.ul"]), fdr * exp(qnorm(.975) * se), tolerance = 0.05)
  expect_equal(unname(r["fdr.ll"]), fdr * exp(-qnorm(.975) * se), tolerance = 0.05)
}
