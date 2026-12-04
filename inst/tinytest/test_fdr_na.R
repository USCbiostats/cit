## fdr.cit with missing component p-values (3.1.1): counted as p = 1, observed and permuted, with a warning
## (Codex review 2026-12-04: one unestimable CIT made fdr.cit stop for the whole family)

## one valid and one unestimable CIT (constant instrument), sharing a permutation matrix
set.seed(19)
n <- 200; L <- rnorm(n); G <- L + rnorm(n); T <- G + rnorm(n)
P <- replicate(10, sample.int(n))
a <- cit.cp(L, G, T, perm.index = P, rseed = 8, maxit = 100)
b <- cit.cp(rep(1, n), G, T, perm.index = P, rseed = 8, maxit = 100)
expect_true(anyNA(b[1, c("p_TassocL", "p_GassocLgvnT")]))
expect_warning(f <- fdr.cit(list(a, b)), "missing component p-values")
expect_equal(nrow(f), 2)
expect_equal(f$q.cit[2], 1)
expect_equal(f$p.cit.cal[2], 1)
expect_true(f$q.cit[1] >= 0 && f$q.cit[1] <= 1)
expect_true(is.na(f$p_TassocL[2]))                     # reported as missing, not as 1

## same result as setting the missing values to 1: observed and permuted
set.seed(20261204)
m <- 100; B <- 10
pn <- c("p_TassocL", "p_TassocGgvnL", "p_GassocLgvnT", "p_LindTgvnG")
Pobs <- matrix(pnorm(rnorm(m * 4) + rbinom(m * 4, 1, 0.5) * 3, lower.tail = FALSE), m, 4)
Pp <- lapply(seq_len(B), function(b) { d <- as.data.frame(matrix(runif(m * 4), m, 4)); names(d) <- pn; d })
mk <- function(P, Pp) lapply(seq_len(nrow(P)), function(i) {
  x <- rbind(P[i, ], t(vapply(Pp, function(d) unlist(d[i, pn]), numeric(4))))
  d <- as.data.frame(x); names(d) <- pn
  cbind(p_cit = apply(x, 1, max), d)
})
Pna <- Pobs; Pna[5, 2] <- NA; P1 <- Pobs; P1[5, 2] <- 1
Ppna <- Pp; Ppna[[3]][7, 3] <- NA; Pp1 <- Pp; Pp1[[3]][7, 3] <- 1
expect_warning(fna <- fdr.cit(mk(Pna, Ppna)), "missing component p-values")
f1 <- fdr.cit(mk(P1, Pp1))
qn <- setdiff(names(f1), c("p.cit", pn))
expect_equal(fna[, qn], f1[, qn])
expect_equal(fna$q.cit[5], 1)

## permuted values only: no warning, same as 1
expect_silent(fp <- fdr.cit(mk(Pobs, Ppna)))
expect_equal(fp[, qn], fdr.cit(mk(Pobs, Pp1))[, qn])
