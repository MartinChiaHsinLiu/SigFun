## Analytic p-values. .scImhof: P(sum_j lam_j chi2_{h_j} > x) (Imhof 1961),
## weights scaled by max |lam|, result clipped to [1e-15, 1].
## .scRotationP: exact rotation p of T = ||Rg'r||^2 / ||r||^2 for a
## Gaussian linear S | Z. .scScoreP: asymptotic p of the binary score
## statistic Q = ||Rg'r||^2.

.scImhof <- function(lam, h = rep(1, length(lam)), x = 0) {
    s <- max(abs(lam))
    res <- CompQuadForm::imhof(x / s, lam / s, h = h,
        delta = rep(0, length(lam)), epsabs = 1e-14, epsrel = 1e-10,
        limit = 10000)
    min(max(res$Qq, 1e-15), 1)
}

.scNonzeroEigen <- function(g) {
    lam <- eigen(g, symmetric = TRUE, only.values = TRUE)$values
    lam[lam > 1e-10 * max(lam)]
}

.scRotationP <- function(rg, r, d) {
    t <- sum(crossprod(rg, r)^2) / sum(r^2)
    lam <- .scNonzeroEigen(crossprod(rg))
    .scImhof(c(lam - t, -t), c(rep(1, length(lam)), d - length(lam)))
}

## Symmetric square root of V = W - W D (D'WD)^-1 D'W, the null covariance
## of S - p_hat (W = diag p(1 - p)).
.scVHalf <- function(ph, d) {
    w <- ph * (1 - ph)
    dw <- d * w
    v <- diag(w) - dw %*% solve(crossprod(d, dw), t(dw))
    e <- eigen((v + t(v)) / 2, symmetric = TRUE)
    e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}

.scScoreP <- function(vh, rg, q) {
    mg <- vh %*% rg
    g <- if (ncol(mg) <= nrow(mg)) crossprod(mg) else tcrossprod(mg)
    .scImhof(.scNonzeroEigen(g), x = q)
}
