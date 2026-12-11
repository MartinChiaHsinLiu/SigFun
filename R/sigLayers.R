## Three-layer decomposition of the signature: Var(S) = global +
## neighbourhood + specific, global = R2(S ~ [1, Z]), neighbourhood =
## (1 - R2) h2, specific = (1 - R2)(1 - h2); h2 is the REML share of the
## residual variance of S explained by a kernel of the residualized,
## standardized genes outside A.

## Orthonormal basis of the complement of [1, Z].
.scComplement <- function(d) {
    q <- qr.Q(qr(d), complete = TRUE)
    q[, -seq_len(ncol(d)), drop = FALSE]
}

## Eigen-decomposition of the kernel W W' / p in the complement space, mean
## diagonal scaled to 1.
.scKernelEigen <- function(qc, res) {
    w <- sweep(res, 2, sqrt(colMeans(res^2)), "/")
    w <- w[, is.finite(colSums(w)), drop = FALSE]
    b <- crossprod(qc, w)
    kq <- tcrossprod(b) / ncol(w)
    ev <- eigen(kq / mean(diag(kq)), symmetric = TRUE)
    list(values = pmax(ev$values, 0), vectors = ev$vectors)
}

## REML for y ~ N(0, s2 (h K + (1 - h) I)); profile over s2.
.scRemlH2 <- function(y, ke) {
    ys <- drop(crossprod(ke$vectors, y))^2
    m <- length(ys)
    nll <- function(h) {
        v <- h * ke$values + (1 - h)
        0.5 * (m * log(mean(ys / v)) + sum(log(v)))
    }
    opt <- stats::optimize(nll, c(0, 1), tol = 1e-8)
    h <- opt$minimum
    eps <- 1e-4
    hh <- min(max(h, 2 * eps), 1 - 2 * eps)
    d2 <- (nll(hh + eps) - 2 * nll(hh) + nll(hh - eps)) / eps^2
    lrt <- 2 * (nll(0) - opt$objective)
    list(h2 = h, se = if (d2 > 0) 1 / sqrt(d2) else NA_real_,
        p = 0.5 * stats::pchisq(lrt, 1, lower.tail = FALSE))
}

.scLayersOne <- function(xs, s, a, k) {
    d <- cbind(1, .scPcs(xs[, .scKeep(ncol(xs), a), drop = FALSE], k))
    qc <- .scComplement(d)
    keep <- .scKeep(ncol(xs), a)
    res <- xs[, keep, drop = FALSE] -
        d %*% qr.solve(d, xs[, keep, drop = FALSE])
    y <- drop(crossprod(qc, s))
    r2 <- 1 - sum(y^2) / sum((s - mean(s))^2)
    fit <- .scRemlH2(y, .scKernelEigen(qc, res))
    c(global = r2, neighbourhood = (1 - r2) * fit$h2,
        specific = (1 - r2) * (1 - fit$h2), h2Local = fit$h2,
        h2SE = fit$se, h2P = fit$p)
}

.scLayersTable <- function(obs, rnd) {
    lay <- c("global", "neighbourhood", "specific", "h2Local")
    q <- apply(rnd[, lay, drop = FALSE], 2, stats::quantile,
        probs = c(0.05, 0.5, 0.95))
    n <- nrow(rnd)
    data.frame(layer = lay, observed = obs[lay], random05 = q[1, ],
        random50 = q[2, ], random95 = q[3, ],
        pHigh = (1 + colSums(rnd[, lay, drop = FALSE] >=
            rep(obs[lay], each = n))) / (n + 1),
        pLow = (1 + colSums(rnd[, lay, drop = FALSE] <=
            rep(obs[lay], each = n))) / (n + 1), row.names = NULL)
}

.scLayersCore <- function(x, s, a, K, nRandom, BPPARAM) {
    xs <- .scCenter(x)
    obs <- .scLayersOne(xs, s, a, K)
    zs <- sweep(xs, 2, sqrt(colMeans(xs^2)), "/")
    pool <- .scKeep(ncol(xs), a)
    draws <- lapply(seq_len(nRandom),
        function(i) pool[sample.int(length(pool), length(a))])
    binary <- .scIsBinary(s)
    rnd <- BiocParallel::bplapply(draws, function(g) {
        .scLayersOne(xs, .scRandomSignature(zs, g, binary, sum(s)), g, K)
    }, BPPARAM = BPPARAM)
    tab <- .scLayersTable(obs, do.call(rbind, rnd))
    attr(tab, "h2") <- obs[c("h2Local", "h2SE", "h2P")]
    tab
}

#' @title Global, Neighbourhood and Specific Layers of a Signature
#' @description Splits the variance of the signature into three layers:
#' global (explained by the K global axes), neighbourhood (explained by
#' local co-expression with other genes once the global axes are removed)
#' and specific (the rest). Each share is compared with random signatures
#' of the same size.
#'
#' @inheritParams sigCondTest
#' @param nRandom Number of random signatures for the reference. Default
#' 200.
#' @param BPPARAM A \code{BiocParallelParam} for the random signatures.
#'
#' @return \code{seData} with \code{metadata} entry \code{sigLayers}, a data
#' frame with one row per layer (\code{global}, \code{neighbourhood},
#' \code{specific}, and \code{h2Local}, the neighbourhood share of the
#' residual variance) and columns \code{observed}, \code{random05},
#' \code{random50}, \code{random95} (quantiles over random signatures),
#' \code{pHigh} and \code{pLow} (empirical p for the observed share being
#' above or below the random ones). Attribute \code{h2} holds the REML
#' estimate of \code{h2Local}, its standard error and likelihood-ratio p.
#'
#' @details h2Local is a restricted maximum likelihood estimate in the
#' space orthogonal to the intercept and Z, with a kernel built from the
#' residualized, standardized genes outside the signature (a linear
#' approximation, also for binary signatures). The likelihood-ratio p of
#' h2Local is nearly always small, also for random signatures, so the
#' comparison with the
#' random reference (\code{pHigh}, \code{pLow}) is the main result. Call
#' \code{set.seed()} first for reproducible results.
#'
#' @seealso \code{\link{sigCond}}
#' @export
#' @examples
#' data("expr.data")
#' data("SIG_MAT")
#' data("SIG_GENES")
#' seData <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(abundance = as.matrix(expr.data)),
#'     colData = S4Vectors::DataFrame(SIG_MAT))
#' set.seed(1)
#' res <- sigLayers(seData, SIG_GENES, K = 7, nRandom = 9,
#'     BPPARAM = BiocParallel::SerialParam())
#' S4Vectors::metadata(res)$sigLayers
sigLayers <- function(seData, sigGenes, K = NULL, nRandom = 200,
    sigCol = "value", assayName = 1, BPPARAM = BiocParallel::bpparam()) {
    inp <- .scInput(seData, sigGenes, NULL, sigCol, assayName)
    kk <- .scResolveK(.scCenter(inp$x), inp$a, K)
    tab <- .scLayersCore(inp$x, inp$s, inp$a, kk$K, nRandom, BPPARAM)
    S4Vectors::metadata(seData)$sigLayers <- tab
    seData
}
