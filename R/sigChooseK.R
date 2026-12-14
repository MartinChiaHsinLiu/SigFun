## Number of global axes K: Horn parallel analysis (PA), eigenvalue ratio
## (ER) and Bai-Ng IC_p2 (BN) on the sample-space eigenvalues of xk
## (samples x genes, centred, signature genes removed). kmax and the BN grid
## are capped at rank - 1 for small n.
.scChooseK <- function(xk, nPerm = 20, kmax = 40) {
    ev <- svd(xk, nu = 0, nv = 0)$d^2
    null <- vapply(seq_len(nPerm), function(i) {
        svd(apply(xk, 2, sample), nu = 0, nv = 0)$d^2
    }, numeric(length(ev)))
    thr <- apply(null, 1, stats::quantile, probs = 0.95, type = 7)
    above <- ev > thr
    kPa <- if (all(above)) length(ev) else which(!above)[1] - 1
    kmax <- min(kmax, length(ev) - 2)
    kEr <- which.max(ev[seq_len(kmax)] / ev[seq_len(kmax) + 1])
    n <- nrow(xk)
    p <- ncol(xk)
    tot <- sum(xk^2)
    ks <- seq_len(min(41, length(ev) - 1)) - 1
    v <- vapply(ks, function(k) (tot - sum(ev[seq_len(k)])) / (n * p),
        numeric(1))
    icp2 <- log(v) + ks * (n + p) / (n * p) * log(min(n, p))
    list(PA = kPa, ER = kEr, BN = ks[which.min(icp2)], eigen = ev)
}

## Default K: Bai-Ng for n >= 60, parallel analysis for n < 60 (Bai-Ng picks
## K close to n at n = 40), at least 0 and at most floor(n / 5). K = 0
## (no global axis) is allowed: forcing K = 1 when there is no global axis
## inflates the type I error (Aim 4.1 simulation).
.scDefaultK <- function(xk, nPerm = 20) {
    n <- nrow(xk)
    kk <- .scChooseK(xk, nPerm = nPerm)
    rule <- if (n < 60) "PA" else "BN"
    list(K = as.integer(min(max(kk[[rule]], 0), floor(n / 5))), rule = rule,
        PA = kk$PA, BN = kk$BN, ER = kk$ER, eigen = kk$eigen)
}

#' @title Choose the Number of Global Axes
#' @description Estimates K, the number of global expression axes (principal
#' components of the expression matrix without the signature genes) that
#' \code{\link{sigCondTest}} conditions on. Three rules are computed: Horn's
#' parallel analysis (PA), the Bai-Ng IC_p2 criterion (BN) and the
#' eigenvalue ratio (ER).
#'
#' @param seData A \code{SummarizedExperiment}; the assay holds log-scale
#' expression (genes in rows, samples in columns).
#' @param sigGenes Character vector of signature genes (row names of the
#' assay). They are removed before the principal components are computed.
#' @param sigCol Column of \code{colData} holding the signature (samples
#' with a missing signature are dropped). Default \code{"value"}.
#' @param assayName Name or index of the assay. Default 1.
#' @param nPerm Number of column permutations for parallel analysis.
#' Default 20.
#'
#' @return A list with \code{K} (the default: BN when there are at least 60
#' samples, PA otherwise, at most floor(n / 5); 0 means no global axis is
#' removed), \code{rule}
#' (the rule behind \code{K}), \code{PA}, \code{BN}, \code{ER} (the
#' uncapped values of each rule) and \code{eigen} (sample-space eigenvalues).
#'
#' @details Parallel analysis uses random permutations; call
#' \code{set.seed()} first for reproducible results. The Bai-Ng rule is
#' unreliable with fewer than about 60 samples (it chose K close to n with
#' 40 samples in our simulations), hence the switch to PA.
#'
#' @references
#' Horn JL (1965) Psychometrika 30:179-185.
#' Bai J, Ng S (2002) Econometrica 70:191-221.
#' @export
#' @examples
#' data("expr.data")
#' data("SIG_MAT")
#' data("SIG_GENES")
#' seData <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(abundance = as.matrix(expr.data)),
#'     colData = S4Vectors::DataFrame(SIG_MAT))
#' set.seed(1)
#' kk <- sigChooseK(seData, SIG_GENES)
#' kk[c("K", "rule", "PA", "BN")]
sigChooseK <- function(seData, sigGenes, sigCol = "value", assayName = 1,
    nPerm = 20) {
    inp <- .scInput(seData, sigGenes, NULL, sigCol, assayName)
    xs <- .scCenter(inp$x)
    .scDefaultK(xs[, .scKeep(ncol(xs), inp$a), drop = FALSE], nPerm = nPerm)
}

## K for the exported functions: user value or the default rule.
.scResolveK <- function(xs, a, K) {
    if (!is.null(K)) {
        return(list(K = as.integer(K), rule = "user"))
    }
    .scDefaultK(xs[, .scKeep(ncol(xs), a), drop = FALSE])
}
