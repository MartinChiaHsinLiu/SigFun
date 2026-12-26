## Signature-competitive reference: for every set, T_G of the real
## signature is compared with T_G of random signatures built from |A| random
## genes outside A (score = mean z-score of the genes; binary S: the top n1
## samples = 1). Each signature's own genes leave Z and every set.

.scSignatureStat <- function(xs, sig, asig, m, k, gram = NULL) {
    if (!is.null(gram)) {
        return(.scSignatureStatGram(xs, sig, asig, m, k, gram))
    }
    su <- .scSetup(xs, sig, asig, k)
    u <- drop(crossprod(su$res, su$r))^2
    u[asig] <- 0
    as.numeric(m %*% u) / sum(su$r^2)
}

## Same statistic from the n x n Gram matrix gram = xs %*% t(xs): the top-k
## principal components of the genes outside asig are the top-k
## eigenvectors of gram - xs[, asig] %*% t(xs[, asig]), and
## t(res) %*% r = t(xs) %*% (r - q q' r). Avoids one SVD of the n x p
## matrix per random signature.
.scSignatureStatGram <- function(xs, sig, asig, m, k, gram) {
    xa <- xs[, asig, drop = FALSE]
    z <- if (k == 0) {
        matrix(0, nrow(xs), 0)
    } else {
        ev <- eigen(gram - tcrossprod(xa), symmetric = TRUE)
        ev$vectors[, seq_len(k), drop = FALSE]
    }
    d <- cbind(1, z)
    q <- qr.Q(qr(d))
    ph <- if (.scIsBinary(sig)) .scLogitFit(sig, d)$p else
        drop(q %*% crossprod(q, sig))
    r <- sig - ph
    w <- r - drop(q %*% crossprod(q, r))
    u <- drop(crossprod(xs, w))^2
    u[asig] <- 0
    as.numeric(m %*% u) / sum(r^2)
}

.scRandomSignature <- function(zs, genesR, binary, n1) {
    score <- rowMeans(zs[, genesR, drop = FALSE])
    if (!binary) {
        return(score)
    }
    s <- numeric(length(score))
    s[order(-score)[seq_len(n1)]] <- 1
    s
}

## Matched reference (method "matched"): genes are put in 5 x 5 strata of
## mean expression (mu) and residual connectivity (kappa = share of a gene's
## variance, after removing [1, Z], explained by the top 50 residual
## principal components); each signature gene gets the pool of non-signature
## genes in its stratum, widened along kappa until it has >= 20 genes.
.scMatchPools <- function(x, xs, a, K, npc = 50, nbin = 5, minpool = 20) {
    z <- .scPcs(xs[, .scKeep(ncol(xs), a), drop = FALSE], K)
    q <- qr.Q(qr(cbind(1, z)))
    res <- xs - q %*% crossprod(q, xs)
    npc <- max(1L, min(npc, nrow(xs) - ncol(q) - 1L, ncol(xs) - 1L))
    sv <- svd(res, nu = 0, nv = npc)
    kappa <- colSums((t(sv$v) * sv$d[seq_len(npc)])^2) /
        pmax(colSums(res^2), 1e-12)
    bin <- function(v) {
        br <- stats::quantile(v, seq(0, 1, length.out = nbin + 1))
        findInterval(v, br[-c(1, nbin + 1)]) + 1L
    }
    bm <- bin(rowMeans(x))
    bk <- bin(kappa)
    keep <- .scKeep(ncol(xs), a)
    lapply(a, function(g) {
        w <- 0
        repeat {
            pool <- keep[bm[keep] == bm[g] & abs(bk[keep] - bk[g]) <= w]
            if (length(pool) >= minpool || w >= nbin) return(pool)
            w <- w + 1
        }
    })
}

## One matched draw: one gene per signature gene from its pool, no repeats.
.scMatchedDraw <- function(pools, keep) {
    out <- integer(0)
    for (pool in pools) {
        cand <- setdiff(pool, out)
        if (length(cand) == 0) cand <- setdiff(keep, out)
        out <- c(out, cand[sample.int(length(cand), 1)])
    }
    out
}

## Rank p of v0 among the rows of ref, per column: (1 + #{ref >= v0}) / (R + 1).
.scRankP <- function(v0, ref) {
    big <- colSums(ref >= rep(v0 - 1e-9 * abs(v0), each = nrow(ref)))
    (1 + big) / (nrow(ref) + 1)
}

## log T standardized by the reference: z (population sd), p_z = 1 - Phi(z);
## p_comp = rank p of T. Double standardization: d = z - median over sets of
## z, for the signature and for every random signature; p_d = rank p of d.
.scCompare <- function(t0, tr) {
    lt <- log(pmax(tr, 1e-300))
    mu <- colMeans(lt)
    sdp <- sqrt(colMeans(sweep(lt, 2, mu)^2))
    z <- (log(pmax(t0, 1e-300)) - mu) / sdp
    zr <- sweep(sweep(lt, 2, mu), 2, sdp, "/")
    dr <- zr - apply(zr, 1, stats::median)
    d <- z - stats::median(z)
    data.frame(pComp = .scRankP(t0, tr), z = z,
        pZ = stats::pnorm(z, lower.tail = FALSE), d = d, pD = .scRankP(d, dr))
}

.scCompetitiveCore <- function(x, s, setsFull, a, K, nRandom, randomGenes,
    BPPARAM, method = "matched", alpha = 0.05) {
    xs <- .scCenter(x)
    zs <- sweep(xs, 2, sqrt(colMeans(xs^2)), "/")
    m <- .scMembership(setsFull, ncol(xs))
    gram <- tcrossprod(xs)
    t0 <- .scSignatureStat(xs, s, a, m, K, gram)
    if (is.null(randomGenes)) {
        keep <- .scKeep(ncol(xs), a)
        randomGenes <- if (method == "matched") {
            pools <- .scMatchPools(x, xs, a, K)
            lapply(seq_len(nRandom), function(i) .scMatchedDraw(pools, keep))
        } else {
            lapply(seq_len(nRandom),
                function(i) keep[sample.int(length(keep), length(a))])
        }
    }
    if (method == "matched" &&
        length(randomGenes) + 1 < 2 * length(setsFull) / alpha) {
        cli::cli_alert_warning("With {length(randomGenes)} random signatures
            the smallest p is {signif(1 / (length(randomGenes) + 1), 2)},
            too large for the Benjamini-Hochberg step over
            {length(setsFull)} sets; use nRandom >=
            {ceiling(2 * length(setsFull) / alpha)}.")
    }
    binary <- .scIsBinary(s)
    tr <- .scBplapply(randomGenes, function(g) {
        sg <- .scRandomSignature(zs, g, binary, sum(s))
        .scSignatureStat(xs, sg, g, m, K, gram)
    }, BPPARAM = BPPARAM)
    tr <- do.call(rbind, tr)
    out <- data.frame(ID = names(setsFull), stat = t0, .scCompare(t0, tr),
        row.names = NULL)
    out$pZ.adjust <- stats::p.adjust(out$pZ, "BH")
    out$pSpec <- if (method == "matched") out$pD else out$pZ
    out$pSpec.adjust <- stats::p.adjust(out$pSpec, "BH")
    out$pD <- NULL
    if (method != "matched") out$d <- NULL
    attr(out, "method") <- method
    out
}

#' @title Comparison with Random Signatures
#' @description For every gene set, compares the conditional association
#' statistic of the signature (as in \code{\link{sigCondTest}}) with the
#' same statistic for random signatures of the same size. This answers
#' whether the set is more strongly tied to this signature than to an
#' arbitrary combination of the same number of genes, which matters because
#' after removing the global axes almost any composite score is still
#' associated with many pathways.
#'
#' @inheritParams sigCondTest
#' @param nRandom Number of random signatures. Default 9999: with the
#' rank p, the smallest possible p is 1 / (nRandom + 1), and the
#' Benjamini-Hochberg step over m sets needs p-values down to about
#' alpha / m, so a warning is given when nRandom + 1 < 2 m / alpha.
#' @param method \code{"matched"} (default) or \code{"uniform"}; see
#' Details.
#' @param alpha Level used only for the nRandom warning. Default 0.05.
#' @param randomGenes Optional list of gene index vectors (rows of the
#' assay), one per random signature, to reproduce a given draw; overrides
#' \code{nRandom}.
#' @param BPPARAM A \code{BiocParallelParam} for the random signatures.
#'
#' @return \code{seData} with \code{metadata} entry \code{sigCompetitive}, a
#' data frame with \code{ID}, \code{stat} (statistic of the signature),
#' \code{pComp} (rank p of \code{stat} among the random signatures),
#' \code{z} (standardized log statistic), \code{pZ} (normal p of
#' \code{z}), \code{d} (method \code{"matched"} only: \code{z} minus its
#' median over the sets), \code{pZ.adjust}, \code{pSpec} (the p-value of
#' the method: rank p of \code{d} for \code{"matched"}, \code{pZ} for
#' \code{"uniform"}) and \code{pSpec.adjust} (Benjamini-Hochberg).
#'
#' @details A random signature is built from random genes outside the
#' signature: the mean z-score of the genes; for a binary signature the
#' samples with the highest n1 scores are set to 1, where n1 is the number
#' of samples with S = 1. The genes of each signature, real or random, are
#' removed from Z and from every set. Random draws: call
#' \code{set.seed()} first for reproducible results.
#'
#' \code{method = "matched"}: each random signature takes, for every
#' signature gene, a random non-signature gene of similar mean expression
#' and residual connectivity (5 x 5 strata; connectivity = share of the
#' gene's variance, after removing the global axes, explained by the top 50
#' residual principal components). The comparison uses \code{d}, which also
#' removes the signature's typical association with all sets, and the rank
#' p. Signature genes are usually highly expressed, highly connected genes,
#' and a uniform reference does not account for that: in simulations built
#' from five real data sets, scores of such genes with no specific link to a
#' set were called specific 9-19\% of the time at the 5\% level with
#' \code{"uniform"}, and 5\% with \code{"matched"}. The matched reference
#' assumes the signature is a score of \code{sigGenes}.
#'
#' \code{method = "uniform"}: random genes drawn uniformly, normal p of
#' \code{z} (the method of SigFun 0.99.12), kept for comparison.
#'
#' @seealso \code{\link{sigCond}}
#' @export
#' @examples
#' data("expr.data")
#' data("SIG_MAT")
#' data("SIG_GENES")
#' data("t2g")
#' seData <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(abundance = as.matrix(expr.data)),
#'     colData = S4Vectors::DataFrame(SIG_MAT))
#' hallmark <- t2g[grepl("^HALLMARK", t2g$gs_name), ]
#' set.seed(1)
#' res <- sigCompetitive(seData, hallmark, SIG_GENES, K = 7, nRandom = 19,
#'     BPPARAM = BiocParallel::SerialParam())
#' head(S4Vectors::metadata(res)$sigCompetitive)
sigCompetitive <- function(seData, t2g, sigGenes, K = NULL, nRandom = 9999,
    method = c("matched", "uniform"), sigCol = "value", assayName = 1,
    minSize = 10, maxSize = 500, randomGenes = NULL, alpha = 0.05,
    BPPARAM = BiocParallel::bpparam()) {
    method <- match.arg(method)
    inp <- .scInput(seData, sigGenes, t2g, sigCol, assayName, minSize,
        maxSize)
    kk <- .scResolveK(.scCenter(inp$x), inp$a, K)
    out <- .scCompetitiveCore(inp$x, inp$s, inp$setsFull, inp$a, kk$K,
        nRandom, randomGenes, BPPARAM, method, alpha)
    S4Vectors::metadata(seData)$sigCompetitive <- out
    seData
}
