## Signature-competitive reference: for every set, T_G of the real
## signature is compared with T_G of random signatures built from |A| random
## genes outside A (score = mean z-score of the genes; binary S: the top n1
## samples = 1). Each signature's own genes leave Z and every set.

.scSignatureStat <- function(xs, sig, asig, m, k) {
    su <- .scSetup(xs, sig, asig, k)
    u <- drop(crossprod(su$res, su$r))^2
    u[asig] <- 0
    as.numeric(m %*% u) / sum(su$r^2)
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

## p_comp = (1 + #{T_r >= T_0}) / (R + 1);
## z = (log T_0 - mean log T_r) / sd log T_r (population sd); p_z = 1 - Phi(z)
.scCompare <- function(t0, tr) {
    big <- colSums(tr >= rep(t0 * (1 - 1e-6), each = nrow(tr)))
    lt <- log(pmax(tr, 1e-300))
    sdp <- sqrt(colMeans(sweep(lt, 2, colMeans(lt))^2))
    z <- (log(pmax(t0, 1e-300)) - colMeans(lt)) / sdp
    data.frame(pComp = (1 + big) / (nrow(tr) + 1), z = z,
        pZ = stats::pnorm(z, lower.tail = FALSE))
}

.scCompetitiveCore <- function(x, s, setsFull, a, K, nRandom, randomGenes,
    BPPARAM) {
    xs <- .scCenter(x)
    zs <- sweep(xs, 2, sqrt(colMeans(xs^2)), "/")
    m <- .scMembership(setsFull, ncol(xs))
    t0 <- .scSignatureStat(xs, s, a, m, K)
    if (is.null(randomGenes)) {
        pool <- .scKeep(ncol(xs), a)
        randomGenes <- lapply(seq_len(nRandom),
            function(i) pool[sample.int(length(pool), length(a))])
    }
    binary <- .scIsBinary(s)
    tr <- BiocParallel::bplapply(randomGenes, function(g) {
        sg <- .scRandomSignature(zs, g, binary, sum(s))
        .scSignatureStat(xs, sg, g, m, K)
    }, BPPARAM = BPPARAM)
    tr <- do.call(rbind, tr)
    out <- data.frame(ID = names(setsFull), stat = t0, .scCompare(t0, tr),
        row.names = NULL)
    out$pZ.adjust <- stats::p.adjust(out$pZ, "BH")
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
#' @param nRandom Number of random signatures. Default 999.
#' @param randomGenes Optional list of gene index vectors (rows of the
#' assay), one per random signature, to reproduce a given draw; overrides
#' \code{nRandom}.
#' @param BPPARAM A \code{BiocParallelParam} for the random signatures.
#'
#' @return \code{seData} with \code{metadata} entry \code{sigCompetitive}, a
#' data frame with \code{ID}, \code{stat} (statistic of the signature),
#' \code{pComp} (empirical p, share of random signatures at least as
#' large), \code{z} (standardized log statistic), \code{pZ} (normal p of
#' \code{z}) and \code{pZ.adjust} (Benjamini-Hochberg).
#'
#' @details A random signature is built from random genes outside the
#' signature: the mean z-score of the genes; for a binary signature the
#' samples with the highest n1 scores are set to 1, where n1 is the number
#' of samples with S = 1. The genes of each signature, real or random, are
#' removed from Z and from every set. \code{pZ} resolves small p-values
#' that \code{pComp} cannot with \code{nRandom} draws. Random draws: call
#' \code{set.seed()} first for reproducible results.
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
sigCompetitive <- function(seData, t2g, sigGenes, K = NULL, nRandom = 999,
    sigCol = "value", assayName = 1, minSize = 10, maxSize = 500,
    randomGenes = NULL, BPPARAM = BiocParallel::bpparam()) {
    inp <- .scInput(seData, sigGenes, t2g, sigCol, assayName, minSize,
        maxSize)
    kk <- .scResolveK(.scCenter(inp$x), inp$a, K)
    out <- .scCompetitiveCore(inp$x, inp$s, inp$setsFull, inp$a, kk$K,
        nRandom, randomGenes, BPPARAM)
    S4Vectors::metadata(seData)$sigCompetitive <- out
    seData
}
