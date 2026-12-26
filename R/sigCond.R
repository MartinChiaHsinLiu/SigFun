#' @title Conditional Signature-to-Function Workflow
#' @description Runs the whole conditional workflow in one call: chooses K
#' (\code{\link{sigChooseK}}), tests every gene set conditionally on the
#' global axes (\code{\link{sigCondTest}}), compares each set's statistic
#' with random signatures (\code{\link{sigCompetitive}}) and, optionally,
#' splits the signature into global, neighbourhood and specific layers
#' (\code{\link{sigLayers}}). The same K is used throughout.
#'
#' @inheritParams sigCondTest
#' @param nRandom Number of random signatures for
#' \code{\link{sigCompetitive}}. Default 9999.
#' @param method Reference of \code{\link{sigCompetitive}}:
#' \code{"matched"} (default) or \code{"uniform"}.
#' @param layers Logical. Also run \code{\link{sigLayers}} (200 random
#' signatures). Default \code{TRUE}.
#' @param alpha Threshold on the Benjamini-Hochberg adjusted p-values for
#' the \code{significant} column. Default 0.05.
#'
#' @return \code{seData} with the \code{metadata} entries of the functions
#' above and \code{sigCond}, a data frame with one row per gene set:
#' \code{ID}, \code{setSize}, \code{stat}, \code{pvalue}, \code{p.adjust}
#' (conditional test), \code{pComp}, \code{z}, \code{d}, \code{pZ},
#' \code{pSpec}, \code{pSpec.adjust} (comparison with random signatures)
#' and \code{significant} (\code{p.adjust < alpha} and
#' \code{pSpec.adjust < alpha}: the set is associated with the signature
#' beyond the global axes, and more strongly than with random signatures
#' built from comparable genes).
#'
#' @details Random numbers are used by the K rule, the CRT and the random
#' signatures; call \code{set.seed()} first for reproducible results.
#' @seealso \code{\link{sig2Fun}} for the correlation-ranking and GSEA
#' workflow.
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
#' res <- sigCond(seData, hallmark, SIG_GENES, K = 7, B = 199,
#'     nRandom = 19, layers = FALSE, BPPARAM = BiocParallel::SerialParam())
#' head(S4Vectors::metadata(res)$sigCond)
sigCond <- function(seData, t2g, sigGenes, K = NULL, B = NULL,
    nRandom = 9999, method = c("matched", "uniform"), layers = TRUE,
    alpha = 0.05, sigCol = "value", assayName = 1, minSize = 10,
    maxSize = 500, BPPARAM = BiocParallel::bpparam()) {
    method <- match.arg(method)
    inp <- .scInput(seData, sigGenes, t2g, sigCol, assayName, minSize,
        maxSize)
    kk <- .scResolveK(.scCenter(inp$x), inp$a, K)
    tst <- .scCondCore(inp$x, inp$s, inp$sets, inp$a, kk, B, NULL, BPPARAM)
    cmp <- .scCompetitiveCore(inp$x, inp$s, inp$setsFull, inp$a, kk$K,
        nRandom, NULL, BPPARAM, method, alpha)
    seData <- .scStoreTest(seData, tst)
    md <- S4Vectors::metadata(seData)
    md$sigCompetitive <- cmp
    if (layers) {
        md$sigLayers <- .scLayersCore(inp$x, inp$s, inp$a, kk$K, 200,
            BPPARAM)
    }
    md$sigCond <- .scMergeResults(tst$table, cmp, alpha)
    S4Vectors::metadata(seData) <- md
    seData
}

.scMergeResults <- function(tst, cmp, alpha) {
    keep <- c("ID", "setSize", "stat", "pvalue", "p.adjust")
    ck <- intersect(c("ID", "pComp", "z", "d", "pZ", "pZ.adjust", "pSpec",
        "pSpec.adjust"), names(cmp))
    out <- merge(tst[, keep], cmp[, ck], by = "ID", sort = FALSE)
    out$significant <- out$p.adjust < alpha & out$pSpec.adjust < alpha
    out <- out[order(!out$significant, out$pvalue, out$pSpec), ]
    rownames(out) <- NULL
    out
}
