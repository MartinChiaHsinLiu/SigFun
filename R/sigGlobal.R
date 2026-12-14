## Annotation of the global axes: for each PC the gene sets whose mean
## z-score is most correlated with it.
.scAnnotatePcs <- function(xs, u, sets, nTop) {
    zs <- sweep(xs, 2, sqrt(colMeans(xs^2)), "/")
    sc <- vapply(sets, function(g) rowMeans(zs[, g, drop = FALSE]),
        numeric(nrow(xs)))
    rr <- stats::cor(sc, u)
    vapply(seq_len(ncol(u)), function(j) {
        top <- order(-abs(rr[, j]))[seq_len(min(nTop, nrow(rr)))]
        paste(sprintf("%s %+.2f", colnames(sc)[top], rr[top, j]),
            collapse = "; ")
    }, character(1))
}

## Empty sigGlobal table (K = 0), with the same columns as for K > 0.
.scGlobalEmpty <- function(sets) {
    out <- data.frame(pc = integer(0), varShare = numeric(0),
        corSig = numeric(0), r2Cum = numeric(0), corLoadMean = numeric(0),
        corLoadSD = numeric(0))
    if (!is.null(sets)) {
        out$topSets <- character(0)
    }
    out
}

#' @title Describe the Global Axes
#' @description Describes the K global axes that \code{\link{sigCondTest}}
#' conditions on: their share of the expression variance, their
#' correlation with the signature, the cumulative share of the signature
#' variance they explain, and (with \code{t2g}) the gene sets most
#' correlated with each axis.
#'
#' @inheritParams sigCondTest
#' @param t2g Optional TERM2GENE data frame or named list of gene sets used
#' to annotate the axes.
#' @param nTop Number of gene sets listed per axis. Default 3.
#'
#' @return \code{seData} with \code{metadata} entry \code{sigGlobal}, a data
#' frame with one row per axis: \code{pc}, \code{varShare} (share of the
#' expression variance), \code{corSig} (correlation with the signature),
#' \code{r2Cum} (cumulative share of the signature variance),
#' \code{corLoadMean} and \code{corLoadSD} (correlation of the gene
#' loadings with gene mean and SD: values near 1 point to an intensity or
#' technical axis) and, with \code{t2g}, \code{topSets}. With K = 0 the
#' table has no rows.
#'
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
#' res <- sigGlobal(seData, SIG_GENES, K = 7, t2g = hallmark)
#' S4Vectors::metadata(res)$sigGlobal
sigGlobal <- function(seData, sigGenes, K = NULL, t2g = NULL, nTop = 3,
    sigCol = "value", assayName = 1, minSize = 10, maxSize = 500) {
    inp <- .scInput(seData, sigGenes, t2g, sigCol, assayName, minSize,
        maxSize)
    xs <- .scCenter(inp$x)
    k <- .scResolveK(xs, inp$a, K)$K
    if (k == 0) {
        cli::cli_inform("K = 0: no global axis to annotate.")
        S4Vectors::metadata(seData)$sigGlobal <- .scGlobalEmpty(inp$sets)
        return(seData)
    }
    keep <- .scKeep(ncol(xs), inp$a)
    sv <- svd(xs[, keep, drop = FALSE], nu = k, nv = k)
    u <- sv$u[, seq_len(k), drop = FALSE]
    r <- as.numeric(stats::cor(u, inp$s))
    xk <- inp$x[keep, , drop = FALSE]
    out <- data.frame(pc = seq_len(k),
        varShare = sv$d[seq_len(k)]^2 / sum(sv$d^2), corSig = r,
        r2Cum = cumsum(r^2),
        corLoadMean = as.numeric(stats::cor(sv$v, rowMeans(xk))),
        corLoadSD = as.numeric(stats::cor(sv$v, apply(xk, 1, stats::sd))))
    if (!is.null(inp$sets)) {
        out$topSets <- .scAnnotatePcs(xs, u, inp$sets, nTop)
    }
    S4Vectors::metadata(seData)$sigGlobal <- out
    seData
}
