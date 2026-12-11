## The conditional test H0(G): S independent of X_G given Z. A is removed
## from X before the PCs and from every set; Z = top-K PCs of X_-A;
## R = X residualized on [1, Z]; r = S - p_hat(Z) (binary) or the OLS
## residual (continuous); T_G = ||R_G' r||^2 / ||r||^2.

## Everything that depends on (S, A, K) but not on the sets.
.scSetup <- function(xs, s, a, k) {
    z <- .scPcs(xs[, .scKeep(ncol(xs), a), drop = FALSE], k)
    d <- cbind(1, z)
    q <- qr.Q(qr(d))
    res <- xs - q %*% crossprod(q, xs)
    binary <- .scIsBinary(s)
    fit <- if (binary) {
        .scLogitFit(s, d)
    } else {
        list(p = drop(q %*% crossprod(q, s)), method = "ols")
    }
    sq <- s - q %*% crossprod(q, s)
    list(res = res, d = d, q = q, r = s - fit$p, ph = fit$p,
        binary = binary, fitMethod = fit$method,
        r2Glob = 1 - sum(sq^2) / sum((s - mean(s))^2))
}

.scAnalyticP <- function(su, sets, qstat) {
    if (!su$binary) {
        df <- nrow(su$d) - ncol(su$d)
        return(vapply(sets, function(g) {
            .scRotationP(su$res[, g, drop = FALSE], su$r, df)
        }, numeric(1)))
    }
    vh <- .scVHalf(su$ph, su$d)
    vapply(seq_along(sets), function(i) {
        .scScoreP(vh, su$res[, sets[[i]], drop = FALSE], qstat[i])
    }, numeric(1))
}

## Null residuals: refitted Bernoulli CRT (binary: every S* ~ Bern(p_hat)
## is refitted with the ML / Firth rule) or Monte Carlo rotation
## (continuous). Random numbers are drawn here, the refits run in parallel.
.scNullResiduals <- function(su, nb, BPPARAM) {
    n <- nrow(su$d)
    if (!su$binary) {
        g <- matrix(stats::rnorm(n * nb), n, nb)
        return(g - su$q %*% crossprod(su$q, g))
    }
    ystar <- matrix(as.numeric(stats::runif(n * nb) < su$ph), n, nb)
    idx <- split(seq_len(nb), ceiling(seq_len(nb) / 25))
    e <- .scBplapply(idx, function(j, ystar, d) {
        vapply(j, function(i) {
            ystar[, i] - .scLogitFit(ystar[, i], d)$p
        }, numeric(nrow(d)))
    }, ystar = ystar, d = su$d, BPPARAM = BPPARAM)
    do.call(cbind, e)
}

.scResampleP <- function(su, m, stat, b, BPPARAM, chunk = 200) {
    exceed <- numeric(length(stat))
    done <- 0
    while (done < b) {
        nb <- min(chunk, b - done)
        e <- .scNullResiduals(su, nb, BPPARAM)
        ts <- as.matrix(m %*% crossprod(su$res, e)^2) /
            rep(colSums(e^2), each = nrow(m))
        exceed <- exceed + rowSums(ts >= stat * (1 - 1e-12))
        done <- done + nb
    }
    (1 + exceed) / (b + 1)
}

## Defaults for B and analytic, and the small-sample warning.
.scTestDefaults <- function(s, k, B, analytic) {
    binary <- .scIsBinary(s)
    if (is.null(B)) {
        B <- if (binary) 1999L else 0L
    }
    if (is.null(analytic)) {
        analytic <- !binary
    }
    if (binary && B == 0 && !analytic) {
        cli::cli_abort("A binary signature needs {.arg B} > 0 (CRT) or
            {.code analytic = TRUE}.")
    }
    minority <- if (binary) min(sum(s), length(s) - sum(s)) else NA
    if (binary && minority < k) {
        cli::cli_warn("The smaller signature group has {minority} samples,
            fewer than K = {k}; the type I error of the CRT can reach about
            8% in this setting.")
    }
    list(B = as.integer(B), analytic = analytic, minority = minority)
}

## Gene-level view (for plotting): conditional correlation of every gene
## outside A with S given Z, an approximate t-test p-value and the gene's
## share of T_G (u_g^2 / ||r||^2; T_G is the sum over the set).
.scGeneLevel <- function(su, a, genes) {
    keep <- .scKeep(ncol(su$res), a)
    u <- drop(crossprod(su$res[, keep, drop = FALSE], su$r))
    nr <- sqrt(sum(su$r^2))
    cr <- u / (sqrt(colSums(su$res[, keep, drop = FALSE]^2)) * nr)
    df <- nrow(su$d) - ncol(su$d) - 1
    tt <- cr * sqrt(df / pmax(1 - cr^2, 1e-12))
    data.frame(gene = genes[keep], cor = cr,
        pval = 2 * stats::pt(-abs(tt), df), score = u^2 / nr^2,
        row.names = NULL)
}

## Core test on matrices; returns the result table, the run info, the
## gene-level view and the tested sets (gene IDs).
.scCondCore <- function(x, s, sets, a, kk, B, analytic, BPPARAM) {
    xs <- .scCenter(x)
    df <- .scTestDefaults(s, kk$K, B, analytic)
    su <- .scSetup(xs, s, a, kk$K)
    m <- .scMembership(sets, ncol(xs))
    qstat <- as.numeric(m %*% drop(crossprod(su$res, su$r))^2)
    stat <- qstat / sum(su$r^2)
    out <- data.frame(ID = names(sets), setSize = lengths(sets),
        stat = stat, row.names = NULL)
    pa <- if (df$analytic) .scAnalyticP(su, sets, qstat) else NULL
    pr <- if (df$B > 0) .scResampleP(su, m, stat, df$B, BPPARAM) else NULL
    if (su$binary) {
        out$pvalue <- if (is.null(pr)) pa else pr
        out$pvalueScore <- pa
    } else {
        out$pvalue <- if (is.null(pa)) pr else pa
        out$pvalueMC <- if (is.null(pa)) NULL else pr
    }
    out$p.adjust <- stats::p.adjust(out$pvalue, "BH")
    info <- list(K = kk$K, kRule = kk$rule, binary = su$binary,
        fit = su$fitMethod, r2Glob = su$r2Glob, minority = df$minority,
        B = df$B, method = if (su$binary && df$B > 0) "CRT" else
            if (su$binary) "score" else "rotation")
    genes <- colnames(xs)
    list(table = out[order(out$pvalue, -out$stat), ], info = info,
        genes = .scGeneLevel(su, a, genes),
        sets = lapply(sets, function(g) genes[g]))
}

#' @title Conditional Signature-Function Test
#' @description Tests, for every gene set G, whether the signature S is
#' associated with the genes of G after removing the global expression axes
#' Z: H0(G): S independent of X_G given Z. Z is the top-K principal
#' components of the expression matrix without the signature genes, and
#' the signature genes are also removed from every gene set. Unlike
#' correlation ranking followed by GSEA (\code{\link{sig2Fun}}), the
#' p-values resample samples, not genes, and are not driven by axes such as
#' proliferation, ER status or immune infiltration that move thousands of
#' genes at once.
#'
#' @param seData A \code{SummarizedExperiment}: log-scale expression in the
#' assay (genes in rows, samples in columns; missing values are replaced by
#' the gene mean) and the signature in
#' \code{colData} column \code{sigCol}, either 0/1 (binary, e.g. high/low
#' risk) or continuous (a score).
#' @param t2g A TERM2GENE data frame (gene set name, gene ID; as used by
#' \code{\link{sig2Fun}}) or a named list of gene IDs. IDs must match the
#' row names of the assay.
#' @param sigGenes Character vector of the signature genes.
#' @param K Number of global axes. \code{NULL} (default) uses
#' \code{\link{sigChooseK}}.
#' @param B Number of resamples. \code{NULL} (default) is 1999 for a binary
#' signature (refitted conditional randomization test) and 0 for a
#' continuous signature (the exact rotation p-value needs no resampling).
#' @param analytic Logical. Also compute the analytic p-value. \code{NULL}
#' (default) is \code{FALSE} for a binary signature (the score asymptotic
#' p-value is anti-conservative in small samples) and \code{TRUE} for a
#' continuous signature.
#' @param sigCol Column of \code{colData} holding the signature. Default
#' \code{"value"}.
#' @param assayName Name or index of the assay. Default 1.
#' @param minSize,maxSize Gene sets with fewer or more genes (after removing
#' the signature genes) are skipped. Defaults 10 and 500.
#' @param BPPARAM A \code{BiocParallelParam} for the CRT refits.
#'
#' @return \code{seData} with these \code{metadata} entries:
#' \code{sigCondTest}, a data frame with \code{ID}, \code{setSize},
#' \code{stat} (share of the residual signature variance aligned with the
#' set), \code{pvalue} (CRT for a binary, rotation for a continuous
#' signature), \code{p.adjust} (Benjamini-Hochberg) and, when computed,
#' \code{pvalueScore} or \code{pvalueMC}; and \code{sigCondInfo}, a list
#' with \code{K}, \code{kRule}, \code{binary}, \code{fit} (\code{"ml"},
#' \code{"firth"} or \code{"ols"}), \code{r2Glob} (share of the signature
#' variance explained by Z), \code{minority}, \code{B} and \code{method}.
#' Two further entries are used by \code{\link{sigCondToGsea}} for plotting:
#' \code{sigCondGenes}, a data frame with \code{gene}, \code{cor} (the
#' gene's correlation with S after removing Z), \code{pval} (approximate
#' t-test) and \code{score} (the gene's contribution to \code{stat}), and
#' \code{sigCondSets}, the tested gene sets without the signature genes.
#'
#' @details For a binary signature, P(S = 1 | Z) is fitted by logistic
#' regression (Firth's penalized likelihood when the classes are
#' separated) and refitted for every resampled S*, so the p-value accounts
#' for the estimation of the nuisance model. A warning is given when the
#' smaller group has fewer samples than K; K is not reduced, because too
#' few axes leave global confounding in place. Resampling is random: call
#' \code{set.seed()} first for reproducible results.
#'
#' @seealso \code{\link{sigCompetitive}} for the comparison with random
#' signatures, \code{\link{sigCond}} for the whole workflow.
#' @references
#' Candes E, Fan Y, Janson L, Lv J (2018) JRSS-B 80:551-577.
#' Firth D (1993) Biometrika 80:27-38.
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
#' res <- sigCondTest(seData, hallmark, SIG_GENES, K = 7, B = 199,
#'     BPPARAM = BiocParallel::SerialParam())
#' head(S4Vectors::metadata(res)$sigCondTest)
sigCondTest <- function(seData, t2g, sigGenes, K = NULL, B = NULL,
    analytic = NULL, sigCol = "value", assayName = 1, minSize = 10,
    maxSize = 500, BPPARAM = BiocParallel::bpparam()) {
    inp <- .scInput(seData, sigGenes, t2g, sigCol, assayName, minSize,
        maxSize)
    kk <- .scResolveK(.scCenter(inp$x), inp$a, K)
    res <- .scCondCore(inp$x, inp$s, inp$sets, inp$a, kk, B, analytic,
        BPPARAM)
    .scStoreTest(seData, res)
}

## Writes the outputs of .scCondCore into metadata.
.scStoreTest <- function(seData, res) {
    md <- S4Vectors::metadata(seData)
    md$sigCondTest <- res$table
    md$sigCondInfo <- res$info
    md$sigCondGenes <- res$genes
    md$sigCondSets <- res$sets
    S4Vectors::metadata(seData) <- md
    seData
}
