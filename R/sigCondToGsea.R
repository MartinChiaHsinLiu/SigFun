## Core genes of one set: the genes with the largest contributions to the
## set statistic, until they account for coreShare of it.
.scCoreGenes <- function(g, score, coreShare) {
    sc <- sort(score[g], decreasing = TRUE)
    n <- which(cumsum(sc) >= coreShare * sum(sc))[1]
    names(sc)[seq_len(n)]
}

## The gseaResult table: one row per tested set, significant sets first.
.scGseaTable <- function(md, gl, coreShare) {
    tab <- if (!is.null(md$sigCond)) md$sigCond else md$sigCondTest
    gd <- md$sigCondGenes
    score <- stats::setNames(gd$score, gd$gene)
    sets <- md$sigCondSets[tab$ID]
    es <- vapply(sets, function(g) mean(gl[g]), numeric(1))
    core <- lapply(sets, .scCoreGenes, score = score, coreShare = coreShare)
    out <- data.frame(ID = tab$ID, Description = tab$ID,
        setSize = tab$setSize, enrichmentScore = es,
        NES = sign(es) * stats::qnorm(tab$pvalue / 2, lower.tail = FALSE),
        pvalue = tab$pvalue, p.adjust = tab$p.adjust, qvalue = tab$p.adjust,
        rank = NA_integer_,
        leading_edge = sprintf("tags=%.0f%%",
            100 * lengths(core) / tab$setSize),
        core_enrichment = vapply(core, paste, character(1), collapse = "/"),
        row.names = tab$ID)
    extra <- intersect(c("stat", "z", "d", "pZ", "pZ.adjust", "pSpec",
        "pSpec.adjust", "significant"),
        names(tab))
    cbind(out, tab[, extra, drop = FALSE])
}

#' @title Prepare Conditional Results for the SigFun Plots
#' @description Converts the results of \code{\link{sigCond}} or
#' \code{\link{sigCondTest}} into the layout written by
#' \code{\link{sig2Fun}} (a \code{gseaResult} and a gene table in
#' \code{metadata}), so that \code{\link{barPlot}}, \code{\link{dotPlot}},
#' \code{\link{lollipopPlot}}, \code{\link{cnetPlot}},
#' \code{\link{heatPlot}}, \code{\link{emapPlot}}, \code{\link{treePlot}},
#' \code{\link{upsetPlot}}, \code{\link{chordPlot}},
#' \code{\link{ridgePlot}} and \code{\link{gseaPlot}} draw the conditional
#' results.
#'
#' @param seData The output of \code{\link{sigCond}} or
#' \code{\link{sigCondTest}}.
#' @param coreShare Share of a set's statistic that its core genes must
#' account for. Default 0.5.
#'
#' @return \code{seData} with \code{metadata} entries \code{gseaResult}
#' and \code{cor.df} replaced (other entries are kept):
#' \itemize{
#'   \item \code{cor.df}: \code{gene}, \code{cor} (correlation with the
#'   signature after removing the global axes Z), \code{pval}.
#'   \item \code{gseaResult}: one row per tested set, ordered as in the
#'   input table (significant sets first for \code{sigCond}).
#'   \code{pvalue} and \code{p.adjust} are those of the conditional test
#'   (\code{qvalue} repeats \code{p.adjust}); \code{enrichmentScore} is the
#'   mean conditional correlation of the set's genes; \code{NES} is the
#'   signed normal score of the conditional p-value (the sign of
#'   \code{enrichmentScore}); \code{core_enrichment} lists the genes that
#'   account for \code{coreShare} of the set statistic. Columns
#'   \code{stat}, \code{z}, \code{d}, \code{pZ}, \code{pZ.adjust},
#'   \code{pSpec}, \code{pSpec.adjust} and \code{significant} are added
#'   when present. The ranked gene list is
#'   the conditional correlation.
#' }
#'
#' @details The conditional test is not directional: a set is significant
#' when its genes are correlated with the signature after removing Z, in
#' either direction. The sign of \code{NES} is a summary (the mean
#' conditional correlation), not part of the test. \code{gseaPlot} and
#' \code{ridgePlot} show where the genes of a set lie in the conditional
#' correlation ranking; their running score is descriptive, the p-values
#' come from \code{\link{sigCondTest}}. Keep the \code{\link{sig2Fun}}
#' output in a separate object if both are needed, because its
#' \code{gseaResult} is replaced.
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
#' set.seed(1)
#' res <- sigCond(seData, hallmark, SIG_GENES, K = 7, B = 199,
#'     nRandom = 19, layers = FALSE, BPPARAM = BiocParallel::SerialParam())
#' resPlot <- sigCondToGsea(res)
#' barPlot(resPlot, topN = 5)
sigCondToGsea <- function(seData, coreShare = 0.5) {
    .classCheck(seData, "SummarizedExperiment")
    md <- S4Vectors::metadata(seData)
    miss <- setdiff(c("sigCondTest", "sigCondGenes", "sigCondSets"),
        names(md))
    if (length(miss) > 0) {
        cli::cli_abort("Run {.fn sigCond} or {.fn sigCondTest} first;
            {.field metadata} has no {.val {miss}}.")
    }
    gl <- sort(stats::setNames(md$sigCondGenes$cor, md$sigCondGenes$gene),
        decreasing = TRUE)
    tab <- .scGseaTable(md, gl, coreShare)
    md$gseaResult <- methods::new("gseaResult", result = tab,
        geneSets = md$sigCondSets, geneList = gl, permScores = matrix(),
        params = list(pvalueCutoff = 1, pAdjustMethod = "BH",
            exponent = 1, minGSSize = min(tab$setSize),
            maxGSSize = max(tab$setSize)),
        organism = "UNKNOWN", setType = "UNKNOWN", keytype = "UNKNOWN",
        readable = FALSE, gene2Symbol = character())
    md$cor.df <- md$sigCondGenes[, c("gene", "cor", "pval")]
    S4Vectors::metadata(seData) <- md
    seData
}
