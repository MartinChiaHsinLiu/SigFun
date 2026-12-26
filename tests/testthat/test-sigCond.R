library(testthat)
library(SummarizedExperiment)
library(S4Vectors)
library(SigFun)

data("expr.data")
data("SIG_MAT")
data("SIG_GENES")
data("t2g")

## Small problem: the signature genes, the HALLMARK genes of six sets and
## 1500 other genes, all 127 samples.
hm <- t2g[t2g$gs_name %in% c("HALLMARK_E2F_TARGETS",
    "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA", "HALLMARK_APOPTOSIS",
    "HALLMARK_MYOGENESIS", "HALLMARK_ADIPOGENESIS"), ]
set.seed(11)
keep <- unique(c(SIG_GENES, intersect(hm$ensembl_gene, rownames(expr.data)),
    sample(rownames(expr.data), 1500)))
x <- as.matrix(expr.data)[keep, ]
seBin <- SummarizedExperiment(assays = list(abundance = x),
    colData = DataFrame(SIG_MAT))
seCon <- seBin
seCon$value <- as.numeric(scale(colMeans(x[SIG_GENES, ], na.rm = TRUE)))
sp <- BiocParallel::SerialParam()

test_that("sigChooseK returns a capped K and the three rules", {
    set.seed(1)
    kk <- suppressMessages(sigChooseK(seBin, SIG_GENES, nPerm = 5))
    expect_true(kk$K >= 0 && kk$K <= floor(ncol(x) / 5))
    expect_equal(kk$rule, "BN")
    expect_true(all(c("PA", "BN", "ER") %in% names(kk)))
})

test_that("binary signature: CRT only by default", {
    set.seed(2)
    res <- suppressMessages(sigCondTest(seBin, hm, SIG_GENES, K = 3,
        B = 49, BPPARAM = sp))
    tab <- metadata(res)$sigCondTest
    info <- metadata(res)$sigCondInfo
    expect_s3_class(tab, "data.frame")
    expect_equal(nrow(tab), 6)
    expect_false("pvalueScore" %in% names(tab))
    expect_true(all(tab$pvalue > 0 & tab$pvalue <= 1))
    expect_equal(min(tab$pvalue), 1 / 50)
    expect_equal(info$method, "CRT")
    expect_true(info$binary)
})

test_that("binary signature: analytic score p on request, no resampling", {
    res <- suppressMessages(sigCondTest(seBin, hm, SIG_GENES, K = 3, B = 0,
        analytic = TRUE, BPPARAM = sp))
    tab <- metadata(res)$sigCondTest
    expect_equal(tab$pvalue, tab$pvalueScore)
    expect_equal(metadata(res)$sigCondInfo$method, "score")
})

test_that("small minority group triggers a warning", {
    se3 <- seBin
    v <- numeric(ncol(se3))
    v[seq_len(3)] <- 1
    se3$value <- v
    set.seed(3)
    expect_warning(suppressMessages(sigCondTest(se3, hm, SIG_GENES, K = 5,
        B = 9, BPPARAM = sp)), "fewer than K")
})

test_that("continuous signature: rotation p by default", {
    res <- suppressMessages(sigCondTest(seCon, hm, SIG_GENES, K = 3,
        BPPARAM = sp))
    tab <- metadata(res)$sigCondTest
    expect_equal(metadata(res)$sigCondInfo$method, "rotation")
    expect_false("pvalueMC" %in% names(tab))
    expect_true(all(tab$pvalue > 0 & tab$pvalue <= 1))
})

test_that("sigCompetitive is reproducible with given random genes", {
    set.seed(4)
    rg <- lapply(seq_len(9), function(i) sample(nrow(x), length(SIG_GENES)))
    rg <- lapply(rg, setdiff, match(SIG_GENES, rownames(x)))
    r1 <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        randomGenes = rg, BPPARAM = sp))
    r2 <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        randomGenes = rg, BPPARAM = sp))
    expect_identical(metadata(r1)$sigCompetitive,
        metadata(r2)$sigCompetitive)
    expect_true(all(metadata(r1)$sigCompetitive$pComp >= 0.1))
})

test_that("sigLayers shares add up to one", {
    set.seed(5)
    res <- suppressMessages(sigLayers(seBin, SIG_GENES, K = 3, nRandom = 5,
        BPPARAM = sp))
    tab <- metadata(res)$sigLayers
    expect_equal(sum(tab$observed[1:3]), 1, tolerance = 1e-8)
    expect_equal(tab$layer, c("global", "neighbourhood", "specific",
        "h2Local"))
})

test_that("sigGlobal describes K axes", {
    res <- suppressMessages(sigGlobal(seBin, SIG_GENES, K = 3, t2g = hm))
    tab <- metadata(res)$sigGlobal
    expect_equal(nrow(tab), 3)
    expect_true(all(diff(tab$r2Cum) >= 0))
    expect_type(tab$topSets, "character")
})

test_that("sigCond merges the test and the random comparison", {
    set.seed(6)
    res <- suppressMessages(sigCond(seBin, hm, SIG_GENES, K = 3, B = 19,
        nRandom = 9, layers = FALSE, BPPARAM = sp))
    tab <- metadata(res)$sigCond
    expect_true(all(c("pvalue", "p.adjust", "pZ", "pZ.adjust", "d",
        "pSpec", "pSpec.adjust", "significant") %in% names(tab)))
    expect_equal(tab$significant, tab$p.adjust < 0.05 &
        tab$pSpec.adjust < 0.05)
    expect_type(tab$significant, "logical")
    expect_true(all(c("sigCondTest", "sigCompetitive") %in%
        names(metadata(res))))
})

test_that("input errors are reported", {
    expect_error(suppressMessages(sigCondTest(seBin, hm, "not_a_gene",
        K = 3, BPPARAM = sp)), "sigGenes")
    expect_error(suppressMessages(sigCondTest(seBin, hm, SIG_GENES,
        K = 3, sigCol = "missing", BPPARAM = sp)), "colData")
    expect_error(suppressMessages(sigCondTest(seBin, hm, SIG_GENES, K = 3,
        B = 0, analytic = FALSE, BPPARAM = sp)), "B")
    expect_error(sigCondTest(list(), hm, SIG_GENES, K = 3))
})

test_that("sigCondToGsea feeds the existing plots", {
    set.seed(7)
    res <- suppressMessages(sigCond(seBin, hm, SIG_GENES, K = 3, B = 19,
        nRandom = 9, layers = FALSE, BPPARAM = sp))
    gd <- metadata(res)$sigCondGenes
    expect_false(any(SIG_GENES %in% gd$gene))
    expect_true(all(abs(gd$cor) <= 1))
    tst <- metadata(res)$sigCondTest
    sets <- metadata(res)$sigCondSets
    sc <- setNames(gd$score, gd$gene)
    expect_equal(unname(vapply(sets[tst$ID], function(g) sum(sc[g]),
        numeric(1))), tst$stat, tolerance = 1e-8)
    rp <- sigCondToGsea(res)
    g <- metadata(rp)$gseaResult
    expect_s4_class(g, "gseaResult")
    expect_equal(nrow(g@result), nrow(metadata(res)$sigCond))
    expect_true(all(c("NES", "core_enrichment", "significant") %in%
        names(g@result)))
    expect_equal(names(metadata(rp)$cor.df), c("gene", "cor", "pval"))
    expect_true(all(sign(g@result$NES) == sign(g@result$enrichmentScore)))
    expect_s3_class(barPlot(rp, topN = 3)[[1]], "ggplot")
    expect_s3_class(dotPlot(rp, showCategory = 3)[[1]], "ggplot")
    expect_error(sigCondToGsea(seBin), "sigCond")
})

test_that("forked workers give the same result as serial", {
    skip_on_os("windows")
    set.seed(8)
    r1 <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        nRandom = 9, BPPARAM = sp))
    set.seed(8)
    r2 <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        nRandom = 9, BPPARAM = BiocParallel::MulticoreParam(2)))
    expect_equal(metadata(r1)$sigCompetitive, metadata(r2)$sigCompetitive)
})

test_that("matched and uniform references", {
    set.seed(9)
    rm <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        nRandom = 19, BPPARAM = sp))
    cm <- metadata(rm)$sigCompetitive
    expect_equal(attr(cm, "method"), "matched")
    expect_true(all(cm$pSpec >= 1 / 20 & cm$pSpec <= 1))
    expect_equal(cm$d, cm$z - stats::median(cm$z))
    set.seed(9)
    ru <- suppressMessages(sigCompetitive(seBin, hm, SIG_GENES, K = 3,
        nRandom = 19, method = "uniform", BPPARAM = sp))
    cu <- metadata(ru)$sigCompetitive
    expect_equal(cu$pSpec, cu$pZ)
    expect_false("d" %in% names(cu))
    expect_message(sigCompetitive(seBin, hm, SIG_GENES, K = 3, nRandom = 9,
        BPPARAM = sp), "smallest p")
})

test_that("K = 0 (no global axis) works throughout", {
    set.seed(5)
    noise <- matrix(rnorm(80 * 300), 300, 80,
        dimnames = list(paste0("g", seq_len(300)), NULL))
    se0 <- SummarizedExperiment(assays = list(abundance = noise),
        colData = DataFrame(value = colMeans(noise[1:10, ])))
    t0 <- data.frame(gs_name = rep(c("S1", "S2"), each = 20),
        ensembl_gene = paste0("g", 11:50))
    kk <- suppressMessages(sigChooseK(se0, paste0("g", 1:10), nPerm = 5))
    expect_equal(kk$K, 0L)
    res <- suppressMessages(sigCond(se0, t0, paste0("g", 1:10), B = 99,
        nRandom = 19, BPPARAM = sp))
    expect_equal(metadata(res)$sigCondInfo$K, 0L)
    expect_true(all(metadata(res)$sigCond$pvalue > 0))
    gl <- suppressMessages(sigGlobal(se0, paste0("g", 1:10), K = 0))
    expect_equal(nrow(metadata(gl)$sigGlobal), 0)
})
