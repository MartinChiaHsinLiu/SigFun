## Internal helpers of the conditional signature test (sigCondTest and
## friends). Conventions: x is genes x samples (Bioconductor orientation);
## internally xs = samples x genes, gene-centred. A = signature genes.

.scCenter <- function(x) {
    t(x - rowMeans(x))
}

.scPcs <- function(xs, k) {
    if (k == 0) {
        return(matrix(0, nrow(xs), 0))
    }
    sv <- svd(xs, nu = k, nv = 0)
    sv$u[, seq_len(k), drop = FALSE]
}

.scKeep <- function(p, a) {
    setdiff(seq_len(p), a)
}

.scIndex <- function(g, genes) {
    if (is.character(g)) {
        g <- match(g, genes)
        g <- g[!is.na(g)]
    }
    as.integer(g)
}

.scMembership <- function(sets, p) {
    i <- rep(seq_along(sets), lengths(sets))
    Matrix::sparseMatrix(i = i, j = unlist(sets), x = 1,
        dims = c(length(sets), p))
}

.scIsBinary <- function(s) {
    all(s %in% c(0, 1))
}

## Gene sets from a TERM2GENE data frame (gs_name, gene ID; as in sig2Fun)
## or a named list of gene IDs.
.scSetsFromT2g <- function(t2g) {
    if (is.data.frame(t2g)) {
        return(split(as.character(t2g[[2]]), t2g[[1]]))
    }
    if (is.list(t2g) && !is.null(names(t2g))) {
        return(lapply(t2g, as.character))
    }
    cli::cli_abort("{.arg t2g} must be a TERM2GENE data frame or a named
        list of gene IDs.")
}

## Missing expression values are replaced by the gene mean over samples;
## genes with fewer than 2 observed values are removed.
.scImpute <- function(x) {
    if (!anyNA(x)) {
        return(x)
    }
    nObs <- rowSums(!is.na(x))
    if (any(nObs < 2)) {
        x <- x[nObs >= 2, , drop = FALSE]
    }
    na <- is.na(x)
    cli::cli_alert_info("Replaced {sum(na)} missing value{?s} by the gene
        mean.")
    mu <- rowMeans(x, na.rm = TRUE)
    x[na] <- mu[row(x)[na]]
    x
}

## Expression matrix and signature from a SummarizedExperiment.
.scInputX <- function(seData, sigCol, assayName) {
    .classCheck(seData, "SummarizedExperiment")
    x <- as.matrix(SummarizedExperiment::assay(seData, assayName))
    cd <- SummarizedExperiment::colData(seData)
    if (!sigCol %in% colnames(cd)) {
        cli::cli_abort("colData has no column {.val {sigCol}}.")
    }
    s <- as.numeric(cd[[sigCol]])
    if (anyNA(s)) {
        cli::cli_alert_warning("Removed {sum(is.na(s))} sample{?s} with a
            missing signature.")
        x <- x[, !is.na(s), drop = FALSE]
        s <- s[!is.na(s)]
    }
    x <- .scImpute(x)
    sdv <- apply(x, 1, stats::sd)
    if (any(sdv == 0)) {
        cli::cli_alert_warning("Removed {sum(sdv == 0)} constant gene{?s}.")
        x <- x[sdv > 0, , drop = FALSE]
    }
    if (is.null(rownames(x))) {
        cli::cli_abort("The assay needs row names (gene IDs).")
    }
    list(x = x, s = s)
}

## Everything the exported functions need: x, s, signature genes (indices)
## and gene sets (indices, signature genes removed, size-filtered).
.scInput <- function(seData, sigGenes, t2g = NULL, sigCol = "value",
    assayName = 1, minSize = 10, maxSize = 500) {
    xs <- .scInputX(seData, sigCol, assayName)
    genes <- rownames(xs$x)
    a <- .scIndex(as.character(sigGenes), genes)
    if (length(a) == 0) {
        cli::cli_abort("None of {.arg sigGenes} is a row name of the assay.")
    }
    if (length(a) < length(unique(sigGenes))) {
        cli::cli_alert_warning("{length(a)} of {length(unique(sigGenes))}
            signature genes found in the assay.")
    }
    sets <- full <- NULL
    if (!is.null(t2g)) {
        full <- lapply(.scSetsFromT2g(t2g),
            function(g) unique(.scIndex(g, genes)))
        sets <- lapply(full, setdiff, a)
        keep <- lengths(sets) >= minSize & lengths(sets) <= maxSize
        if (!any(keep)) {
            cli::cli_abort("No gene set has {minSize}-{maxSize} genes in the
                assay after removing the signature genes.")
        }
        sets <- sets[keep]
        full <- full[keep]
    }
    list(x = xs$x, s = xs$s, a = a, sets = sets, setsFull = full,
        binary = .scIsBinary(xs$s))
}

## bplapply for the resampling steps. Forked workers (MulticoreParam, the
## default on Linux and macOS) can deadlock in a multi-threaded OpenMP BLAS
## that the parent has already used, so the BLAS and OpenMP threads are set
## to 1 while forked workers run (needs RhpcBLASctl; restored afterwards).
.scBplapply <- function(X, FUN, ..., BPPARAM) {
    forked <- methods::is(BPPARAM, "MulticoreParam") &&
        BiocParallel::bpnworkers(BPPARAM) > 1
    if (forked && requireNamespace("RhpcBLASctl", quietly = TRUE)) {
        nb <- RhpcBLASctl::blas_get_num_procs()
        no <- RhpcBLASctl::omp_get_max_threads()
        RhpcBLASctl::blas_set_num_threads(1)
        RhpcBLASctl::omp_set_num_threads(1)
        on.exit({
            RhpcBLASctl::blas_set_num_threads(nb)
            RhpcBLASctl::omp_set_num_threads(no)
        })
    } else if (forked) {
        cli::cli_inform(c("i" = "If this step stalls with a multi-threaded
            BLAS, install {.pkg RhpcBLASctl} or set OMP_NUM_THREADS=1."),
            .frequency = "once", .frequency_id = "scBlas")
    }
    BiocParallel::bplapply(X, FUN, ..., BPPARAM = BPPARAM)
}
