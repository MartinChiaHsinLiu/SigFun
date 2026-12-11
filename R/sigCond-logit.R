## Logistic fit of a binary signature on D = [1, Z]: ordinary maximum
## likelihood when the MLE exists (checked with the linear program of
## Konis 2007), Firth's penalized likelihood under (quasi-)complete
## separation.

.scExpit <- function(eta) {
    1 / (1 + exp(-eta))
}

.scClip <- function(p) {
    pmin(pmax(p, 1e-12), 1 - 1e-12)
}

.scLoglik <- function(y, d, b) {
    eta <- drop(d %*% b)
    sum(y * eta - (pmax(eta, 0) + log1p(exp(-abs(eta)))))
}

## Newton with step-halving on the log-likelihood.
.scLogitMl <- function(y, d, iters = 100) {
    b <- numeric(ncol(d))
    cur <- .scLoglik(y, d, b)
    for (it in seq_len(iters)) {
        mu <- .scExpit(drop(d %*% b))
        h <- crossprod(d, d * (mu * (1 - mu)))
        step <- solve(h, crossprod(d, y - mu))
        t <- 1
        while (t > 1e-6) {
            new <- .scLoglik(y, d, b + t * step)
            if (new >= cur - 1e-12) {
                break
            }
            t <- t / 2
        }
        b <- b + t * step
        done <- abs(new - cur) < 1e-10
        cur <- new
        if (done) {
            break
        }
    }
    .scClip(.scExpit(drop(d %*% b)))
}

## TRUE if a separating direction exists: max sum_i s_i d_i'w subject to
## s_i d_i'w >= 0, -1 <= w_j <= 1 (s_i = 2 y_i - 1) has a positive optimum.
## w = w+ - w- with 0 <= w+, w- <= 1; scale = 0 avoids spurious
## "unbounded" answers of lpSolve's default scaling.
.scSeparated <- function(y, d, tol = 1e-7) {
    s <- (2 * y - 1) * d
    k <- ncol(d)
    obj <- colSums(s)
    con <- rbind(cbind(s, -s), diag(2 * k))
    rhs <- c(rep(0, nrow(s)), rep(1, 2 * k))
    dir <- c(rep(">=", nrow(s)), rep("<=", 2 * k))
    lp <- lpSolve::lp("max", c(obj, -obj), con, dir, rhs, scale = 0)
    if (lp$status != 0) {
        cli::cli_abort("Separation check failed (lpSolve status
            {lp$status}).")
    }
    lp$objval > tol * sum(abs(s))
}

.scFirthObj <- function(y, d, b) {
    mu <- .scExpit(drop(d %*% b))
    info <- crossprod(d, d * (mu * (1 - mu)))
    .scLoglik(y, d, b) +
        0.5 * as.numeric(determinant(info, logarithm = TRUE)$modulus)
}

.scFirthStep <- function(y, d, b) {
    mu <- .scExpit(drop(d %*% b))
    w <- mu * (1 - mu)
    iinv <- solve(crossprod(d, d * w))
    h <- rowSums((d %*% iinv) * d) * w
    drop(iinv %*% crossprod(d, y - mu + h * (0.5 - mu)))
}

## Firth (1993) by modified-score Newton steps with step-halving; stops when
## the step is < tol or the fitted probabilities change by < ptol.
.scFirth <- function(y, d, iters = 1000, tol = 1e-10, ptol = 1e-7) {
    b <- numeric(ncol(d))
    cur <- .scFirthObj(y, d, b)
    for (it in seq_len(iters)) {
        pOld <- .scClip(.scExpit(drop(d %*% b)))
        step <- .scFirthStep(y, d, b)
        t <- 1
        new <- .scFirthObj(y, d, b + step)
        while (new < cur - 1e-12 && t > 1e-8) {
            t <- t / 2
            new <- .scFirthObj(y, d, b + t * step)
        }
        b <- b + t * step
        cur <- new
        pNew <- .scClip(.scExpit(drop(d %*% b)))
        if (max(abs(t * step)) < tol || max(abs(pNew - pOld)) < ptol) {
            return(list(p = pNew, converged = TRUE))
        }
    }
    list(p = .scClip(.scExpit(drop(d %*% b))), converged = FALSE)
}

.scLogitFit <- function(y, d) {
    if (.scSeparated(y, d)) {
        f <- .scFirth(y, d)
        return(list(p = f$p, method = "firth", converged = f$converged))
    }
    list(p = .scLogitMl(y, d), method = "ml", converged = TRUE)
}
