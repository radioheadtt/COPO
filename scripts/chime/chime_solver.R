chime_solve_beta <- function(Z, q, mu1, mu2, lambda, beta_init = NULL, tol = 1e-06, maxit = 10000L, ridge = 0) {
    n <- nrow(Z)
    p <- ncol(Z)
    stopifnot(n > 0L, p > 0L, length(q) == n, all(q >= 0 & q <= 1), length(mu1) == p, length(mu2) == 
        p, length(lambda) == 1L, is.finite(lambda), lambda >= 0, length(ridge) == 1L, is.finite(ridge), 
        ridge >= 0, length(tol) == 1L, is.finite(tol), tol > 0, length(maxit) == 1L, is.finite(maxit), 
        maxit >= 1)
    contrast <- as.numeric(mu1 - mu2)
    beta <- if (is.null(beta_init)) 
        numeric(p)
    else as.numeric(beta_init)
    stopifnot(length(beta) == p, all(is.finite(beta)), all(is.finite(contrast)))
    iterations <- 0L
    target <- tol * max(1, lambda, abs(contrast))
    finish <- function(status) {
        objective <- if (any(beta != 0)) {
            (sum((D %*% beta)^2) + ridge * sum(beta^2))/2 - sum(contrast * beta) + lambda * sum(abs(beta))
        }
        else 0
        list(beta = beta, objective = objective, kkt = max(violation), iterations = iterations, converged = identical(status, 
            "solved"), status = status)
    }
    kkt_violation <- function(b, gradient) {
        error <- pmax(abs(gradient) - lambda, 0)
        active <- b != 0
        error[active] <- abs(gradient[active] + lambda * sign(b[active]))
        error
    }
    if (max(abs(contrast)) <= lambda) {
        beta[] <- 0
        violation <- 0
        return(finish("solved"))
    }
    D <- rbind((sweep(Z, 2L, mu1, "-") + tcrossprod(q, contrast))/sqrt(n), sqrt(mean(q * (1 - q))) * 
        contrast)
    if (ridge > 0) {
        dual <- drop(D %*% beta)
        evaluate <- function(v) {
            linear <- contrast - drop(crossprod(D, v))
            b <- sign(linear) * pmax(abs(linear) - lambda, 0)/ridge
            list(b = b, value = (sum(v^2) + ridge * sum(b^2))/2)
        }
        state <- evaluate(dual)
        repeat {
            beta <- state$b
            score <- drop(D %*% beta)
            gradient <- drop(crossprod(D, score)) + ridge * beta - contrast
            violation <- kkt_violation(beta, gradient)
            if (max(violation) <= target) 
                return(finish("solved"))
            if (iterations >= maxit) 
                return(finish("iteration_limit"))
            residual <- dual - score
            active_D <- D[, beta != 0, drop = FALSE]
            hessian <- tcrossprod(active_D)/ridge
            diag(hessian) <- diag(hessian) + 1
            U <- chol(hessian)
            step <- drop(backsolve(U, forwardsolve(t(U), residual)))
            slope <- sum(residual * step)
            fraction <- 1
            repeat {
                trial <- dual - fraction * step
                proposal <- evaluate(trial)
                slack <- 8 * .Machine$double.eps * max(1, abs(state$value))
                if (proposal$value <= state$value - 1e-04 * fraction * slope + slack) 
                  break
                fraction <- fraction/2
                if (fraction < .Machine$double.eps) 
                  return(finish("line_search_failed"))
            }
            dual <- trial
            state <- proposal
            iterations <- iterations + 1L
        }
    }
    active <- which(beta != 0)
    repeat {
        gradient <- drop(crossprod(D, D %*% beta)) - contrast
        violation <- kkt_violation(beta, gradient)
        if (max(violation) <= target) 
            return(finish("solved"))
        if (iterations >= maxit) 
            return(finish("iteration_limit"))
        candidates <- which(violation > target & beta == 0)
        add_count <- min(length(candidates), max(16L, length(active)))
        add <- head(candidates[order(violation[candidates], decreasing = TRUE)], add_count)
        active <- sort(unique(c(which(beta != 0), add)))
        m <- length(active)
        design <- D[, active, drop = FALSE]
        eye <- Matrix::Diagonal(m)
        constraints <- rbind(cbind(eye, -eye), cbind(-eye, -eye))
        linear <- c(-contrast[active], rep(lambda, m))
        lower <- rep(-Inf, 2L * m)
        upper <- numeric(2L * m)
        if (m <= nrow(D)) {
            hessian <- Matrix::bdiag(crossprod(design), 0 * eye)
        }
        else {
            r <- nrow(D)
            hessian <- Matrix::Diagonal(2L * m + r, c(numeric(2L * m), rep(1, r)))
            constraints <- Matrix::bdiag(constraints, Matrix::Diagonal(r))
            constraints[2L * m + seq_len(r), seq_len(m)] <- -design
            linear <- c(linear, numeric(r))
            lower <- c(lower, numeric(r))
            upper <- c(upper, numeric(r))
        }
        settings <- osqp::osqpSettings(verbose = FALSE, polish = TRUE, eps_abs = min(1e-08, target/100), 
            eps_rel = min(1e-08, tol/100), eps_dual_inf = 1e-10, max_iter = as.integer(maxit - iterations))
        answer <- osqp::solve_osqp(hessian, linear, constraints, lower, upper, pars = settings)
        iterations <- iterations + as.integer(answer$info$iter)
        if (identical(answer$info$status, "dual infeasible")) 
            return(finish("unbounded"))
        if (!answer$info$status %in% c("solved", "solved inaccurate")) {
            return(finish(answer$info$status))
        }
        b <- answer$x[seq_len(m)]
        tiny <- which(abs(b) <= settings$eps_abs * 10)
        if (length(tiny)) {
            columns <- design[, tiny, drop = FALSE]
            gradient_if_zero <- drop(crossprod(columns, design %*% b)) - contrast[active[tiny]] - colSums(columns^2) * 
                b[tiny]
            b[tiny[abs(gradient_if_zero) <= lambda + target/2]] <- 0
        }
        beta <- numeric(p)
        beta[active] <- b
    }
}
