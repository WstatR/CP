# CP_ZImixReg.R  |  Zero-inflated mixture CP regression by AL-EM and IRLS
# =============================================================================
# CP_ZImixReg(y = NULL, X = NULL, K = 2, component = "Logarithmic",
#                 fixed = list(), formula = NULL, data = NULL, init = NULL,
#                 nstart = 8, seed = 1000, tol = 1e-6, max_iter = 800,
#                 series_tol = 1e-12, max_terms = 10000, verbose = FALSE)
#
# Supply y and a numeric design matrix X, or specify formula and data.
# If X includes an intercept, its first column must consist entirely of ones.
# Otherwise, an intercept is added automatically.
# Use X=NULL for an intercept-only model. A formula must include an intercept.
# For numerical stability, center and scale continuous covariates with large
# magnitudes before fitting, e.g. x_std <- as.numeric(scale(x)). Leave the
# intercept and binary indicators unchanged. Coefficients refer to the
# supplied covariate scale. The NMES example uses the original study units.
# K is the number of regression classes, independent of the jump family.
# Conditional on class k (probability pi[k]), a structural zero occurs with
# probability omega[k]. Otherwise Y follows the compound Poisson model.
# Positive-mean jumps: log E[Y | CP part,k] = X beta[,k].
# Normal jumps: log lambda[,k] = X beta[,k], allowing signed response means.
#
# Optional single start: init = list(beta = p-by-K matrix, theta = K values,
#   omega = K zero probabilities, pi = K positive weights summing to 1).
# Otherwise run nstart initializations sequentially with seeds seed+1,...,seed+nstart.
# The largest finite log likelihood wins, including runs at the iteration
# limit. A warning is issued if the selected run did not converge. Inspect
# starts for individual outcomes. safeguards counts iterations in which
# the selected fit needed a rate-based retry.
# tol applies to summed squared changes in beta, theta, omega and pi.
# Returns coefficients beta, class parameters and n-by-K posterior matrices:
# tau (class), sigma (class and structural zero), rho (class and CP part).
# mu is the CP mean, fitted is the unconditional regression mean. Also returns
# lambda, class assignments, likelihood diagnostics and a summary of starts.
# The data identify pi[k]*(1-omega[k]) and the TOTAL extra zero probability.
# For K>1 the separate pi/omega split can depend on the initialization.
#
# Standalone R code for "A Unified Alternative Likelihood Framework for
# Compound Poisson Models". Only base R and the standard stats package are used.
# Use source() to load the function, or Rscript to run the example at the end.
#
# Table C1: component is the law of ONE jump X, not the law of Y.
# M ~ Poisson(lambda), Y = X_1 + ... + X_M.  Names ignore spaces, "-" and "_".
#
# component          theta in the output         fixed (defaults shown)
# Bernoulli          q (known)                   list(q = 0.5)
# Poisson            Poisson mean                list()
# Geometric          q, Pr(X=x)=(1-q) q^x        list()
# NegativeBinomial   q, R prob=1-q               list(r = 2)
# Logarithmic        q, also called theta        list()
# Binomial           success probability q       list(n = 5)
# ShiftedPoisson     E[X] - 1                    list()
# Gamma              rate beta                   list(alpha = 2)
# Exponential        rate beta                   list()
# Normal             mean mu (may be negative)   list(sigma2 = 1)
# InverseGaussian    mean mu                     list(kappa = 1)
#
# "Logarithmic" gives the paper's NB observation model with p = 1-theta
# and r = lambda / [-log(1-theta)]. "Poisson" gives Neyman Type A.
# For Bernoulli and Binomial(n=1), only lambda*q is identifiable. Supply
# a known q in fixed or use the stated convention. Fixed values are shared.
# For continuous jumps, y=0 is an exact point mass and nonzero y uses a
# density. Rounded or censored values require a different observation model.
#
# Numerical controls: series_tol bounds the relative omitted tail of the
# positive series and its first moment. max_terms limits terms per observation.
# ll_trace includes the initial log likelihood and each completed update.
# Always inspect converged, iterations and logLik before interpreting a fit.

CP_ZImixReg <- local({
  # Shared CP calculations are private to this file so it can run on its own.
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  whole <- function(x) scalar(x) && x >= 1 && x == floor(x) && x <= .Machine$integer.max
  check_vector <- function(x, n, label) {
    if (!is.numeric(x) || length(x) != n || any(!is.finite(x)))
      stop(label, " must contain ", n, " finite numeric value(s).")
    as.numeric(x)
  }
  check_controls <- function(tol, max_iter, series_tol, max_terms, verbose) {
    if (!scalar(tol) || tol <= 0 || !whole(max_iter) ||
        !scalar(series_tol) || series_tol <= 0 || series_tol >= 1 ||
        !whole(max_terms) || !is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
      stop("Check tol > 0, max_iter and max_terms >= 1, 0 < series_tol < 1 and verbose.")
  }

  # All component-specific calculations are collected here. The outer EM
  # only needs log f(y), E[M|y], the jump moments and a weighted M-step.
  cp_family <- function(y, component, fixed, series_tol, max_terms) {
    families <- c("Bernoulli", "Poisson", "Geometric", "NegativeBinomial",
                  "Logarithmic", "Binomial", "ShiftedPoisson", "Gamma",
                  "Exponential", "Normal", "InverseGaussian")
    if (!is.character(component) || length(component) != 1L || is.na(component))
      stop("Specify one component name from Table C1.")
    key <- tolower(gsub("[ _-]", "", component))
    if (key %in% c("logseries", "logarithmicseries")) key <- "logarithmic"
    name <- families[match(key, tolower(families))]
    if (is.na(name)) stop("Choose component from: ", paste(families, collapse = ", "))
    discrete <- name %in% families[1:7]
    normal <- name == "Normal"
    if (!is.numeric(y) || !is.null(dim(y)) || !length(y) || any(!is.finite(y)))
      stop("y must be a nonempty finite numeric vector.")
    if (!normal && any(y < 0)) stop("Negative observations require Normal jumps.")
    if (discrete && any(y != floor(y))) stop("Discrete jumps require integer observations.")
    if (all(y == 0)) stop("All observations are zero. The CP parameters are not identified.")

    defaults <- switch(name, Bernoulli = list(q = 0.5), Binomial = list(n = 5),
                       NegativeBinomial = list(r = 2), Gamma = list(alpha = 2),
                       Normal = list(sigma2 = 1), InverseGaussian = list(kappa = 1),
                       list())
    if (!is.list(fixed) || (length(fixed) && (is.null(names(fixed)) ||
        anyDuplicated(names(fixed)) || !all(vapply(fixed, function(a) scalar(a) && a > 0,
                                                  logical(1))))))
      stop("fixed must be a named list of positive finite scalars.")
    if (name == "Binomial") {
      b <- if (is.null(fixed$n)) defaults$n else fixed$n
      if (!whole(b)) stop("Binomial n must be a positive integer.")
      if (b == 1) defaults$q <- 0.5
    }
    if (length(setdiff(names(fixed), names(defaults))))
      stop("Unexpected fixed parameter for ", name, ". See the Table C1 options above.")
    defaults[names(fixed)] <- fixed
    fx <- lapply(defaults, as.numeric)
    thin <- !is.null(fx$q)
    if (thin && fx$q >= 1) stop("The fixed success probability must be in (0,1).")
    nb <- name == "Logarithmic"
    prob <- name %in% c("Bernoulli", "Binomial", "NegativeBinomial",
                         "Geometric", "Logarithmic")
    r <- if (name == "Geometric") 1 else fx$r
    a <- if (name == "Exponential") 1 else fx$alpha

    bound <- function(th) {
      if (normal) return(th)
      if (prob) return(pmin(pmax(th, 1e-10), 1 - 1e-10))
      pmax(th, 1e-10)
    }
    validate <- function(th, K) {
      th <- check_vector(th, K, "theta")
      if ((!normal && any(th <= 0)) || (prob && any(th >= 1)) ||
          (thin && any(th != fx$q))) stop("Invalid theta for ", name, ". Check fixed.")
      th
    }
    jump <- function(th) {
      switch(name, Bernoulli = th, Binomial = fx$n * th, Poisson = th,
             Geometric = , NegativeBinomial = r * th / (1 - th),
             Logarithmic = th / ((1 - th) * (-log1p(-th))),
             ShiftedPoisson = 1 + th, Gamma = , Exponential = a / th,
             Normal = , InverseGaussian = th)
    }
    jump_var <- function(th) {
      u <- jump(th)
      switch(name, Bernoulli = , Binomial = u * (1 - th), Poisson = th,
             Geometric = , NegativeBinomial = u / (1 - th),
             Logarithmic = u * (1 / (1 - th) - u),
             ShiftedPoisson = th, Gamma = , Exponential = a / th^2,
             Normal = rep(fx$sigma2, length(th)), InverseGaussian = u^3 / fx$kappa)
    }

    # Moment starts use Var(Y)/E[Y] = E[X^2]/E[X]. The empirical zero
    # frequency also informs the event rate for continuous jumps.
    initial <- function(z) {
      avg <- mean(z)
      v <- if (length(z) > 1L) var(z) else 0
      if (normal) {
        rate <- if (any(z == 0)) -log(mean(z == 0)) else max(1, v / fx$sigma2 / 2)
        return(c(lambda = max(rate, 0.1), theta = avg / max(rate, 0.1)))
      }
      m <- max(avg, 0.01)
      d <- v / m
      excess <- if (d > 1 + 1e-8) d - 1 else 0.5
      if (d <= 0) d <- m
      th <- if (thin) fx$q else switch(name,
        Poisson = excess, Logarithmic = excess / (1 + excess),
        Geometric = , NegativeBinomial = excess / (excess + r + 1),
        Binomial = min(0.9, excess / (fx$n - 1)),
        ShiftedPoisson = (d - 3 + sqrt((d - 1)^2 + 4)) / 2,
        Gamma = , Exponential = (a + 1) / d,
        InverseGaussian = 2 * d / (1 + sqrt(1 + 4 * d / fx$kappa)))
      if (!thin && prob) th <- max(0.02, min(th, 1 - 1e-6))
      if (name == "ShiftedPoisson") th <- max(th, 0.1)
      c(lambda = m / jump(th), theta = th)
    }

    # Conditional law Y|M=m. In particular the sum of m iid IG jumps has
    # mean m*theta and shape m^2*kappa. All calculations are in log space.
    log_cond <- function(z, m, th) {
      switch(name,
        Poisson = dpois(z, m * th, log = TRUE),
        Binomial = dbinom(z, m * fx$n, th, log = TRUE),
        Geometric = , NegativeBinomial = dnbinom(z, size = m * r, prob = 1 - th, log = TRUE),
        ShiftedPoisson = dpois(z - m, m * th, log = TRUE),
        Gamma = , Exponential = dgamma(z, shape = m * a, rate = th, log = TRUE),
        Normal = dnorm(z, m * th, sqrt(m * fx$sigma2), log = TRUE),
        InverseGaussian = log(m) + 0.5 * (log(fx$kappa / (2 * base::pi)) - 3 * log(z)) -
          fx$kappa * (m - z / th)^2 / (2 * z))
    }

    # For nonzero y, w_m = Pr(M=m) f(y|m). Sum w_m and m*w_m with a
    # running common scale. Both sequences are log-concave in m on their
    # support for the laws below. Once the moment ratio R falls below 1,
    # the remaining moment is bounded by m*w_m*R/(1-R). Its relative
    # bound also controls the mass tail. Never silently truncate at the cap.
    series <- function(z, rate, th) {
      n <- length(z)
      m <- if (name == "Binomial") ceiling(z / fx$n) else rep(1, n)
      active <- seq_len(n)
      peak <- prev <- rep(-Inf, n)
      mass <- moment <- numeric(n)
      for (step in seq_len(max_terms)) {
        j <- active
        h <- m[j]
        lw <- dpois(h, rate[j], log = TRUE) + log_cond(z[j], h, th)
        if (any(!is.finite(lw))) stop("Non-finite CP term. Check the scale and starting values.")
        top <- pmax(peak[j], lw)
        old <- exp(peak[j] - top)
        w <- exp(lw - top)
        mass[j] <- mass[j] * old + w
        moment[j] <- moment[j] * old + h * w
        peak[j] <- top
        lm <- lw + log(h)
        ratio <- exp(pmin(0, lm - prev[j]))
        done <- h * w * ratio <= series_tol * moment[j] * (1 - ratio) & ratio < 1
        if (name == "ShiftedPoisson") done <- done | (h >= z[j])
        active <- j[!done]
        if (!length(active)) break
        prev[j] <- lm
        m[active] <- m[active] + 1
      }
      if (length(active)) stop("CP series needs more terms. Increase max_terms or revise init.")
      list(logf = peak + log(mass), delta = moment / mass)
    }

    # Inner E-step. For discrete jumps that can vanish, M|Y=0 is
    # Poisson(lambda * P(X=0)). A continuous density at zero is never added.
    evaluate <- function(z, lambda, th) {
      if (any(!is.finite(lambda)) || any(lambda <= 0)) stop("Invalid Poisson rate.")
      if (thin) {
        return(list(logf = dpois(z, lambda * th, log = TRUE),
                    delta = z + lambda * (1 - th)))
      }
      if (nb) {
        size <- lambda / (-log1p(-th))
        d <- size * (digamma(size + z) - digamma(size))
        # Near the Poisson limit use the digamma expansion to avoid
        # subtracting two nearly equal numbers at very large NB size.
        if (any(size > 1e6)) {
          s <- rep_len(size, length(z))
          j <- which(s > 1e6)
          big <- s[j]
          h <- z[j] / big
          d[j] <- big * log1p(h) + h / (2 * (1 + h)) -
            expm1(-2 * log1p(h)) / (12 * big)
        }
        d[z == 0] <- 0
        return(list(logf = dnbinom(z, size = size, prob = 1 - th, log = TRUE), delta = d))
      }
      rate <- rep_len(lambda, length(z))
      lp0 <- switch(name, Poisson = -th, Binomial = fx$n * log1p(-th),
                    Geometric = , NegativeBinomial = r * log1p(-th), -Inf)
      lf <- rate * expm1(lp0)
      d <- rate * exp(lp0)
      j <- which(z != 0)
      if (length(j)) {
        s <- series(z[j], rate[j], th)
        lf[j] <- s$logf
        d[j] <- s$delta
      }
      list(logf = lf, delta = d)
    }

    # Weighted AL M-step. sy = sum(w*y), sm = sum(w*delta).
    # For g=-s the auxiliary total has expectation sz = sm * E[Z].
    # Logarithmic: s=-log(1-q), exp(-A)=1/s, Z~Exp(s) (paper).
    # The following additional choices are implementations of the general
    # construction in Section 2, not additional empirical models in the paper.
    # Binomial: s=q/(1-q), exp(-A)=(1+s)^(-n), Z~Gamma(n,rate=1+s).
    # Pascal/geometric: same s, replace n by r, eta=log(q).
    # Shifted Poisson: s=theta, exp(-A)=exp(-s)/s, Z=1+Exp(s).
    # Gamma: s=1/beta, exp(-A)=s^(-alpha), Z~Gamma(alpha,rate=s).
    # IG: s=mu, exp(-A)=exp(kappa/s). Expand the exponential into powers
    # of 1/s (Laplace transforms). Then E[Z]=kappa/s^2.
    # Poisson and Normal use the ordinary EM special case (Z=1, g=-A).
    update <- function(sy, sm, th) {
      if (thin || sm <= 0) return(th)
      if (!is.finite(sm) || !is.finite(sy)) stop("Non-finite sufficient statistics.")
      if (!normal && sy <= 0) return(th)
      ans <- switch(name,
        Logarithmic = {
          sz <- sm / (-log1p(-th))
          sy / (sy + sz)
        },
        Binomial = {
          sz <- sm * fx$n * (1 - th)
          sy / (sy + sz)
        },
        Geometric = , NegativeBinomial = {
          sz <- sm * r * (1 - th)
          2 * sy / (2 * sy + sz + sqrt(sz * (sz + 4 * sy)))
        },
        ShiftedPoisson = sy / (sm * (1 + 1 / th)),
        Gamma = , Exponential = sqrt(sm * a * th / sy),
        InverseGaussian = (sy * th^2 / sm)^(1/3),
        Poisson = , Normal = sy / sm)
      if (!is.finite(ans)) stop("The M-step produced a non-finite component parameter.")
      bound(ans)
    }
    list(name = name, fixed = fx, thin = thin, nb = nb, normal = normal,
         validate = validate, jump = jump, jump_var = jump_var,
         initial = initial, evaluate = evaluate, update = update)
  }

  # A supplied seed makes starts reproducible without changing the caller's RNG.
  with_seed <- function(seed, expr) {
    if (is.null(seed)) return(force(expr))
    if (!scalar(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)
      stop("seed must be NULL or a nonnegative integer.")
    old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (is.null(old)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
          rm(list = ".Random.seed", envir = .GlobalEnv)
      } else assign(".Random.seed", old, envir = .GlobalEnv)
    })
    set.seed(seed)
    force(expr)
  }

  design_data <- function(y, X, formula, data) {
    if (!is.null(formula)) {
      if (!is.null(y) || !is.null(X) || is.null(data))
        stop("Use either formula with data or y with X.")
      mf <- model.frame(formula, data = data, na.action = na.fail)
      if (!is.null(model.offset(mf))) stop("Offsets are not supported.")
      tt <- attr(mf, "terms")
      if (attr(tt, "intercept") != 1L) stop("The regression needs an intercept.")
      y <- model.response(mf)
      X <- model.matrix(tt, mf)
    } else {
      if (is.null(y) || !is.null(data)) stop("Supply y with X or formula with data.")
      if (is.null(X)) X <- matrix(1, length(y), 1L)
      X <- as.matrix(X)
      if (!is.numeric(X) || any(!is.finite(X))) stop("Supply finite numeric covariates.")
      if (!ncol(X) || !all(X[, 1L] == 1)) X <- cbind(Intercept = 1, X)
    }
    if (!is.numeric(X) || any(!is.finite(X)) || nrow(X) != length(y) ||
        ncol(X) > nrow(X) || qr(X)$rank < ncol(X))
      stop("X must be finite and full rank with one row per response.")
    if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)) - 1L)
    missing_names <- which(!nzchar(colnames(X)))
    colnames(X)[missing_names] <- paste0("x", missing_names - 1L)
    colnames(X)[1L] <- "(Intercept)"
    list(y = y, X = X)
  }

  # Start from a partition of the response, followed by local log-link fits.
  # The NB branch keeps the same dispersion starts as the NMES application.
  start_mix <- function(y, X, K, f) {
    n <- length(y)
    p <- ncol(X)
    target <- if (f$normal) abs(y) else y
    fit0 <- glm.fit(X, target, family = quasipoisson())
    if (K == 1L) {
      cls <- rep(1L, n)
    } else if (n == K) {
      cls <- seq_len(K)
    } else if (length(unique(y)) >= K) {
      z <- if (f$normal) asinh(y) else log1p(y)
      km <- kmeans(z, centers = K, nstart = 3)
      cls <- match(km$cluster, order(km$centers))
    } else cls <- sample(rep_len(seq_len(K), n))
    beta <- matrix(0, p, K)
    theta <- omega <- prob <- numeric(K)
    for (k in seq_len(K)) {
      j <- which(cls == k)
      prob[k] <- length(j) / n
      if (length(j) < p + 1L || all(y[j] == 0)) j <- seq_len(n)
      U <- X[j, , drop = FALSE]
      local_fit <- tryCatch(glm.fit(U, target[j], family = quasipoisson()),
                            error = function(e) NULL)
      if (!is.null(local_fit) && all(is.finite(local_fit$coefficients))) {
        beta[, k] <- local_fit$coefficients + rnorm(p, 0, 0.05)
      } else beta[, k] <- fit0$coefficients + rnorm(p, 0, 0.1)
      if (f$nb) {
        mu <- pmax(as.vector(exp(U %*% beta[, k])), 1e-10)
        disp <- sum((y[j] - mu)^2 / mu) / max(length(j) - p, 1)
        theta[k] <- if (disp > 1.05) max(min(1 - 1 / disp, 0.95), 0.02) else runif(1, 0.05, 0.3)
      } else {
        s <- f$initial(y[j])
        theta[k] <- s[2L]
        if (f$normal) beta[1L, k] <- beta[1L, k] + log(s[1L] / mean(target[j]))
      }
      omega[k] <- max(min(mean(y[j] == 0) * runif(1, 0.3, 0.8), 0.9), 0.01)
    }
    prob <- pmax(prob, 0.01)
    list(beta = beta, theta = theta, omega = omega, pi = prob / sum(prob))
  }

  function(y = NULL, X = NULL, K = 2, component = "Logarithmic",
           fixed = list(), formula = NULL, data = NULL, init = NULL,
           nstart = 8, seed = 1000, tol = 1e-6, max_iter = 800,
           series_tol = 1e-12, max_terms = 10000, verbose = FALSE) {
    check_controls(tol, max_iter, series_tol, max_terms, verbose)
    input <- design_data(y, X, formula, data)
    y <- input$y
    X <- input$X
    n <- length(y)
    p <- ncol(X)
    f <- cp_family(y, component, fixed, series_tol, max_terms)
    if (!whole(K) || K > n || !whole(nstart)) stop("Require 1 <= K <= n and nstart >= 1.")
    if (!is.null(init)) nstart <- 1L
    if (!is.null(seed) && (!scalar(seed) || seed < 0 || seed + nstart > .Machine$integer.max))
      stop("Invalid starting seed.")
    zeros <- which(y == 0)
    # Normal jumps can have zero or negative means. Model the positive
    # event rate directly in that case. Otherwise lambda = exp(X beta)/E[X].
    divisor <- function(th) if (f$normal) rep(1, K) else f$jump(th)

    expectation <- function(b, th, omega, prob) {
      eta <- X %*% b
      rate <- sweep(exp(eta), 2L, divisor(th), "/")
      if (any(!is.finite(rate)) || any(rate <= 0)) stop("Non-finite or zero rate.")
      log_cp <- mhat <- matrix(0, n, K)
      log_zero <- matrix(-Inf, n, K)
      for (k in seq_len(K)) {
        e <- f$evaluate(y, rate[, k], th[k])
        mhat[, k] <- e$delta
        log_cp[, k] <- log(prob[k]) + log1p(-omega[k]) + e$logf
        log_zero[zeros, k] <- log(prob[k]) + log(omega[k])
      }
      # Normalize all 2K joint probabilities simultaneously in log space.
      peak <- rep(-Inf, n)
      for (k in seq_len(K)) peak <- pmax(peak, log_cp[, k], log_zero[, k])
      if (any(!is.finite(peak))) stop("An observation has no finite likelihood in any class.")
      cp <- exp(log_cp - peak)
      z0 <- exp(log_zero - peak)
      den <- rowSums(cp + z0)
      list(tau = (cp + z0) / den, rho = cp / den, sigma = z0 / den,
           delta = mhat, lambda = rate, eta = eta, logLik = sum(peak + log(den)))
    }

    fit_once <- function(s) {
      if (!is.list(s)) stop("init must be a list.")
      b <- s$beta
      if (is.list(b)) b <- do.call(cbind, b)
      if (!is.matrix(b) || !is.numeric(b) || !all(dim(b) == c(p, K)) || any(!is.finite(b)))
        stop("init$beta must have one row per coefficient and K columns.")
      th <- f$validate(s$theta, K)
      omega <- check_vector(s$omega, K, "omega")
      prob <- check_vector(s$pi, K, "pi")
      if (any(omega < 0 | omega >= 1) || any(prob <= 0) || abs(sum(prob) - 1) > 1e-8)
        stop("Check 0 <= omega < 1 and positive pi summing to 1.")
      e <- expectation(b, th, omega, prob)
      ll <- numeric(max_iter + 1L)
      ll[1L] <- e$logLik
      safeguards <- 0L
      for (it in seq_len(max_iter)) {
        nk <- colSums(e$tau)
        if (any(nk < 1e-10)) stop("A mixture class is empty. Try another start.")
        prob_new <- nk / n
        omega_new <- pmin(colSums(e$sigma) / nk, 1 - 1e-10)
        b_irls <- b
        th_new <- th
        for (k in seq_len(K)) {
          w <- e$rho[, k]
          if (sum(w) < 1e-8) next
          # One IRLS step for the Poisson event rate at the old jump mean.
          rate <- e$lambda[, k]
          work <- e$eta[, k] - 1 + e$delta[, k] / rate
          fit <- lm.wfit(X, work, w * rate)
          if (fit$rank == p && all(is.finite(fit$coefficients)))
            b_irls[, k] <- fit$coefficients
          th_new[k] <- f$update(sum(w * y), sum(w * e$delta[, k]), th[k])
        }

        # The original NB and Neyman Type A scripts propose b_irls directly.
        # For other jumps, preserve the proposed event rate when changing
        # the jump parameter by shifting the mean intercept. If a full step
        # decreases the likelihood, retry in rate coordinates with step halving.
        shift <- log(divisor(th_new) / divisor(th))
        b_new <- b_irls
        if (!(f$nb || f$name == "Poisson")) b_new[1L, ] <- b_irls[1L, ] + shift
        attempt <- function(candidate) {
          tryCatch(expectation(candidate, th_new, omega_new, prob_new),
                   error = function(err) list(logLik = -Inf, reason = conditionMessage(err)))
        }
        next_e <- attempt(b_new)
        if (!is.finite(next_e$logLik) || next_e$logLik < ll[it] - 1e-9) {
          safeguards <- safeguards + 1L
          for (h in 0:24) {
            b_new <- b + (b_irls - b) * 2^(-h)
            b_new[1L, ] <- b_new[1L, ] + shift
            next_e <- attempt(b_new)
            if (is.finite(next_e$logLik) && next_e$logLik >= ll[it] - 1e-9) break
          }
          if (!is.finite(next_e$logLik) || next_e$logLik < ll[it] - 1e-9)
            stop("IRLS step failed. ", next_e$reason)
        }
        change <- sum((b_new - b)^2) + sum((th_new - th)^2) +
          sum((omega_new - omega)^2) + sum((prob_new - prob)^2)
        b <- b_new
        th <- th_new
        omega <- omega_new
        prob <- prob_new
        e <- next_e
        ll[it + 1L] <- e$logLik
        if (change < tol) break
      }
      list(beta = b, theta = th, omega = omega, pi = prob, e = e,
           logLik = e$logLik, ll_trace = ll[seq_len(it + 1L)],
           iterations = it, converged = change < tol, change = change,
           safeguards = safeguards)
    }

    # Keep the largest finite final likelihood and report every start.
    runs <- data.frame(start = seq_len(nstart), logLik = -Inf, iterations = NA_integer_,
                       converged = FALSE, error = "", stringsAsFactors = FALSE)
    best <- NULL
    for (i in seq_len(nstart)) {
      fit <- tryCatch({
        s <- init
        if (is.null(s)) {
          rng <- if (is.null(seed)) NULL else seed + i
          s <- with_seed(rng, start_mix(y, X, K, f))
        }
        fit_once(s)
      }, error = function(err) err)
      if (inherits(fit, "error")) {
        runs$error[i] <- conditionMessage(fit)
      } else {
        runs$logLik[i] <- fit$logLik
        runs$iterations[i] <- fit$iterations
        runs$converged[i] <- fit$converged
        if (is.null(best) || fit$logLik > best$logLik) best <- fit
      }
      if (verbose) message(sprintf("Start %d/%d  logLik %.8f  %s", i, nstart,
                                   runs$logLik[i], runs$error[i]))
    }
    if (is.null(best)) stop("No valid start. ", paste(unique(runs$error), collapse = " / "))
    if (!isTRUE(best$converged)) {
      warning("The selected solution reached max_iter (", max_iter,
              ") without convergence. Check the starts table and consider ",
              "increasing max_iter or revising the starting values.", call. = FALSE)
    }

    # Label by intercept. Apply the same permutation to all posterior columns.
    ord <- order(best$beta[1L, ])
    best$beta <- best$beta[, ord, drop = FALSE]
    dimnames(best$beta) <- list(colnames(X), paste0("class", seq_len(K)))
    for (nm in c("pi", "omega", "theta")) best[[nm]] <- best[[nm]][ord]
    for (nm in c("lambda", "tau", "rho", "sigma"))
      best[[nm]] <- best$e[[nm]][, ord, drop = FALSE]
    best$e <- NULL
    best$mu <- sweep(best$lambda, 2L, f$jump(best$theta), "*")
    weights <- best$pi * (1 - best$omega)
    best$fitted <- as.vector(best$mu %*% weights)
    best$cluster <- max.col(best$tau, ties.method = "first")
    best$estimates <- data.frame(pi = best$pi, omega = best$omega, theta = best$theta,
                                 cp_weight = weights)
    best$zero_weight <- sum(best$pi * best$omega)
    if (f$nb) {
      best$estimates$alpha <- best$theta / (1 - best$theta)
      best$estimates$p <- 1 - best$theta
      best$r <- sweep(best$lambda, 2L, -log1p(-best$theta), "/")
    }
    best$component <- f$name
    best$fixed <- f$fixed
    best$link <- if (f$normal) "log(lambda)" else "log(mu)"
    best$starts <- runs
    best$best_start <- which.max(runs$logLik)
    best$n <- n
    best$K <- K
    best
  }
})

# Reproducible example: two zero-inflated regression classes.
if (sys.nframe() == 0L) {
  set.seed(2026)
  n <- 600
  x <- runif(n, -1, 1)
  k <- sample.int(2, n, replace = TRUE, prob = c(0.7, 0.3))
  theta <- c(0.4, 0.65)[k]
  mu <- exp(c(0.8, 2.7)[k] + c(0.6, -0.4)[k] * x)
  y <- rnbinom(n, size = mu * (1 - theta) / theta, prob = 1 - theta)
  y[runif(n) < c(0.15, 0.05)[k]] <- 0
  fit <- CP_ZImixReg(y, X = x, K = 2, component = "Logarithmic", nstart = 2)
  print(fit$estimates)
  print(fit$beta)
  print(fit$starts)
}

# To fit a different jump law to the same counts:
# fit <- CP_ZImixReg(y, X = x, K = 2, component = "Poisson", nstart = 2)
#
# The formula interface also accepts factors:
# fit <- CP_ZImixReg(formula = y ~ x, data = data.frame(y, x), K = 2)
#
# Optional NMES1988 application. The data are not bundled with this script.
# Source: 1988 National Medical Expenditure Survey, AER dataset NMES1988.
# The CSV is available from Rdatasets. Use the URL below or read the same
# file locally. The simulation above runs offline.
# d <- read.csv("https://vincentarelbundock.github.io/Rdatasets/csv/AER/NMES1988.csv")
# Alternatively, after downloading the CSV into your working directory:
# d <- read.csv("NMES1988.csv")
#
# Use the original 4406 rows, annual office visits and 16 covariates.
# Age is already measured in decades. Keep the original column order and
# reference levels to compare the coefficients with the paper.
# X <- with(d, cbind(Intercept = 1, EXCLHLTH = health == "excellent",
#   POORHLTH = health == "poor", NUMCHRON = chronic, ADLDIFF = adl == "limited",
#   NOREAST = region == "northeast", MIDWEST = region == "midwest",
#   WEST = region == "west", AGE = age, BLACK = afam == "yes",
#   MALE = gender == "male", MARRIED = married == "yes", SCHOOL = school,
#   FAMINC = income, EMPLOYED = employed == "yes", PRIVINS = insurance == "yes",
#   MEDICAID = medicaid == "yes"))
# fit <- CP_ZImixReg(d$visits, X, K = 2, component = "Logarithmic",
#                    nstart = 8, seed = 1000, tol = 1e-6, max_iter = 800)
# fit$estimates
# fit$beta
# fit$starts
# fit[c("best_start", "converged", "iterations", "logLik")]
# Reference fit: start 8, converged in 734 iterations, logLik about -12078.12.
