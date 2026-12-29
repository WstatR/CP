# CP_HMM.R  |  AL-EM for a hidden Markov model with CP emissions
# =============================================================================
# CP_HMM(y, K = 2, component = "Logarithmic", fixed = list(), init = NULL,
#        tol = 1e-7, max_iter = 500, seed = 123, series_tol = 1e-12,
#        max_terms = 10000, verbose = FALSE)
#
# y: one ordered sequence. K: number of states. A[i,j] = P(next=j | now=i).
# Optional init: list(delta = initial probabilities, A = transition matrix,
#                     lambda = event rates, theta = jump parameters).
# Each vector has K entries. The automatic start uses k-means and a persistent A.
# tol applies to the sum of squared changes in delta, A and emission parameters
# (r,p for NB emissions as in the FIRMS implementation, lambda,theta otherwise).
# Final labels are ordered by increasing E[Y|state]. Returns estimates, delta, A,
# gamma[t,k] = P(state[t]=k | y), expected transition counts, Viterbi path,
# log likelihood, convergence diagnostics and the full likelihood history.
# The default 500 updates match the application. If converged is FALSE,
# increase max_iter (e.g. 2000) and inspect the likelihood and state occupancy.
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

CP_HMM <- local({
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

  # One row per fitted CP distribution, on the jump and observation scales.
  estimates <- function(f, lambda, theta) {
    u <- f$jump(theta)
    ans <- data.frame(lambda = lambda, theta = theta, mean = lambda * u,
                      variance = lambda * (f$jump_var(theta) + u^2))
    if (f$nb) {
      ans$p <- 1 - theta
      ans$r <- lambda / (-log1p(-theta))
    }
    ans
  }

  # Scaled forward-backward on the log scale. Rows are times, columns states.
  # Pairwise posteriors are summed as we go, without a T x K x K array.
  log_sum <- function(x) {
    a <- max(x)
    if (a == -Inf) return(-Inf)
    a + log(sum(exp(x - a)))
  }
  smooth_states <- function(logf, delta, A) {
    n <- nrow(logf)
    K <- ncol(logf)
    logA <- log(A)
    alpha <- gamma <- matrix(0, n, K)
    scale <- numeric(n)
    for (t in seq_len(n)) {
      if (t == 1L) {
        v <- log(delta) + logf[t, ]
      } else {
        joint <- alpha[t - 1L, ] + logA
        v <- logf[t, ]
        for (j in seq_len(K)) v[j] <- v[j] + log_sum(joint[, j])
      }
      scale[t] <- log_sum(v)
      if (!is.finite(scale[t])) stop("No reachable state at time ", t, ". Check init.")
      alpha[t, ] <- v - scale[t]
    }
    gamma[n, ] <- exp(alpha[n, ])
    counts <- matrix(0, K, K)
    beta <- numeric(K)
    for (t in (n - 1L):1L) {
      # B[i,j] = log A[i,j] + log f_j(y[t+1]) + log beta[t+1,j].
      B <- logA + rep(logf[t + 1L, ] + beta, each = K)
      xi <- exp(alpha[t, ] + B - scale[t + 1L])
      xi <- xi / sum(xi)
      gamma[t, ] <- rowSums(xi)
      counts <- counts + xi
      for (i in seq_len(K)) beta[i] <- log_sum(B[i, ]) - scale[t + 1L]
    }
    list(gamma = gamma, counts = counts, logLik = sum(scale))
  }

  viterbi <- function(logf, delta, A) {
    n <- nrow(logf)
    K <- ncol(logf)
    logA <- log(A)
    score <- log(delta) + logf[1L, ]
    back <- matrix(0L, n, K)
    for (t in 2:n) {
      v <- score + logA
      for (j in seq_len(K)) {
        back[t, j] <- which.max(v[, j])
        score[j] <- v[back[t, j], j] + logf[t, j]
      }
    }
    path <- integer(n)
    path[n] <- which.max(score)
    for (t in (n - 1L):1L) path[t] <- back[t + 1L, path[t + 1L]]
    path
  }

  start_hmm <- function(y, K, f) {
    A <- if (K == 1L) matrix(1) else {
      P <- matrix(0.1 / (K - 1), K, K)
      diag(P) <- 0.9
      P
    }
    if (K == 1L) {
      s <- f$initial(y)
      lambda <- unname(s[1L])
      theta <- unname(s[2L])
    } else {
      z <- if (f$nb && length(unique(y[y > 0])) >= K) y[y > 0] else y
      if (length(unique(z)) < K) stop("Too few distinct values for k-means. Supply init.")
      km <- if (length(z) == K) {
        list(centers = z, cluster = seq_len(K))
      } else kmeans(z, centers = K, nstart = 10)
      if (f$nb) {
        # Same moment start as the original fire regime fit.
        mu <- pmax(sort(as.numeric(km$centers)), 1e-4)
        v <- pmax(var(z), mu + 1e-6)
        size <- pmax(mu^2 / (v - mu), 1e-6)
        p <- pmin(1 - 1e-10, pmax(mu / v, 1e-10))
        theta <- 1 - p
        lambda <- -size * log(p)
      } else if (!f$normal) {
        # Within-cluster variances understate jump dispersion because splitting
        # on y truncates both tails. Use a pooled jump start and local rates.
        theta <- rep(unname(f$initial(z)[2L]), K)
        lambda <- pmax(as.numeric(km$centers), 0.1) / f$jump(theta)
      } else {
        s <- vapply(seq_len(K), function(k) f$initial(z[km$cluster == k]), numeric(2))
        lambda <- s[1L, ]
        theta <- s[2L, ]
      }
    }
    list(delta = rep(1 / K, K), A = A, lambda = lambda, theta = theta)
  }

  function(y, K = 2, component = "Logarithmic", fixed = list(), init = NULL,
           tol = 1e-7, max_iter = 500, seed = 123, series_tol = 1e-12,
           max_terms = 10000, verbose = FALSE) {
    check_controls(tol, max_iter, series_tol, max_terms, verbose)
    f <- cp_family(y, component, fixed, series_tol, max_terms)
    n <- length(y)
    if (n < 2 || !whole(K) || K > n) stop("Need at least two observations and 1 <= K <= length(y).")
    if (is.null(init)) init <- with_seed(seed, start_hmm(y, K, f))
    if (!is.list(init)) stop("Supply init as a list of delta, A, lambda, theta.")
    delta <- check_vector(init$delta, K, "delta")
    lambda <- check_vector(init$lambda, K, "lambda")
    theta <- f$validate(init$theta, K)
    A <- init$A
    if (any(lambda <= 0) || any(delta < 0) || abs(sum(delta) - 1) > 1e-8 ||
        !is.matrix(A) || !is.numeric(A) || !all(dim(A) == K) || any(!is.finite(A)) ||
        any(A < 0) || any(abs(rowSums(A) - 1) > 1e-8))
      stop("Require positive rates, a probability vector delta and row-stochastic A.")

    z <- unique(y)
    index <- match(y, z)
    # Evaluate each distinct response only once per state and iteration.
    expectation <- function() {
      logf <- mhat <- matrix(0, n, K)
      for (k in seq_len(K)) {
        e <- f$evaluate(z, lambda[k], theta[k])
        logf[, k] <- e$logf[index]
        mhat[, k] <- e$delta[index]
      }
      out <- smooth_states(logf, delta, A)
      out$logf <- logf
      out$mhat <- mhat
      out
    }
    parameters <- function() {
      if (f$nb) return(c(delta, A, lambda / (-log1p(-theta)), 1 - theta))
      c(delta, A, lambda, theta)
    }
    ll <- numeric(max_iter + 1L)
    e <- expectation()
    ll[1L] <- e$logLik
    for (it in seq_len(max_iter)) {
      old <- parameters()
      # Baum-Welch updates. Keep the previous row if a state has no exits.
      delta <- e$gamma[1L, ]
      for (k in seq_len(K)) {
        exits <- sum(e$counts[k, ])
        if (exits > 0) A[k, ] <- e$counts[k, ] / exits
        w <- e$gamma[, k]
        if (sum(w) < 1e-12) next
        sm <- sum(w * e$mhat[, k])
        lambda[k] <- max(sm / sum(w), 1e-10)
        theta[k] <- f$update(sum(w * y), sm, theta[k])
      }
      ord <- order(lambda * f$jump(theta))
      delta <- delta[ord]
      A <- A[ord, ord, drop = FALSE]
      lambda <- lambda[ord]
      theta <- theta[ord]
      change <- sum((parameters() - old)^2)
      # Recompute all posteriors and emissions at the returned parameters.
      e <- expectation()
      ll[it + 1L] <- e$logLik
      if (verbose && (it == 1L || it %% 20L == 0L))
        message(sprintf("Iteration %d   logLik %.8f   change %.3g", it, e$logLik, change))
      if (change < tol) break
    }
    path <- viterbi(e$logf, delta, A)
    list(component = f$name, fixed = f$fixed, K = K, n = n,
         estimates = estimates(f, lambda, theta), lambda = lambda, theta = theta,
         delta = delta, A = A, gamma = e$gamma, transition_counts = e$counts,
         path = path, log_emission = e$logf, logLik = e$logLik,
         ll_trace = ll[seq_len(it + 1L)], iterations = it,
         converged = change < tol, change = change)
  }
})

# Reproducible two-state simulation. A row of A indexes the previous state.
if (sys.nframe() == 0L) {
  set.seed(2026)
  A <- matrix(c(0.97, 0.03, 0.08, 0.92), 2, 2, byrow = TRUE)
  state <- integer(600)
  state[1] <- 1L
  for (i in 2:length(state))
    state[i] <- sample.int(2, 1, prob = A[state[i - 1L], ])
  y <- rnbinom(length(state), size = c(2, 6)[state], prob = c(0.65, 0.25)[state])
  fit <- CP_HMM(y, K = 2, component = "Logarithmic")
  print(fit$estimates)
  print(fit$A)
  print(table(actual = state, decoded = fit$path))
  print(fit[c("converged", "iterations", "logLik")])
}

# Optional FIRMS application. The data are not bundled with this script.
# Source: NASA FIRMS, Suomi NPP VIIRS 375 m, Collection 2 (archive).
# https://firms.modaps.eosdis.nasa.gov/download/
# Select Central Kalimantan (111.0 E to 115.5 E, 4.5 S to 0.5 N).
# The daily series used for the fit spans 2015-01-01 through 2024-12-29.
# Use one of the two inputs below, then run the common fitting block.
#
# A. If you already have the daily CSV, use one row per day in time order.
# Only Yt is used for fitting. State labels and posterior columns are ignored.
# daily <- read.csv("daily_hotspots_NB_HMM.csv")
#
# B. Alternatively, save the FIRMS archive CSV as "firms.csv". Keep presumed
# vegetation fires with nominal or high confidence. Count by acquisition
# date and fill days without retained detections with zeros.
# fires <- read.csv("firms.csv", stringsAsFactors = FALSE)
# keep <- with(fires, type == 0 & confidence %in% c("n", "h") &
#                   longitude >= 111 & longitude <= 115.5 &
#                   latitude >= -4.5 & latitude <= 0.5)
# days <- seq(as.Date("2015-01-01"), as.Date("2024-12-29"), by = "day")
# index <- match(as.Date(fires$acq_date[which(keep)]), days)
# daily <- data.frame(date = days, Yt = tabulate(index, nbins = length(days)))
#
# Fit after A or B. The reference input has 3651 days and 442066 detections.
# fit <- CP_HMM(daily$Yt, K = 2, component = "Logarithmic", seed = 123)
# fit$estimates
# fit$A
# fit[c("converged", "iterations", "logLik")]  # TRUE, 98, about -13314.79
#
# Other jump laws use the same interface. For example, for count data y:
# fit <- CP_HMM(y, K = 2, component = "Binomial", fixed = list(n = 5),
#               max_iter = 2000)
