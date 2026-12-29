# CP_MLE.R  |  AL-EM for independent compound Poisson observations
# =============================================================================
# CP_MLE(y, component = "Logarithmic", fixed = list(), init = NULL,
#        tol = 1e-7, max_iter = 5000, series_tol = 1e-12,
#        max_terms = 10000, verbose = FALSE)
#
# y: numeric response vector. init: optional list(lambda=..., theta=...).
# For Logarithmic jumps, list(r=..., p=...) is also accepted for Table C2.
# Stop on the maximum scaled parameter change, except for Logarithmic jumps.
# For these jumps, both the sum of squared changes in (mean, r) and the
# squared change in theta must be below tol. The theta check guards against
# early stopping when mean and r are both small in sparse count data.
# Returns estimates (including p and r for NB observations), conditional
# E[M|y], likelihood history, convergence information, AIC and BIC.
# For the Table C2 AL-EM settings use tol = 1e-5 and max_iter = 5000.
# The optional simulation below uses fresh samples. It does not reproduce
# the original random draws, the other three estimators or the timings.
# With little or no overdispersion, some count models approach a Poisson
# limit without an interior maximum. Inspect convergence and the parameters.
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

CP_MLE <- local({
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

  # Algorithm 1, specialized to independent observations.
  function(y, component = "Logarithmic", fixed = list(), init = NULL,
           tol = 1e-7, max_iter = 5000, series_tol = 1e-12,
           max_terms = 10000, verbose = FALSE) {
    check_controls(tol, max_iter, series_tol, max_terms, verbose)
    f <- cp_family(y, component, fixed, series_tol, max_terms)
    if (is.null(init)) {
      init <- as.list(f$initial(y))
      if (f$nb && (length(y) == 1 || var(y) <= mean(y) + 1e-12))
        init <- list(r = 100, p = 0.95)
    }
    if (!is.list(init)) stop("init must be a named list.")
    if (f$nb && setequal(names(init), c("r", "p"))) {
      if (!scalar(init$r) || init$r <= 0 || !scalar(init$p) || init$p <= 0 || init$p >= 1)
        stop("Initial NB values require r > 0 and 0 < p < 1.")
      init <- list(lambda = -init$r * log(init$p), theta = 1 - init$p)
    }
    if (f$thin && is.null(init$theta)) init$theta <- f$fixed$q
    if (!setequal(names(init), c("lambda", "theta")) || !scalar(init$lambda) || init$lambda <= 0)
      stop("Supply init = list(lambda = positive_rate, theta = jump_parameter).")
    lambda <- init$lambda
    theta <- f$validate(init$theta, 1)
    z <- unique(y)
    index <- match(y, z)
    freq <- tabulate(index, nbins = length(z))
    sy <- sum(y)
    n <- length(y)
    e <- f$evaluate(z, lambda, theta)
    ll <- numeric(max_iter + 1L)
    ll[1L] <- sum(freq * e$logf)
    for (it in seq_len(max_iter)) {
      sm <- sum(freq * e$delta)
      lambda_new <- max(sm / n, 1e-10)
      theta_new <- f$update(sy, sm, theta)
      if (f$nb) {
        before <- c(lambda * f$jump(theta), lambda / (-log1p(-theta)))
        after <- c(lambda_new * f$jump(theta_new), lambda_new / (-log1p(-theta_new)))
        # Small mean and size changes can mask a substantial jump in theta.
        change <- max(sum((after - before)^2), (theta_new - theta)^2)
      } else {
        change <- max(abs(lambda_new - lambda) / (1 + lambda),
                      abs(theta_new - theta) / (1 + abs(theta)))
      }
      lambda <- lambda_new
      theta <- theta_new
      e <- f$evaluate(z, lambda, theta)
      ll[it + 1L] <- sum(freq * e$logf)
      if (!is.finite(ll[it + 1L])) stop("Non-finite log likelihood.")
      if (verbose && (it == 1L || it %% 50L == 0L))
        message(sprintf("Iteration %d   logLik %.8f   change %.3g", it, ll[it + 1L], change))
      if (change < tol) break
    }
    df <- if (f$thin) 1L else 2L
    loglik <- ll[it + 1L]
    list(component = f$name, fixed = f$fixed, n = n,
         estimates = estimates(f, lambda, theta), lambda = lambda, theta = theta,
         delta = e$delta[index], logLik = loglik, ll_trace = ll[seq_len(it + 1L)],
         iterations = it, converged = change < tol, change = change,
         AIC = -2 * loglik + 2 * df, BIC = -2 * loglik + log(n) * df)
  }
})

# Reproducible example: negative binomial observations (Table C2 notation).
if (sys.nframe() == 0L) {
  set.seed(2026)
  y <- rnbinom(2000, size = 3, prob = 0.4)
  fit <- CP_MLE(y, component = "Logarithmic", tol = 1e-5)
  print(fit$estimates)
  print(fit[c("converged", "iterations", "logLik")])
}

# Example with continuous jumps and an atom at zero:
# m <- rpois(500, lambda = 1.6)
# y <- rgamma(length(m), shape = 2 * m, rate = 3)
# CP_MLE(y, component = "Gamma", fixed = list(alpha = 2))$estimates

# Optional AL-EM simulation for the nine NB settings in Table C2.
# Uncomment this block after loading CP_MLE. Each row uses 200 samples of
# size 2000. Only converged replicates enter the means and Monte Carlo SDs.
# set.seed(123)
# grid <- data.frame(p = rep(c(0.2, 0.5, 0.8), each = 3),
#                    r = c(20, 50, 100, 100, 300, 500, 100, 500, 1500))
# results <- lapply(seq_len(nrow(grid)), function(i) {
#   estimates <- replicate(200, {
#     y <- rnbinom(2000, size = grid$r[i], prob = grid$p[i])
#     fit <- CP_MLE(y, component = "Logarithmic", tol = 1e-5, max_iter = 5000)
#     if (fit$converged) c(fit$estimates$p, fit$estimates$r) else c(NA_real_, NA_real_)
#   })
#   ok <- is.finite(estimates[1, ]) & is.finite(estimates[2, ])
#   phat <- estimates[1, ok]
#   rhat <- estimates[2, ok]
#   data.frame(grid[i, ], converged = sum(ok),
#              mean_p = mean(phat), sd_p = sd(phat),
#              mean_r = mean(rhat), sd_r = sd(rhat))
# })
# print(do.call(rbind, results))
