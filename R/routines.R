################################################################################
################################################################################
################################################################################
# General functions
################################################################################
################################################################################
################################################################################


#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) probability density function.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the PGW probability density function
#' @export
dpgw <- function(t, sigma, nu, gamma, log = FALSE) {
  val <- log(nu) - log(gamma) - nu * log(sigma) + (nu - 1) * log(t) +
    (1 / gamma - 1) * log(1 + (t / sigma) ^ nu) +
    (1 - (1 + (t / sigma) ^ nu) ^ (1 / gamma))
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) survival function.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log.p: log scale (TRUE or FALSE)
#' @return the value of the PGW survival function
#' @export
spgw <- function(t, sigma, nu, gamma, log.p = FALSE) {
  val <- 1 - (1 + (t / sigma) ^ nu) ^ (1 / gamma)
  if (log.p)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) hazard function.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the PGW hazard function
#' @export
hpgw <- function(t, sigma, nu, gamma, log = FALSE) {
  val <- log(nu) - log(gamma) - nu * log(sigma) + (nu - 1) * log(t) +
    (1 / gamma - 1) * log(1 + (t / sigma) ^ nu)
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) cumulative hazard function.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @return the value of the PGW cumulative hazard function
#' @export
chpgw <- function(t, sigma, nu, gamma) {
  val <- -1 + (1 + (t / sigma) ^ nu) ^ (1 / gamma)
  return(val)
}

#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) random number generation.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param n       : 	number of observations
#' @return generates random deviates
#' @export
rpgw <- function(n, sigma, nu, gamma) {
  p <- runif(n)
  out <- sigma * ((1 - log(1 - p)) ^ gamma - 1) ^ (1 / nu)
  return(as.vector(out))
}

#----------------------------------------------------------------------------------------
#' Power Generalised Weibull (PGW) quantile function.
#' http://rpubs.com/FJRubio/PGW
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param p       : 	probability. A value in (0,1)
#' @return the value of the PGW quantile function
#' @export
qpgw <- function(p, sigma, nu, gamma) {
  out <- sigma * ((1 - log(1 - p)) ^ gamma - 1) ^ (1 / nu)
  return(out)
}


#----------------------------------------------------------------------------------------
#' Power Exponentiated Weibull (EW) hazard function.
#' https://rpubs.com/FJRubio/EWD
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the EW hazard function
#' @export
hew <- function(t, sigma, nu, gamma, log = FALSE) {
  log.pdf <-
    log(gamma) + (gamma - 1) * pweibull(t,
                                        scale = sigma,
                                        shape = nu,
                                        log.p = TRUE) +
    dweibull(t,
             scale = sigma,
             shape = nu,
             log = TRUE)
  cdf <- exp(gamma * pweibull(
    t,
    scale = sigma,
    shape = nu,
    log.p = TRUE
  ))
  log.h <- log.pdf - log(1 - cdf)
  ifelse(log, return(log.h), return(exp(log.h)))
}

#----------------------------------------------------------------------------------------
#' Power Exponentiated Weibull (EW) cumulative hazard function.
#' https://rpubs.com/FJRubio/EWD
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @return the value of the EW cumulative hazard function
#' @export
chew <- function(t, sigma, nu, gamma) {
  cdf <- exp(gamma * pweibull(
    t,
    scale = sigma,
    shape = nu,
    log.p = TRUE
  ))
  return(-log(1 - cdf))
}

#----------------------------------------------------------------------------------------
#' Power Exponentiated Weibull (EW) quantile function.
#' https://rpubs.com/FJRubio/EWD
#----------------------------------------------------------------------------------------
#' @param p       : 	probability. A value in (0,1)
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @return the value of the EW quantile function
#' @export
qew <- function(p, sigma, nu, gamma) {
  quant <-  qweibull(p ^ (1 / gamma), scale = sigma, shape = nu)
  return(quant)
}

#----------------------------------------------------------------------------------------
#' Weibull (W) hazard function.
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the Weibull hazard function
#' @export
hweibull <- function(t, sigma, nu, log = FALSE) {
  log.pdf <-  dweibull(t,
                       scale = sigma,
                       shape = nu,
                       log = TRUE)
  log.s <-
    pweibull(
      t,
      scale = sigma,
      shape = nu,
      lower.tail = FALSE,
      log.p = TRUE
    )
  log.h <- log.pdf - log.s
  ifelse(log, return(log.h), return(exp(log.h)))
}


#----------------------------------------------------------------------------------------
#'  Weibull (W) cumulative hazard function.
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param t       : positive argument
#' @return the value of the Weibull cumulative hazard function
#' @export
chweibull <- function(t, sigma, nu) {
  H0 <-
    -pweibull(
      t,
      scale = sigma,
      shape = nu,
      lower.tail = FALSE,
      log.p = TRUE
    )
  return(H0)
}

#----------------------------------------------------------------------------------------
#' Lognormal (LN) hazard function.
#----------------------------------------------------------------------------------------
#' @param mu      : mean parameter in the log scale
#' @param sigma     : scale parameter in the log scale
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the LN hazard function
#' @export
hlnorm <- function(t, mu, sigma, log = FALSE) {
  lpdf0 <-  dlnorm(t, mu, sigma, log = TRUE)
  ls0 <- plnorm(t, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  val <- lpdf0 - ls0
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Lognormal (LN) cumulative hazard function.
#----------------------------------------------------------------------------------------
#' @param mu      : mean parameter in the log scale
#' @param sigma     : scale parameter in the log scale
#' @param t       : positive argument
#' @return the value of the LN cumulative hazard function
#' @export
chlnorm <- function(t, mu, sigma) {
  H0 <- -plnorm(t, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  return(H0)
}

#----------------------------------------------------------------------------------------
#' Log-logistic (LL) hazard function.
#----------------------------------------------------------------------------------------
#' @param mu      : mean parameter in the log scale
#' @param sigma     : scale parameter in the log scale
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the LL hazard function
#' @export
hllogis <- function(t, mu, sigma, log = FALSE) {
  lpdf0 <-  dlogis(log(t), mu, sigma, log = TRUE) - log(t)
  ls0 <- plogis(log(t), mu, sigma, lower.tail = FALSE, log.p = TRUE)
  val <- lpdf0 - ls0
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Log-logistic (LL) cumulative hazard function.
#----------------------------------------------------------------------------------------
#' @param mu      : mean parameter in the log scale
#' @param sigma     : scale parameter in the log scale
#' @param t       : positive argument
#' @return the value of the LL cumulative hazard function
#' @export
chllogis <- function(t, mu, sigma) {
  H0 <- -plogis(log(t), mu, sigma, lower.tail = FALSE, log.p = TRUE)
  return(H0)
}

#----------------------------------------------------------------------------------------
#' Log-logistic (LL) quantile function.
#----------------------------------------------------------------------------------------
#' @param mu      : mean parameter in the log scale
#' @param sigma     : scale parameter in the log scale
#' @param p       : 	probability. A value in (0,1)
#' @return the value of the LL quantile function
#' @export
qllogis <- function(p, mu, sigma) {
  qq <- exp(qlogis(p, mu, sigma))
  return(qq)
}

#----------------------------------------------------------------------------------------
#'  Gamma (G) hazard function.
#----------------------------------------------------------------------------------------
#' @param scale     : scale parameter
#' @param shape      : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the Gamma hazard function
#' @export
hgamma <- function(t, shape, scale, log = FALSE) {
  lpdf0 <-  dgamma(t,
                   shape = shape,
                   scale = scale,
                   log = TRUE)
  ls0 <-
    pgamma(
      t,
      shape = shape,
      scale = scale,
      lower.tail = FALSE,
      log.p = TRUE
    )
  val <- lpdf0 - ls0
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#'  Gamma (G) cumulative hazard function.
#----------------------------------------------------------------------------------------
#' @param scale     : scale parameter
#' @param shape      : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the Weibull hazard function
#' @export
chgamma <- function(t, shape, scale) {
  H0 <-
    -pgamma(
      t,
      shape = shape,
      scale = scale,
      lower.tail = FALSE,
      log.p = TRUE
    )
  return(H0)
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) probability density function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the GG probability density function
#' @export
dggamma <- function(t, sigma, nu, gamma, log = FALSE) {
  val <-
    log(gamma) - nu * log(sigma) - lgamma(nu / gamma) + (nu - 1) * log(t) -
    (t / sigma) ^ gamma
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) cumulative distribution function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log.p: log scale (TRUE or FALSE)
#' @return the value of the GG cumulative distribution function
#' @export
pggamma <- function(t, sigma, nu, gamma, log.p = FALSE) {
  val <-
    pgamma(
      t ^ gamma,
      shape = nu / gamma,
      scale = sigma ^ gamma,
      log.p = TRUE
    )
  if (log.p)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) survival function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log.p: log scale (TRUE or FALSE)
#' @return the value of the GG survival function
#' @export
sggamma <- function(t, sigma, nu, gamma, log.p = FALSE) {
  val <-
    pgamma(
      t ^ gamma,
      shape = nu / gamma,
      scale = sigma ^ gamma,
      log.p = TRUE,
      lower.tail =  FALSE
    )
  if (log.p)
    return(val)
  else
    return(exp(val))
}


#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) hazard function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @param log: log scale (TRUE or FALSE)
#' @return the value of the GG hazard function
#' @export
hggamma <- function(t, sigma, nu, gamma, log = FALSE) {
  log.pdf <- dggamma(t, sigma, nu, gamma, log = TRUE)
  log.s <- sggamma(t, sigma, nu, gamma, log.p = TRUE)
  val <- log.pdf - log.s
  if (log)
    return(val)
  else
    return(exp(val))
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) cumulative hazard function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param t       : positive argument
#' @return the value of the GG cumulative hazard function
#' @export
chggamma <- function(t, sigma, nu, gamma) {
  val <-
    -pgamma(
      t ^ gamma,
      shape = nu / gamma,
      scale = sigma ^ gamma,
      log.p = TRUE,
      lower.tail =  FALSE
    )
  return(val)
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) quantile function.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param p       : 	probability. A value in (0,1)
#' @return the value of the GG quantile function
#' @export
qggamma <- function(p, sigma, nu, gamma) {
  out <- qgamma(p, shape = nu / gamma, scale = sigma ^ gamma) ^ (1 / gamma)
  return(out)
}

#----------------------------------------------------------------------------------------
#' Generalised Gamma (GG) random number generation.
#' https://rpubs.com/FJRubio/GG
#----------------------------------------------------------------------------------------
#' @param sigma     : scale parameter
#' @param nu      : shape parameter
#' @param gamma   : shape parameter
#' @param n       : 	number of observations
#' @return generates random deviates
#' @export
rggamma <- function(n, sigma, nu, gamma) {
  p <- runif(n)
  out <- qgamma(p, shape = nu / gamma, scale = sigma ^ gamma) ^ (1 / gamma)
  return(as.vector(out))
}




################################################################################
################################################################################
################################################################################
# Baseline covariates
################################################################################
################################################################################
################################################################################


#----------------------------------------------------------------------------------------
#' GHMLE function: Hazard Regression Models with a parametric baseline hazard
#----------------------------------------------------------------------------------------
#' @param init    : initial point for optimisation step
#' under the parameterisation (log(scale), log(shape1), log(shape2), alpha, beta) for scale-shape1-shape2 models or
#' (mu, log(scale), alpha, beta) for log-location scale models.
#' @param hstr    : hazard structure:
#'            No covariates ("baseline"),
#'           AFT model with PGW baseline hazard ("AFT"),
#'           PH model with PGW baseline hazard ("PH"),
#'           AH model with PGW baseline hazard ("AH"),
#'           GH model with PGW baseline hazard ("GH")
#'           *GH is not available with Weibull dist
#' @param dist    : distribution for the baseline hazard:
#'                 Power Generalised Weibull ("PGW")
#'                 Generalised Gamma ("GenGamma"))
#'                 Exponentiated Weibull ("EW")
#'                 Weibull ("Weibull")
#'                 Gamma ("Gamma")
#'                 LogNormal ("LogNormal")
#'                 LogLogistic ("LogLogistic")
#' @param method  : "nlminb" or optimisation method to be used in optim (see ?optim)
#' @param control  : list of control parameters passed to optim (see ?optim) or nlminb (see ?nlminb),
#'                 e.g. list(maxit = 500, reltol = 1e-10) for optim or list(iter.max = 500, rel.tol = 1e-10) for nlminb.
#'                 Defaults: maxit = 100 (optim) or iter.max = 100 (nlminb). Supplied elements override the defaults.
#' @param times   : times to event
#' @param status    : vital status indicators (TRUE or 1 = observed, FALSE  or 0 = censored)
#' @param des     : design matrix for hazard-level effects
#' @param des_t   : design matrix for time-level effects (it is recommended not to use splines here)
#' @return It returns the output from optim or nlminb for the selected model and the negative log likelihood function
#' @export
GHMLE <-
  function(init,
           times,
           status,
           hstr = NULL,
           dist = NULL,
           des = NULL,
           des_t = NULL,
           method = "Nelder-Mead",
           control = list()) {
    # Required variables
    times <- as.vector(times)
    status <- as.vector(as.logical(status))
    times.obs <- times[status]
    if (!is.null(des)) {
      des <- as.matrix(des)
      des.obs <- des[status,]
    }
    if (!is.null(des_t)) {
      des_t <- as.matrix(des_t)
      des_t.obs <- des_t[status,]
    }

    #------------------------------------------------------------------------------------
    # baseline models
    #------------------------------------------------------------------------------------

    if (hstr == "baseline") {
      # PGW
      if (dist == "PGW") {
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])

          lhaz0 <- hpgw(times.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) + sum(chpgw(times, ae0, be0, ce0))
          return(val)
        }
      }

      # EW
      if (dist == "EW") {
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])

          lhaz0 <- hew(times.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) + sum(chew(times, ae0, be0, ce0))
          return(val)
        }
      }

      # GenGamma
      if (dist == "GenGamma") {
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])

          lhaz0 <- hggamma(times.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) + sum(chggamma(times, ae0, be0, ce0))
          return(val)
        }
      }

      # LogNormal
      if (dist == "LogNormal") {
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])

          lhaz0 <- hlnorm(times.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) + sum(chlnorm(times, ae0, be0))
          return(val)
        }
      }

      # LogLogistic
      if (dist == "LogLogistic") {
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])

          lhaz0 <- hllogis(times.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) + sum(chllogis(times, ae0, be0))
          return(val)
        }
      }

      # Gamma
      if (dist == "Gamma") {
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])

          lhaz0 <- hgamma(times.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) + sum(chgamma(times, ae0, be0))
          return(val)
        }
      }

      # Weibull
      if (dist == "Weibull") {
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])

          lhaz0 <- hweibull(times.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) + sum(chweibull(times, ae0, be0))
          return(val)
        }
      }

    }

    #------------------------------------------------------------------------------------
    # Proportional Hazards models
    #------------------------------------------------------------------------------------

    if (hstr == "PH") {
      # PGW
      if (dist == "PGW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hpgw(times.obs, ae0, be0, ce0, log = TRUE)  + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chpgw(times, ae0, be0, ce0) * exp.x.beta)
          return(val)
        }
      }

      # EW
      if (dist == "EW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hew(times.obs, ae0, be0, ce0, log = TRUE)  + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chew(times, ae0, be0, ce0) * exp.x.beta)
          return(val)
        }
      }

      # GenGamma
      if (dist == "GenGamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hggamma(times.obs, ae0, be0, ce0, log = TRUE)  + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chggamma(times, ae0, be0, ce0) * exp.x.beta)
          return(val)
        }
      }

      # LogNormal
      if (dist == "LogNormal") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hlnorm(times.obs, ae0, be0, log = TRUE)  + x.beta.obs

          val <-
            -sum(lhaz0) + sum(chlnorm(times, ae0, be0) * exp.x.beta)
          return(val)
        }
      }

      # LogLogistic
      if (dist == "LogLogistic") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hllogis(times.obs, ae0, be0, log = TRUE)  + x.beta.obs

          val <-
            -sum(lhaz0) + sum(chllogis(times, ae0, be0) * exp.x.beta)
          return(val)
        }
      }

      # Gamma
      if (dist == "Gamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hgamma(times.obs, ae0, be0, log = TRUE)  + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chgamma(times, ae0, be0) * exp.x.beta)
          return(val)
        }
      }

      # Weibull
      if (dist == "Weibull") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <-
            hweibull(times.obs, ae0, be0, log = TRUE)  + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chweibull(times, ae0, be0) * exp.x.beta)
          return(val)
        }
      }
    }

    #------------------------------------------------------------------------------------
    # Accelerated Failure Time models
    #------------------------------------------------------------------------------------

    if (hstr == "AFT") {
      # PGW
      if (dist == "PGW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hpgw(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chpgw(times * exp.x.beta, ae0, be0, ce0))
          return(val)
        }
      }

      # EW
      if (dist == "EW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hew(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chew(times * exp.x.beta, ae0, be0, ce0))
          return(val)
        }
      }

      # GenGamma
      if (dist == "GenGamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          beta <- par[4:(3 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hggamma(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chggamma(times * exp.x.beta, ae0, be0, ce0))
          return(val)
        }
      }

      # LogNormal
      if (dist == "LogNormal") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hlnorm(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chlnorm(times * exp.x.beta, ae0, be0))
          return(val)
        }
      }

      # LogLogistic
      if (dist == "LogLogistic") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hllogis(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chllogis(times * exp.x.beta, ae0, be0))
          return(val)
        }
      }

      # Gamma
      if (dist == "Gamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hgamma(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chgamma(times * exp.x.beta, ae0, be0))
          return(val)
        }
      }

      # Weibull
      if (dist == "Weibull") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          beta <- par[3:(2 + p)]

          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <-
            hweibull(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chweibull(times * exp.x.beta, ae0, be0))
          return(val)
        }
      }

    }


    #------------------------------------------------------------------------------------
    # Accelerated Hazards models
    #------------------------------------------------------------------------------------

    if (hstr == "AH") {
      # PGW
      if (dist == "PGW") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hpgw(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chpgw(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
          return(val)
        }
      }

      # EW
      if (dist == "EW") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hew(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chew(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
          return(val)
        }
      }

      # GenGamma
      if (dist == "GenGamma") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hggamma(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chggamma(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
          return(val)
        }
      }

      # LogNormal
      if (dist == "LogNormal") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hlnorm(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chlnorm(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
          return(val)
        }
      }

      # LogLogistic
      if (dist == "LogLogistic") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hllogis(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chllogis(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
          return(val)
        }
      }

      # Gamma
      if (dist == "Gamma") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hgamma(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chgamma(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
          return(val)
        }
      }

      # Weibull
      if (dist == "Weibull") {
        p <- ncol(des_t)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p)]

          exp.x.alpha <- as.vector(exp(des_t %*% alpha))
          exp.x.alpha.obs <- exp.x.alpha[status]
          lhaz0 <-
            hweibull(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE)

          val <- -sum(lhaz0) +
            sum(chweibull(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
          return(val)
        }
      }

    }

    #------------------------------------------------------------------------------------
    # General Hazards models
    #------------------------------------------------------------------------------------

    if (hstr == "GH") {
      # PGW
      if (dist == "PGW") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p0)]
          beta <- par[(4 + p0):(3 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hpgw(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chpgw(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
          return(sum(val))
        }
      }

      # EW
      if (dist == "EW") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p0)]
          beta <- par[(4 + p0):(3 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hew(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chew(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
          return(sum(val))
        }
      }

      # GenGamma
      if (dist == "GenGamma") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          alpha <- par[4:(3 + p0)]
          beta <- par[(4 + p0):(3 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hggamma(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs

          val <-  -sum(lhaz0) +
            sum(chggamma(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
          return(sum(val))
        }
      }

      # LogNormal
      if (dist == "LogNormal") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p0)]
          beta <- par[(3 + p0):(2 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hlnorm(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chlnorm(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
          return(sum(val))
        }
      }

      # LogLogistic
      if (dist == "LogLogistic") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p0)]
          beta <- par[(3 + p0):(2 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hllogis(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chllogis(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
          return(sum(val))
        }
      }

      # Gamma
      if (dist == "Gamma") {
        p0 <- dim(des_t)[2]
        p1 <- dim(des)[2]
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          alpha <- par[3:(2 + p0)]
          beta <- par[(3 + p0):(2 + p0 + p1)]

          x.alpha <- des_t %*% alpha
          x.beta <- des %*% beta
          x.alpha.obs <- x.alpha[status]
          x.beta.obs <- x.beta[status]
          exp.x.alpha <- as.vector(exp(x.alpha))
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
          exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
          exp.x.beta.obs <- as.vector(exp.x.beta[status])

          lhaz0 <-
            hgamma(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) + x.beta.obs

          val <- -sum(lhaz0) +
            sum(chgamma(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
          return(sum(val))
        }
      }
    }

    #------------------------------------------------------------------------------------
    # Optimisation step
    #------------------------------------------------------------------------------------

    if (method != "nlminb") {
      OPT <- optim(init,
                   log.lik,
                   control = control,
                   method = method)
    }
    if (method == "nlminb") {
      OPT <- nlminb(init, log.lik, control = control)
    }

    #------------------------------------------------------------------------------------
    # Output
    #------------------------------------------------------------------------------------
    OUT <- list(log_lik = log.lik, OPT = OPT)
    return(OUT)
  }



#----------------------------------------------------------------------------------------
#' Function to calculate the normal confidence intervals.
#' The parameters indicated with "index" are transformed to the real line using log().
#----------------------------------------------------------------------------------------
#' @param FUN   : minus log-likelihood function to be used to calculate the confidence intervals
#' @param MLE   : maximum likelihood estimator of the parameters of interest
#' @param level : confidence level
#' @param index : position of the positive parameters under the original parameterisation
#' @return a list containing the upper and lower conf.int limits, the transformed MLE, and std errors
#' @export
Conf_Int <- function(FUN,
                     MLE,
                     level = 0.95,
                     index = NULL) {
  sd.int <- abs(qnorm(0.5 * (1 - level)))
  tempf <- function(par) {
    par[index] = exp(par[index])
    return(FUN(par))
  }
  r.MLE <- MLE
  r.MLE[index] <- log(MLE[index])
  HESS <- hessian(tempf, x = r.MLE)
  Fisher.Info <- solve(HESS)
  Sigma <- sqrt(diag(Fisher.Info))
  U <- r.MLE + sd.int * Sigma
  L <- r.MLE - sd.int * Sigma
  C.I <- cbind(L, U, r.MLE, Sigma)
  names.row <- paste0("par", seq_along(1:length(MLE)))
  names.row[index] <- paste0("log.par", seq_along(index))
  rownames(C.I) <- names.row
  colnames(C.I) <- c("Lower", "Upper", "Transf MLE", "Std. Error")
  return(C.I)
}

#----------------------------------------------------------------------------------------
#' simGH function: Function to simulate times to event from a model with a GH structure
#' for different parametric baseline hazards.
#' Distributions: LogNormal, LogLogistic, GenGamma, Gamma, Weibull, PGW, EW.
#' See: https://github.com/FJRubio67/HazReg
#----------------------------------------------------------------------------------------
#' @param seed  : seed for simulation
#' @param n : sample size (number of individuals)
#' @param theta  :  parameters of the baseline hazard
#' @param beta_h  : regression parameters multiplying the hazard for GH model
#' @param beta_t  : regression parameters multiplying the time scale for GH model
#' @param beta  : regression parameters for AFT, PH, and AH models
#' @param des_h : Design matrix for GH model (hazard scale)
#' @param des_t : Design matrix for GH and AH models (time scale)
#' @param des : Design matrix for AFT and PH models
#' @param hstr  : hazard structure (AH, AFT, PH, GH)
#' @param baseline  : baseline hazard distribution
#' @return a vector containing the simulated times to event
#' @export
simGH <-
  function(seed,
           n,
           des = NULL,
           des_h = NULL,
           des_t = NULL,
           theta,
           beta_h = NULL,
           beta_t = NULL,
           beta = NULL,
           hstr,
           baseline) {
    if (!is.null(des))
      des <- as.matrix(des)
    if (!is.null(des_h))
      des_h <- as.matrix(des_h)
    if (!is.null(des_t))
      des_t <- as.matrix(des_t)

    # Baseline hazard
    if (baseline == "LogNormal")
      quantf <- function(p)
        qlnorm(p, theta[1], theta[2])
    if (baseline == "LogLogistic")
      quantf <- function(p)
        qllogis(p, theta[1], theta[2])
    if (baseline == "Gamma")
      quantf <- function(p)
        qgamma(p, theta[1], theta[2])
    if (baseline == "Weibull")
      quantf <- function(p)
        qweibull(p, theta[1], theta[2])
    if (baseline == "PGW")
      quantf <- function(p)
        qpgw(p, theta[1], theta[2], theta[3])
    if (baseline == "EW")
      quantf <- function(p)
        qew(p, theta[1], theta[2], theta[3])
    if (baseline == "GenGamma")
      quantf <- function(p)
        qggamma(p, theta[1], theta[2], theta[3])

    # Uniform variates used in the simulation
    set.seed(seed)
    u = runif(n)

    # GH simulation
    if (hstr == "GH") {
      # Linear predictors
      exp.xbeta_t  <- exp(des_t %*% beta_t)
      exp.dif <- exp(des_t %*% beta_t - des_h %*% beta_h)

      # Simulating the times to event
      p0 <- as.vector(1 - exp(log(1 - u) * exp.dif))
      times <- as.vector(quantf(p0) / exp.xbeta_t)
    }

    # PH simulation
    if (hstr == "PH") {
      # Linear predictors
      exp.xbeta_t  <- 1
      exp.dif <- exp(-des %*% beta)

      # Simulating the times to event
      p0 <- as.vector(1 - exp(log(1 - u) * exp.dif))
      times <- as.vector(quantf(p0) / exp.xbeta_t)
    }

    # AFT simulation
    if (hstr == "AFT") {
      # Linear predictors
      exp.xbeta_t  <- exp(des %*% beta)
      exp.dif <- 1

      # Simulating the times to event
      p0 <- as.vector(1 - exp(log(1 - u) * exp.dif))
      times <- as.vector(quantf(p0) / exp.xbeta_t)
    }

    # AH simulation
    if (hstr == "AH") {
      # Linear predictors
      exp.xbeta_t  <- exp(des_t %*% beta)
      exp.dif <- exp(des_t %*% beta)

      # Simulating the times to event
      p0 <- as.vector(1 - exp(log(1 - u) * exp.dif))
      times <- as.vector(quantf(p0) / exp.xbeta_t)
    }

    return(as.vector(times))
  }




###############################################################################################
###############################################################################################
###############################################################################################
#' Relative (Net) Survival models
###############################################################################################
###############################################################################################
###############################################################################################

########################################################################################################
#' Log likelihood and MLE for the GH excess hazards model.
#' Baseline hazards: Lognormal, Log-logistic, Gamma, PGW, EW, GG
########################################################################################################
#' @param init initial point for optimisation step
#' @param hstr hazard structure: "baseline", "AFT", "PH", "AH", or "GH"
#' @param dist distribution for the baseline hazard: "PGW", "GenGamma", "EW", "Weibull", "Gamma", "LogNormal", "LogLogistic"
#' @param method "nlminb" or optimisation method to be used in optim
#' @param control list of control parameters passed to optim (see ?optim) or nlminb (see ?nlminb).
#' Defaults: maxit = 100 (optim) or iter.max = 100 (nlminb). Supplied elements override the defaults.
#' @param times times to event
#' @param status vital status indicators
#' @param hp population hazard
#' @param des design matrix for hazard-level effects
#' @param des_t design matrix for time-level effects
#' @return It returns the output from optim or nlminb and the negative log likelihood function
#' @export
GEHMLE <-  function(init,
                    times,
                    status,
                    hp,
                    hstr = NULL,
                    dist = NULL,
                    des = NULL,
                    des_t = NULL,
                    method = "Nelder-Mead",
                    control = list()) {
  # Required variables
  times <- as.vector(times)
  status <- as.vector(as.logical(status))
  times.obs <- times[status]
  if (!is.null(des)) {
    des <- as.matrix(des)
    des.obs <- des[status,]
  }
  if (!is.null(des_t)) {
    des_t <- as.matrix(des_t)
    des_t.obs <- des_t[status,]
  }
  hp <- as.vector(hp)
  hp.obs <- as.vector(hp[status])
  lhp.obs <- log(hp.obs)

  #------------------------------------------------------------------------------------
  # baseline models
  #------------------------------------------------------------------------------------

  if (hstr == "baseline") {
    # PGW
    if (dist == "PGW") {
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])

        MAT = cbind(lhp.obs , hpgw(times.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chpgw(times, ae0, be0, ce0))
        return(val)
      }
    }

    # EW
    if (dist == "EW") {
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])

        MAT <-
          cbind(lhp.obs , hew(times.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chew(times, ae0, be0, ce0))
        return(val)
      }
    }

    # GenGamma
    if (dist == "GenGamma") {
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])

        MAT <-
          cbind(lhp.obs , hggamma(times.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chggamma(times, ae0, be0, ce0))
        return(val)
      }
    }

    # LogNormal
    if (dist == "LogNormal") {
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])

        MAT <-
          cbind(lhp.obs , hlnorm(times.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chlnorm(times, ae0, be0))
        return(val)
      }
    }

    # LogLogistic
    if (dist == "LogLogistic") {
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])

        MAT <-
          cbind(lhp.obs , hllogis(times.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chllogis(times, ae0, be0))
        return(val)
      }
    }

    # Gamma
    if (dist == "Gamma") {
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])

        MAT <-
          cbind(lhp.obs , hgamma(times.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chgamma(times, ae0, be0))
        return(val)
      }
    }

    # Weibull
    if (dist == "Weibull") {
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])

        MAT <-
          cbind(lhp.obs , hweibull(times.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) + sum(chweibull(times, ae0, be0))
        return(val)
      }
    }

  }



  #------------------------------------------------------------------------------------
  # Proportional Hazards models
  #------------------------------------------------------------------------------------

  if (hstr == "PH") {
    # PGW
    if (dist == "PGW") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <-
          cbind(lhp.obs ,
                hpgw(times.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chpgw(times, ae0, be0, ce0) * exp.x.beta)
        return(val)
      }
    }

    # EW
    if (dist == "EW") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hew(times.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chew(times, ae0, be0, ce0) * exp.x.beta)
        return(val)
      }
    }

    # GenGamma
    if (dist == "GenGamma") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hggamma(times.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chggamma(times, ae0, be0, ce0) * exp.x.beta)
        return(val)
      }
    }

    # LogNormal
    if (dist == "LogNormal") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hlnorm(times.obs, ae0, be0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-
          -sum(lhaz0) + sum(chlnorm(times, ae0, be0) * exp.x.beta)
        return(val)
      }
    }

    # LogLogistic
    if (dist == "LogLogistic") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hllogis(times.obs, ae0, be0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-
          -sum(lhaz0) + sum(chllogis(times, ae0, be0) * exp.x.beta)
        return(val)
      }
    }

    # Gamma
    if (dist == "Gamma") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hgamma(times.obs, ae0, be0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chgamma(times, ae0, be0) * exp.x.beta)
        return(val)
      }
    }

    # Weibull
    if (dist == "Weibull") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))

        MAT <-
          cbind(lhp.obs ,
                hweibull(times.obs, ae0, be0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chweibull(times, ae0, be0) * exp.x.beta)
        return(val)
      }
    }
  }


  #------------------------------------------------------------------------------------
  # Accelerated Failure Time models
  #------------------------------------------------------------------------------------

  if (hstr == "AFT") {
    # PGW
    if (dist == "PGW") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hpgw(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chpgw(times * exp.x.beta, ae0, be0, ce0))
        return(val)
      }
    }

    # EW
    if (dist == "EW") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hew(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chew(times * exp.x.beta, ae0, be0, ce0))
        return(val)
      }
    }

    # GenGamma
    if (dist == "GenGamma") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        beta <- par[4:(3 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(
          lhp.obs ,
          hggamma(times.obs * exp.x.beta.obs, ae0, be0, ce0, log = TRUE) +
            x.beta.obs
        )
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chggamma(times * exp.x.beta, ae0, be0, ce0))
        return(val)
      }
    }

    # LogNormal
    if (dist == "LogNormal") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hlnorm(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chlnorm(times * exp.x.beta, ae0, be0))
        return(val)
      }
    }

    # LogLogistic
    if (dist == "LogLogistic") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hllogis(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chllogis(times * exp.x.beta, ae0, be0))
        return(val)
      }
    }

    # Gamma
    if (dist == "Gamma") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hgamma(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chgamma(times * exp.x.beta, ae0, be0))
        return(val)
      }
    }

    # Weibull
    if (dist == "Weibull") {
      p <- ncol(des)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        beta <- par[3:(2 + p)]

        x.beta <- des %*% beta
        x.beta.obs <- x.beta[status]
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.obs <- exp.x.beta[status]

        MAT <- cbind(lhp.obs ,
                     hweibull(times.obs * exp.x.beta.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chweibull(times * exp.x.beta, ae0, be0))
        return(val)
      }
    }

  }

  #------------------------------------------------------------------------------------
  # Accelerated Hazards models
  #------------------------------------------------------------------------------------

  if (hstr == "AH") {
    # PGW
    if (dist == "PGW") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hpgw(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chpgw(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
        return(val)
      }
    }

    # EW
    if (dist == "EW") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hew(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chew(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
        return(val)
      }
    }

    # GenGamma
    if (dist == "GenGamma") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hggamma(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chggamma(times * exp.x.alpha, ae0, be0, ce0) / exp.x.alpha)
        return(val)
      }
    }

    # LogNormal
    if (dist == "LogNormal") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hlnorm(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chlnorm(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
        return(val)
      }
    }

    # LogLogistic
    if (dist == "LogLogistic") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hllogis(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chllogis(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
        return(val)
      }
    }

    # Gamma
    if (dist == "Gamma") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hgamma(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chgamma(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
        return(val)
      }
    }

    # Weibull
    if (dist == "Weibull") {
      p <- ncol(des_t)
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p)]

        exp.x.alpha <- as.vector(exp(des_t %*% alpha))
        exp.x.alpha.obs <- exp.x.alpha[status]

        MAT <- cbind(lhp.obs ,
                     hweibull(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE))
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chweibull(times * exp.x.alpha, ae0, be0) / exp.x.alpha)
        return(val)
      }
    }

  }

  #------------------------------------------------------------------------------------
  # General Hazards models
  #------------------------------------------------------------------------------------

  if (hstr == "GH") {
    # PGW
    if (dist == "PGW") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p0)]
        beta <- par[(4 + p0):(3 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(
          lhp.obs ,
          hpgw(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs
        )
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chpgw(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
        return(sum(val))
      }
    }

    # EW
    if (dist == "EW") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p0)]
        beta <- par[(4 + p0):(3 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(lhp.obs ,
                     hew(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) + x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chew(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
        return(sum(val))
      }
    }

    # GenGamma
    if (dist == "GenGamma") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        ce0 <- exp(par[3])
        alpha <- par[4:(3 + p0)]
        beta <- par[(4 + p0):(3 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(
          lhp.obs ,
          hggamma(times.obs * exp.x.alpha.obs, ae0, be0, ce0, log = TRUE) +
            x.beta.obs
        )
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <-  -sum(lhaz0) +
          sum(chggamma(times * exp.x.alpha, ae0, be0, ce0) * exp.x.beta.dif)
        return(sum(val))
      }
    }

    # LogNormal
    if (dist == "LogNormal") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p0)]
        beta <- par[(3 + p0):(2 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(lhp.obs ,
                     hlnorm(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chlnorm(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
        return(sum(val))
      }
    }

    # LogLogistic
    if (dist == "LogLogistic") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- par[1]
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p0)]
        beta <- par[(3 + p0):(2 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(lhp.obs ,
                     hllogis(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chllogis(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
        return(sum(val))
      }
    }

    # Gamma
    if (dist == "Gamma") {
      p0 <- dim(des_t)[2]
      p1 <- dim(des)[2]
      log.lik <- function(par) {
        ae0 <- exp(par[1])
        be0 <- exp(par[2])
        alpha <- par[3:(2 + p0)]
        beta <- par[(3 + p0):(2 + p0 + p1)]

        x.alpha <- des_t %*% alpha
        x.beta <- des %*% beta
        x.alpha.obs <- x.alpha[status]
        x.beta.obs <- x.beta[status]
        exp.x.alpha <- as.vector(exp(x.alpha))
        exp.x.beta <- as.vector(exp(x.beta))
        exp.x.beta.dif <-  as.vector(exp(x.beta - x.alpha))
        exp.x.alpha.obs <- as.vector(exp.x.alpha[status])
        exp.x.beta.obs <- as.vector(exp.x.beta[status])

        MAT <- cbind(lhp.obs ,
                     hgamma(times.obs * exp.x.alpha.obs, ae0, be0, log = TRUE) +
                       x.beta.obs)
        lhaz0 <- apply(MAT, 1, logSumExp)

        val <- -sum(lhaz0) +
          sum(chgamma(times * exp.x.alpha, ae0, be0) * exp.x.beta.dif)
        return(sum(val))
      }
    }
  }

  #------------------------------------------------------------------------------------
  # Optimisation step
  #------------------------------------------------------------------------------------

  if (method != "nlminb") {
    OPT <- optim(init,
                 log.lik,
                 control = control,
                 method = method)
  }
  if (method == "nlminb") {
    OPT <- nlminb(init, log.lik, control = control)
  }

  #------------------------------------------------------------------------------------
  # Output
  #------------------------------------------------------------------------------------
  OUT <- list(log_lik = log.lik, OPT = OPT)
  return(OUT)

}


################################################################################
################################################################################
################################################################################
# Bivariate (copula-based) hazard regression models
################################################################################
################################################################################
################################################################################

# All copula quantities (C, dC/du, dC/dv and the density c) are obtained from the
# analytic implementations in the R package 'copula' (pCopula, cCopula, dCopula).
# No numerical differentiation is used. Rotations are built from the base copula
# using exact identities (copula::cCopula() on rotCopula objects returns a
# Rosenblatt transform, which equals 1 - dC/du for some rotations, so it is not
# used for rotated copulas).

#===============================================================================
# Internal helpers: baseline distributions
#===============================================================================

# Number of baseline parameters
.hr_npar_dist <- function(dist) {
  switch(dist,
         PGW = 3, EW = 3, GenGamma = 3,
         Weibull = 2, Gamma = 2, LogNormal = 2, LogLogistic = 2,
         stop("dist must be one of 'PGW', 'EW', 'GenGamma', 'Weibull', 'Gamma', 'LogNormal', 'LogLogistic'"))
}

# Names of the baseline parameters (original parameterisation)
.hr_names_dist <- function(dist) {
  switch(dist,
         PGW = , EW = , GenGamma = c("sigma", "nu", "gamma"),
         Weibull = c("sigma", "nu"),
         Gamma = c("shape", "scale"),
         LogNormal = , LogLogistic = c("mu", "sigma"))
}

# Baseline parameters: real line -> original parameterisation
.hr_orig_dist <- function(dist, pb) {
  if (dist %in% c("LogNormal", "LogLogistic")) c(pb[1], exp(pb[2])) else exp(pb)
}

# Baseline log-hazard, cumulative hazard and quantile functions
# (pb is on the real line, as in GHMLE)
.hr_base <- function(dist, pb) {
  q <- .hr_orig_dist(dist, pb)
  switch(dist,
         PGW = list(lh = function(t) hpgw(t, q[1], q[2], q[3], log = TRUE),
                    H  = function(t) chpgw(t, q[1], q[2], q[3]),
                    Q  = function(p) qpgw(p, q[1], q[2], q[3])),
         EW = list(lh = function(t) hew(t, q[1], q[2], q[3], log = TRUE),
                   H  = function(t) chew(t, q[1], q[2], q[3]),
                   Q  = function(p) qew(p, q[1], q[2], q[3])),
         GenGamma = list(lh = function(t) hggamma(t, q[1], q[2], q[3], log = TRUE),
                         H  = function(t) chggamma(t, q[1], q[2], q[3]),
                         Q  = function(p) qggamma(p, q[1], q[2], q[3])),
         Weibull = list(lh = function(t) hweibull(t, q[1], q[2], log = TRUE),
                        H  = function(t) chweibull(t, q[1], q[2]),
                        Q  = function(p) qweibull(p, scale = q[1], shape = q[2])),
         Gamma = list(lh = function(t) hgamma(t, q[1], q[2], log = TRUE),
                      H  = function(t) chgamma(t, q[1], q[2]),
                      Q  = function(p) qgamma(p, shape = q[1], scale = q[2])),
         LogNormal = list(lh = function(t) hlnorm(t, q[1], q[2], log = TRUE),
                          H  = function(t) chlnorm(t, q[1], q[2]),
                          Q  = function(p) qlnorm(p, q[1], q[2])),
         LogLogistic = list(lh = function(t) hllogis(t, q[1], q[2], log = TRUE),
                            H  = function(t) chllogis(t, q[1], q[2]),
                            Q  = function(p) qllogis(p, q[1], q[2])))
}

#===============================================================================
# Internal helpers: marginal hazard structures
#===============================================================================

# Which design matrices each hazard structure uses (GHMLE conventions):
#   baseline: none; PH: des; AFT: des; AH: des_t; GH: des_t (alpha) and des (beta)
.hr_uses <- function(hstr) {
  switch(hstr,
         baseline = c(t = FALSE, h = FALSE),
         PH  = c(t = FALSE, h = TRUE),
         AFT = c(t = FALSE, h = TRUE),
         AH  = c(t = TRUE,  h = FALSE),
         GH  = c(t = TRUE,  h = TRUE),
         stop("hstr must be one of 'baseline', 'PH', 'AFT', 'AH', 'GH'"))
}

# Check inputs for one margin and return the parameter layout
.hr_margin_setup <- function(hstr, dist, des, des_t, n, j) {
  if (hstr == "GH" && dist == "Weibull")
    stop(sprintf("Margin %d: the GH structure is not available with a Weibull baseline (not identifiable)", j))
  use <- .hr_uses(hstr)
  if (use["t"] && is.null(des_t))
    stop(sprintf("Margin %d: hstr = '%s' requires des_t%d", j, hstr, j))
  if (use["h"] && is.null(des))
    stop(sprintf("Margin %d: hstr = '%s' requires des%d", j, hstr, j))
  if (!is.null(des_t)) des_t <- as.matrix(des_t)
  if (!is.null(des))   des   <- as.matrix(des)
  if (use["t"] && nrow(des_t) != n) stop(sprintf("des_t%d must have %d rows", j, n))
  if (use["h"] && nrow(des)   != n) stop(sprintf("des%d must have %d rows", j, n))
  nb <- .hr_npar_dist(dist)
  pa <- if (use["t"]) ncol(des_t) else 0
  pb <- if (use["h"]) ncol(des) else 0
  nm.a <- if (pa > 0) paste0("alpha.", if (is.null(colnames(des_t))) seq_len(pa) else colnames(des_t)) else NULL
  nm.b <- if (pb > 0) paste0("beta.",  if (is.null(colnames(des)))   seq_len(pb) else colnames(des))   else NULL
  list(hstr = hstr, dist = dist,
       des = if (use["h"]) des else NULL,
       des_t = if (use["t"]) des_t else NULL,
       nb = nb, pa = pa, pb = pb, npar = nb + pa + pb,
       names = c(.hr_names_dist(dist), nm.a, nm.b))
}

# Split the parameters of one margin: baseline, alpha (des_t), beta (des)
.hr_split <- function(par, M) {
  list(base  = par[seq_len(M$nb)],
       alpha = if (M$pa > 0) par[M$nb + seq_len(M$pa)] else NULL,
       beta  = if (M$pb > 0) par[M$nb + M$pa + seq_len(M$pb)] else NULL)
}

# Log-hazard and cumulative hazard of one margin at times t
.hr_margin_lh <- function(par, t, M) {
  P <- .hr_split(par, M)
  B <- .hr_base(M$dist, P$base)
  xa <- if (M$pa > 0) as.vector(M$des_t %*% P$alpha) else 0
  xb <- if (M$pb > 0) as.vector(M$des %*% P$beta) else 0
  switch(M$hstr,
         baseline = list(lh = B$lh(t), H = B$H(t)),
         PH  = list(lh = B$lh(t) + xb, H = B$H(t) * exp(xb)),
         AFT = list(lh = B$lh(t * exp(xb)) + xb, H = B$H(t * exp(xb))),
         AH  = list(lh = B$lh(t * exp(xa)), H = B$H(t * exp(xa)) * exp(-xa)),
         GH  = list(lh = B$lh(t * exp(xa)) + xb, H = B$H(t * exp(xa)) * exp(xb - xa)))
}

# Inverse of the marginal survival function: solves S(t) = s
.hr_margin_qsurv <- function(par, s, M) {
  P <- .hr_split(par, M)
  B <- .hr_base(M$dist, P$base)
  xa <- if (M$pa > 0) as.vector(M$des_t %*% P$alpha) else 0
  xb <- if (M$pb > 0) as.vector(M$des %*% P$beta) else 0
  ls <- log(s)
  switch(M$hstr,
         baseline = B$Q(-expm1(ls)),
         PH  = B$Q(-expm1(ls * exp(-xb))),
         AFT = B$Q(-expm1(ls)) / exp(xb),
         AH  = B$Q(-expm1(ls * exp(xa))) / exp(xa),
         GH  = B$Q(-expm1(ls * exp(xa - xb))) / exp(xa))
}

#===============================================================================
# Internal helpers: copulas (via the 'copula' package)
#===============================================================================

.cop_codes <- c("N", "T", "F", "AMH",
                "C0", "C90", "C180", "C270",
                "G0", "G90", "G180", "G270",
                "J0", "J90", "J180", "J270")

.cop_parse <- function(copula) {
  if (length(copula) != 1 || !(copula %in% .cop_codes))
    stop("copula must be one of: ", paste(.cop_codes, collapse = ", "))
  if (copula %in% c("N", "T", "F", "AMH")) return(list(fam = copula, rot = 0))
  list(fam = substr(copula, 1, 1), rot = as.numeric(substring(copula, 2)))
}

# Link function (original -> real line) and its inverse
.cop_link <- function(fam, theta) {
  switch(fam, N = , T = , AMH = atanh(theta), C = log(theta),
         G = , J = log(theta - 1), F = theta)
}
.cop_linkinv <- function(fam, eta) {
  th <- switch(fam,
               N = , T = , AMH = tanh(eta),
               C = exp(eta),
               G = , J = 1 + exp(eta),
               F = eta)
  # keep away from the boundary / independence values where the
  # 'copula' constructors fail
  if (fam %in% c("N", "T")) th <- pmin(pmax(th, -1 + 1e-10), 1 - 1e-10)
  if (fam == "AMH") th <- pmin(pmax(th, -1), 1 - 1e-10)
  if (fam == "C") th <- pmin(pmax(th, 1e-10), 1e10)
  if (fam %in% c("G", "J")) th <- pmin(th, 1e10)
  if (fam == "F") th <- ifelse(abs(th) < 1e-8, 1e-8, th)
  th
}

# Base (unrotated) copula object from the 'copula' package
.cop_base <- function(fam, theta, df) {
  switch(fam,
         N   = copula::normalCopula(theta),
         T   = copula::tCopula(theta, df = df, df.fixed = TRUE),
         F   = copula::frankCopula(theta),
         AMH = copula::amhCopula(theta),
         C   = copula::claytonCopula(theta),
         G   = copula::gumbelCopula(theta),
         J   = copula::joeCopula(theta))
}

# Copula object including rotation (used for simulation only)
.cop_object <- function(fam, rot, theta, df) {
  cop <- .cop_base(fam, theta, df)
  if (rot == 0) return(cop)
  flip <- switch(as.character(rot),
                 "90" = c(TRUE, FALSE), "180" = c(TRUE, TRUE), "270" = c(FALSE, TRUE))
  copula::rotCopula(cop, flip = flip)
}

# Kendall's tau (analytic, from the 'copula' package)
.cop_tau <- function(fam, rot, theta, df) {
  sgn <- if (rot %in% c(90, 270)) -1 else 1
  sapply(theta, function(th) sgn * copula::tau(.cop_base(fam, th, df)))
}

# Log of the copula likelihood terms for a scalar parameter theta.
#   d1, d2 : event indicators;  u, v : marginal survival probabilities
#   both observed  -> log c(u, v)
#   only 1st obs.  -> log dC/du(u, v)
#   only 2nd obs.  -> log dC/dv(u, v)
#   both censored  -> log C(u, v)
# Rotations (counter-clockwise, as in GJRM; C_ab = dC/da):
#   C90(u,v)  = v - C(1-u, v);           C270(u,v) = u - C(u, 1-v)
#   C180(u,v) = u + v - 1 + C(1-u, 1-v)
# All base families are exchangeable, so dC/dv(a,b) = dC/du(b,a).
.cop_terms <- function(u, v, d1, d2, fam, rot, theta, df) {
  cop <- .cop_base(fam, theta, df)
  fu <- rot %in% c(90, 180)   # first argument flipped
  fv <- rot %in% c(180, 270)  # second argument flipped
  a <- if (fu) 1 - u else u
  b <- if (fv) 1 - v else v
  tiny <- .Machine$double.xmin
  l1m <- function(x) log1p(-pmin(x, 1 - 1e-16))      # log(1 - x)
  out <- numeric(length(u))

  i11 <- which(d1 & d2)
  if (length(i11))
    out[i11] <- copula::dCopula(cbind(a[i11], b[i11]), cop, log = TRUE)

  i10 <- which(d1 & !d2)   # dC_rot/du
  if (length(i10)) {
    if (fv) {
      cu <- copula::cCopula(cbind(a[i10], b[i10]), copula = cop, indices = 2, drop = TRUE)
      out[i10] <- l1m(cu)
    } else {
      out[i10] <- copula::cCopula(cbind(a[i10], b[i10]), copula = cop, indices = 2,
                                  log = TRUE, drop = TRUE)
    }
  }

  i01 <- which(!d1 & d2)   # dC_rot/dv
  if (length(i01)) {
    if (fu) {
      cv <- copula::cCopula(cbind(b[i01], a[i01]), copula = cop, indices = 2, drop = TRUE)
      out[i01] <- l1m(cv)
    } else {
      out[i01] <- copula::cCopula(cbind(b[i01], a[i01]), copula = cop, indices = 2,
                                  log = TRUE, drop = TRUE)
    }
  }

  i00 <- which(!d1 & !d2)
  if (length(i00)) {
    Cb <- copula::pCopula(cbind(a[i00], b[i00]), cop)
    Cr <- switch(as.character(rot),
                 "0"   = Cb,
                 "90"  = v[i00] - Cb,
                 "270" = u[i00] - Cb,
                 "180" = u[i00] + v[i00] - 1 + Cb)
    out[i00] <- log(pmax(Cr, tiny))
  }
  out
}

# Same as .cop_terms but with one parameter per observation
# (evaluated once per distinct value of theta)
.cop_terms_vec <- function(u, v, d1, d2, fam, rot, theta, df) {
  if (length(theta) == 1) return(.cop_terms(u, v, d1, d2, fam, rot, theta, df))
  ut <- unique(theta)
  if (length(ut) == 1) return(.cop_terms(u, v, d1, d2, fam, rot, ut, df))
  g <- match(theta, ut)
  out <- numeric(length(u))
  for (k in seq_along(ut)) {
    id <- which(g == k)
    out[id] <- .cop_terms(u[id], v[id], d1[id], d2[id], fam, rot, ut[k], df)
  }
  out
}


#----------------------------------------------------------------------------------------
#' MGHMLE function: Bivariate copula-based hazard regression models with parametric
#' baseline hazards (GH, AFT, PH, AH or baseline marginal structures)
#----------------------------------------------------------------------------------------
#' The joint survival function is S(t1, t2) = C(S1(t1), S2(t2); theta), where C is a
#' copula and S1, S2 are the marginal survival functions (overall survival framework).
#' Copula functions, conditional copulas and densities are evaluated with the analytic
#' implementations of the R package 'copula'.
#'
#' @param init    : initial point for optimisation step, on the real line:
#'                  (margin 1: baseline parameters, alpha1, beta1,
#'                   margin 2: baseline parameters, alpha2, beta2,
#'                   copula: eta0, gamma).
#'                  Baseline parameters use the same parameterisation as in GHMLE
#'                  (log(scale), log(shape1), log(shape2)) or (mu, log(scale)).
#'                  alpha (des_t) is only included for AH and GH; beta (des) only for
#'                  PH, AFT and GH. If des_cop = NULL, the copula block is a single
#'                  value link(theta); otherwise it is (intercept, gamma), with
#'                  theta_i = link^{-1}(intercept + des_cop[i, ] %*% gamma).
#'                  Links: atanh (N, T, AMH), log (Clayton), log(theta - 1) (Gumbel, Joe),
#'                  identity (Frank).
#' @param times   : n x 2 matrix of times to event (or censoring)
#' @param status  : n x 2 matrix of vital status indicators (TRUE or 1 = observed,
#'                  FALSE or 0 = censored)
#' @param hstr    : length-2 character vector with the hazard structure of each margin:
#'                  "baseline", "AFT", "PH", "AH", "GH" (GH is not available with Weibull)
#' @param dist    : length-2 character vector with the baseline distribution of each margin:
#'                  "PGW", "GenGamma", "EW", "Weibull", "Gamma", "LogNormal", "LogLogistic"
#' @param copula  : copula family:
#'                  Gaussian ("N"), Student-t with fixed df ("T"), Frank ("F"),
#'                  Ali-Mikhail-Haq ("AMH"), Clayton ("C0", "C90", "C180", "C270"),
#'                  Gumbel ("G0", "G90", "G180", "G270"), Joe ("J0", "J90", "J180", "J270").
#'                  The number gives the counter-clockwise rotation (as in GJRM).
#' @param des1,des_t1 : design matrices for margin 1 (hazard-level and time-level effects).
#'                  PH and AFT use des1; AH uses des_t1; GH uses both (as in GHMLE).
#'                  Unused matrices can be NULL.
#' @param des2,des_t2 : design matrices for margin 2 (as above)
#' @param des_cop : design matrix for the copula parameter (without intercept column;
#'                  an intercept is always included). NULL gives a scalar copula parameter.
#' @param cop_df  : degrees of freedom of the Student-t copula (fixed positive integer;
#'                  required if copula = "T")
#' @param method  : "nlminb" (default) or optimisation method to be used in optim (see ?optim)
#' @param control : list of control parameters passed to nlminb (see ?nlminb) or optim (see ?optim)
#' @return A list with the negative log-likelihood function (log_lik), the output of
#'         nlminb or optim (OPT), the MLE in the original parameterisation (MLE), the
#'         copula parameter and Kendall's tau (theta, tau; vectors of length n if
#'         des_cop is not NULL), and a description of the model (model).
#' @export
MGHMLE <-
  function(init,
           times,
           status,
           hstr,
           dist,
           copula,
           des1 = NULL,
           des_t1 = NULL,
           des2 = NULL,
           des_t2 = NULL,
           des_cop = NULL,
           cop_df = NULL,
           method = "nlminb",
           control = list()) {
    #------------------------------------------------------------------------------------
    # Checks and required variables
    #------------------------------------------------------------------------------------
    times <- as.matrix(times)
    status <- as.matrix(status)
    if (ncol(times) != 2 || ncol(status) != 2)
      stop("times and status must be matrices with 2 columns")
    if (nrow(times) != nrow(status))
      stop("times and status must have the same number of rows")
    if (length(hstr) != 2 || length(dist) != 2)
      stop("hstr and dist must be character vectors of length 2")
    n <- nrow(times)
    t1 <- as.vector(times[, 1]); t2 <- as.vector(times[, 2])
    d1 <- as.vector(as.logical(status[, 1])); d2 <- as.vector(as.logical(status[, 2]))

    M1 <- .hr_margin_setup(hstr[1], dist[1], des1, des_t1, n, 1)
    M2 <- .hr_margin_setup(hstr[2], dist[2], des2, des_t2, n, 2)

    cp <- .cop_parse(copula)
    if (cp$fam == "T") {
      if (is.null(cop_df)) stop("cop_df must be provided for the Student-t copula")
      if (cop_df != round(cop_df) || cop_df < 1)
        stop("cop_df must be a positive integer (copula::pCopula() only supports integer df for the t copula)")
    } else cop_df <- NULL
    if (!is.null(des_cop)) {
      des_cop <- as.matrix(des_cop)
      if (nrow(des_cop) != n) stop(sprintf("des_cop must have %d rows", n))
    }
    pc <- 1 + if (is.null(des_cop)) 0 else ncol(des_cop)

    ind1 <- seq_len(M1$npar)
    ind2 <- M1$npar + seq_len(M2$npar)
    indc <- M1$npar + M2$npar + seq_len(pc)
    npar <- M1$npar + M2$npar + pc
    if (length(init) != npar)
      stop(sprintf("init must have length %d: margin 1 (%d), margin 2 (%d), copula (%d)",
                   npar, M1$npar, M2$npar, pc))

    #------------------------------------------------------------------------------------
    # Copula parameter (on the original scale)
    #------------------------------------------------------------------------------------
    cop_theta <- function(par) {
      eta <- if (is.null(des_cop)) par[indc]
      else par[indc[1]] + as.vector(des_cop %*% par[indc[-1]])
      .cop_linkinv(cp$fam, eta)
    }

    #------------------------------------------------------------------------------------
    # Negative log-likelihood
    #------------------------------------------------------------------------------------
    # survival probabilities passed to the copula are kept in [eps, 1 - eps]
    # (the 'copula' routines return NaN for some families below ~1e-20)
    eps <- 1e-15
    log.lik <- function(par) {
      m1 <- .hr_margin_lh(par[ind1], t1, M1)
      m2 <- .hr_margin_lh(par[ind2], t2, M2)
      u <- pmin(pmax(exp(-m1$H), eps), 1 - eps)
      v <- pmin(pmax(exp(-m2$H), eps), 1 - eps)
      th <- cop_theta(par)

      lcop <- .cop_terms_vec(u, v, d1, d2, cp$fam, cp$rot, th, cop_df)
      # marginal densities log f = log h - H for the observed components
      lmarg <- d1 * (m1$lh - m1$H) + d2 * (m2$lh - m2$H)

      val <- -sum(lcop + lmarg)
      if (!is.finite(val)) val <- 1e10
      return(val)
    }

    #------------------------------------------------------------------------------------
    # Optimisation step
    #------------------------------------------------------------------------------------
    if (method != "nlminb") {
      OPT <- optim(init, log.lik, control = control, method = method)
    }
    if (method == "nlminb") {
      OPT <- nlminb(init, log.lik, control = control)
    }

    #------------------------------------------------------------------------------------
    # Output: MLE in the original parameterisation
    #------------------------------------------------------------------------------------
    par <- OPT$par
    orig_margin <- function(p, M) {
      P <- .hr_split(p, M)
      c(.hr_orig_dist(M$dist, P$base), P$alpha, P$beta)
    }
    th.hat <- cop_theta(par)
    if (is.null(des_cop)) {
      cop.est <- th.hat
      cop.names <- "theta"
    } else {
      cop.est <- par[indc]
      cop.names <- paste0("cop.", c("(Intercept)",
                                    if (is.null(colnames(des_cop))) seq_len(ncol(des_cop))
                                    else colnames(des_cop)))
    }
    MLE <- c(orig_margin(par[ind1], M1), orig_margin(par[ind2], M2), cop.est)
    names(MLE) <- c(paste0("m1.", M1$names), paste0("m2.", M2$names), cop.names)

    ut <- unique(th.hat)
    tau.u <- .cop_tau(cp$fam, cp$rot, ut, cop_df)
    tau.hat <- tau.u[match(th.hat, ut)]

    OUT <- list(log_lik = log.lik,
                OPT = OPT,
                MLE = MLE,
                theta = th.hat,
                tau = tau.hat,
                model = list(hstr = hstr, dist = dist, copula = copula, cop_df = cop_df,
                             index = list(margin1 = ind1, margin2 = ind2, copula = indc)))
    return(OUT)
  }


#----------------------------------------------------------------------------------------
#' simMGH function: simulate bivariate times to event from a copula-based model with
#' GH, AFT, PH, AH or baseline marginal structures (the model fitted by MGHMLE)
#----------------------------------------------------------------------------------------
#' @param seed    : seed for simulation
#' @param n       : sample size
#' @param par     : parameter vector on the real line, with the same layout as init in MGHMLE
#' @param hstr, dist, copula, des1, des_t1, des2, des_t2, des_cop, cop_df : as in MGHMLE
#' @return an n x 2 matrix with the simulated times to event
#' @export
simMGH <-
  function(seed,
           n,
           par,
           hstr,
           dist,
           copula,
           des1 = NULL,
           des_t1 = NULL,
           des2 = NULL,
           des_t2 = NULL,
           des_cop = NULL,
           cop_df = NULL) {
    M1 <- .hr_margin_setup(hstr[1], dist[1], des1, des_t1, n, 1)
    M2 <- .hr_margin_setup(hstr[2], dist[2], des2, des_t2, n, 2)
    cp <- .cop_parse(copula)
    if (cp$fam == "T" && is.null(cop_df)) stop("cop_df must be provided for the Student-t copula")
    if (!is.null(des_cop)) des_cop <- as.matrix(des_cop)
    pc <- 1 + if (is.null(des_cop)) 0 else ncol(des_cop)
    ind1 <- seq_len(M1$npar)
    ind2 <- M1$npar + seq_len(M2$npar)
    indc <- M1$npar + M2$npar + seq_len(pc)
    if (length(par) != M1$npar + M2$npar + pc)
      stop(sprintf("par must have length %d", M1$npar + M2$npar + pc))

    eta <- if (is.null(des_cop)) rep(par[indc], n)
    else par[indc[1]] + as.vector(des_cop %*% par[indc[-1]])
    th <- .cop_linkinv(cp$fam, eta)

    # (U, V) ~ C : marginal survival probabilities
    set.seed(seed)
    UV <- matrix(NA_real_, n, 2)
    ut <- unique(th)
    g <- match(th, ut)
    for (k in seq_along(ut)) {
      id <- which(g == k)
      UV[id, ] <- copula::rCopula(length(id), .cop_object(cp$fam, cp$rot, ut[k], cop_df))
    }

    times <- cbind(.hr_margin_qsurv(par[ind1], UV[, 1], M1),
                   .hr_margin_qsurv(par[ind2], UV[, 2], M2))
    colnames(times) <- c("time1", "time2")
    return(times)
  }

