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
