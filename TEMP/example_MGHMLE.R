################################################################################
# Example: bivariate GH/PH model with a rotated Gumbel copula (MGHMLE / simMGH)
################################################################################
library(HazReg)   # with MGHMLE.R added to R/ and 'copula' in Imports
library(copula)

set.seed(10)
n <- 3000
X1  <- cbind(age = rnorm(n), sex = rbinom(n, 1, 0.5))  # margin 1, hazard level (beta1)
Xt1 <- cbind(age = X1[, 1])                             # margin 1, time level (alpha1)
X2  <- cbind(trt = rbinom(n, 1, 0.5))                   # margin 2, hazard level (beta2)

# True values on the real line, same layout as init:
# margin 1 (GH-PGW): log(sigma), log(nu), log(gamma), alpha1, beta1
# margin 2 (PH-LogNormal): mu, log(sigma), beta2
# copula (G90): log(theta - 1)
true <- c(log(2), log(0.8), log(3), 0.3, -0.4, 0.5,
          1.5, log(0.8), 0.6,
          log(1.8 - 1))

# Simulate event times and add independent censoring
tm <- simMGH(seed = 1, n = n, par = true,
             hstr = c("GH", "PH"), dist = c("PGW", "LogNormal"), copula = "G90",
             des1 = X1, des_t1 = Xt1, des2 = X2)
cens <- matrix(rexp(2 * n, 0.05), n)
times  <- pmin(tm, cens)
status <- (tm <= cens) * 1

# Fit
fit <- MGHMLE(init = true + rnorm(length(true), 0, 0.15),
              times = times, status = status,
              hstr = c("GH", "PH"), dist = c("PGW", "LogNormal"), copula = "G90",
              des1 = X1, des_t1 = Xt1, des2 = X2,
              method = "nlminb", control = list(iter.max = 500, eval.max = 1000))

fit$OPT$par       # estimates on the real line
fit$MLE           # estimates in the original parameterisation
unique(fit$tau)   # Kendall's tau

# Wald intervals on the real-line scale
Conf_Int(FUN = fit$log_lik, MLE = fit$OPT$par, level = 0.95)

# Copula parameter depending on a covariate (theta_i = tanh(eta0 + sex * gamma))
# fitN <- MGHMLE(init = c(..., atanh(0.3), 0), times, status, hstr, dist, copula = "N",
#                des1 = ..., des_cop = cbind(sex = X1[, 2]))
