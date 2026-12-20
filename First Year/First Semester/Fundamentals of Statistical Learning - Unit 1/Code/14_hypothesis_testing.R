# Lab Session 14 - Hypothesis Testing -------------------------------------

install.packages("manipulate")
require(manipulate)
library(MASS)
library(viridis)

# Two-Sided Hypothesis Testing --------------------------------------------

# Suppose you want to evaluate two prediction algorithms, A1 and A2, that are
# trained on different datasets of size n1 and n2, respectively.
# If E1 denotes the number of errors made by A1 while E2 denotes the number of
# errors made by A2, then E1 ~ Bin(n1, p1) and E2 ~ Bin(n2, p2), with the two
# variables being independent.
# Let delta = p1 - p2 and consider testing H0: delta = 0 against H1: delta ≠ 0.

# Set up a simulation to perform a hypothesis test.
set.seed(1353) # For reproducibility.
n1 <- 1000
n2 <- 1000
p1 <- 0.6
p2 <- p1 # Assume the null hypothesis is true.
M <- 100000
e1 <- rbinom(M, size = n1, prob = p1)
e2 <- rbinom(M, size = n2, prob = p2)

# Perform maximum likelihood estimation to estimate the success probabilities of
# the two algorithms.
p1_hat <- e1 / n1
p2_hat <- e2 / n2
delta_hat <- p1_hat - p2_hat # Non-parametric estimate for delta.
se_hat <- sqrt((p1_hat * (1 - p1_hat) / n1) + (p2_hat * (1 - p2_hat) / n2)) # Estimated standard error.

# Compute the observed test statistic and the corresponding p-value.
w_obs <- delta_hat / se_hat # Remember that, under the null hypothesis, delta = 0.
pval <- 2 * pnorm(-abs(w_obs))

# Plot the p-value distribution under the null hypothesis.
hist(pval, prob = T, breaks = 10, border = "white", col = gray(.75),
     xlab = "Simulated p-values", sub = "(Under the Null Hypothesis)", main = "",
     ylim = c(0,1.2))
abline(h = 1, lwd = 4, lty = 2, col = "red")

# Repeat the simulation under an alternative hypothesis.
set.seed(1353) # For reproducibility.
n1 <- 1000
n2 <- 1000
p1 <- 0.40
p2 <- 0.45
M <- 100000
e1 <- rbinom(M, size = n1, prob = p1)
e2 <- rbinom(M, size = n2, prob = p2)

# Perform maximum likelihood estimation to estimate the success probabilities of
# the two algorithms.
p1_hat <- e1 / n1
p2_hat <- e2 / n2
delta_hat <- p1_hat - p2_hat # Non-parametric estimate for delta.
se_hat <- sqrt((p1_hat * (1 - p1_hat) / n1) + (p2_hat * (1 - p2_hat) / n2)) # Estimated standard error.

# Compute the observed test statistic and the corresponding p-value.
w_obs <- delta_hat / se_hat # Remember that, under the null hypothesis, delta = 0.
pval <- 2 * pnorm(-abs(w_obs))

# Plot the p-value distribution under the alternative hypothesis.
hist(pval, prob = T, breaks = 10, border = "white", col = gray(.75),
     xlab = "Simulated p-values", sub = "(Under the Alternative Hypothesis)", main = "",
     ylim = c(0,1.2))

# Hypothesis Testing on a Beta Population ---------------------------------

# Given a random variable X ~ Beta(a, b), let mu = h(a, b) = a / (a + b) and
# consider testing H0: mu = 0.5 against H1: mu ≠ 0.5.

# Set up a simulation to perform a hypothesis test.
set.seed(124) # For reproducibility.
mu0 <- 0.5 # Value of the population mean assumed by the null hypothesis.
n <- 10
a_true <- 2
b_true <- 10
mu_true <- a_true / (a_true + b_true) # True value of the population mean.
mu_true

# Plot the population model.
curve(dbeta(x, a_true, b_true), 0, 1, col = "orchid", lwd = 4,
      ylab = "Density", xlab = "", main = "Population Model")

# Get a random sample from the population model and use it to perform maximum
# likelihood estimation numerically.
dat <- rbeta(n, shape1 = a_true, shape2 = b_true)
beta_fit <- MASS::fitdistr(dat, densfun = "beta", 
                           start = list(shape1 = 2, shape2 = 2))
names(beta_fit)
a_hat <- beta_fit$estimate["shape1"]
b_hat <- beta_fit$estimate["shape2"]
mu_hat <- as.vector(a_hat / (a_hat + b_hat)) # Exploit the equivariance of maximum likelihood estimators.
mu_hat

# Since the maximum likelihood estimator of the population mean is a many-to-one
# transformation of the maximum likelihood estimators of the population parameters,
# the asymptotic standard error must be computed using the multivariate delta method.
grad <- function(a, b) c(b / ((a + b)^2), -a / ((a + b)^2))
Sigma <- beta_fit$vcov
sqrt(diag(Sigma))
se_var <- as.vector(sqrt(t(grad(a_hat, b_hat)) %*% Sigma %*% grad(a_hat, b_hat)))
se_var

# Compute the observed test statistic.
w_obs <- (mu_hat - mu0) / se_var
w_obs

# Reject H0 if |w_abs| > z(alpha / 2).
alpha <- 0.05
abs(w_obs) > -qnorm(alpha/2)

# Compute the p-value associated to the test statistic.
2 * pnorm(-abs(w_obs))

# Construct an asymptotic 95% confidence interval for the population mean.
z  <- -qnorm(alpha/2)
mu_ci <- mu_hat + c(-1, +1) * z * c(se_var)
round(mu_ci, 2)

# Overall, the test statistic and the corresponding p-value provide evidence
# against the null hypothesis.
# Additionally, the 95% confidence interval supports this evidence as it does
# not contain mu0 = 0.5, allowing to reject the null hypothesis.

# Plot the population model and compare it to the fitted model.
curve(dbeta(x, a_true, b_true), 0, 1, col = "orchid", lwd = 4,
      ylab = "Density", xlab = "", main = "Fitting a Beta Model via MLE",
      sub = paste("(n = ", n,")", sep = ""))
curve(dbeta(x, shape1 = a_hat, shape2 = b_hat), 
      lwd = 4, col = "purple", add = T)
grid()
rug(dat)
legend("topright", c("Truth", "Fit"), lwd = 4, 
       col = c("orchid", "purple"),
       bty = "n", cex = .8)
rect(mu_ci[1], -10, mu_ci[2], +10, border = NA, col = viridis::viridis(1, .3))
abline(v = mu_hat, lwd = 3, col = viridis::viridis(1, .3))
abline(v = mu0, lwd = 3, lty = 3, col = gray(.85))
text(mu0, 2, expression(H[0]), pos = 4)

# Run a simulation under the null hypothesis to check the uniformity of the p-value.
set.seed(124) # For reproducibility.
mu0 <- 0.5 # Value of the population mean assumed by the null hypothesis.
n <- 100
M <- 10^4
alpha <- 0.05
a_true <- 3
b_true <- 3
mu_true <- a_true / (a_true + b_true) # True value of the population mean.
mu_true
grad <- function(a, b) c(b / ((a + b)^2), -a / ((a + b)^2)) # Jacobian of the population mean.

# Plot the population model.
mu_true = a_true/(a_true + b_true)
mu_true
curve(dbeta(x, a_true, b_true), 0, 1, col = "orchid", lwd = 4,
      ylab = "Density", xlab = "", main = "Population Model")

# Define output structures to store the result of each simulation.
pval_seq <- rep(NA, M)
cover <- matrix(NA, nrow = M, ncol = 2)
colnames(cover) <- c("Reject", "Cover")

# Run the main simulation.
for (m in 1:M){
  # Generate a random sample under the null hypothesis and use it to perform
  # maximum likelihood estimator.
  dat <- rbeta(n, shape1 = a_true, shape2 = b_true)
  beta_fit <- suppressWarnings(MASS::fitdistr(dat, densfun = "beta", 
                                              start = list(shape1 = 4, shape2 = 3))
  )
  
  # Analyse the maximum likelihood estimates for the population parameters and
  # use them to compute the maximum likelihood estimate of the population mean.
  a_hat <- beta_fit$estimate["shape1"]
  b_hat <- beta_fit$estimate["shape2"]
  mu_hat <- a_hat / (a_hat + b_hat)
  names(mu_hat) <- NULL
  
  # Compute the observed Wald statistic and compute the corresponding p-value.
  Sigma <- beta_fit$vcov  
  se_var <- sqrt(t(grad(a_hat, b_hat)) %*% Sigma %*% grad(a_hat, b_hat))
  w_obs <- (mu_hat - mu0) / se_var
  pval_seq[m] <- 2 * pnorm(-abs(w_obs))
  
  # Construct an asymptotic confidence interval for the population mean.
  z <- -qnorm(alpha/2)
  ci <- mu_hat + c(-1, +1) * z * c(se_var)
  
  # Save the results of the current simulations.
  cover[m, "Cover"] <-(mu0 > ci[1]) & (mu0 < ci[2]) # Check whether the confidence interval contains mu0.
  cover[m, "Reject"] <- abs(w_obs) > z # Check whether the test rejects the null hypothesis.
}


# Plot the p-value distribution under the null hypothesis and compare it to the
# Unif(0, 1) distribution.
hist(pval_seq, prob = T, border = "white", col = "orchid",
     xlab = "p-values", main = "p-values Distribution Under H0",
     sub = paste("(n =", n, ", M =", M,")", sep = "") )
curve(dunif(x), col = "purple", lwd = 3, add = T)

# Analyse the rejection and coverage rates for the test.
apply(cover, 2, mean)

# The Power of a Wald Test ------------------------------------------------

# Define an auxiliary function that computes the power of a size alpha Wald test.
pow <- function(t, t0 = 0, se = 1, alpha = 0.05){
  z <- qnorm(1 - (alpha / 2))
  1 - pnorm(((t0 - t) / se) + z) + pnorm(((t0 - t) / se) - z)
}
colo <- c(rgb(32 / 255, 74 / 255, 135 / 255, 0.7),
          rgb(204 / 255, 0, 0, 0.7),
          rgb(200 / 255, 141 / 255, 0, 0.7),
          rgb(78 / 255, 153 / 255, 6 / 255, 0.7)
)

# Plot the power function of a Wald test for different choices of alpha.
plotta_pow <- function(n = 1){
  curve(pow(x, 0, se = 1 / sqrt(n), alpha = 0.20), -5, +5, n = 500, col = colo[1], lwd = 4,
        ylim = c(0,1), xlab = expression(theta^"*"), ylab = "Power Function",
        main = expression(paste("Wald Test / ", H[0], ": ", theta, " = ", theta[0], " = 0"))
  )
  abline(h = 0.20, lty = 3, col = colo[1])
  text(-5, 0.21, "0.20", cex = .7, col = colo[1], pos = 4)
  
  curve(pow(x, 0, se = 1 / sqrt(n), alpha = 0.10), n = 500, col = colo[2], lwd = 4,
        add = TRUE)
  abline(h = 0.10, lty = 3, col = colo[2])
  text(-5, 0.11, "0.10", cex = .7, col = colo[2], pos = 4)
  
  curve(pow(x, 0, se = 1 / sqrt(n), alpha = 0.05), n = 500, col = colo[3], lwd = 4,
        add = TRUE)
  abline(h = 0.05, lty = 3, col = colo[3])
  text(-5, 0.06, "0.05", cex = .7, col = colo[3], pos = 4)
  
  curve(pow(x, 0, se = 1 / sqrt(n), alpha = 0.01), n = 500, col = colo[4], lwd = 4,
        add = TRUE)
  abline(h = 0.01, lty = 3, col = colo[4])
  text(-5, 0.02, "0.01", cex = .7, col = colo[4], pos = 4)
  abline(v = 0, lty = 3, lwd = 2, col = "lightgray")
  text(0, pow(0, 0, 0.10) - 0.04, expression(paste(theta[0], " = 0")), cex = 1, pos = 1, col = gray(.5))
  
  legend("bottomright", c(expression(paste(alpha, " = 0.20")), expression(paste(alpha, " = 0.10")), 
                          expression(paste(alpha, " = 0.05")), expression(paste(alpha, " = 0.01")) 
  ), lwd = 4, col = colo[1:4], cex = .75, bty = "n")
}

plotta_pow()

manipulate(
  plotta_pow(n = n),
  n = slider(1, 50, initial = 1, step = 1)
)