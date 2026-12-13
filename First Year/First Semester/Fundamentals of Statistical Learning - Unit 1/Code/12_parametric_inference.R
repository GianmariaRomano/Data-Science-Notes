# Lab Session 12 - Parametric Inference -----------------------------------

install.packages("rootSolve")
require(rootSolve)
library(rootSolve)
install.packages("RColorBrewer")
require(RColorBrewer)
library(RColorBrewer)
install.packages("viridis")
library(viridis)
install.packages("maxLik")
library(maxLik)
library(MASS)
install.packages("foreach")
require(foreach,quietly = T)
install.packages("doMC")
require(doMC, quietly = T)

# Creating a Dataset ------------------------------------------------------

# The `adm27` vector reports the probability that each students in a class
# scores a grade of (at least) 27/30 on the "Algorithmic Methods of Data Mining
# and Laboratory" exam.
adm27 <- c(0.12, 1, 0.01, 0.67, 0.70, 1, 0.70, 0.80, 0.85, 0.41,
           0.60, 0.75, 0.70, 0.40, 0.10, 0.50, 0.60, 0.20, 0.70,
           0.30, 0.50, 0.05, 0.50, 0.40, 0.60, 0.75, 0.99, 0.55, 0.80)

# Plot the distribution.
hist(adm27, prob = T, main = "Likelihood of ADM >= 27", xlab = "Probability",
     col = "navy", border = "white", breaks = 10)
rug(jitter(adm27))
lines(density(adm27), lwd = 4, col = "skyblue")

# Assume that this population follows a Beta distribution.
# When considering a small dataset, however, it is difficult to opt for a valid
# parametric model without introducing side information.

# The Method of Moments ---------------------------------------------------

# The method of moments estimates a parameter vector by solving a system of
# random equations that match theoretical moments and sample moments.
# Since a Beta distribution is defined using two parameters, alpha and beta, the
# method of moments requires using the first and second population moments.

# Define auxiliary functions to compute the mean, variance and second moment of
# a Beta distribution.
mu1 <- function(a, b) a / (a + b)
vari <- function(a, b) (a * b) / (((a + b)^2) * (a + b + 1))
mu2 <- function(a, b) vari(a, b) + (mu1(a, b))^2

# Compute the plug-in estimators of the first two moments.
mu1_hat <- mean(adm27)
mu2_hat <- mean(adm27^2)
c(mu1_hat, mu2_hat)

# Define the system of equations matching the theoretical moments with the
# sample moments.
S <- function(x) c(mu1(x[1], x[2]) - mu1_hat,
                   mu2(x[1], x[2]) - mu2_hat)

# Solve the system using various initial guesses.
myroot <- multiroot(S, start = c(1, 1))$root
myroot
myroot2 <- multiroot(S, start = c(2, 1))$root
myroot2
myroot3 <- multiroot(S, start = c(1, 2))$root
myroot3

# Plot the distribution and compare it with the estimate obtained by applying the
# method of moments.
hist(adm27, prob = T, main = "Likelihood of ADM >= 27", xlab = "Probability",
     col = "navy", border = "white", breaks = 10)
rug(jitter(adm27))
lines(density(adm27), lwd = 4, col = "skyblue")
curve(dbeta(x, shape1 = myroot[1], shape2 = myroot[2]),
      lwd = 4, col = "cyan", add = TRUE)

# Overall, the resulting provides a poor representation of the data, meaning that
# the corresponding inferential conclusions will be week.

# However, since the data is known to come from a Beta distribution, it is
# possible to analyse the properties of a method of moments estimator under a
# well-specified setup.

set.seed(3414) # For reproducibility.
n <- 100
a_true <- 2
b_true <- 5

# Plot the Beta population model.
curve(dbeta(x, shape1 = a_true, shape2 = b_true), from = 0, to = 1, 
      lwd = 5, col = "navy",
      main = "Population Model", ylab = "PDF")

# Get a sample of size n = 100 from the population model.
x <- rbeta(n, a_true, b_true)
head(x)

# Use the Beta assumptions to estimate the true parameters (a, b) using the
# method of moments.
mu1 <- function(a, b) a / (a + b)
vari <- function(a, b) (a * b) / (((a + b)^2) * (a + b + 1))
mu2 <- function(a, b) vari(a, b) + (mu1(a, b))^2

# Find the first and second population moments.
mu1(a_true, b_true)
mu2(a_true, b_true)

# Find the sample moments via plug-in principle.
mu1_hat <- mean(x)
mu2_hat <- mean(x^2)

# Define the system of equations matching the theoretical moments with the
# sample moments.
S <- function(x) c(mu1(x[1], x[2]) - mu1_hat,
                   mu2(x[1], x[2]) - mu2_hat)

# Solve the system using an initial guess and compare the returned solution with
# the true population parameters.
myroot <- multiroot(S, start = c(1,1))
res <- rbind(c(a_true, b_true), myroot$root)
colnames(res) <- c("a", "b")
rownames(res) <- c("True Value", "Estimate")
round(res, 2)

# It is also possible to evaluate the sampling variability and the asymptotic
# behaviour of the method of moments estimator by running a simulation based on
# the initial Beta assumption.
beta_moments <- function(n = 200, a = 2, b = 5){
  # Get a sample of size n from the population model.
  x <- rbeta(n, a, b)
  
  # Compute the empirical moments.
  mu1_hat <- mean(x)
  mu2_hat <- mean(x^2)
  
  # Solve the system of equations matching the theoretical moments with the
  # sample moments.
  S <- function(x) c(mu1(x[1], x[2]) - mu1_hat, 
                     mu2(x[1], x[2]) - mu2_hat)
  theta_n <- multiroot(S, start = c(1, 1))$root
  return(theta_n)
}

# Run the simulation.
set.seed(34321) # For reproducibility.
M <- 10000
nn <- 500
a_true <- 2
b_true <- 5
vals <- replicate(M, beta_moments(n = nn, a = a_true, b = b_true))

# Separate the estimates.
a_hat <- vals[1, ]
b_hat <- vals[2, ]

# Analyse the convergence of the sampling distributions of the estimators.
col1 <- brewer.pal(4, "Purples")
col2 <- brewer.pal(4, "YlGnBu")
par(mfrow = c(1, 2))

# Plot the sampling distribution of a_hat.
hist(a_hat, prob = T, border = "white", col = col1[2],
     xlab = expression(hat(alpha)),
     main = "Sampling Distribution", sub = paste("n =", nn, ":: M =", M),
     breaks = 50)
curve(dnorm(x, mean = a_true, sd = sd(a_hat)),
      add = TRUE, lwd = 4, col = col1[3])
abline(v = a_true, lwd = 4, lty = 3, col = col1[4])

# Plot the sampling distribution of b_hat.
hist(b_hat, prob = T, border = "white", col = col2[2],
     xlab = expression(hat(beta)),
     main = "Sampling Distribution", sub = paste("n =", nn, ":: M =", M),
     breaks = 50)
curve(dnorm(x, mean = b_true, sd = sd(b_hat)),
      add = TRUE, lwd = 4, col = col2[3])
abline(v = b_true, lwd = 4, lty = 3, col = col2[4])

par(mfrow = c(1,1))

# Approximate the joint sampling distribution of a_hat and b_hat using a
# bivariate Gaussian distribution with non-zero correlation that is centered at
# the true parameter pair (a, b) = (2, 5).
Lab.palette <- colorRampPalette(c("white", "pink", "orchid"), space = "Lab")
smoothScatter(a_hat, b_hat, xlab = expression(hat(alpha)), ylab = expression(hat(beta)),
              colramp = Lab.palette)
points(a_true, b_true, pch = 21, bg = "pink", col = "purple", cex = 1.5)

# Maximum Likelihood Estimation -------------------------------------------

# Load the dataset and represent it as a table.
load("meweed.RData")
levels(meweed)
n <- length(meweed)
tt <- prop.table(table(meweed))
tt

# Find the maximum likelihood estimator for the population parameter p.
p.hat <- tt["yes"]
p.hat

# Define the log-likelihood function for a Bernoulli population.
L <- function(p, x){
  n <- length(x)
  x.bar <- mean(x, na.rm = T)
  (n * x.bar * log(p)) + ((n - n * x.bar) * log(1 - p))
}

# Transform the class labels from categorical to 0-1.
dd <- as.numeric(as.character(factor(meweed, labels = c("0", "1"))))

# Plot the population distribution and the maximum likelihood estimator.
par(mfrow = c(2, 1))
barplot(tt, col = "orchid", border = "white",
        main = "Weed Data")

curve(L(x,dd), lwd = 6, col = "orchid",
      xlab = "p", ylab = "L(p|x)", 
      main = "Bernoulli Likelihood: Weed Data")
segments(-5, L(p.hat, dd), p.hat, L(p.hat, dd), 
         lty = 3, lwd = 3, col = "green3")
segments(p.hat, -150, p.hat, L(p.hat, dd), 
         lty = 3, lwd = 3, col = "green3")
text(p.hat, -120, bquote(hat(p) == .(round(p.hat, 2))), 
     pos = 4, cex = .8, col = "green3")
grid()
par(mfrow = c(1,1))

# Analyse the sampling variability of the maximum likelihood estimator using the
# likelihood function.
L <- function(p, x){
  n <- length(x)
  x.bar <- mean(x, na.rm = T)
  exp((n * x.bar * log(p)) + ((n - n * x.bar) * log(1 - p)))
}

# Setup the simulation.
set.seed(12) # For reproducibility.
n <- 30
M <- 5
colo <- viridis(3 * M, alpha = .2)
m.vec <- rep(NA, M)

# Plot the variability of the likelihood function.
dat <- rbinom(n, size = 1, prob = 0.57)
curve(L(x, dat), col = colo[1], lwd = 4, # ylim = c(0, 2e-8),
      xlab = "p", ylab = " ", yaxt = "n", 
      main = "Bernoulli Likelihood Variability")
points(mean(dat), L(mean(dat), dat), pch = 21, bg = "white", cex = 2)
text(mean(dat), L(mean(dat), dat), 1, cex = .6)
m.vec[1] <- mean(dat)

# Run the simulation loop.
for (m in 2:M){
  dat <- rbinom(n, size = 1, prob = 0.57)
  curve(L(x, dat), col = colo[m], lwd = 4, add = TRUE)
  points(mean(dat), L(mean(dat), dat), pch = 21, bg = "white", cex = 2)
  text(mean(dat), L(mean(dat), dat), m, cex = .6)
  m.vec[m] <- mean(dat)
}

# Analyse the maximum likelihood estimator.
round(m.vec, 3)

# In general, maximum likelihood estimators can be optimized using functions like
# `optimize()`, which is used for one-dimensional optimization problems, or
# `optim()`, which comes in handy for multi-dimensional optimization problems.

# Example of a one-dimensional optimization problem.
test.fun <- function(x) x^2
curve(test.fun(x), -1, 1, lwd = 4, type="l", col="orchid",
      xlab = "x", ylab = "f(x)", main = expression(f(x) == x^2))
grid()
ans <- optimize(test.fun, lower = -1, upper = 1, maximum = FALSE)
ans$minimum

# Example of a multi-dimensional problem.
test.fun <- function(theta) theta[1]^2 + theta[2]^2 # The function to be optimized takes a single argument that collects all inputs.
theta.0 <- c(1,1) # Starting value.
ans <- optim(par = theta.0, fn = test.fun, method = "BFGS")
ans$par

# Load a new dataset and plot the distribution of interest.
data("airquality")
x <- airquality$Wind
n <- length(x)
hist(x, prob = T, main = "Wind Speed", xlab = "mph", breaks = 20)

# Get the maximum likelihood estimation targets by considering that the `Wind`
# attribute follows a Gaussian distribution.
mle <- c(mean = mean(x), var = ((n - 1) / n) * var(x))
mle

# Since `optim()` solves minimization problems, maximum likelihood estimation
# is performed by minimizing the negative log-likelihood function.
loglike.normal = function(theta, x) {
  mu = theta[1]
  sig2 = theta[2]
  n = length(x)
  a1 = (-(n / 2) * log(2 * pi)) -((n / 2) * log(sig2))
  a2 = -1 / (2 * sig2)
  y = (x - mu)^2
  ans = a1 + (a2 * sum(y))
  return(-ans) 
}

# Compute the maximum likelihood estimator and get approximate standard errors.
theta.0 = c(5, 5)
ans = optim(par = theta.0, fn = loglike.normal, x = x, method = "BFGS", hessian = TRUE)

# Compare the true parameters to the approximate results.
mle
ans$par
ans$hessian
se.mle = sqrt(diag(solve(ans$hessian)))
se.mle # Numerically approximated standard error of the maximum likelihood estimator.
c(sd(x) / sqrt(n), se.mle[1])
se.mle[2] # Numerical approximation to the estimate of the standard error of the sample variance.

# Alternative tools for implementing maximum likelihood estimation include the
# `maxLik()` function, which computes log-likelihood values directly, and the
# `fitdistr()` function, which performs maximum likelihood estimation using an
# iterative numerical method.

# Implement the log-likelihood function of a Gaussian population.
loglike.normal <- function(theta, x){
  mu <- theta[1]
  sig2 <- theta[2]
  n <- length(x)
  a1 <- (-(n / 2) * log(2 * pi)) - ((n / 2) * log(sig2))
  a2 <- -1 / (2 * sig2)
  y <- (x - mu)^2
  ans <- a1 + (a2 * sum(y))
  return(ans)
}

# Choose a starting value for the parameter vector and run the `maxLik()`
# function on the log-likelihood function.
theta.0 <- c(5, 5)
names(theta.0) <- c("mu", "sig2")
theta.mle <- maxLik(loglike.normal, start = theta.0, x = x)
theta.mle
summary(theta.mle)

# Load a new dataset and plot the distribution of interest.
data("quakes")
x <- quakes$mag
hist(x, prob = T, col = "pink", border = "white", 
     main = "Earthquakes off Fiji: Magnitude",  xlab = "Richter Magnitude")
lines(density(x), col = "orchid", lty = 3, lwd = 6)
rug(x)
box()

# Perform Gamma and log-normal fits using the `fitdistr()` function.
gfit <- fitdistr(x, "gamma")
gfit
gfit$vcov # Look at the variance-covariance matrix of the Gamma fit.
lfit <- fitdistr(x, "lognormal")
lfit
lfit$vcov # Look at the variance-covariance matrix of the log-normal fit.

# Plot the fits to compare them against the true distribution.
curve(dgamma(x, gfit$estimate["shape"], gfit$estimate["rate"]), 
      lwd = 5, col = "palevioletred3", add = T)
curve(dlnorm(x, lfit$estimate["meanlog"], lfit$estimate["sdlog"]), 
      lwd = 5, col = "palevioletred4", add = T)
legend("topright", c("Kernel Density", "Gamma Fit", "Log-Normal Fit"),
       col = c("orchid", "palevioletred3", "palevioletred4"), 
       lty = c(3,1,1), lwd = 5, bty = "n", cex = .8)

# Analyse the equivariance property of maximum likelihood estimation.
a_mle <- gfit$estimate["shape"]
b_mle <- gfit$estimate["rate"]
tau_mle <- a_mle / b_mle # Population mean of the Gamma model.
tau_mle
tau_mle <- as.vector(tau_mle) # Remove the inherited attribute name.
tau_mle

# Construct a confidence interval for the population mean of the Gamma model
# using the multivariate delta-method.
my_grad <- function(a, b) as.vector(c(1 / b, -a / (b^2)))
my_grad_hat <- my_grad(a_mle, b_mle)
my_grad_hat
V_hat <- gfit$vcov # Variance-covariance matrix of the fit.
se_tau <- as.numeric(sqrt(t(my_grad_hat) %*% V_hat %*% my_grad_hat)) # Compute an asymptotic estimate of the standard error.
se_tau
alpha <- 0.01
z <- -qnorm(alpha / 2)
round(tau_mle + c(-1, +1) * z * se_tau, 3) # Construct a 99% confidence interval for the population mean.

# Add the confidence interval to the plot.
rect(xleft  = tau_mle - z*se_tau, ybottom = 0, 
     xright = tau_mle + z*se_tau, ytop = 2,
     border = rgb(0, 0, 0, .5), col = rgb(0, 0, 0, .2))
points(tau_mle, 0, pch = 21, cex = .7,
       col = rgb(0, 0, 0, .5), bg = "palevioletred3")

# The Multivariate Delta Method -------------------------------------------

# The `adm27_new` vector reports the probability that each students in a class
# scores a grade of (at least) 27/30 on the "Algorithmic Methods of Data Mining
# and Laboratory" exam.
adm27_new <- c(0.12, 1, 0.01, 0.67, 0.70, 1, 0.70, 0.80, 0.85, 0.41, 0.60, 0.75,
               0.70, 0.40, 0.10, 0.50, 0.60, 0.20, 0.70, 0.30, 0.50, 0.05, 0.50,
               0.40, 0.60, 0.75, 0.99, 0.55, 0.80)

# Assume the `adm27_new` vector follows a Beta distribution and consider the
# expected value as the parameter of interest.
tau = function(a,b) a / (a + b)
tau_grad <- function(a, b) c(b / ((a + b)^2), -a / ((a + b)^2)) # Transformation gradient for the multivariate delta method.

# Perform a Beta fit using the `fitdistr()` function.
mle_new <- fitdistr(adm27_new[adm27_new < 1], "beta", list(shape1 = 1, shape2 = 2)) # New version.
mle_new

# Analyse the estimated parameters and look at the asymptotic standard error
# and variance-covariance matrix.
mle_new$estimate
ahat <- mle_new$estimate["shape1"]
bhat <- mle_new$estimate["shape2"]
mle_new$sd # Asymptotic standard error.
mle_new$vcov # Variance-covariance matrix.
Vhat <- mle_new$vcov

# Perform maximum likelihood estimation for the parameter of interest.
tauhat <- as.numeric(tau(ahat, bhat))
tauhat
tau_gradhat <- tau_grad(ahat, bhat) 

# Compute the asymptotic standard error for the parameter of interest.
tau_sehat <- as.numeric(sqrt(t(tau_gradhat) %*% mle_new$vcov %*% tau_gradhat))
tau_sehat

# Construct a normal asymptotic confidence interval for the parameter of interest.
alpha <- 0.05
z <- -qnorm(alpha / 2)
tau_ci <- tauhat + c(-1, +1) * tau_sehat * z
round(tau_ci, 2)

# Plot the distribution of the `adm27_new` vector, adding the Beta fit and the
# confidence interval.
hist(adm27_new, prob = T, main = "Likelihood of ADM >= 27", xlab = "Probability",
     col = "navy", border = "white", breaks = 10)
lines(density(adm27_new), col = "skyblue", lwd = 5)
curve(dbeta(x, ahat, bhat), add = T, col = "cyan", lwd = 5)
legend("topleft", c("KDE", "Beta Fit (MLE)"),
       lwd = 5, col = c("skyblue", "cyan"), 
       bty = "n", cex = .7)
points(x = tau_ci, y = c(0, 0), cex = 1.5, 
       pch = 21, col = "black", bg = "cadetblue2")
points(x = tauhat, y = 0, cex = 1.5, 
       pch = 8, col = "dodgerblue3", lwd = 2)

# Run bootstrapping on the Beta fit.
n <- length(adm27_new)
B <- 1000
tau_boot <- rep(NA, B)
for (b in 1:B){
  # Construct a bootstrap sample from the Beta fit.
  x_boot <- rbeta(n, shape1 = ahat, shape2 = bhat)
  
  # Compute bootstrap replicates of the (a, b) maximum likelihood estimator.
  mle_boot <- suppressWarnings(fitdistr(x_boot, "beta", list(shape1 = 1, shape2 = 2)))
  
  # Compute bootstrap replicates of the maximum likelihood estimator for the
  # parameter of interest.
  tau_boot[b] <- tau(mle_boot$estimate["shape1"], mle_boot$estimate["shape2"])
}

# Plot the histogram for the bootstrap replicates.
hist(tau_boot, prob = T, col = gray(.75),
     border = "white", main = "Bootstrap Replicates",
     xlab = "Probability")

# Compute the parametric bootstrap standard error for the maximum likelihood
# estimator of the parameter of interest.
c("boot_se" = sd(tau_boot), "fisher_se" = tau_sehat)

# Parametric Bootstrapping ------------------------------------------------

# Load a new dataset and model it as a Bernoulli population.
load("meweed.RData")
n <- length(meweed)
tt <- prop.table(table(meweed))
tt
x <- as.numeric(meweed) - 1
head(x)
mean(x)

# Perform maximum likelihood estimation on the success probability.
p_mle <- as.numeric(tt["yes"])
p_mle
se_p <- sqrt(p_mle * (1 - p_mle) / n)
se_p

# Construct a 90% asymptotic confidence interval for the parameter of interest.
# Note: Since the sample size is small, asymptotic procedures require care.
alpha <- 0.1
z <- qnorm(1 - (alpha / 2))
round(c(p_mle - z * se_p, p_mle + z * se_p), 3)

# Use the equivariance property of maximum likelihood estimators to perform
# maximum likelihood estimation on the log-odds ratio transformation.
h <- function(x) log(x / (1 - x))
tau_mle <- h(p_mle)
round(tau_mle, 3)
se_tau <- 1 / sqrt(n * p_mle * (1 - p_mle))
round(se_tau, 3)

# Construct a 90% asymptotic confidence interval for the parameter of interest.
round(c(tau_mle - z * se_tau, tau_mle + z * se_tau), 3)

# Estimate the standard error of tau using non-parametric bootstrapping.
B <- 1000
bootrep <- rep(NA, B)
for (b in 1:B){
  # Sample data points with replacement.
  idx <- sample(1:n, replace = T)
  
  # Compute a plug-in estimate of tau.
  xstar <- x[idx]
  bootrep[b] <- log(mean(xstar) / (1 - mean(xstar)))
}

# Compare the non-parametric bootstrap standard error with the asymptotic standard
# error.
round(c(se_nboot = sd(bootrep), se_asymp = se_tau), 3)

# Plot the recentered bootstrap replicates and compare the results to the
# asymptotic recentered sampling distribution of the maximum likelihood estimator.
hist(bootrep - tau_mle, prob = TRUE, breaks = 10,
     col = "orchid", border = "white", main = "",
     xlab = expression(hat(tau)[boot] - hat(tau)[n]))
curve(dnorm(x, 0, se_tau), add = T, col = "purple", lwd = 4)

# Repeat the procedure using parametric bootstrapping.
B <- 1000
bootpar <- rep(NA, B)
for (b in 1:B){
  # Sample from the estimated model.
  xstar <- rbinom(n, 1, p_mle)
  
  # Compute a plug-in estimate of tau.
  bootpar[b] <- log(mean(xstar) / (1 - mean(xstar)))
}

# Compare the parametric standard error with the non-parametric and asymptotic
# standard errors.
se_par = sd(bootpar)
round(c(se_nboot = sd(bootrep), se_pboot = se_par, se_asymp = se_tau), 3)

# Add the recentered parametric bootstrap distribution to the previous plot.
hist(bootpar - tau_mle, add = T,
     prob = T, breaks = 10,
     col = rgb(0, 0, 0, .25), border = "white")

# Note: In general, parametric and non-parametric bootstrapping are not equivalent.

# Run a simulation to check the actual coverage of percentile confidence intervals
# from a parametric bootstrapping scheme for a Bernoulli model.
set.seed(123) # For reproducibility.
n_seq <- c(20, 40, 80, 1000)
p_seq <- c(0.1, 0.3, 0.5, 0.7, 0.9)
nom_lev <- seq(0.900, 0.998, by = 0.002)
M <- 10^4
B <- 10^4

# First Run: Keep p fixed and change n and the nominal level.
p_true <- p_seq[2]
cover <- matrix(NA, nrow = length(n_seq), ncol = length(nom_lev))
rownames(cover) <- paste("n =", n_seq)
colnames(cover) <- nom_lev

ini <- Sys.time()
for (i in 1:length(n_seq)){
  # Vectorize with respect to M using the plug-in estimator.
  n <- n_seq[i]
  p_hat <- rbinom(M, size = n, prob = p_true) / n
  
  # Perform parametric bootstrapping.
  p_b <- sapply(p_hat, function(x) rbinom(B, size = n, prob = x) / n)
  for (ll in 1:length(nom_lev)){
    # Construct percentile bootstrap confidence intervals.
    al <- 1 - nom_lev[ll]
    ci <- apply(p_b, 2, quantile, probs = c(al / 2, 1 - (al / 2)))
    
    # Report the proportion of confidence intervals that contain the true parameter.
    jnk <- apply(ci, 2, function(x) (p_true > x[1]) & p_true < x[2])
    cover[i, ll] <- mean(jnk)
  }
}
ela <- Sys.time() - ini
ela

# Plot the overall results.
colo <- viridis::viridis(length(n_seq), 0.4)
matplot(nom_lev, t(cover), type = "l", 
        main = paste("Actual Coverage Probability for p = ", p_true, 
                     "\n (M =", M, "Simulations)"),
        sub = paste("Percentile CI / Parametric Bootstrap (B = ", B,")", sep = ""),
        xlab = "Nominal", ylab = "Actual",
        lty = 1, lwd = 4, col = colo)
grid()
abline(a = 0, b = 1, lty = 3, lwd = 3, col = rgb(1, 0, 0, .5))
legend("topleft", c(paste("n =", n_seq), "Reference"), 
       lwd = c(rep(4, length(n_seq)), 3), 
       lty = c(rep(1, length(n_seq)), 3), 
       col = c(colo, rgb(1, 0, 0, .5)), cex = .7, bty = "n")

# Second Run: Keep n fixed and change p and the nominal level.
n <- n_seq[2]
cover <- matrix(NA, nrow = length(p_seq), ncol = length(nom_lev))
rownames(cover) <- paste("p =", p_seq)
colnames(cover) <- nom_lev

ini <- Sys.time()
for (i in 1:length(p_seq)){
  # Vectorize with respect to M using the plug-in estimator.
  p  <- p_seq[i]
  p_hat <- rbinom(M, size = n, prob = p) / n
  
  # Perform parametric bootstrapping.
  p_b <- sapply(p_hat, function(x) rbinom(B, size = n, prob = x) / n)
  for (ll in 1:length(nom_lev)){
    # Construct percentile bootstrap confidence intervals.
    al  <- 1 - nom_lev[ll]
    ci  <- apply(p_b, 2, quantile, probs = c(al/2, 1 - al/2))
    
    # Report the proportion of confidence intervals that contain the true parameter.
    jnk <- apply(ci, 2, function(x) (p > x[1]) & (p < x[2]) )
    cover[i, ll] <- mean(jnk)
  }
}
ela <- Sys.time() - ini   
ela     

# Plot the overall results.
colo <- viridis::viridis(length(p_seq), 0.4)
matplot(nom_lev, t(cover), type = "l", 
        main = paste("Actual Coverage Probability for n = ", n, 
                     "\n (M =", M, "Simulations)"),
        sub = paste("Percentile CI / Parametric Bootstrap (B = ", B,")", sep = ""),
        xlab = "Nominal", ylab = "Actual",
        lty = 1, lwd = 4, col = colo)
grid()
legend("topleft", paste("p =", p_seq), lwd = 4, col = colo, cex = .7, bty = "n")

# Third Run: Keep the nominal level fixed and change n and p.
actual90 <- function(n, p_seq = seq(0.05, 0.95, by = 0.05), nom_lev = 0.900, M = 10^3, B = 10^3){
  # This function runs a single loop over n.
  # Initialize the coverage matrix.
  cover <- rep(NA, length(p_seq))
  names(cover) <- paste("p =", p_seq)
  for(i in 1:length(p_seq)){
    # Vectorize with respect to M using the plug-in estimator.
    p <- p_seq[i]
    p_hat <- rbinom(M, size = n, prob = p) / n
    
    # Perform parametric bootstrapping.
    p_b <- sapply(p_hat, function(x) rbinom(B, size = n, prob = x) / n)
    al <- 1 - nom_lev
    ci <- apply(p_b, 2, quantile, probs = c(al / 2, 1 - (al / 2)))
    
    # Report the proportion of confidence intervals that contain the true parameter.
    jnk <- apply(ci, 2, function(x) (p > x[1]) & (p < x[2]))
    cover[i] <- mean(jnk)
  }
  return(cover)
}

# Parallelize the simulation.
nco <- parallel::detectCores()
registerDoMC(cores = nco - 1)

n_seq <- c(10, 20, 40, 80)
p_seq <- seq(0.05, 0.95, by = 0.05)
nom_lev <- 0.9
M <- 10^4
B <- 10^4
ini   <- Sys.time()
cover <- foreach(n = n_seq, .combine = cbind, .inorder = TRUE) %dopar% 
  actual90(n, p_seq = p_seq, nom_lev = nom_lev, M = M, B = B)
ela <- Sys.time() - ini
ela

# Plot the overall results.
colnames(cover) <- paste("n =", n_seq)
colo <- viridis::viridis(length(n_seq), 0.4)
matplot(p_seq, cover, type = "l", 
        main = paste("Nominal ", round(nom_lev, 2), 
                     "Percentile Confidence Interval \n (M =", M, "Simulations)"),
        sub  = paste("Parametric Bootstrap (B = ", B,")", sep = ""),
        xlab = "True Parameter", ylab = "Actual Coverage",
        lty = 1, lwd = 4, col = colo)
grid()
abline(h = nom_lev, lty = 3, lwd = 3, col = rgb(1,0,0,.5))
legend("bottom", paste("n =", n_seq),
       lwd = 4, col = colo, cex = .7, bty = "n")

# Overall, the correct nominal level depends on the sample size n.
# For a fixed sample size, the coverage depends on the true parameter p.
# Furthermore, the results of parametric bootstrapping tend to be sensitive to
# the number of simulations and the bootstrap size.

# Concerning run-specific results:
# 1) When keeping p fixed, percentile confidence intervals tend to undercover.
# 2) When keeping n fixed, extreme values of p make it difficult to achieve a good
#    coverage.