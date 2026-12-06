# Lab Session 09 - Estimating a Distribution ------------------------------

# The Empirical Cumulative Distribution Function --------------------------

# Define a normal population model for a random variable X.
mu0 <- 175
s0 <- 2.5
fx <- function(x) dnorm(x, mean = mu0, sd = s0)
Fx <- function(x) pnorm(x, mean = mu0, sd = s0)

# Plot the distribution of the population model.
par(mfrow = c(2, 1))
curve(fx(x), main = "True PDF", from = 165, to = 185,
      ylab = expression(f[X]), xlab = "x", lwd = 4, col = "orange")
curve(Fx(x), main = "True CDF", from = 165, to = 185,
      ylab = expression(F[X]), xlab = "x", lwd = 4, col = "red")
par(mfrow = c(1,1))

# Draw a random sample of size n = 50 from the population model.
set.seed(1413) # For reproducibility.
n <- 50
xx <- rnorm(n, mu0, s0)
head(xx)
range(xx)

# Use the empirical cumulative distribution function as an estimate of the true
# cumulative distribution function.
# In general, estimating a distribution can be posed as a pointwise problem,
# which focuses one estimating the value of the distribution at a fixed point, or
# as a uniform problem, which aims to estimate the entire distribution.
Fhat <- ecdf(xx)
Fhat(178)

# Plot the empirical cumulative distribution function.
plot(Fhat, main = "Empirical CDF vs True CDF", cex = 0.5)
curve(Fx(x), add = T, lwd = 3, col = "red") # Add the ground-truth distribution.

# Pointwise Estimation ----------------------------------------------------

# The pointwise formulation focuses on estimating the value of the distribution
# at a fixed point x0.
x0 <- 174
theta_hat <- Fhat(x0) # Get a point estimate of Fx(x0).
theta_hat
theta <- Fx(x0) # Get the true value of Fx(x0).
theta

# Compare the estimate with the true value and add the true value to the plot.
round(c(true = theta, estimate = theta_hat), 3)
abline(v = x0, lwd = 2, lty = 3, col = "red")
points(x0, theta, pch = 21, bg = "yellow", cex = 1.5)

# Constructing Chebyshev Confidence Intervals -----------------------------

# Start by picking a confidence level.
alpha <- 0.05

# Estimate the standard deviation by considering the empirical cumulative
# distribution function as a Bernoulli population.
sd.hat = sqrt(theta_hat * (1 - theta_hat)) # Estimating will lose the guaranteed coverage.
sd.hat

# Estimate the radius of the Chebyshev confidence interval.
thrC <- sd.hat / sqrt(n * alpha)

# Find the lower and upper bounds and use them to construct the interval.
lC <- max(c(0, theta_hat - thrC))
uC <- min(c(1, theta_hat + thrC))
round(c(lC, uC), 4)

# Add the confidence interval to the plot.
rect(x0 - .4, lC, 
     x0 + .4, uC, 
     border = NA, col = rgb(0, 1, 0, .2))
text(x0 - .4, uC, 
     "Chebyshev - CI", pos = 2, 
     cex = .8, col = rgb(0, 1, 0, .7))

# Determine whether the confidence interval contains the true parameter.
# Note: This is possible only because the ground-truth is known.
(theta <= uC) & (theta >= lC)

# Constructing Hoeffding Confidence Intervals -----------------------------

# Estimate the radius of the Hoeffding confidence interval.
thrH <- sqrt((1 / (2 * n)) * log(2 / alpha))

# Find the lower and upper bounds and use them to construct the interval.
lH <- max(c(0, theta_hat - thrH))
uH <- min(c(1, theta_hat + thrH))
round(c(lH, uH), 4)

# Add the confidence interval to the plot.
rect(x0 - .2, lH, 
     x0 + .2, uH, 
     border = NA, col = rgb(.8, .4, .8, .3))
text(x0 - .4, uH, 
     "Hoeffding - CI", pos = 2, 
     cex = .8, col = rgb(.8, .4, .8, .7))

# Determine whether the confidence interval contains the true parameter.
(theta <= uH) & (theta >= lH)

# Constructing Normal Confidence Intervals --------------------------------

# Estimate the radius of the normal confidence interval.
se_hat <- sd.hat / sqrt(n) # Estimate the standard error of theta_hat.
zq = qnorm(1 - (alpha / 2)) # Equivalent of -qnorm(alpha / 2).
thrN <- zq * se_hat

# Find the lower and upper bounds and use them to construct the interval.
lN <- max(c(0, theta_hat - thrN))
uN <- min(c(1, theta_hat + thrN))
round(c(lN, uN), 4)

# Add the confidence interval to the plot.
rect(x0 - .1, lN, 
     x0 + .1, uN, 
     border = NA, col = rgb(0, 0, 1, .2))
text(x0 - .4, uN, 
     "Normal - CI", pos = 2, 
     cex = .8, col = rgb(0, 0, 1, .7))

# Determine whether the confidence interval contains the true parameter.
(theta <= uN) & (theta >= lN)

# Simulating Confidence Intervals -----------------------------------------

# It is possible to compare the nominal coverage of a confidence interval to
# the actual coverage of the estimated confidence intervals by running many
# simulations of the confidence interval.
set.seed(43141) # For reproducibility.
M <- 1000
n <- 50
alpha <- 0.10
x0 <- 170
theta <- Fx(x0)

# Define a matrix to store the various results.
res.mat <- matrix(NA, nrow = M, ncol = 13)
colnames(res.mat) <- c("est", "lCv1", "uCv1", "lCv2", "uCv2", "lH", "uH", "lN", "uN", "chkCv1", "chkCv2", "chkH", "chkN")
head(res.mat)

# Run the simulation.
for (i in 1:M){
  # Simulate the data and use it to build an estimate of theta.
  x_samp <- rnorm(n, mean = mu0, sd = s0)
  Fhat <- ecdf(x_samp)
  theta_hat <- Fhat(x0)
  
  # Find the Chebyshev confidence interval.
  sd.hat <- sqrt(theta_hat * (1 - theta_hat))
  thrCv1 <- sd.hat / sqrt(n * alpha) # Classical radius.
  thrCv2 <- sqrt(1 / (4 * n * alpha)) # Fixed radius based on the fact that p(1 - p) <= 1 / 4.
  lCv1 <- theta_hat - thrCv1
  uCv1 <- theta_hat + thrCv1
  lCv2 <- theta_hat - thrCv2
  uCv2 <- theta_hat + thrCv2
  
  # Find the Hoeffding confidence interval.
  thrH <- sqrt((1 / (2 * n)) * log(2 / alpha))
  lH <- theta_hat - thrH
  uH <- theta_hat + thrH
  
  # Find the normal confidence interval.
  zq <- qnorm(1 - (alpha / 2))
  thrN <- zq * (sd.hat / sqrt(n))
  lN <- theta_hat - thrN
  uN <- theta_hat + thrN
  
  # Determine whether each confidence interval contains the true parameter or not.
  chkCv1 <- (theta <= uCv1) & (theta >= lCv1)
  chkCv2 <- (theta <= uCv2) & (theta >= lCv2)
  chkH <- (theta <= uH) & (theta >= lH)
  chkN <- (theta <= uN) & (theta >= lN)
  
  # Store the results of the current simulation.
  res.mat[i, 1] <- theta_hat
  res.mat[i, 2] <- max(c(0, lCv1))
  res.mat[i, 3] <- min(c(1, uCv1))
  res.mat[i, 4] <- max(c(0, lCv2))
  res.mat[i, 5] <- min(c(1, uCv2))
  res.mat[i, 6] <- max(c(0, lH))
  res.mat[i, 7] <- min(c(1, uH))
  res.mat[i, 8] <- max(c(0, lN))
  res.mat[i, 9] <- min(c(1, uN))
  res.mat[i,10] <- chkCv1 * 1
  res.mat[i,11] <- chkCv2 * 1
  res.mat[i,12] <- chkH * 1
  res.mat[i,13] <- chkN * 1
}

# Check the overall results.
round(head(res.mat), 2)
round(c(
  "Chebyshev - Random" = mean(res.mat[, "chkCv1"]),
  "Chebyshev - Fixed" = mean(res.mat[, "chkCv2"]),
  "Hoeffding" = mean(res.mat[, "chkH"]),
  "Normal" = mean(res.mat[, "chkN"])
))

# Check the overall results.
round(head(res.mat), 2)
round(c( 
  "Chebyshev - Random" = mean(res.mat[, "chkCv1"]), 
  "Chebyshev - Fixed" = mean(res.mat[, "chkCv2"]),
  "Hoeffding" = mean(res.mat[, "chkH"]),
  "Normal" = mean(res.mat[, "chkN"])
  ), 3)

# Analyse the overall interval length for each confidence interval.
# Chebyshev - Random.
round(head(res.mat[, "uCv1"] - res.mat[, "lCv1"]), 3)
round(mean(res.mat[, "uCv1"] - res.mat[, "lCv1"]), 3)
hist(res.mat[, "uCv1"] - res.mat[, "lCv1"], prob = T,
     col = rgb(1, 0, 0, .3), border = "white", 
     xlab = "", main = "Radius Distribution for Confidence Intervals")

# Chebyshev - Fixed.
round(head(res.mat[, "uCv2"] - res.mat[, "lCv2"]), 3)
round(mean(res.mat[, "uCv2"] - res.mat[, "lCv2"]), 3)

# Hoeffding.
round(head(res.mat[, "uH"] - res.mat[, "lH"]), 3)
round(mean(res.mat[, "uH"] - res.mat[, "lH"]), 3)

# Normal.
round(head(res.mat[, "uN"] - res.mat[, "lN"] ), 3)
round(mean(res.mat[, "uN"] - res.mat[, "lN"] ), 3)
hist(res.mat[, "uN"] - res.mat[, "lN"], prob = T, 
     col = rgb(0,0,1,.3), add = T, border = "white")

# Confidence Bands --------------------------------------------------------

# The uniform formulation of the problem typically estimates the curve using
# confidence bands of possible functions.

# Primitive version.
eps <- function(n, alpha) sqrt((1 / (2 * n)) * log(2 / alpha))
Lq <- function(x, obs, alpha = 0.05) pmax(ecdf(obs)(x) - eps(length(obs), alpha), 0)
Uq <- function(x, obs, alpha = 0.05) pmin(ecdf(obs)(x) + eps(length(obs), alpha), 1)

# Careful version that considers the bands as step functions.
L = function(obs, alpha = 0.05){
  n <- length(obs)
  obs <- sort(obs)
  vals <- unique(obs)
  rval <- approxfun(vals, pmax(cumsum(tabulate(match(obs, vals))) / n - eps(n, alpha), 0), 
                    method = "constant", yleft = 0, yright = 1, f = 0, ties = "ordered")
  class(rval) <- c("ecdf", "stepfun", class(rval))
  rval
}


U = function(obs, alpha = 0.05){
  n <- length(obs)
  obs <- sort(obs)
  vals <- unique(obs)
  rval <- approxfun(vals, pmin(cumsum(tabulate(match(obs, vals))) / n + eps(n, alpha), 1), 
                    method = "constant", yleft = 0, yright = 1, f = 0, ties = "ordered")
  class(rval) <- c("ecdf", "stepfun", class(rval))
  rval
}

# Load the reference dataset.
load("nerve.RData")

# Prepare the plots.
par(mfrow = c(2,1))
par(family = "HersheySans", font.main = 2, 
    font.sub = 2, font.lab = 2)

# Plot the histogram and kernel density estimate.
hist(nerve, prob = T, col = "pink", border = "white", cex.main = .95,
     main = "Histogram + Kernel Density Estimator", xlab = "Nerve Data")
lines(density(nerve), lwd = 4, col = "orchid")
# rug(jitter(nerve)) # To add a small amount of noise.
rug(nerve)
box()
?jitter

# Plot the empirical cumulative distribution function using 90% and 99.9% bands.
plot(ecdf(nerve), cex = .25, xlim = c(-.1, 1.5), 
     col = "purple", xlab = "Nerve Data", cex.main = .95,
     main = "Empirical CDF + 90% and 99.9% Confidence Bands")
plot(U(nerve, .1), cex = .25, add = T, col = "violet")
plot(L(nerve, .1), cex = .25, add = T, col = "violet")
x.seq <- seq(-.1, 1.5, length.out = 1000)
polygon(c(x.seq, rev(x.seq)), c(U(nerve, .1)(x.seq), rev(L(nerve, .1)(x.seq))), 
        border = NA, col = rgb(.85, 0.44, .84, .3))
plot(U(nerve, 0.001), cex = .25, add = T, col = "pink")
plot(L(nerve, 0.001), cex = .25, add = T, col = "pink")
x.seq <- seq(-.1, 1.5, length.out = 1000)
polygon(c(x.seq, rev(x.seq)), c(U(nerve, 0.001)(x.seq), rev(L(nerve,0.001)(x.seq))), 
        border = NA, col = rgb(.85, 0.44, .84, .3))
rug(nerve)
par(mfrow = c(1,1))