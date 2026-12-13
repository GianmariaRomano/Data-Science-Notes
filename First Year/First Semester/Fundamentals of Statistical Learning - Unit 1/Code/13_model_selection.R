# Lab Session 13 - Model Selection ----------------------------------------

install.packages("mixtools")
suppressMessages(library(mixtools, quietly = T))
install.packages("mclust")
suppressMessages(library(mclust, quietly = T))
suppressMessages(library(MASS))
install.packages("KScorrect")
suppressMessages(library(KScorrect, quietly = T))
library(help = KScorrect)
install.packages("viridis")
suppressMessages(library(viridis, quietly = T))

# Data Visualization ------------------------------------------------------

# Place 500 random points on a circumference of radius 2.
set.seed(123) # For reproducibility.
n <- 500
radius <- 2
angle <- runif(n) * pi * 2
x <- cos(angle) * radius
y <- sin(angle) * radius

# Add some noise to the sampled points.
# The noise follows a Gaussian distribution with mean = 0 and sd = 0.15.
SD <- 0.15
xn <- x + rnorm(n, sd = SD)
yn <- y + rnorm(n, sd = SD)
XX <- cbind(xn, yn)

# Plot clean data on a circumference.
plot(x, y, xlab = "", ylab = "",
     pch = 21, cex = .5, asp = 1, axes = F,
     col = rgb(0, 0, 0, 0.3), bg = rgb(0, 0, 0, 0.1))

# Plot noisy data on a circumference.
plot(xn, yn, xlab = "", ylab = "",
     pch = 19, cex = .5, asp = 1, axes = F,
     col = rgb(0, 0, 0, 0.3), bg = rgb(0, 0, 0, 0.1))

# Implement a rescaling function.
rescale <- function(x, int.in = range(x), int.out = c(0, 1)){
  a <- int.in[1]
  b <- int.in[2]
  c <- int.out[1]
  d <- int.out[2]
  beta = (d - c) / (b - a)
  alpha = (a * d - b * c) / (b - a)
  out = x * beta + alpha
  return(list(x.res = out, alpha = alpha, beta = beta))
}

# The "galaxies" dataset contains the velocities in km/s of 82 galaxies.
data(galaxies)
gal <- galaxies / 1000 # Scale to m/s.
n <- length(gal)
hist(gal, prob = T, breaks = 40, main = " ", xlab = "Velocity of Galaxy (m/s)",
     border = "white")
lines(density(gal), lwd = 5, col = rgb(.4, .1, .6, .5))
rug(gal)

# Since the dataset appears to follow a Mixture of Gaussians distribution, it
# is possible to perform model-based clustering using the `Mclust` library.
ncomp <- seq(1, 13, 1)
my_fit <- lapply(ncomp, function(x) Mclust(gal, G = x, model = "V"))
length(my_fit)
plot(my_fit[[3]], what = "density", main = "", xlab = "Velocity of Galaxy (m/s)")


# The Akaike Information Criterion ----------------------------------------

# To avoid biased estimates, the Akaike information criterion introduces a penalty
# on complex models in order to choose a suitable model based on a bias-corrected
# risk evaluation.
pen <- 2 * (3 * ncomp - 1)
ll <- sapply(my_fit, function(x) x$loglik)
AIC <- -2 * ll + 2 * pen
emprisk_scaled <- rescale(-ll, int.out = range(AIC))$x.res

# Plot the Akaike scores across the possible numbers of components.
plot(ncomp, AIC, xlab = "Number of Components", ylab = "AIC Score",
     type = "l", lwd = 4, col = "orchid")
points(ncomp, AIC, pch = 21, bg = "pink")
j_aic <- ncomp[which.min(AIC)] # Find the most suitable number of components.
points(j_aic, AIC[j_aic], pch = 1, cex = 2, col = "orchid")
lines(emprisk_scaled, col = rgb(0, 0, 0, .1), lwd = 4)
lines(emprisk_scaled, col = rgb(0, 0, 0, .2), lwd = 4, lty = 3)
legend("bottomright", c("AIC Score", "Empirical Risk"), lwd = 4, 
       col = c("orchid", rgb(0, 0, 0, .2)), bty = "n", cex = .7)

# Fit the dataset using the a Mixture of Gaussians with j = j_aic components and
# plot the result.
act <- my_fit[[j_aic]]
curve(dmixnorm(x, mean = act$parameters$mean, 
                sd = sqrt(act$parameters$variance$sigmasq),
                pro = act$parameters$pro),
      from = min(gal) - 1, to = max(gal) + 1,
      xlab = "Velocity of Galaxy (m/s)", ylab = "Density",
      main = paste("MoG with j =", act$G, "Components"),
      # n = 501, sub = paste("Plot-Grid: ", 501, "Points"),
      n = 50001, sub = paste("Plot-Grid: ", 50001, "Points"),
      # ylim = c(0, 20)
      )
col_bar <- viridis(act$G, alpha = .4)
col_pt <- viridis(act$G)
jump <- seq(0, .05, length.out = act$G)
idx <- order(sqrt(act$parameters$variance$sigmasq), decreasing = T)
low <- act$parameters$mean - 2 * sqrt(act$parameters$variance$sigmasq)
upp <- act$parameters$mean + 2 * sqrt(act$parameters$variance$sigmasq)
segments(low[idx], jump, upp[idx], jump,
         col = col_bar, lwd = 4)
points(act$parameters$mean[idx], jump, pch = 21, bg = col_pt)

# Add a histogram representing the data points.
hist(gal, prob = T, border = rgb(0, 0, 0, .01), col = rgb(0, 0, 0, .1), 
     breaks = 40, add = T)
rug(gal, col = "black", lwd = 1)

# Cross-Validation --------------------------------------------------------

# Assuming a dataset contains an even number of data points, a cross-validation
# technique splits the dataset into a training set, which is used to find the
# maximum likelihood estimator for each model, and a testing set, which is used
# to evaluate the resulting fit using a cross-validation estimator.
set.seed(2134) # For reproducibility.
tr_idx <- sort(sample(1:n, 0.6 * n, replace = F)) # 60% of the dataset will make up the training set.
gal_tr <- gal[tr_idx]
gal_te <- gal[-tr_idx]

# Visualize the data distribution with the training-testing split.
hist(gal, prob = T, breaks = 40,
     main = " ", xlab = "Velocity of Galaxy (m/s)",
     border = "white")
lines(density(gal), lwd = 5, col = rgb(.4, .1, .6, .5))
box()
rug(gal_tr, col = "black", lwd = 2)
rug(gal_te, col = "purple", lwd = 2, side = 3)
legend("topleft", c("Train", "Validation"), lwd = 3,
       col = c("black", "purple"), bty = "n", cex = .7)

# Use the training set to perform maximum likelihood estimation.
# Note: For simplicity, the log-likelihood function is used for this distribution.
loglike_mix <- function(x, mean, sd, pro) sum(log(dmixnorm(x, mean = mean, sd = sd, pro = pro)))
my_tr <- lapply(ncomp, function(x) Mclust(gal_tr, G = x, model = "V"))

# Use the testing set to compute the log-likelihood for each number of components,
# which is used to evaluate the resulting fit using a sample splitting score.
ll_te <- sapply(my_tr, function(x) loglike_mix(gal_te, 
                                               mean = x$parameters$mean,
                                               sd = sqrt(x$parameters$variance$sigmasq),
                                               pro = x$parameters$pro))
cv_score <- -ll_te

# Compute the (scaled) empirical risk on the training set.
ll_tr  <- sapply(my_tr, function(x) x$loglik)
emprisk_scaled <- rescale(-ll_tr, int.out = range(cv_score))$x.res

# Plot the sample splitting scores across the possible number of components.
plot(ncomp, cv_score, xlab = "Number of Components", ylab = "Sample-Splitting Score",
     type = "l", lwd = 4, col = "orange")
points(ncomp, cv_score, pch = 21, bg = "red")
j_cv <- ncomp[which.min(cv_score)]  # Find the most suitable number of components.
points(j_cv, cv_score[j_cv], pch = 1, cex = 2, col = "orange")
lines(emprisk_scaled, col = rgb(0, 0, 0, .1), lwd = 4)
lines(emprisk_scaled, col = rgb(0, 0, 0, .2), lwd = 4, lty = 3)
legend("bottomright", c("SS Score", "Empirical Risk"), lwd = 4, 
       col = c("orange", rgb(0, 0, 0, .2)), bty = "n", cex = .7)

# Fit the dataset using the a Mixture of Gaussians with j = j_cv components and
# plot the result.
act <- my_fit[[j_cv]]
curve( dmixnorm(x, mean = act$parameters$mean, 
                sd = sqrt(act$parameters$variance$sigmasq),
                pro = act$parameters$pro), 
       from = min(gal) - 1, to = max(gal) + 1,
       xlab = "Velocity of Galaxy (m/s)", ylab = "Density",
       main = paste("MoG with j =", act$G, "Components"),
       # n = 501, sub = paste("Plot-Grid: ", 501, "Points"),
       n = 50001, sub = paste("Plot-Grid: ", 50001, "Points"),
       # ylim = c(0, 20)
       )
col_bar <- viridis(act$G, alpha = .4)
col_pt <- viridis(act$G)
jump <- seq(0, .05, length.out = act$G)
idx <- order(sqrt(act$parameters$variance$sigmasq), decreasing = T)
low <- act$parameters$mean - 2 * sqrt(act$parameters$variance$sigmasq)
upp <- act$parameters$mean + 2 * sqrt(act$parameters$variance$sigmasq)
segments(low[idx], jump, upp[idx], jump,
         col = col_bar, lwd = 4)
points(act$parameters$mean[idx], jump, pch = 21, bg = col_pt)

# Add a histogram representing the data points and include the training-testing
# split as well.
hist(gal, prob = T, border = rgb(0, 0, 0, .01), col = rgb(0, 0, 0, .1), 
     breaks = 40, add = T)
rug(gal_tr, col = "black",  lwd = 1)
rug(gal_te, col = "purple", lwd = 1, side = 3)
legend("topleft", c("Train", "Validation"), lwd = 3,
       col = c("black", "purple"), bty = "n", cex = .7)