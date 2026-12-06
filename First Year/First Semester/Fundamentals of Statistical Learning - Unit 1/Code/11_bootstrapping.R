# Lab Session 11 - Bootstrapping ------------------------------------------

install.packages("corrplot")
suppressMessages(require(corrplot, quietly = T))
install.packages("plotrix")
suppressMessages(require("plotrix", quietly = T))
install.packages("igraph")
suppressMessages(require(igraph, quietly = T))

# Data Extaction ----------------------------------------------------------

data("airquality")
colnames(airquality)
rownames(airquality)

oz <- airquality[,"Ozone"]
?is.na
mean(is.na(oz)) # The proportion of missing values is around 24%.

# Handle missing values by specifying na.rm = T.
mean(oz, na.rm = T)
sd(oz, na.rm = T)
median(oz, na.rm = T)

# Extract the rows where all values are present.
air_clean <- airquality[complete.cases(airquality), ]
mean(is.na(air_clean))
dim(air_clean)

# Non-Parametric Bootstrapping --------------------------------------------

set.seed(12342113) # For reproducibility.

summary(oz)
hist(oz, prob = T, breaks = 25, main = "Ozone", xlab = "")
rug(oz)
lines(density(air_clean$Ozone), col = "blue", lwd = 4)

# Implement non-parametric bootstrapping as a Monte Carlo simulation.
B <- 1000 # A perfect bootstrap requires B = +Inf, but this is not feasible on a computer.

# Work on the pre-processed dataset.
n <- nrow(air_clean)

# Keep track of the bootstrap replicates.
boot_rep <- rep(NA, B)

for (b in 1:B){
  # Sample with replacement from the empirical cumulative distribution function.
  boot_idx <- sample(1:n, replace = T)
  boot_smp <- air_clean$Ozone[boot_idx]
  
  # Evaluate the estimator and store it as a bootstrap replicate.
  jnk <- mean(boot_smp)
  boot_rep[b] <- jnk
}

# Look at the bootstrap replicates.
head(boot_rep)
tail(boot_rep)

# Get a bootstrap estimate of the standard error.
sd(boot_rep)
sd(air_clean$Ozone)/sqrt(n)

# Check whether the empirical average is unbiased.
thetastar <- mean(air_clean$Ozone) # True value in the bootstrap world.
mean(boot_rep) - thetastar

# One can look at the sampling distribution of the estimator through bootstrapping.
# By the central limit theorem, the sampling distribution should be asymptoticaly normal.
hist(boot_rep, prob = T, main = "Bootstrapped Sampling Distribution")

# Bootstrapped Confidence Intervals ---------------------------------------

# Choose a nominal confidence level-
alpha <- 0.05

# Define the plug-in estimate for the learning target population mean
theta_hat <- mean(air_clean$Ozone)
theta_hat

# Compute the bootstrapped standard error for theta_hat.
se_boot <- sd(boot_rep)
se_boot

# Plot the distribution to compare it with interval estimates of the population mean.
hist(air_clean$Ozone, breaks = 20, xlab = "", main = "Ozone")

# Normal confidence interval.
CI_n <- theta_hat + c(-1, +1) * se_boot * 2 # For alpha = 0.05, -qnorm(alpha / 2) is approximately 2.
points(CI_n, c(0, 0), pch = 21, col = "black", bg = "deeppink", cex = 1)
abline(v = theta_hat, lty = 3, lwd = 2, col = "pink3")
points(theta_hat, 0, pch = 8, col = "pink", cex = 1)
round(CI_n, 2)

# Percentile confidence interval.
CI_p <- quantile(boot_rep, c(alpha / 2, 1 - (alpha / 2)))
points(CI_p, c(0, 0), pch = 21, cex = 1.5, 
       bg = rgb(.92, .27, .57, .4))
round(CI_p, 2)

# Pivotal confidence interval.
qq <- quantile(boot_rep, c(alpha / 2, 1 - (alpha / 2)))
CI_piv <- c(2 * theta_hat - qq[2], 2 * theta_hat - qq[1])
points(CI_piv, c(0,0), pch = 21, cex = 2, 
       bg = rgb(.92, .27, .57, .4))
round(CI_piv, 2)

# Note that the (unknown) distribution of the data, which can be learned using a
# histogram, is NOT the same as the sampling distribution of an estimator, which
# can be approximated via bootstrap or convergence.

# True data distribution.
hist(air_clean$Ozone, prob = T,
     breaks = 20, xlab = "", 
     main = "Ozone Observed Distribution")

# Bootstrapped sampling distribution.
hist(boot_rep, prob = T,
     breaks = 20, xlab = "",
     main = "Bootstrapped Sampling Distribution")

# Bootstrapped Correlation ------------------------------------------------

# Select two variables and work with them.
air_my <- air_clean[,c("Solar.R", "Temp")]
cor(air_my$Solar.R, air_my$Temp)
plot(air_my)

# Plot all the variables together, adding correlation coefficients between pairs
# of variables and single data distributions.
plot(air_clean) # Standard plot.

# Add histograms for each variable.
panel.hist <- function(x, ...)
{
  usr <- par("usr")
  par(usr = c(usr[1:2], 0, 1.5))
  h <- hist(x, plot = FALSE)
  breaks <- h$breaks
  nB <- length(breaks)
  y <- h$counts
  y <- y / max(y)
  rect(breaks[-nB], 0, breaks[-1], y, col = "cyan", ...)
}

# Add correlations between variables.
panel.cor <- function(x, y, digits = 2, prefix = "", cex.cor, ...)
{
  par(usr = c(0, 1, 0, 1))
  r <- abs(cor(x, y))
  txt <- format(c(r, 0.123456789), digits = digits)[1]
  txt <- paste0(prefix, txt)
  if(missing(cex.cor)) cex.cor <- 0.8 / strwidth(txt)
  text(0.5, 0.5, txt, cex = cex.cor * r)
}

pairs(air_clean, 
      lower.panel = panel.smooth, upper.panel = panel.cor,
      diag.panel = panel.hist,
      gap = 0, row1attop = FALSE)

# Alternative correlation plot.
corrplot(cor(air_clean))

# Construct an asymptotic confidence interval for the correlation coefficient.
jnk <- cor.test(air_my$Solar.R, air_my$Temp, conf.level = 0.95)
CI_asy <- c(jnk$conf.int[1], jnk$conf.int[2])
CI_asy

# Construct a bootstrap confidence interval for the correlation coefficient.
B <- 10000
boot_rep <- rep(NA, B)
for (b in 1:B){
  # Resample the indices with replacement.
  boot_idx <- sample(1:nrow(air_my), rep = T)
  # Extract and evaluate the bootstrap sample.
  boot_x <- air_my[boot_idx, ]
  boot_rep[b] <- cor(boot_x$Solar.R, boot_x$Temp)
}

# Compute a bootstrap estimate of the standard error.
se_boot <- sd(boot_rep)
se_boot

# Compute a bootstrap estimate of the bias.
truth_boot <- cor(air_my$Solar.R, air_my$Temp) # Plug-in estimate.
bias_boot <- mean(boot_rep) - truth_boot
bias_boot

# Get a bootstrap estimate of the mean squared error via bias-variance decomposition.
(se_boot)^2 + (bias_boot)^2

# Construct a bootstrapped normal confidence interval.
alpha <- 0.05

theta_hat <- cor(air_my$Solar.R, air_my$Temp)
CI_n <- theta_hat + c(-1, +1) * se_boot * qnorm(1- (alpha / 2))
round(rbind(CI_asy, CI_n), 2) # Compare the bootstrapped interval to the asymptotic one.

# Construct a bootstrapped percentile confidence interval.
CI_p <- quantile(boot_rep, c(alpha / 2, 1 - (alpha/2)))
round(rbind(CI_asy, CI_n, CI_p), 3) # Compare the percentile interval to the normal ones.

# Construct a bootstrapped pivotal confidence interval.
qq <- quantile(boot_rep, c(alpha / 2, 1 - (alpha / 2)))
CI_piv <- c(2 * theta_hat - qq[2], 2 * theta_hat - qq[1])
round(rbind(CI_asy, CI_n, CI_p, CI_piv), 3) # Compare the pivotal interval to the others.

# Perform the Z-transformation to ensure (asymptotic) normality.
h = function(x) 0.5 * log((1 + x) / (1 - x))
curve(h(x), -1, 1)
z_boot = h(boot_rep) - h(truth_boot) # Boostrapped pivot.

# Plot the bootstrapped pivot and the asymptotic distribution under the Z-transformation.
hist(z_boot, prob = T, main = "", 
     xlab = expression(h(hat(theta)[boot]) - h(hat(theta)[n])), 
     col = "orchid", border = "white")
curve(dnorm(x, 0, sqrt(1 / (n - 3))), add = TRUE,
      col = "purple", lwd = 4)

# The Bonferroni Correction -----------------------------------------------

# Extract the dataset.
air_my <- air_clean[, 1:4]
str(air_my)

# An association graph places an undirected edge between two vertices if and only
# if the association between the corresponding variables is over a chosen
# threshold eps.
# For this reason, a correlation graph can be estimated by constructing
# (1 - alpha) confidence intervals for each correlation coefficient and adding
# an edge if and only if an interval does not intersect [-eps, eps], suggesting
# that the association is indeed strong.

# However, this control only works locally.
# A simple adjustment is provided by the Bonferroni correction method.
# Assuming m parameters are considered, the idea is to build individual (1 - alpha / m)
# confidence intervals for each parameter so that, under repeated sampling, the
# probability of covering all true values will be (1 - alpha).

cor_mat <- cor(air_my)
round(cor_mat , 2)

# The dataset contains 4 variables and, potentially, 6 edges.
p <- ncol(air_my)
m = choose(p, 2)

# Construct m = 6 confidence intervals at level (1 - alpha / m), using the
# bootstrapped confidence intervals.
B <- 10000
n <- nrow(air_my)
boot_rep <- matrix(NA, nrow = B, ncol = m)
varpairs <- t(combn(names(air_my), 2)) # Use the transpose for visualization.
varpairs
namepairs <- apply(varpairs, MARGIN = 1, FUN = paste, collapse = "-") # Collapse by rows.
colnames(boot_rep) <- namepairs
head(boot_rep)

# Perform non-parametric bootstrapping.
set.seed(9622) # For reproducibility.
for (b in 1:B){
  boot_idx <- sample(1:n, replace = T)
  boot_smp <- air_my[boot_idx, ]
  jnk <- cor(boot_smp)
  boot_rep[b,] <- jnk[upper.tri(jnk)] # Store the bootstrap replicates in vectorized form.
}
round(head(boot_rep), 2)

# Construct unadjusted percentile intervals.
alpha = 0.05
CI_unadj <- apply(boot_rep, MARGIN = 2, FUN = quantile, 
                  c(alpha / 2, 1 - (alpha/2)))
t(round(CI_unadj, 2))

# Retrieve the Bonferroni adjusted and bootstrapped confidence intervals.
alpha_adj = alpha / m
alpha_adj
CI_adj <- apply(boot_rep, MARGIN = 2, FUN = quantile, 
                c(alpha_adj / 2, 1 - (alpha_adj/2)))
t(round(CI_adj,2))

# Compare and visualize the resulting confidence intervals.
round(rbind(CI_unadj, CI_adj), 3)
eps = 0.35

# Plot the unadjusted confidence intervals.
plotCI(x = 1:m, 
       y = cor_mat[upper.tri(cor_mat)],
       li = CI_unadj[1,], 
       ui = CI_unadj[2,],
       main = "Percentile CIs for the Correlation Coefficient",
       sub = paste("Threshold =", eps, " | Level:", 1-alpha, "(Unadjusted)"),
       ylab = "", xlab = "", ylim = c(-1, +1),
       xaxt = "n")
axis(side=1, at = 1:m, labels = colnames(CI_unadj),
     cex.axis = .7)
# Add a "death zone" based on the threshold.
abline(h = 0, lty = 3, lwd = 3, col = gray(.75))
polygon(c(1 - 1, m + 1, m + 1, 1 - 1),c(-eps,-eps, eps, eps), 
        col = rgb(1, 0, 0, .3),border = "red")

# Plot the Bonferroni adjusted confidence intervals.
plotCI(x = 1:m, 
       y = cor_mat[upper.tri(cor_mat)],
       li = CI_adj[1,], 
       ui = CI_adj[2,],
       main = "Percentile CIs for the Correlation Coefficient",
       sub = paste("Threshold =", eps, " | Level:", 1-alpha, "(Bonferroni Adjusted)"),
       ylab = "", xlab = "", ylim = c(-1, +1),
       xaxt = "n")
axis(side=1, at = 1:m, labels = colnames(CI_unadj),
     cex.axis = .7)
# Add a "death done" based on the threshold.
abline(h = 0, lty = 3, lwd = 3, col = gray(.75))
polygon(c(1 - 1, m + 1, m + 1, 1 - 1),c(-eps, -eps, eps, eps), 
        col = rgb(1, 0, 0, .3),border = "red")

# Visualize the marginal correlation graphs.
# Start by building the adjacency matrix for the unadjusted and adjusted cases.
int_chk <- function(interval, thr)
  # This function checks whether the confidence interval overlaps with [-thr, thr].
  (interval[2] < -thr) | (interval[1] > +thr)

# Apply a Boolean mask on the association graph for the unadjusted confidence intervals.
yes_edge <- apply(CI_unadj, 2, int_chk, eps)
yes_edge
A_unadj <- matrix(0, nrow = p, ncol = p, 
                  dimnames = dimnames(cor_mat))
A_unadj[lower.tri(A_unadj)] <- yes_edge
A_unadj <- A_unadj + t(A_unadj)
A_unadj

# Analyse the estimated association graph.
G_unadj <- graph_from_adjacency_matrix(A_unadj, mode = "undirected")

# Extract the vertex and edge set.
V(G_unadj)
E(G_unadj)
length(E(G_unadj))

# Plot the marginal correlation graph for the unadjusted confidence intervals.
plot(G_unadj, vertex.size = 50, vertex.color = rgb(0, 0, 1, .2),
     label.col = "black", curved = TRUE,
     main = "Marginal Correlation Graph \n (Bootstrapped Percentile CI)",
     sub = paste("Threshold =", eps, " | Level:", 1-alpha, "(Unadjusted)")
)

# Apply a Boolean mask on the association graph for the Bonferroni adjusted confidence intervals.
yes_edge <- apply(CI_adj, 2, int_chk, eps)
yes_edge
A_adj <-  matrix(0, nrow = p, ncol = p, 
                 dimnames = dimnames(cor_mat))
A_adj[lower.tri(A_adj)] <- yes_edge
A_adj <- A_adj + t(A_adj)
A_adj

# Analyse the estimated association graph-
G_adj <- graph_from_adjacency_matrix(A_adj, mode = "undirected")

# Extract the vertex and edge set.
V(G_adj)
E(G_adj)
length(E(G_adj))

# Plot the marginal correlation graph for the Bonferroni adjusted confidence intervals.
plot(G_adj, vertex.size = 50, vertex.color = rgb(0, 0, 1, .2),
     label.col = "black", curved = TRUE,
     main = "Marginal Correlation Graph \n (Bootstrapped Percentile CI)",
     sub = paste("Threshold =", eps, " | Level:", 1-alpha, "(Bonferroni Adjusted)")
)