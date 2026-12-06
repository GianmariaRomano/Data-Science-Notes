# Lab Session 10 - Convergence --------------------------------------------

install.packages("mixtools")
library(mixtools)

# Convergence of a Bernoulli Population -----------------------------------

# Plot the Ber(0.6) population.
# Note: On R, it is possible to represent a Ber(p) population by sampling from
#       a Bin(1, p) population.
plot(0:1, dbinom(0:1, 1, 0.6), type = "h", xlab = "", ylab = "", xaxt = "n",
     lty = 3, lwd = 5, col = rgb(0, 0, 0, 0.4), ylim = c(0, 1))
points(0:1, dbinom(0:1, 1, 0.6), pch = 21,
       bg = rgb(0.9, 0.4, 0.8, 0.7), cex = 1.4)
axis(1, 0:1, c("M", "F"))

# Apply the weak law of large numbers.
M = 10000 # Note: A finite sample size only gives an approximation of the true value.
n <- c(1, 2, 4, 9, 16, 400) # Test various sample sizes.
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

for (i in 1:length(n)){
  for (j in 1:M){
    # Draw n independent and identically distributed samples from the Ber(0.6) population.
    dd <- rbinom(n[i], 1, 0.6)
    avg.mat[j, i] <- mean(dd) # Evaluate an instance of the sample mean.
  }
  tt <- prop.table(table(avg.mat[, i]))
  plot(as.numeric(names(tt)), as.numeric(tt), type = "h", xlab = "", ylab = "",
       xlim = c(0,1), 
       # ylim = c(0,1), 
       main = paste("n =", n[i]))
  abline(v = 0.6, lty = 3, col = rgb(.9, .4, .8, .7), lwd = 3)
  box()
}
par(mfrow = c(1,1))
head(avg.mat)

# Apply the central limit theorem.
M = 10000
n <- c(1, 2, 4, 9, 16, 400)
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

for (i in 1:length(n)){
  for (j in 1:M){
    # Draw n independent and identically distributed samples from the Ber(0.6) population.
    dd <- rbinom(n[i], 1, .6)
    avg.mat[j, i] <- mean(dd) # Evaluate an instance of the sample mean.
  }
  tt <- scale(avg.mat[,i], center = 0.6, scale = sqrt(0.6 *0.4 / n[i]))
  hist(tt, prob = T, col = rgb(.9, .4, .8, .7), border = "white", 
       xlab = "", main = paste("n =", n[i]), xlim = c(-4,4))
  curve(dnorm(x), add = T, col = rgb(.6, .2, .9, .7), lwd = 4)
  rug(tt, col = rgb(0, 0, 0, .05))
  box()
}
par(mfrow = c(1,1))
head(avg.mat)

# Convergence of a Gamma Population ---------------------------------------

# Plot the Gamma(2, 1) population.
curve(dgamma(x, 2, 1), from = 0, to = 8, n = 500, 
      col = rgb(.6, .2, .9, .7), lwd = 4, xlab = "", ylab = "")
n = 10000
data_gamma = rgamma(n, 2, 1)
h <- hist(data_gamma, prob = T, col = rgb(.9, .4, .8, .7), border = "white", xlab = "", main = "")
curve(dgamma(x, 2, 1), from = 0, to = 8, n = 500, 
      col = rgb(.6,.2,.9,.7), lwd = 4, add = T)
rug(data_gamma, col = rgb(0, 0, 0, .05))
abline(v = 2 / 1, col = rgb(0, 0, 0, .5), lty = 3, lwd = 4) # Population mean.
box()

# Apply the weak law of large numbers.
M = 10000
n = c(1, 2, 4, 9, 16, 400)
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

for (i in 1:length(n)){
  for (j in 1:M){
    # Draw n independent and identically distributed samples from the Gamma(2, 1) population.
    dd <- rgamma(n[i], 2, 1)
    avg.mat[j, i] <- mean(dd) # Evaluate an instance of the sample mean.
  }
  hist(avg.mat[,i], prob = T, col = rgb(.9, .4, .8, .7), border = "white", 
       xlab = "", main = paste("n =", n[i]), xlim = c(0, 8))
  suppressWarnings(rug(avg.mat[,i], col = rgb(0, 0, 0, .05)) )
  abline(v = 2 * 1, col = rgb(0, 0, 0, .5), lty = 3, lwd = 4)
  box()
}
par(mfrow = c(1,1))
head(avg.mat)

# Apply the central limit theorem.
M = 10000
n <- c(1, 2, 4, 9, 16, 400)
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

par(mfrow = c(2,3))
for (i in 1:length(n)){
  for (j in 1:M){
    dd <- rgamma(n[i], 2, 1)
    avg.mat[j, i] <- mean(dd)
  }
  tt <- scale(avg.mat[,i], center = 2 * 1, scale = sqrt(2 * (1^2) / n[i]))
  hist(tt, breaks = 50, prob = T, col = rgb(.9, .4, .8, .7), border = "white", 
       main = paste("n =", n[i]), xlab = "", xlim = c(-4, 4))
  curve(dnorm(x), add = T, col = rgb(.6, .2, .9, .7), lwd = 4)
  suppressWarnings( rug(tt, col = rgb(0, 0, 0, .05)) )
  box()
}
par(mfrow = c(1,1))
head(avg.mat)

# Convergence of a Gaussian Mixture ---------------------------------------

# Plot the population.
curve(0.6 * dnorm(x, 160, 4) + 0.4 * dnorm(x, 175, 4), from = 140, to = 200, n = 500, 
      col = rgb(.6, .2, .9, .7), lwd = 4, xlab = "", ylab = "")
n = 10000
data_gm = rnormmix(n, lambda = c(.6, .4), mu = c(160, 175), sigma = c(4, 4))
hist(data_gm, prob = T, col = rgb(.9, .4, .8, .7), border = "white", xlab = "", main = "")
curve(0.6 * dnorm(x, 160, 4) + 0.4 * dnorm(x, 175, 4), from = 140, to = 200, n = 500, 
      col = rgb(.6, .2, .9, .7), lwd = 4, add = T)
rug(data_gm, col = rgb(0, 0, 0, .05))
abline(v = 0.6 * 160 + 0.4 * 175, col = rgb(0, 0, 0, .5), lty = 3, lwd = 4) # Population mean.
box()

# Apply the weak law of large numbers.
M = 10000
n <- c(1, 2, 4, 9, 16, 400)
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

for (i in 1:length(n)){
  for (j in 1:M){
    # Draw n random samples from the Gaussian mixture.
    dd <- rnormmix(n[i], lambda = c(.6, .4), mu = c(160, 175), sigma = c(4, 4))
    avg.mat[j, i] <- mean(dd)
  }
  hist(avg.mat[,i], prob = T, col = rgb(.9, .4, .8, .7), border = "white", 
       xlab = "", main = paste("n =", n[i]), xlim = c(140, 200))
  rug(avg.mat[,i], col = rgb(0, 0, 0, .05))
  abline(v = 0.6 * 160 + 0.4 * 175, col = rgb(0, 0, 0, .5), lty = 3, lwd = 4)
  box()
}
par(mfrow = c(1,1))
head(avg.mat)

# Apply the central limit theorem.
M = 10000
n <- c(1, 2, 4, 9, 16, 400)
avg.mat <- matrix(NA, nrow = M, ncol = length(n))
colnames(avg.mat) <- paste("n =", n)
head(avg.mat)
par(mfrow = c(2, 3))

for (i in 1:length(n)){
  for (j in 1:M){
    dd <- rnormmix(n[i], lambda = c(.6, .4), mu = c(160, 175), sigma = c(4, 4))
    avg.mat[j,i] <- mean(dd)
  }
  mu <- 0.6 * 160 + 0.4 * 175
  s2 <- 0.6 * ((160 - mu)^2 + 4) + 0.4 * ((175 - mu)^2 + 4)
  tt <- scale(avg.mat[,i], center = mu, scale = sqrt(s2 / n[i]))
  hist(tt, breaks = 50, prob = T, col = rgb(.9, .4, .8, .7), border = "white", 
       main = paste("n =", n[i]), xlab = "", xlim = c(-4, 4))
  curve(dnorm(x), add = T, col = rgb(.6, .2, .9, .7), lwd = 4)
  suppressWarnings(rug(tt, col = rgb(0, 0, 0, .05)) )
  box()
}
par(mfrow = c(1,1))
head(avg.mat)