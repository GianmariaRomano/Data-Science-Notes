# Lab Session 08 - Multivariate Distributions -----------------------------

install.packages(c("mnormt", "mvtnorm", "plotly", "rgl", "misc3d", "viridis", "car"))
library(mnormt)
library(viridis)
library(plotly)
library(rgl)
library(car)

# Operations on Matrices --------------------------------------------------

xx <- c(45, 23, 21, 22, 40)
yy <- c(15, 20, 11, 25, 8)
oo <- cbind(xx, yy)

# Extract elements from oo.
oo[1, ] # First row of oo.
oo[, 1] # First column of oo.
oo[c(1, 3), 1] # Take

# Inspect the structure of oo.
attributes(oo)
dimnames(oo)
colnames(oo)
rownames(oo)

# Perform operations on matrices.
set.seed(13411) # For reproducibility.
A <- matrix(c(0, 1), 5, 3, byrow = FALSE)
B <- matrix(c(0, 1), 5, 3, byrow = FALSE)
R <- matrix(rnorm(5 * 3), 5, 3) # Sample values from a standard Gaussian distribution.
A * R # Element-wise product.
A - R
A + R
R^2 # Multiply R by itself.
sin(A) # Apply the sine transformation to each entry of A.
A %*% t(R) # Matrix multiplication, which requires compatible dimensions.

# Look at more advanced commands.
?det
?solve
?eigen
?svd

# The Bivariate Normal Distribution ---------------------------------------

?dmnorm
f <- function(x, y, mu, sigma) dmnorm(cbind(x, y), mu, sigma)

# Create a bivariate normal distribution using centered and isotropic parameters.
mu <- c(0, 0)
sigma <- matrix(c(1, 0, 0, 1), ncol = 2, nrow = 2, byrow = FALSE)
x <- seq(-4, 4, 0.1)
y <- seq(-4, 4, 0.1)
z <- outer(x, y, f, mu = mu, sigma = sigma)

# Plot the distribution, using both a contour plot and a 3D plot.
# Note: It is also possible to create plots using the plotly library.
par(pty = "s")
image(x, y, z, col = inferno(100),
      asp = 1,
      xlab = expression(x[1]),
      ylab = expression(x[2]))
contour(x, y, z, col = "orange", add = T)
persp(x, y, z,
      theta = 135, phi = 30,
      col = "orchid",
      ltheta = -120, shade = 0.75,
      border = NA, box = FALSE)

# Simulate samples from various bivariate normal distributions.
set.seed(2134)
M <- 1000

# Bivariate normal distribution using centered and isotropic parameters.
mu <- c(0, 0)
sigma1 <- 2 * matrix(c(1, 0, 0, 1), 2, 2)
x <- seq(-4, 4, 0.1)
y <- seq(-4, 4, 0.1)
z1 <- outer(x, y, f, mu = mu, sigma = sigma1)

p1 <- plot_ly(x = ~x, y = ~y, z = ~z1, 
              opacity = 0.98, 
              type = "surface") 
p1

plot(rmnorm(M, mu, sigma1),
     pch = ".", cex = 2.5,
     xlab = "", ylab = "",
     asp = 1, axes = F)
points(mu[1], mu[2], pch = "x", cex = 3, col = "red")

# Bivariate normal distribution using different variances along the two dimensions.
mu <- c(0, 0)
sigma1b <- matrix(c(1, 0, 0, 4), 2, 2)
x <- seq(-4, 4, 0.1)
y <- seq(-4, 4, 0.1)
z1b <- outer(x, y, f, mu = mu, sigma = sigma1b)

p1b <- plot_ly(x = ~x, y = ~y, z = ~z1b, 
               opacity = 0.98, 
               type = "surface") 
p1b

plot(rmnorm(M, mu, sigma1b),
     pch = ".", cex = 2.5,
     xlab = "", ylab = "",
     asp = 1, axes = F)
points(mu[1], mu[2], pch = "x", cex = 3, col = "red")

# Bivariate normal distribution with zero mean and non-isotropic variances with non-zero correlation.
mu <- c(0, 0)
# sigma2 <- matrix(c(1, -0.60, -0.60, 1), 2, 2)
sigma2 <- matrix(c(1, 0.60, 0.60, 1), 2, 2)
x <- seq(-4, 4, 0.1)
y <- seq(-4, 4, 0.1)
z2 <- outer(x, y, f, mu = mu, sigma = sigma2)

p2 <- plot_ly(x = ~x, y = ~y, z = ~z2,
              opacity = 0.98,
              type = "surface")
p2

plot(rmnorm(M, mu, sigma2),
     pch = ".", cex = 2.5,
     xlab = "", ylab = "",
     asp = 1, axes = F)
points(mu[1], mu[2], pch = "x", cex = 3, col = "red")

# Normalizing a Multivariate Gaussian Vector ------------------------------

norm_vec <- function(x) x / sqrt(sum(x^2))

# Simulate samples from a three-dimensional normal distribution.
set.seed(4133)
M <- 2500
mu <- c(0, 0, 0)
sigma1 <- diag(rep(1, 3)) # Isotropic covariance matrix.
sigma2 <- matrix(c(1, 2, 0, 2, 5, 0.5, 0, 0.5, 3), 3, 3) # Generic covariance matrix.

# Simulate samples from the first distribution.
x1 <- rmnorm(M, mu, sigma1)
x1.n <- t(apply(x1, 1, norm_vec)) # Normalize the sample.
spheres3d(0, 0, 0, lit = FALSE, color = "white")
spheres3d(0, 0, 0, radius = 1.01, lit = FALSE, color = "black", front = "lines")
spheres3d(x1.n[,1], x1.n[,2], x1.n[,3],
          col = "red", radius = 0.02)
# rgl.snapshot("sphere_unif.png") # Save the plot.

# Simulate samples from the second distribution.
x2 <- rmnorm(M, mu, sigma2)
x2.n <- t(apply(x2, 1, norm_vec))
spheres3d(0, 0, 0, lit = FALSE, color = "white")
spheres3d(0, 0, 0, radius = 1.01, lit = FALSE, color = "black", front = "lines")
spheres3d(x2.n[,1], x2.n[,2], x2.n[,3],
          col = "red", radius = 0.02)
# rgl.snapshot("sphere_unif.png") # Save the plot.

# Principal Component Analysis --------------------------------------------

# Initialize a centroid vector and a covariance matrix.
ctr <- c(0, 0)
A <- matrix(c(5, -2, -2, 5), 2, 2)

# Perform a spectral decomposition on the covariance matrix.
eigDec <- eigen(A)
eigVal <- eigDec$values # Eigenvalues.
eigVec <- eigDec$vectors # Eigenvectors.
eigScl <- eigVec %*% diag(sqrt(eigVal)) # Scaled eigenvectors.

# Visualize the results of the spectral decomposition.
xMat <- rbind(ctr[1] + eigScl[1, ], ctr[1] - eigScl[1, ])
yMat <- rbind(ctr[2] + eigScl[2, ], ctr[2] - eigScl[2, ])

par(mfrow = c(2,1))

# Plot the original and principal axes.
ellipse(ctr, shape = A, radius = 0.98, 
        col = rgb(.85, .44, .84, .5), 
        lty = 1, lwd = 6,
        draw = TRUE, add = FALSE, asp = 1)
matlines(xMat, yMat, lty = 1, lwd = 2, col = rgb(.50, 0, .50, .7))

# Rotation.
ellipse(ctr, shape = diag(eigVal), radius = 0.98, 
        col = rgb(.85, .44, .84, .5), 
        lty = 1, lwd = 6,
        draw = TRUE, add = FALSE, asp = 1)
par(mfrow = c(1,1))

# dev.off() # To save the plot.