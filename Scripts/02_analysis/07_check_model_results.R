~~~~~~~~~~~~~~~~~~~~~~~~~
# DDA model analysis ----
~~~~~~~~~~~~~~~~~~~~~~~~~

#-------------- INDEX

#      1. (R)  Libraries
#      2. (R)  Load data 
#      3. (R)  Gelman and Rubin's convergence diagnostic


#      1. (R) Libraries ----              

library(coda)
library(nlist)


#      2. (R) Load data ----

load("Outputs/02_analysis/06_dda_dna_all_sp_nothresh.Rdata")

#      3. (R)  Gelman and Rubin's convergence diagnostic ----

# Gelman and Rubin's convergence diagnostic where potential scale reduction factor (Point est.) should be lower than 1.1 for a good convergence (Gelman & Rubin, 1992).
# Gelman, A., & Rubin, D. B. (1992). Inference from Iterative Simulation Using Multiple Sequences. Statistical Science, 7(4). https://doi.org/10.1214/ss/1177011136
# Define the function of Gelman and Rubin's convergence diagnostic which accepts parameters having identical trajectories to other parameters such as dda and b parameters for categorical variables, which means are forced to be 0.

Gelman.Diag <- function(x, confidence = 0.95){
  n.iter <- coda::niter(x)
  n.chain <- coda::nchain(x)
  n.var <- coda::nvar(x)
  xnames <- coda::varnames(x)
  x <- lapply(x, as.matrix)
  S2 <- array(sapply(x, var, simplify = TRUE),
              dim = c(n.var, n.var, n.chain)
  )
  W <- apply(S2, c(1, 2), mean)
  xbar <- matrix(sapply(x, apply, 2, mean, simplify = TRUE),
                 nrow = n.var, ncol = n.chain)
  B <- n.iter * var(t(xbar))
  emax <- 1
  mpsrf <- sqrt((1 - 1/n.iter) + (1 + 1/n.var) * emax/n.iter)
  
  w <- diag(W)
  b <- diag(B)
  s2 <- matrix(apply(S2, 3, diag), nrow = n.var, ncol = n.chain)
  muhat <- apply(xbar, 1, mean)
  var.w <- apply(s2, 1, var)/n.chain
  var.b <- (2 * b^2)/(n.chain - 1)
  cov.wb <- (n.iter/n.chain) * diag(var(t(s2), t(xbar^2)) - 2 *
                                      muhat * var(t(s2), t(xbar)))
  V <- (n.iter - 1) * w/n.iter + (1 + 1/n.chain) * b/n.iter
  var.V <- ((n.iter - 1)^2 * var.w + (1 + 1/n.chain)^2 * var.b +
              2 * (n.iter - 1) * (1 + 1/n.chain) * cov.wb)/n.iter^2
  df.V <- (2 * V^2)/var.V
  df.adj <- (df.V + 3)/(df.V + 1)
  B.df <- n.chain - 1
  W.df <- (2 * w^2)/var.w
  R2.fixed <- (n.iter - 1)/n.iter
  R2.random <- (1 + 1/n.chain) * (1/n.iter) * (b/w)
  R2.estimate <- R2.fixed + R2.random
  R2.upper <- R2.fixed + qf((1 + confidence)/2, B.df, W.df) *
    R2.random
  psrf <- cbind(sqrt(df.adj * R2.estimate), sqrt(df.adj * R2.upper))
  dimnames(psrf) <- list(xnames, c("Point est.", "Upper C.I."))
  out <- list(psrf = psrf, mpsrf = mpsrf, B = B, W = W) #added ph
  class(out) <- "gelman.diag"
  return( out )
}

# dda.sp and dda.site are in the logit scale, and does not suit for Gelman and Rubin's convergence diagnostic. Instead, examine linear.dda.sp and linear.dda.site for convergence. To inspect dda value itself, dda.sp and dda.site are intuitive as dda ranges 0-1.
Params <- Params[which(Params!="dda.sp"&Params!="dda.site")]

# calculation of Gelman and Rubin's convergence diagnostic
gelm.dig<- Gelman.Diag(posterior.samples)

# print largest R-hat value
max(gelm.dig$psrf[,2])

# Plots of posterior distributions along sampling iteration and their density distributions.
plot(posterior.samples, ask=T) 

# Statistics of posterior distributions
summary(posterior.samples, ask=T) 

