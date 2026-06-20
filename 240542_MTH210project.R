set.seed(3)

# =====================================================
# 1. Data
# =====================================================
x <- c(1.075,0.702,0.477,2.227,1.243,2.643,1.211,2.652,0.808,1.934,
       1.410,0.911,1.553,1.464,0.418,1.801,1.080,2.700,2.299,3.069,
       1.166,1.561,2.167,1.076,1.247)

n <- length(x)

# =====================================================
# 2. Initial Guess
# =====================================================
init_guess <- function(x){
  lambda0 <- 1 / mean(x)
  
  y <- 1 - exp(-lambda0 * x)
  m <- mean(y)
  
  if(m <= 0) m <- 0.1
  if(m >= 1) m <- 0.9
  
  alpha0 <- m / (1 - m)
  
  c(alpha0, lambda0)
}

# =====================================================
# 3. Log-likelihood
# =====================================================
loglik <- function(theta, x){
  alpha <- theta[1]
  lambda <- theta[2]
  
  if(alpha <= 0 || lambda <= 0) return(-Inf)
  
  temp <- 1 - exp(-lambda * x)
  temp[temp < 1e-12] <- 1e-12
  
  sum(log(alpha) + log(lambda) - lambda*x +
        (alpha-1)*log(temp))
}

# =====================================================
# 4. Score
# =====================================================
score <- function(theta, x){
  alpha <- theta[1]
  lambda <- theta[2]
  
  temp <- 1 - exp(-lambda * x)
  temp[temp < 1e-12] <- 1e-12
  
  c(
    sum(1/alpha + log(temp)),
    sum(1/lambda - x +
          (alpha-1)*(x*exp(-lambda*x)/temp))
  )
}

# =====================================================
# 5. Hessian
# =====================================================
hessian <- function(theta, x){
  alpha <- theta[1]
  lambda <- theta[2]
  
  temp <- 1 - exp(-lambda * x)
  temp[temp < 1e-12] <- 1e-12
  
  h11 <- -sum(1/alpha^2)
  
  term1 <- x*exp(-lambda*x)/temp
  term2 <- (x^2 * exp(-lambda*x))/(temp^2)
  
  h22 <- -sum(1/lambda^2 + (alpha-1)*term2)
  
  h12 <- sum(term1)
  
  matrix(c(h11, h12, h12, h22), 2, 2)
}

# =====================================================
# 6. Newton–Raphson (WITH HISTORY FOR TABLE 1)
# =====================================================
newton_raphson <- function(x, init, tol=1e-8, max_iter=50){
  
  theta <- init
  
  history <- data.frame(
    iter = 0,
    alpha = theta[1],
    lambda = theta[2],
    d_alpha = NA,
    d_lambda = NA
  )
  
  for(i in 1:max_iter){
    
    S <- score(theta, x)
    H <- hessian(theta, x)
    
    step <- solve(H, S)
    theta_new <- theta - step
    
    if(any(theta_new <= 0) || any(is.na(theta_new))) break
    
    d_alpha <- abs(theta_new[1] - theta[1])
    d_lambda <- abs(theta_new[2] - theta[2])
    
    history <- rbind(history,
                     data.frame(
                       iter = i,
                       alpha = theta_new[1],
                       lambda = theta_new[2],
                       d_alpha = d_alpha,
                       d_lambda = d_lambda
                     )
    )
    
    if(max(d_alpha, d_lambda) < tol){
      return(list(theta=theta_new, iter=i, history=history))
    }
    
    theta <- theta_new
  }
  
  list(theta=theta, iter=i, history=history)
}

# =====================================================
# 7. RUN MLE
# =====================================================
init <- init_guess(x)
nr <- newton_raphson(x, init)

alpha_hat <- nr$theta[1]
lambda_hat <- nr$theta[2]

cat("MLEs:\n")
cat("alpha =", alpha_hat, "\n")
cat("lambda =", lambda_hat, "\n")
cat("Iterations =", nr$iter, "\n\n")

# =====================================================
# 8. TABLE 1: ITERATION HISTORY
# =====================================================
cat("\n================ Table 1: Newton–Raphson ================\n")
print(nr$history)

# =====================================================
# 9. TABLE 2: MLE + SE + LOG-LIKELIHOOD
# =====================================================
H <- hessian(nr$theta, x)
Fisher <- -H + diag(1e-2,2)

cov_mat <- solve(Fisher)
se <- sqrt(pmax(diag(cov_mat), 1e-8))

cat("\n================ Table 2: MLE Results ================\n")
cat("Parameter   MLE     Std.Error\n")
cat("----------------------------------\n")
cat("alpha     ", round(alpha_hat,4), "  ", round(se[1],4), "\n")
cat("lambda    ", round(lambda_hat,4), "  ", round(se[2],4), "\n")
cat("----------------------------------\n")
cat("Log-Likelihood:", loglik(nr$theta, x), "\n\n")

# =====================================================
# 10. RANDOM GENERATOR
# =====================================================
r_sample <- function(alpha, lambda, n){
  u <- runif(n)
  u <- pmin(pmax(u,1e-12),1-1e-12)
  (-1/lambda)*log(1 - u^(1/alpha))
}

# =====================================================
# 11. BOOTSTRAP (R = 20)
# =====================================================
B <- 500
R <- 20

alpha_param <- matrix(NA, R, 2)
lambda_param <- matrix(NA, R, 2)

alpha_np <- matrix(NA, R, 2)
lambda_np <- matrix(NA, R, 2)

mean_alpha <- numeric(R)
mean_lambda <- numeric(R)

delta_alpha <- numeric(R)
delta_lambda <- numeric(R)

for(r in 1:R){
  
  boot_p <- matrix(NA, B, 2)
  boot_np <- matrix(NA, B, 2)
  
  # PARAMETRIC
  for(b in 1:B){
    
    x_star <- r_sample(alpha_hat, lambda_hat, n)
    
    res <- try(newton_raphson(x_star, init_guess(x_star)), silent=TRUE)
    
    if(!inherits(res,"try-error"))
      boot_p[b,] <- res$theta
  }
  
  boot_p <- na.omit(boot_p)
  
  if(nrow(boot_p) > 10){
    ci_a <- quantile(boot_p[,1], c(0.025,0.975))
    ci_l <- quantile(boot_p[,2], c(0.025,0.975))
    
    alpha_param[r,] <- ci_a
    lambda_param[r,] <- ci_l
    
    mean_alpha[r] <- mean(boot_p[,1])
    mean_lambda[r] <- mean(boot_p[,2])
    
    delta_alpha[r] <- diff(ci_a)
    delta_lambda[r] <- diff(ci_l)
  }
  
  # NON-PARAMETRIC
  for(b in 1:B){
    
    x_star <- sample(x, n, replace=TRUE)
    
    res <- try(newton_raphson(x_star, init_guess(x_star)), silent=TRUE)
    
    if(!inherits(res,"try-error"))
      boot_np[b,] <- res$theta
  }
  
  boot_np <- na.omit(boot_np)
  
  if(nrow(boot_np) > 10){
    alpha_np[r,] <- quantile(boot_np[,1], c(0.025,0.975))
    lambda_np[r,] <- quantile(boot_np[,2], c(0.025,0.975))
  }
}

# =====================================================
# 12. FINAL BOOTSTRAP RESULTS
# =====================================================
cat("\n================ BOOTSTRAP SUMMARY ================\n")

cat("\nParametric Bootstrap Means:\n")
cat("Alpha:", mean(mean_alpha), "\n")
cat("Lambda:", mean(mean_lambda), "\n\n")

cat("Mean CI Width (Δ):\n")
cat("Alpha:", mean(delta_alpha), "\n")
cat("Lambda:", mean(delta_lambda), "\n\n")

cat("================ AVERAGED CI ================\n")
cat("Parametric Alpha:", colMeans(alpha_param, na.rm=TRUE), "\n")
cat("Parametric Lambda:", colMeans(lambda_param, na.rm=TRUE), "\n\n")

cat("Non-Parametric Alpha:", colMeans(alpha_np, na.rm=TRUE), "\n")
cat("Non-Parametric Lambda:", colMeans(lambda_np, na.rm=TRUE), "\n")

