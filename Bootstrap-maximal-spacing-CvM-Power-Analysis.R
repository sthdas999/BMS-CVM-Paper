
###############################################################
# ASYMPTOTIC POWER CALCULATION UNDER LOCAL ALTERNATIVES
# Bootstrap Maximal Spacing Cramer-von Mises Test
#
# Based on:
# Section 5: Asymptotic Null Distribution
# Section 6: Local Alternatives and Asymptotic Power
#
# Theoretical statistic:
# T_inf(theta) = sum_{k=1}^r lambda_k (Z_k + theta*a_k)^2
#
# Z_k ~ iid N(0,1)
###############################################################

rm(list = ls())

###############################
# 1. Simulation specifications
###############################

set.seed(20261210)

alpha <- 0.05

# Number of Monte Carlo replications
N_MC <- 100000

# Number of positive eigenvalues
# Replace these illustrative values with estimated eigenvalues
# from the covariance operator in Section 4.

lambda <- c(2.40, 1.65, 1.10, 0.75, 0.40,
            0.22, 0.12, 0.06)

# Spectral direction of local alternatives
# Replace with the scientifically/model-motivated drift direction.

a <- c(1.00, 0.80, 0.60, 0.45,
       0.30, 0.20, 0.12, 0.08)

# Tuning parameter values
theta_grid <- seq(0, 10, 0.5)

###############################
# 2. Validate the inputs
###############################

stopifnot(
  length(lambda) == length(a),
  length(lambda) >= 1,
  all(is.finite(lambda)),
  all(lambda > 0),
  all(is.finite(a)),
  all(is.finite(theta_grid)),
  all(theta_grid >= 0),
  N_MC > 1000,
  alpha > 0,
  alpha < 1
)

r <- length(lambda)

###############################
# 3. Generate Gaussian variables
###############################

# Each row corresponds to one Monte Carlo replication.
# Each column corresponds to one spectral component.

Z <- matrix(
  rnorm(N_MC * r),
  nrow = N_MC,
  ncol = r
)

###############################
# 4. Null distribution
###############################

# Under H0: theta = 0
#
# T_inf(0) = sum lambda_k Z_k^2

T_null <- as.vector(
  (Z^2) %*% lambda
)

# Upper-tail critical value
critical_value <- as.numeric(
  quantile(T_null, probs = 1 - alpha, type = 8)
)

cat("\n====================================\n")
cat("NULL CALIBRATION\n")
cat("====================================\n")

cat("Significance level:", alpha, "\n")
cat("Number of positive eigenvalues:", r, "\n")
cat("Critical value:", critical_value, "\n")
cat("Empirical null rejection probability:",
    mean(T_null > critical_value), "\n")

###############################
# 5. Function for alternative
###############################

calculate_power <- function(theta, Z, lambda, a,
                            critical_value) {
  
  # Spectral drift coefficients
  eta <- theta * a
  
  # Noncentral weighted chi-square statistic
  T_alt <- as.vector(
    ((sweep(Z, 2, eta, FUN = "+"))^2) %*% lambda
  )
  
  # Rejection indicators
  rejection <- as.integer(T_alt > critical_value)
  
  # Estimated asymptotic power
  power <- mean(rejection)
  
  # Monte Carlo standard error
  MCSE <- sqrt(power * (1 - power) / length(rejection))
  
  # Theoretical mean of the limiting statistic
  theoretical_mean <- sum(lambda * (1 + eta^2))
  
  # Theoretical variance
  theoretical_variance <- sum(
    2 * lambda^2 * (1 + 2 * eta^2)
  )
  
  return(data.frame(
    theta = theta,
    power = power,
    MCSE = MCSE,
    mean = theoretical_mean,
    variance = theoretical_variance
  ))
}

###############################
# 6. Power calculation
###############################

power_results <- do.call(
  rbind,
  lapply(
    theta_grid,
    calculate_power,
    Z = Z,
    lambda = lambda,
    a = a,
    critical_value = critical_value
  )
)

###############################
# 7. Display results
###############################

cat("\n====================================\n")
cat("ASYMPTOTIC POWER RESULTS\n")
cat("====================================\n")

print(
  transform(
    power_results,
    power = round(power, 4),
    MCSE = round(MCSE, 5),
    mean = round(mean, 4),
    variance = round(variance, 4)
  ),
  row.names = FALSE
)

###############################
# 8. Power table
###############################

power_table <- data.frame(
  Tuning_Parameter = power_results$theta,
  Asymptotic_Power = power_results$power,
  Monte_Carlo_SE = power_results$MCSE,
  Lower_95 = pmax(
    0,
    power_results$power - 1.96 * power_results$MCSE
  ),
  Upper_95 = pmin(
    1,
    power_results$power + 1.96 * power_results$MCSE
  )
)

print(power_table, row.names = FALSE)

###############################
# 9. Plot asymptotic power
###############################

plot(
  power_results$theta,
  power_results$power,
  type = "b",
  pch = 19,
  lwd = 2,
  xlab = expression(theta),
  ylab = "Asymptotic Power",
  main = "Asymptotic Power under Local Alternatives",
  ylim = c(0, 1)
)

abline(h = alpha, lty = 2)

###############################
# 10. Save simulation results
###############################

write.csv(
  power_table,
  file = "Asymptotic_Power_Results.csv",
  row.names = FALSE
)

cat("\nSimulation completed successfully.\n")
cat("Results saved as Asymptotic_Power_Results.csv\n")
###############################################################
