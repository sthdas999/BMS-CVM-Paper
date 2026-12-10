
# ==============================================================
# REAL DATA ANALYSIS:
# Bootstrap Maximal Spacing Cramer-von Mises Independence Test
# UCI Combined Cycle Power Plant Dataset
# ==============================================================


# --------------------------------------------------------------
# 0. Required package
# --------------------------------------------------------------

if (!requireNamespace("readxl", quietly = TRUE)) {
  install.packages("readxl")
}

library(readxl)


# --------------------------------------------------------------
# 1. Retrieve and read the dataset
# --------------------------------------------------------------

# Specify the ZIP file location
zip_file <- "C:/Users/hp/Downloads/combined+cycle+power+plant.zip"

# Check whether the ZIP file exists
if (!file.exists(zip_file)) {
  stop("ZIP file not found. Please check the specified path.")
}

# Create extraction directory
extract_dir <- "C:/Users/hp/Downloads/CCPP_Extracted"

if (!dir.exists(extract_dir)) {
  dir.create(extract_dir, recursive = TRUE)
}

# Extract the Excel dataset
unzip(
  zip_file,
  files = "CCPP/Folds5x2_pp.xlsx",
  exdir = extract_dir,
  overwrite = TRUE
)

# Specify the extracted Excel file
data_file <- file.path(
  extract_dir,
  "CCPP",
  "Folds5x2_pp.xlsx"
)

# Check whether the extracted file exists
if (!file.exists(data_file)) {
  stop("Excel dataset could not be located after extraction.")
}

# Read the dataset
dat <- read_excel(data_file)

dat <- as.data.frame(dat)

# Remove incomplete observations, if any
dat <- na.omit(dat)

n <- nrow(dat)

cat("Dataset successfully loaded.\n")
cat("Number of observations:", n, "\n")
cat("Variables:", paste(names(dat), collapse = ", "), "\n")


# --------------------------------------------------------------
# 2. Maximal spacing for a bootstrap sample
#    This formulation accommodates ties in the original data.
# --------------------------------------------------------------

max_spacing_boot <- function(group, idx, n, ngroups) {
  
  counts <- tabulate(group[idx], nbins = ngroups)
  
  positive <- counts[counts > 0]
  
  if (length(positive) == 0) {
    stop("Empty bootstrap sample.")
  }
  
  boundary_left <- 1 + positive[1]
  
  boundary_right <- 1 + positive[length(positive)]
  
  if (length(positive) > 1) {
    
    internal <- positive[-length(positive)] +
      positive[-1]
    
  } else {
    
    internal <- numeric(0)
    
  }
  
  max(c(boundary_left, internal, boundary_right)) /
    (2 * (n + 1))
}


# --------------------------------------------------------------
# 3. Bootstrap maximal spacings
# --------------------------------------------------------------

bootstrap_spacings <- function(x, y, B) {
  
  n <- length(x)
  
  # Group equal observed values
  group_x <- match(x, sort(unique(x)))
  
  group_y <- match(y, sort(unique(y)))
  
  gx <- max(group_x)
  
  gy <- max(group_y)
  
  mx <- numeric(B)
  
  my <- numeric(B)
  
  for (b in seq_len(B)) {
    
    # Joint resampling of pairs
    idx <- sample.int(n, size = n, replace = TRUE)
    
    mx[b] <- max_spacing_boot(
      group_x, idx, n, gx
    )
    
    my[b] <- max_spacing_boot(
      group_y, idx, n, gy
    )
  }
  
  list(mx = mx, my = my)
}


# --------------------------------------------------------------
# 4. Bootstrap Cramer-von Mises statistic
# --------------------------------------------------------------

cvm_statistic <- function(mx, my) {
  
  B <- length(mx)
  
  Hxy <- numeric(B)
  
  Hx <- numeric(B)
  
  Hy <- numeric(B)
  
  for (j in seq_len(B)) {
    
    Hxy[j] <- mean(
      mx <= mx[j] & my <= my[j]
    )
    
    Hx[j] <- mean(mx <= mx[j])
    
    Hy[j] <- mean(my <= my[j])
    
  }
  
  T_B <- B * mean((Hxy - Hx * Hy)^2)
  
  return(T_B)
}


# --------------------------------------------------------------
# 5. Complete permutation-calibrated test
# --------------------------------------------------------------

max_spacing_test <- function(x, y, B, P = 999) {
  
  n <- length(x)
  
  # Observed statistic
  boot_obs <- bootstrap_spacings(x, y, B)
  
  T_obs <- cvm_statistic(
    boot_obs$mx,
    boot_obs$my
  )
  
  # Permutation statistics
  T_perm <- numeric(P)
  
  for (p in seq_len(P)) {
    
    # Permute Y relative to X
    perm <- sample.int(n)
    
    y_perm <- y[perm]
    
    # Fresh bootstrap resampling for each permutation
    boot_perm <- bootstrap_spacings(
      x, y_perm, B
    )
    
    T_perm[p] <- cvm_statistic(
      boot_perm$mx,
      boot_perm$my
    )
  }
  
  # Plus-one permutation p-value
  p_value <- (
    1 + sum(T_perm >= T_obs)
  ) / (P + 1)
  
  list(
    B = B,
    T_obs = T_obs,
    p_value = p_value,
    T_perm = T_perm
  )
}


# --------------------------------------------------------------
# 6. Real-data independence tests
# --------------------------------------------------------------

set.seed(20261210)

# Different bootstrap resample sizes
B_values <- c(100, 250, 500)

# Number of permutation replications
P <- 999

# Environmental predictors
predictors <- c("AT", "V", "AP", "RH")

# Response variable
response <- "PE"

# Check required columns
required_columns <- c(predictors, response)

if (!all(required_columns %in% names(dat))) {
  stop("One or more required variables are missing from the dataset.")
}

results <- list()

counter <- 1

for (variable in predictors) {
  
  cat("\n--------------------------------------\n")
  
  cat("Testing:", variable, "and", response, "\n")
  
  cat("--------------------------------------\n")
  
  x <- dat[[variable]]
  
  y <- dat[[response]]
  
  for (B in B_values) {
    
    cat("\nBootstrap resample size B =", B, "\n")
    
    ans <- max_spacing_test(
      x = x,
      y = y,
      B = B,
      P = P
    )
    
    results[[counter]] <- data.frame(
      Predictor = variable,
      Response = response,
      B = B,
      Statistic = ans$T_obs,
      P_value = ans$p_value
    )
    
    counter <- counter + 1
    
    cat("Statistic:", ans$T_obs, "\n")
    
    cat("Permutation p-value:", ans$p_value, "\n")
    
  }
}


# --------------------------------------------------------------
# 7. Combine results
# --------------------------------------------------------------

final_results <- do.call(rbind, results)

# Holm adjustment for the four comparisons
# separately at each bootstrap resample size

final_results$Holm_P_value <- NA_real_

for (B in B_values) {
  
  ind <- final_results$B == B
  
  final_results$Holm_P_value[ind] <- p.adjust(
    final_results$P_value[ind],
    method = "holm"
  )
  
}

# Display final results
print(final_results)


# --------------------------------------------------------------
# 8. Export results
# --------------------------------------------------------------

output_file <- file.path(
  "C:/Users/hp/Downloads",
  "CCPP_Maximal_Spacing_Independence_Results.csv"
)

write.csv(
  final_results,
  output_file,
  row.names = FALSE
)

cat("\n--------------------------------------\n")

cat("Analysis completed successfully.\n")

cat("Results saved at:\n")

cat(output_file, "\n")

cat("--------------------------------------\n")
