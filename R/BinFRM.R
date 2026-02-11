#' Binary Functional Regression Model (BinFRM) for Mixture Screening
#'
#' @description
#' Implements the Binary Functional Regression Model (FRM) as described in
#' "Rapid Screening of Environmental Mixtures for Binary Health Outcomes".
#' It uses B-spline basis expansion to reduce dimensionality and permutation tests
#' to handle correlation among exposures.
#'
#' @param data A data frame containing the outcome, exposures, and covariates.
#' @param y_char Character string. The name of the binary outcome variable (0/1).
#' @param x_chars Vector of character strings. The names of the mixture exposure variables.
#' @param z_chars Vector of character strings. The names of covariate variables (optional).
#' @param n_basis Integer. Number of B-spline basis functions (default = 7).
#' @param n_perm Integer. Number of permutations for significance testing (default = 1000).
#' @param seed Integer. Random seed for reproducibility (default = 123).
#' @param verbose Logical. Whether to print progress (default = TRUE).
#'
#' @return A list containing:
#' \item{p_value}{The empirical p-value from the permutation test.}
#' \item{lrt_stat}{The observed Likelihood Ratio Test statistic.}
#' \item{perm_stats}{Vector of statistics from permutation samples.}
#' \item{beta_basis}{Number of basis functions used.}
#' @export
#'
#' @examples
#' \dontrun{
#' # Example usage
#' res <- BinFRM(data = my_data,
#'               y_char = "Obesity",
#'               x_chars = c("PCB1", "PCB2", "Pb", "Hg"),
#'               z_chars = c("Age", "Gender"),
#'               n_basis = 7,
#'               n_perm = 100)
#' print(res$p_value)
#' }
BinFRM <- function(data, y_char, x_chars, z_chars = NULL,
                   n_basis = 7, n_perm = 1000,
                   seed = 123, verbose = TRUE) {

  # 1. Check dependencies
  if (!requireNamespace("fda", quietly = TRUE)) {
    stop("Package 'fda' is needed for this function. Please install it.")
  }

  # 2. Data Preparation
  # Ensure inputs are valid
  if (!all(c(y_char, x_chars, z_chars) %in% colnames(data))) {
    stop("Some variables are not found in the provided dataframe.")
  }

  # Extract matrices
  Y <- as.numeric(data[[y_char]])
  X <- as.matrix(data[, x_chars, drop = FALSE])

  if (!is.null(z_chars)) {
    Z <- as.matrix(data[, z_chars, drop = FALSE])
  } else {
    Z <- NULL
  }

  # Remove missing values (Complete Case Analysis)
  if (is.null(Z)) {
    complete_idx <- complete.cases(X) & !is.na(Y)
  } else {
    complete_idx <- complete.cases(X) & complete.cases(Z) & !is.na(Y)
  }

  Y <- Y[complete_idx]
  X <- X[complete_idx, , drop = FALSE]
  if (!is.null(Z)) Z <- Z[complete_idx, , drop = FALSE]

  n_sample <- length(Y)

  # Check if outcome is binary
  if (length(unique(Y)) != 2) {
    warning("Outcome Y does not appear to be binary (0/1). Results may be invalid.")
  }

  # 3. Internal Helper Function: The Core FRM Logic
  # (Adapted from your original flm_fixed_model_binary)
  calc_frm_stat <- function(curr_Y, curr_X, curr_Z) {

    # Standardize X
    X_scaled <- scale(curr_X)

    # QR Decomposition for ordering/positioning
    dqr <- qr(X_scaled)
    # Handle collinearity / Rank deficiency
    if (dqr$rank < ncol(X_scaled)) {
      # Keep only pivoted columns up to rank
      cpn <- dqr$pivot[1:dqr$rank]
      X3 <- X_scaled[, cpn, drop=FALSE]
      pos <- c(1:ncol(X3))[cpn] # Original logical positions
    } else {
      X3 <- X_scaled
      pos <- 1:ncol(X3)
    }

    # Normalize positions to [0, 1]
    if (max(pos) == min(pos)) {
      pos2 <- rep(0, length(pos)) # Edge case: 1 variable
    } else {
      pos2 <- (pos - min(pos)) / (max(pos) - min(pos))
    }

    # B-spline Basis Expansion
    # Ensure basis size doesn't exceed variable count significantly
    actual_n_basis <- min(n_basis, ncol(X3))
    betabasis <- fda::create.bspline.basis(rangeval = c(0, 1), nbasis = actual_n_basis, norder = 4)
    B <- fda::eval.basis(pos2, betabasis)

    # Functional Predictor Term (U*J)
    UJ <- X3 %*% B

    # Build GLM Data
    # Base model (Null model): Y ~ Covariates
    if (!is.null(curr_Z)) {
      df_null <- data.frame(Y = curr_Y, curr_Z)
      f_null <- as.formula(paste("Y ~ ."))
    } else {
      df_null <- data.frame(Y = curr_Y)
      f_null <- as.formula("Y ~ 1")
    }

    # Full model: Y ~ Covariates + UJ
    df_full <- data.frame(df_null, UJ)
    f_full <- as.formula("Y ~ .")

    # Fit GLMs
    fit_null <- glm(f_null, data = df_null, family = binomial())
    fit_full <- glm(f_full, data = df_full, family = binomial())

    # Calculate LRT Statistic (Deviance difference)
    # Using anova() is safer than manual calculation
    lrt_res <- anova(fit_null, fit_full, test = "LRT")
    return(lrt_res$Deviance[2])
  }

  # 4. Calculate Observed Statistic
  if (verbose) message("Calculating observed statistic...")
  obs_stat <- calc_frm_stat(Y, X, Z)

  if (is.na(obs_stat)) {
    stop("Model failed to converge on observed data.")
  }

  # 5. Permutation Test
  if (verbose) message(paste0("Running ", n_perm, " permutations..."))
  set.seed(seed)
  perm_stats <- numeric(n_perm)

  # Progress bar
  pb <- txtProgressBar(min = 0, max = n_perm, style = 3)

  for (i in 1:n_perm) {
    # Shuffle Y
    Y_perm <- sample(Y)

    # Recalculate stat
    # Note: X and Z structure remains same, only Y link is broken
    p_stat <- tryCatch({
      calc_frm_stat(Y_perm, X, Z)
    }, error = function(e) NA)

    perm_stats[i] <- p_stat
    if (verbose) setTxtProgressBar(pb, i)
  }
  if (verbose) close(pb)

  # 6. Compute P-value
  valid_perms <- perm_stats[!is.na(perm_stats)]
  n_valid <- length(valid_perms)

  if (n_valid < n_perm * 0.9) {
    warning("More than 10% of permutations failed to converge.")
  }

  # Empirical p-value calculation
  p_val <- (sum(valid_perms >= obs_stat) + 1) / (n_valid + 1)

  # 7. Return Results
  result <- list(
    p_value = p_val,
    lrt_stat = obs_stat,
    perm_stats = valid_perms,
    n_basis = n_basis,
    valid_permutations = n_valid
  )

  class(result) <- "BinFRM"
  return(result)
}
