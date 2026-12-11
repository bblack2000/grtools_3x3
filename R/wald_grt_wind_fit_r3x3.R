#' Run Wald tests for a 3x3 GRT-wIND model
#'
#' Run Wald tests of perceptual separability, decisional separability,
#' perceptual independence, and equal variances for a 3x3 GRT-wIND model.
#'
#' This function extends the Wald-test logic used by grtools to the
#' 3x3 GRT-wIND parameterization.
#'
#' @param fitted_model A fitted 3x3 GRT-wIND model returned by
#'   \code{\link{grt_wind_fit}}.
#' @param cmats List of 9x9 confusion matrices.
#' @param estimate_hess Logical. If TRUE, numerically estimate the Hessian.
#'   If FALSE, use the Hessian already stored in the fitted model.
#'
#' @return An object of class \code{grt_wind_fit} containing Wald-test
#'   results and the estimated Hessian.
#'
#' @export
wald_grt_wind_fit_r3x3 <- function(fitted_model,
                                   cmats,
                                   estimate_hess = TRUE) {
  
  # ---------------------------------------------------------
  # 1. Basic checks
  # ---------------------------------------------------------
  
  if (!any(fitted_model$restrictions == "r3x3")) {
    stop("wald_grt_wind_fit_r3x3 requires a 3x3 GRT-wIND model.")
  }
  
  # Wald tests should be based on the FULL model
  other_restrictions <- setdiff(
    fitted_model$restrictions,
    c("r3x3", "full")
  )
  
  if (length(other_restrictions) > 0) {
    stop(
      "Wald tests must be computed from the full 3x3 GRT-wIND model."
    )
  }
  
  N <- length(cmats)
  K <- length(fitted_model$par)
  
  
  # ---------------------------------------------------------
  # 2. Estimate Hessian
  # ---------------------------------------------------------
  
  if (estimate_hess == TRUE) {
    
    H <- hessfix(
      par = fitted_model$fullpars,
      fixed = fitted_model$fixed,
      fn = grt_wind_nll_r3x3,
      data = cmats,
      method.args = list(
        d = 0.01,
        r = 6
      )
    )
    
  } else {
    
    if (is.null(fitted_model$hessian)) {
      stop(
        "No Hessian is stored in fitted_model. ",
        "Run wald with estimate_hess = TRUE first."
      )
    }
    
    H <- fitted_model$hessian
  }
  
  
  # ---------------------------------------------------------
  # 3. Check Hessian
  # ---------------------------------------------------------
  
  if (!identical(dim(H), c(K, K))) {
    stop(
      "Hessian dimension does not match the number of free parameters. ",
      "Expected ", K, " x ", K,
      " but obtained ",
      paste(dim(H), collapse = " x "),
      "."
    )
  }
  
  if (any(eigen(H, only.values = TRUE)$values < -1e-8)) {
    
    warning(
      paste0(
        "The estimated Hessian matrix is non-positive definite. ",
        "The results of Wald tests might be invalid. ",
        "Likelihood ratio tests are recommended."
      )
    )
  }
  
  
  # ---------------------------------------------------------
  # 4. Covariance matrix of free parameter estimates
  # ---------------------------------------------------------
  
  S <- tryCatch(
    solve(H),
    error = function(e) MASS::ginv(H)
  )
  
  if (any(!is.finite(S))) {
    S <- MASS::ginv(H)
  }
  
  
  # ---------------------------------------------------------
  # Helper:
  # convert FULL parameter positions to FREE parameter positions
  # ---------------------------------------------------------
  
  free_full_positions <- which(fitted_model$fixed == 0)
  
  free_pos <- function(full_position) {
    
    out <- match(
      full_position,
      free_full_positions
    )
    
    if (any(is.na(out))) {
      stop(
        "A Wald restriction refers to a parameter that is fixed ",
        "in the fitted model."
      )
    }
    
    out
  }
  
  
  # =========================================================
  # 5. Perceptual Separability: Dimension A
  # =========================================================
  #
  # PS(A):
  #
  # For each B level, the x-coordinate of A1, A2, and A3
  # must remain constant across B.
  #
  # Means:
  #
  # A1: mu_x(1) = mu_x(4) = mu_x(7)
  # A2: mu_x(2) = mu_x(5) = mu_x(8)
  # A3: mu_x(3) = mu_x(6) = mu_x(9)
  #
  # Full parameter positions:
  #
  # A1: 1, 7, 13
  # A2: 3, 9, 15
  # A3: 5, 11, 17
  #
  # Parameter 1 is fixed by identification, so its equality
  # constraints are expressed as parameters 7 and 13 = 0.
  #
  # Variance-A equalities:
  #
  # 19 = 28 = 37
  # 22 = 31 = 40
  # 25 = 34 = 43
  #
  # Parameter 19 is fixed to 1 by identification.
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 12,
    ncol = K
  )
  
  q <- matrix(
    0,
    nrow = 12,
    ncol = 1
  )
  
  # ----- A1 x means -----
  # full[7] = full[1] = 0
  R[1, free_pos(7)] <- 1
  
  # full[13] = full[1] = 0
  R[2, free_pos(13)] <- 1
  
  
  # ----- A2 x means -----
  # full[9] = full[3]
  R[3, free_pos(9)] <- 1
  R[3, free_pos(3)] <- -1
  
  # full[15] = full[3]
  R[4, free_pos(15)] <- 1
  R[4, free_pos(3)] <- -1
  
  
  # ----- A3 x means -----
  # full[11] = full[5]
  R[5, free_pos(11)] <- 1
  R[5, free_pos(5)] <- -1
  
  # full[17] = full[5]
  R[6, free_pos(17)] <- 1
  R[6, free_pos(5)] <- -1
  
  
  # ----- A1 x variances -----
  # full[28] = full[19] = 1
  R[7, free_pos(28)] <- 1
  q[7, 1] <- 1
  
  # full[37] = full[19] = 1
  R[8, free_pos(37)] <- 1
  q[8, 1] <- 1
  
  
  # ----- A2 x variances -----
  # full[31] = full[22]
  R[9, free_pos(31)] <- 1
  R[9, free_pos(22)] <- -1
  
  # full[40] = full[22]
  R[10, free_pos(40)] <- 1
  R[10, free_pos(22)] <- -1
  
  
  # ----- A3 x variances -----
  # full[34] = full[25]
  R[11, free_pos(34)] <- 1
  R[11, free_pos(25)] <- -1
  
  # full[43] = full[25]
  R[12, free_pos(43)] <- 1
  R[12, free_pos(25)] <- -1
  
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- data.frame(
    Test = "Perceptual Separability of dimension A",
    Wald_Statistic = wtr$stat,
    df = wtr$df,
    pvalue = wtr$pval,
    Violation = wtr$viol
  )
  
  
  # =========================================================
  # 6. Perceptual Separability: Dimension B
  # =========================================================
  #
  # y means:
  #
  # B1: 2 = 4 = 6
  # B2: 8 = 10 = 12
  # B3: 14 = 16 = 18
  #
  # y variances:
  #
  # B1: 20 = 23 = 26
  # B2: 29 = 32 = 35
  # B3: 38 = 41 = 44
  #
  # Parameters 2 and 20 are fixed by identification.
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 12,
    ncol = K
  )
  
  q <- matrix(
    0,
    nrow = 12,
    ncol = 1
  )
  
  
  # ----- B1 y means -----
  # full[4] = full[2] = 0
  R[1, free_pos(4)] <- 1
  
  # full[6] = full[2] = 0
  R[2, free_pos(6)] <- 1
  
  
  # ----- B2 y means -----
  # full[10] = full[8]
  R[3, free_pos(10)] <- 1
  R[3, free_pos(8)] <- -1
  
  # full[12] = full[8]
  R[4, free_pos(12)] <- 1
  R[4, free_pos(8)] <- -1
  
  
  # ----- B3 y means -----
  # full[16] = full[14]
  R[5, free_pos(16)] <- 1
  R[5, free_pos(14)] <- -1
  
  # full[18] = full[14]
  R[6, free_pos(18)] <- 1
  R[6, free_pos(14)] <- -1
  
  
  # ----- B1 y variances -----
  # full[23] = full[20] = 1
  R[7, free_pos(23)] <- 1
  q[7, 1] <- 1
  
  # full[26] = full[20] = 1
  R[8, free_pos(26)] <- 1
  q[8, 1] <- 1
  
  
  # ----- B2 y variances -----
  # full[32] = full[29]
  R[9, free_pos(32)] <- 1
  R[9, free_pos(29)] <- -1
  
  # full[35] = full[29]
  R[10, free_pos(35)] <- 1
  R[10, free_pos(29)] <- -1
  
  
  # ----- B3 y variances -----
  # full[41] = full[38]
  R[11, free_pos(41)] <- 1
  R[11, free_pos(38)] <- -1
  
  # full[44] = full[38]
  R[12, free_pos(44)] <- 1
  R[12, free_pos(38)] <- -1
  
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Perceptual Separability of dimension B",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 7. Perceptual Independence
  # =========================================================
  #
  # All 9 correlations = 0
  #
  # Full positions:
  #
  # 21, 24, 27,
  # 30, 33, 36,
  # 39, 42, 45
  # =========================================================
  
  corr_full <- c(
    21, 24, 27,
    30, 33, 36,
    39, 42, 45
  )
  
  R <- matrix(
    0,
    nrow = 9,
    ncol = K
  )
  
  for (j in seq_along(corr_full)) {
    R[j, free_pos(corr_full[j])] <- 1
  }
  
  q <- matrix(
    0,
    nrow = 9,
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Perceptual Independence",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 8. Average DS(A)
  # =========================================================
  #
  # Each participant has:
  #
  # kappa lambda
  # by1 a1
  # by2 a2
  # bx3 a3
  # bx4 a4
  #
  # Full parameter block begins at 46.
  #
  # A-bound slope parameters:
  #
  # by1 = offset + 3
  # by2 = offset + 5
  #
  # DS(A) requires both to equal zero.
  #
  # Average DS uses the sum/average across subjects.
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 2,
    ncol = K
  )
  
  for (i in 1:N) {
    
    subject_base <- 45 + (i - 1) * 10
    
    R[1, free_pos(subject_base + 3)] <- 1
    R[2, free_pos(subject_base + 5)] <- 1
  }
  
  q <- matrix(
    0,
    nrow = 2,
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Average Decisional Separability of dimension A",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 9. Individual DS(A)
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 2 * N,
    ncol = K
  )
  
  row_counter <- 1
  
  for (i in 1:N) {
    
    subject_base <- 45 + (i - 1) * 10
    
    R[
      row_counter,
      free_pos(subject_base + 3)
    ] <- 1
    
    row_counter <- row_counter + 1
    
    R[
      row_counter,
      free_pos(subject_base + 5)
    ] <- 1
    
    row_counter <- row_counter + 1
  }
  
  q <- matrix(
    0,
    nrow = 2 * N,
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Individual Decisional Separability of dimension A",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 10. Average DS(B)
  # =========================================================
  #
  # B-bound slopes:
  #
  # bx3 = offset + 7
  # bx4 = offset + 9
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 2,
    ncol = K
  )
  
  for (i in 1:N) {
    
    subject_base <- 45 + (i - 1) * 10
    
    R[1, free_pos(subject_base + 7)] <- 1
    R[2, free_pos(subject_base + 9)] <- 1
  }
  
  q <- matrix(
    0,
    nrow = 2,
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Average Decisional Separability of dimension B",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 11. Individual DS(B)
  # =========================================================
  
  R <- matrix(
    0,
    nrow = 2 * N,
    ncol = K
  )
  
  row_counter <- 1
  
  for (i in 1:N) {
    
    subject_base <- 45 + (i - 1) * 10
    
    R[
      row_counter,
      free_pos(subject_base + 7)
    ] <- 1
    
    row_counter <- row_counter + 1
    
    R[
      row_counter,
      free_pos(subject_base + 9)
    ] <- 1
    
    row_counter <- row_counter + 1
  }
  
  q <- matrix(
    0,
    nrow = 2 * N,
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Individual Decisional Separability of dimension B",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # =========================================================
  # 12. Equal Variances
  # =========================================================
  #
  # Full variance positions:
  #
  # 19 20
  # 22 23
  # 25 26
  # 28 29
  # 31 32
  # 34 35
  # 37 38
  # 40 41
  # 43 44
  #
  # 19 and 20 are already fixed to 1.
  #
  # Therefore test whether the remaining 16 variance
  # parameters equal 1.
  # =========================================================
  
  variance_full <- c(
    22, 23,
    25, 26,
    28, 29,
    31, 32,
    34, 35,
    37, 38,
    40, 41,
    43, 44
  )
  
  R <- matrix(
    0,
    nrow = length(variance_full),
    ncol = K
  )
  
  for (j in seq_along(variance_full)) {
    R[j, free_pos(variance_full[j])] <- 1
  }
  
  q <- matrix(
    1,
    nrow = length(variance_full),
    ncol = 1
  )
  
  wtr <- wald_test(
    R,
    q,
    fitted_model$par,
    S
  )
  
  wt_table <- rbind(
    wt_table,
    data.frame(
      Test = "Equal Variances in All Distributions",
      Wald_Statistic = wtr$stat,
      df = wtr$df,
      pvalue = wtr$pval,
      Violation = wtr$viol
    )
  )
  
  
  # ---------------------------------------------------------
  # 13. Format output
  # ---------------------------------------------------------
  
  names(wt_table) <- c(
    "Test",
    "Wald stat",
    "DF",
    "P-value",
    "Violation?"
  )
  
  
  # ---------------------------------------------------------
  # 14. Store results
  # ---------------------------------------------------------
  
  fitted_model$wald_test <- wt_table
  fitted_model$hessian <- H
  
  return(fitted_model)
}