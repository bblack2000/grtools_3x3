#' Fit a GRT-wIND model to identification data with 3 "A" responses and 3 "B" responses
#'
#' See help file for \code{\link{grt_wind_fit}}
#'
#' @inheritParams grt_wind_fit
#'
#' @return An object of class "\code{grt_wind_fit}."
#' See \code{\link{grt_wind_fit}} for more details.
#'
#' @export
grt_wind_fit_r3x3 <- function(cmats, start_params=c(), model="full", rand_pert=0.3, control=list()) {  
  
  N = length(cmats)
  
  mu_up <- Inf
  mu_low <- -Inf
  corr_up <- 0.999    ###Changed from 1 to avoid determinant of 0 at n-back 0 (fewer trials)
  corr_low <- -0.999  ###Changed from 1 to avoid determinant of 0 
  var_up <- Inf
  var_low <- 0.001
  lambda_low <- 0.001
  lambda_up <- 0.999
  kappa_low <- 0
  kappa_up = Inf
  b_up <- Inf
  b_low <- -Inf
  a_up <- Inf
  a_low <- -Inf
  
  if (length(start_params)==0){
    
    start_params = c(
      # 9 mean vectors: A1B1, A2B1, A3B1, A1B2, A2B2, A3B2, A1B3, A2B3, A3B3
      0,0, 1,0, 2,0,
      0,1, 1,1, 2,1,
      0,2, 1,2, 2,2,
      
      # 9 covariance structures: varA, varB, corr for each stimulus
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0,
      1,1,0
    )
  } 
  
  if (length(start_params)==45) {
    
    lambda_start <- rep(0.5,N)
    kappa_start <- rep(2,N)
    
    bx1_start <- rep(0,N)
    bx2_start <- rep(0,N)
    by1_start <- rep(0,N)
    by2_start <- rep(0,N)
    
    ax1_start <- rep(-0.5,N)
    ax2_start <- rep(-1.5,N)
    ay1_start <- rep(-0.5,N)
    ay2_start <- rep(-1.5,N)
    
    for (i in 1:N) {
      start_params <- c(start_params,
                        kappa_start[i], lambda_start[i],
                        bx1_start[i], ax1_start[i],
                        bx2_start[i], ax2_start[i],
                        by1_start[i], ay1_start[i],
                        by2_start[i], ay2_start[i])
    }
  }
  
  low_params = c(
    rep(mu_low, 18),
    rep(c(var_low, var_low, corr_low), 9)
  )
  
  up_params = c(
    rep(mu_up, 18),
    rep(c(var_up, var_up, corr_up), 9)
  )
  
  for (i in 1:N) {
    low_params <- c(low_params,
                    kappa_low, lambda_low,
                    b_low, a_low,
                    b_low, a_low,
                    b_low, a_low,
                    b_low, a_low)
    
    up_params <- c(up_params,
                   kappa_up, lambda_up,
                   b_up, a_up,
                   b_up, a_up,
                   b_up, a_up,
                   b_up, a_up)
  }
  
  fixed <- rep(0, length(start_params))
  
  fixed[1]  <- 1    # A1B1 X mean fixed at 0
  fixed[2]  <- 2    # A1B1 Y mean fixed at 0
  fixed[19] <- 19   # A1B1 X variance fixed at 1
  fixed[20] <- 20   # A1B1 Y variance fixed at 1
  
  # PS(A)
  if (any(model=="PS(A)")){
    
    # fix means along x axis 
    fixed[7]  <- 1
    fixed[13] <- 1
    
    fixed[9]  <- 3
    fixed[15] <- 3
    
    fixed[11] <- 5
    fixed[17] <- 5
    
    # fix variances along x axis 
    fixed[28] <- 19
    fixed[37] <- 19
    
    fixed[31] <- 22
    fixed[40] <- 22
    
    fixed[34] <- 25
    fixed[43] <- 25
  }

# PS(B)
if (any(model=="PS(B)")){
  
  # fix means along y axis 
  fixed[4] <- 2
  fixed[6] <- 2
  
  fixed[10] <- 8
  fixed[12] <- 8
  
  fixed[16] <- 14
  fixed[18] <- 14
  
  # fix variances along y axis 
  fixed[23] <- 20
  fixed[26] <- 20
  
  fixed[32] <- 29
  fixed[35] <- 29
  
  fixed[41] <- 38
  fixed[44] <- 38
}
  
  # PI
  if (any(model=="PI")){
    start_params[c(21,24,27,30,33,36,39,42,45)] <- 0  # correlations fixed at 0 
    fixed[c(21,24,27,30,33,36,39,42,45)] <-
      c(21,24,27,30,33,36,39,42,45)
  }

# DS(A)
if (any(model=="DS(A)")){
  for (i in 1:N){
    
    # make both A bounds orthogonal
    start_params[45+(i-1)*10+3] <- 0
    start_params[45+(i-1)*10+5] <- 0
    
    # fix both A-bound coefficients to zero
    fixed[45+(i-1)*10+3] <- 45+(i-1)*10+3
    fixed[45+(i-1)*10+5] <- 45+(i-1)*10+5
  }
}

# DS(B)
if (any(model=="DS(B)")){
  for (i in 1:N){
    
    # make both B bounds orthogonal
    start_params[45+(i-1)*10+7] <- 0
    start_params[45+(i-1)*10+9] <- 0
    
    # fix both B-bound coefficients to zero
    fixed[45+(i-1)*10+7] <- 45+(i-1)*10+7
    fixed[45+(i-1)*10+9] <- 45+(i-1)*10+9
  }
}
  
  # 1-VAR 
  if (any(model=="1-VAR")){
    var_indices <- c(19,20,22,23,25,26,28,29,31,32,34,35,37,38,40,41,43,44)
    start_params[var_indices] <- 1   # all variances fixed to 1 
    fixed[var_indices] <- var_indices
  }
  
  
  indx = 1:length(start_params)
  start_params[!fixed] <- start_params[!fixed]+
    (runif(length(start_params[!fixed]))*(2*rand_pert)-rand_pert)
  
  if ( !("maxit" %in% names(control)) ){
    control$maxit <- 1e+5
  }
  if ( !("ndeps" %in% names(control)) ){
    control$ndeps <- rep(1e-2, times=sum(fixed==0))
  }
  if ( !("factr" %in% names(control)) ){
    control$factr <- 1e+5
  }
  
  
  #--------------------------------------------------------
  # find maximum likelihood estimates
  results <- optifix(start_params, fixed, grt_wind_nll_r3x3,
                     data=cmats, method='L-BFGS-B',
                     lower=low_params, upper=up_params,
                     control=control, hessian = F)
  
  results$means <- matrix(results$fullpars[1:18], nrow=9, ncol=2, byrow=T)
  
  ###########################################################
  results$covmat <- list()
  for (s in 1:9){
    base <- 18 + (s-1)*3
    vx <- results$fullpars[base+1]
    vy <- results$fullpars[base+2]
    r  <- results$fullpars[base+3]
    
    results$covmat[[s]] <- matrix(c(vx, r*sqrt(vx*vy),
                                    r*sqrt(vx*vy), vy),
                                  2,2,byrow=TRUE)
  }
  ###########################################################
  
  results$corr <- results$fullpars[c(21,24,27,30,33,36,39,42,45)]
  results$var <- matrix(results$fullpars[c(19,20,22,23,25,26,28,29,31,32,34,35,37,38,40,41,43,44)],
                        nrow=9, ncol=2, byrow=T)
  
  results$indpar <- data.frame()
  pcount <- 45
  
  for (i in 1:N){
    results$indpar <- rbind(results$indpar,
                            data.frame(subject=i,
                                       kappa=results$fullpars[pcount+1],
                                       lambda=results$fullpars[pcount+2],
                                       bx1=1,
                                       by1=results$fullpars[pcount+3],
                                       a1=results$fullpars[pcount+4],
                                       bx2=1,
                                       by2=results$fullpars[pcount+5],
                                       a2=results$fullpars[pcount+6],
                                       bx3=results$fullpars[pcount+7],
                                       by3=1,
                                       a3=results$fullpars[pcount+8],
                                       bx4=results$fullpars[pcount+9],
                                       by4=1,
                                       a4=results$fullpars[pcount+10]) )
    pcount <- pcount+10
  }
  
  class(results) <- "grt_wind_fit"
  
  results$N <- N
  results$model <- "GRT-wIND"
  results$restrictions <- model
  results$predicted <- fitted_grt_wind_fit_r3x3(results)
  results$observed <- c()
  
  for (i in 1:N){
    results$observed <- c(results$observed, as.vector(pmatrix(cmats[[i]])))    
  }
  
  tryCatch(
    {
      results$R2 <- cor(results$predicted[which(!is.na(results$observed))], 
                        results$observed[which(!is.na(results$observed))])^2
    },
    error=function(e) {
      results$R2 <- NA
    }
  )
  
  return(results)
}
