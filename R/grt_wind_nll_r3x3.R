#' @importFrom Rcpp evalCpp
#' @useDynLib grtools
grt_wind_nll_r3x3 <- function(data,params){
  
  N <- length(data)
  L <- 0
  
  # means are the same for everybody
  means<-matrix(params[1:18],9,2,byrow=TRUE)
  
  covmat<-list()
  
  # compute log-likelihood for each subject and add to total value
  for (sub in 1:N){
    
    # get individual attention parameters
    kap = params[45+(sub-1)*10+1]
    lam1 = params[45+(sub-1)*10+2]
    lam2 = 1-lam1
    
    # scale the covariance matrices for this subject
    for (s in 1:9){
      base <- 18+(s-1)*3
      
      covmat[[s]] <- matrix(c(params[base+1]/(kap*lam1), params[base+3]*sqrt((params[base+1]/(kap*lam1))*(params[base+2]/(kap*lam2))),
                              params[base+3]*sqrt((params[base+1]/(kap*lam1))*(params[base+2]/(kap*lam2))), params[base+2]/(kap*lam2)),
                            2,2,byrow=TRUE)
    }
    
    # get decision bound parameters for this subject
    b <- matrix(c(1, params[45+(sub-1)*10+3],
                  1, params[45+(sub-1)*10+5],
                  params[45+(sub-1)*10+7], 1,
                  params[45+(sub-1)*10+9], 1),
                4,2, byrow=TRUE)
    
    c <- matrix(c(params[45+(sub-1)*10+4], 
                  params[45+(sub-1)*10+6],
                  params[45+(sub-1)*10+8],
                  params[45+(sub-1)*10+10]),4,1)
    
    L <- L + matrixloglikC_r3x3(data[[sub]],means,covmat,b,c)
    
  }
  
  L <- -L
  return(L)
  
}