#' Generate predictions from a fitted 3x3 GRT-wIND model
#'
#' Generates predicted response probabilities from a fitted 3x3 GRT-wIND
#' model.
#'
#' @param model A fitted GRT-wIND model using the 3x3 model structure.
#' @param out_format Output format for the predictions. Either
#' \code{"vector"} or \code{"list"}.
#'
#' @return Predicted response probabilities. If \code{out_format="vector"},
#' predictions are returned as a vector. If \code{out_format="list"},
#' predictions are returned as a list of predicted matrices.
#'
#' @export
fitted_grt_wind_fit_r3x3 <- function(model, out_format="vector"){
  
  N <- model$N
  predicted <- c()
  
  # means are the same for everybody
  means<-matrix(model$fullpars[1:18],9,2,byrow=TRUE)
  
  covmat<-list()
  
  for (sub in 1:N){
    
    # get individual attention parameters
    kap = model$fullpars[45+(sub-1)*10+1]
    lam1 = model$fullpars[45+(sub-1)*10+2]
    lam2 = 1-lam1
    
    # scale the covariance matrices for this subject
    for (s in 1:9){
      base <- 18+(s-1)*3
      
      covmat[[s]] <- matrix(c(model$fullpars[base+1]/(kap*lam1),
                              model$fullpars[base+3]*sqrt((model$fullpars[base+1]/(kap*lam1))*(model$fullpars[base+2]/(kap*lam2))),
                              model$fullpars[base+3]*sqrt((model$fullpars[base+1]/(kap*lam1))*(model$fullpars[base+2]/(kap*lam2))),
                              model$fullpars[base+2]/(kap*lam2)),
                            2,2,byrow=TRUE)
    }
    
    # get decision bound parameters for this subject
    b <- matrix(c(1, model$fullpars[45+(sub-1)*10+3], 
                  1, model$fullpars[45+(sub-1)*10+5],
                  model$fullpars[45+(sub-1)*10+7], 1,
                  model$fullpars[45+(sub-1)*10+9], 1),
                4,2,byrow=TRUE)
    
    c <- matrix(c(model$fullpars[45+(sub-1)*10+4],
                  model$fullpars[45+(sub-1)*10+6],
                  model$fullpars[45+(sub-1)*10+8],
                  model$fullpars[45+(sub-1)*10+10]),4,1)
    
    if (out_format=="vector"){
      tryCatch(
        {
          predicted <- c(predicted, as.vector(matrix_predict_r3x3(means,covmat,b,c)))
        },
        error=function(e) {
          warning("The fitted GRT-wIND model could not produce predictions")
          predicted <- NA
        }
      )
    } else if (out_format=="list"){
      predicted <- c(predicted, list(matrix_predict_r3x3(means,covmat,b,c)))
    }
  }
  
  return(predicted)
}
