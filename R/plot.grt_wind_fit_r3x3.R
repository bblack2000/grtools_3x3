#' Plot a 3x3 \code{grt_wind_fit} object
#'
#' Plots the object returned by \code{\link{grt_wind_fit}} when the model
#' includes the \code{"r3x3"} restriction.
#'
#' @param x A fitted \code{grt_wind_fit} object using the 3x3 model structure.
#' @param labels Character vector containing the labels for perceptual
#' dimensions A and B.
#' @param ellipse_width Numeric value specifying the contour level used to
#' draw the perceptual distribution ellipses.
#' @param bounds Logical, numeric, or character value controlling decision
#' boundaries. TRUE plots all block-specific boundaries, FALSE or NA
#' plots none, "average" plots four boundaries using the mean fitted
#' coefficients across blocks, and a numeric vector selects specific
#' blocks whose boundaries should be plotted.
#' @param color_plot Logical indicating whether the perceptual distributions
#' should be plotted in color.
#' @param solid_margs Logical value retained for compatibility with the
#' existing GRT-wIND plotting interface.
#' @param cols Character vector of colors used for the nine perceptual
#' distributions.
#' @param ... Additional arguments retained for compatibility with the
#' existing plotting interface.
#'
#' @return The purpose of this function is to create a plot.
#'
#' @export
plot_grt_wind_fit_r3x3 <- function(x, labels=c("dim A", "dim B"), ellipse_width=0.8, bounds=NA,
                                   color_plot=TRUE, solid_margs=TRUE,
                                   cols=rainbow(9), ...){
  model <- x
  
  if (length(cols) < 9) {
    cols <- rainbow(9)
  }
  
  
  if (!isTRUE(color_plot)){
    cols <- rep("black", 9)
  }
  
  plot.new()
  
  # first plot the main panel
  par(mar=c(4,4,2,2)+0.1,fig=c(0.2,1,0.2,1), lty=1, new=TRUE)
  
  # get range of values
  ranx <- c(min(model$means[,1]-2), max(model$means[,1])+2)
  rany <- c(min(model$means[,2]-2), max(model$means[,2])+2)
  
  # draw model$means of distributions
  plot(model$means[,1], model$means[,2], pch=3, 
       xlim=ranx,
       ylim=rany,
       xlab=labels[1],
       ylab=labels[2],
       col=cols)
  
  # draw contours of distributions
  ellipse <- function(s,t) {u<-c(s,t)-center; u %*% sigma.inv %*% u / 2}
  n <- 200
  x<-1:200/10-10
  y<-1:200/10-10
  for (i in 1:9){
    center <- model$means[i,]
    sigma.inv <- solve(model$covmat[[i]])
    z <- mapply(ellipse, as.vector(rep(x,n)), as.vector(outer(rep(0,n), y, `+`)))
    contour(x,y,matrix(z,n,n), levels=ellipse_width,drawlabels=F, add=T, col=cols[i])
  }
  
  
  # ============================================================
  # ADD DECISION BOUNDS
  #
  # bounds = TRUE       -> plot all fitted boundaries
  # bounds = FALSE / NA -> plot no boundaries
  # bounds = "average"  -> plot four mean-parameter boundaries
  # bounds = numeric    -> plot selected rows
  # ============================================================
  
  if (is.character(bounds) &&
      length(bounds) == 1 &&
      bounds == "average") {
    
    # Average the fitted decision parameters across blocks
    avg <- colMeans(
      model$indpar[, c(
        "a1", "by1",
        "a2", "by2",
        "a3", "bx3",
        "a4", "bx4"
      ), drop = FALSE],
      na.rm = TRUE
    )
    
    # First A boundary: x + by1*y + a1 = 0
    if (abs(avg["by1"]) < 1e-10) {
      abline(v = -avg["a1"], col = "black", lwd = 1)
    } else {
      abline(
        a = -avg["a1"] / avg["by1"],
        b = -1 / avg["by1"],
        col = "black", lwd = 1
      )
    }
    
    # Second A boundary: x + by2*y + a2 = 0
    if (abs(avg["by2"]) < 1e-10) {
      abline(v = -avg["a2"], col = "black", lwd = 1)
    } else {
      abline(
        a = -avg["a2"] / avg["by2"],
        b = -1 / avg["by2"],
        col = "black", lwd = 1
      )
    }
    
    # First B boundary: bx3*x + y + a3 = 0
    abline(
      a = -avg["a3"],
      b = -avg["bx3"],
      col = "black", lwd = 1
    )
    
    # Second B boundary: bx4*x + y + a4 = 0
    abline(
      a = -avg["a4"],
      b = -avg["bx4"],
      col = "black", lwd = 1
    )
    
  } else if (
    isTRUE(bounds) ||
    (is.numeric(bounds) && length(bounds) > 0 &&
     !all(is.na(bounds)))
  ) {
    
    if (isTRUE(bounds)) {
      bounds <- seq_len(nrow(model$indpar))
    }
    
    for (i in bounds) {
      
      # First A boundary
      if (abs(model$indpar[i, ]$by1) < 1e-10) {
        abline(
          v = -model$indpar[i, ]$a1,
          col = rgb(0, 0, 0, alpha = 0.3)
        )
      } else {
        abline(
          a = -model$indpar[i, ]$a1 / model$indpar[i, ]$by1,
          b = -1 / model$indpar[i, ]$by1,
          col = rgb(0, 0, 0, alpha = 0.3)
        )
      }
      
      # Second A boundary
      if (abs(model$indpar[i, ]$by2) < 1e-10) {
        abline(
          v = -model$indpar[i, ]$a2,
          col = rgb(0, 0, 0, alpha = 0.3)
        )
      } else {
        abline(
          a = -model$indpar[i, ]$a2 / model$indpar[i, ]$by2,
          b = -1 / model$indpar[i, ]$by2,
          col = rgb(0, 0, 0, alpha = 0.3)
        )
      }
      
      # First B boundary
      abline(
        a = -model$indpar[i, ]$a3,
        b = -model$indpar[i, ]$bx3,
        col = rgb(0, 0, 0, alpha = 0.3)
      )
      
      # Second B boundary
      abline(
        a = -model$indpar[i, ]$a4,
        b = -model$indpar[i, ]$bx4,
        col = rgb(0, 0, 0, alpha = 0.3)
      )
    }
  }
  
  
  # add marginal distributions at the bottom
  par(mar=c(1,3.7,1,1.7)+0.1,fig=c(0.2,1,0,0.2), new=T)
  for (i in 1:9){
    x <- 1:100 * (ranx[2] - ranx[1])/100 + ranx[1]
    y <- dnorm(x, mean = model$means[i, 1], sd = sqrt(model$covmat[[i]][1,1]))
    
    par(new = T, lty = 1)
    plot(x, -y, type = "l", axes = F, ylab = "", xlab = "", 
         xlim = ranx, col=cols[i])
  }
  par(new=T)
  Axis(side=1)
  
  # add marginal distributions to the left
  par(mar=c(3.7,1,1.7,1)+0.1, fig=c(0,0.2,0.2,1), new=T)
  for (i in 1:9){
    x <- 1:100 * (rany[2] - rany[1])/100 + rany[1]
    y <- dnorm(x, mean = model$means[i, 2], sd = sqrt(model$covmat[[i]][2,2]))
    
    par(new = T, lty = 1)
    plot(-y, x, type = "l", axes = F, ylab = "", xlab = "", 
         ylim = rany, col=cols[i])
  }
  par(new=T)
  Axis(side=2)
  
  # add scatterplot if there are predicted and observed values
  if (any(names(model)=="predicted") & any(names(model)=="observed")) {
    par(mar=c(1.5,1.5,1,1), fig=c(0,0.33,0,0.33), new=T)
    plot(model$predicted[which(!is.na(model$observed))],
         model$observed[which(!is.na(model$observed))],
         pch=21,cex=.3,col='gray40',bg='gray40',bty='n', axes=F)
    mtext("Predicted",side=1)
    mtext("Observed",side=2)
    title("Model Performance", cex.main=1)
    abline(a=0, b=1, lty=1)
    axis(side=1, at=c(0,1), mgp=c(3,0.5,0))
    axis(side=2, at=c(0,1), mgp=c(3,0.5,0))
  }
  
}
  
  
