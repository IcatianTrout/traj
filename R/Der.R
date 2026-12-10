#'@title Function that approximates the derivative of a function
#'
#'@param x vector of strictly increasing real numbers
#'@param y vector of real numbers corresponding to f(x)
#'
#'@details At the boundary points of \code{x}, the derivative is approximated as differential quotient whereas in the interior points, the standard three-point finite-difference formula for unequally spaced observations is used.
Der <- function(x, y) {
  
  # Here x and y are vectors, and y is interpreted as f(x) for the function f that we're trying to approximate the derivative of
  
  if (!length(y) == length(x)) {
    stop("y and x must be vectors of the same length.")
  }
  
  m <- length(x)
  
  if (!identical(order(x), c(1:m))) {
    stop("The elements of the 'x' vector must be strictly increasing.")
  }
  DR <- rep(NA, m)
  DL <- rep(NA, m)
  D <- c()
  
  ## Compute derivative at the boundary points from the differential quotient
  D[1] <- (y[2] - y[1]) / (x[2] - x[1])
  D[m] <- (y[m - 1] - y[m]) / (x[m - 1] - x[m])
  
  ## Compute derivative at the interior points from the standard three-point finite-difference formula for unequally spaced observations
  
  for (i in 2:(m - 1)) {
    hm <- x[i] - x[i - 1]
    hp <- x[i + 1] - x[i]
    
    D[i] <- (-hp * y[i - 1]) / (hm * (hm + hp)) + ((hp - hm) * y[i]) / (hm * hp) + (hm * y[i + 1]) / (hp * (hm + hp)) 
  }
    return(D)
  
}



