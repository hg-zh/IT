compute_dist_mat <- function(Data, comp = c("X","Y"), metric) {
  comp <- match.arg(comp)
  n <- length(Data)
  M <- matrix(0, n, n)

  for (i in seq_len(n)) {
    xi <- Data[[i]][[comp]]
    if (i < n) {
      for (j in (i + 1L):n) {
        xj <- Data[[j]][[comp]]
        d <- as.numeric(metric(xi, xj))[1L]   # force scalar numeric
        M[i, j] <- d
        M[j, i] <- d
      }
    }
  }
  M
}
generate_Cir <- function(n, a) {
  # Check that a is in [0, 1]
  if (a < 0 || a > 1) {
    stop("The value of 'a' must be in [0, 1].")
  }

  # Helper function to compute the (2/a)-norm
  compute_norm <- function(x, a) {
    if (a == 0) {
      return(max(abs(x)))  # Infinite norm
    }
    if (a == 1) {
      return(sqrt(sum(x^2)))  # 2-norm
    }
    p <- 2 / a
    return((sum(abs(x)^p))^(1 / p))
  }

  # Generate the vectors
  result <- matrix(0, nrow = n, ncol = 2)  # Initialize the result matrix
  for (i in 1:n) {
    repeat {
      # Generate a random 2D vector
      x <- runif(2, -1, 1)

      # Scale the vector if its (2/a)-norm is greater than or equal to 1
      norm <- compute_norm(x, a)
      if (norm < 1) {
        result[i, ] <- x  # Store the vector if it satisfies the condition
        break
      }
    }
  }
  Data<-list()
  for (i in 1:n) {
    Data[[i]]<-list(X=result[i,1],Y=result[i,2])
  }
  return(Data)
}
met_R1<-function(a,b){
  norm(a-b,"2")
}
met_sphere<-function(a,b){
  return(acos(max(-1,min(t(a)%*%b,1))   ) )
}


