#' @title Perform conditional independence test
#' @description Using permutation-based method to perform the conditional independence test for random objects.
#' @param Data A list of \code{n} elements containing the observed values for each individual. Each element of the list should be a list of three with name \code{X}, \code{Y} and \code{Z}.
#' @param h a positive scalar that used for bandwidth in local linear smoothing
#' @param workgrid_p A numeric vector holding the support grid of the distance profiles.
#' @param metric A function that calculate the distance between random objects.
#' @param nPerm Number of permutations. Default: 400
#' @return The \eqn{p}-value based on permutations.
#' @export
#'

conditional.test <- function(Data,h,workgrid_p,metric,nPerm=400){
  n <- length(Data)
  Dist_X <- compute_dist_mat(Data, "X", metric)
  Dist_Y <- compute_dist_mat(Data, "Y", metric)

  T_n <- sum(compute_R_hat_rcpp(Data, h, workgrid_p, Dist_X, Dist_Y))

  T_perm<-rep(0,nPerm)
  for (i in 1:nPerm) {
    A<-(sample(n,n))
    Data_perm <- lapply(seq_len(n), function(k) {
      list(Z = Data[[A[k]]]$Z, Y = Data[[A[k]]]$Y, X = Data[[k]]$X)
    })
    Dist_Y_perm <- Dist_Y[A, A, drop = FALSE]
    T_perm[i] <- sum(compute_R_hat_rcpp(Data_perm, h, workgrid_p, Dist_X, Dist_Y_perm))
  }
  return(sum(T_n<=T_perm)/(nPerm+1))
}





