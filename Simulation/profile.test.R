#' @title Perform profile independence test using
#' @description Using permutation-based method to perform independence test for random objects.
#' @param Data A list of \code{n} elements containing the observed values for each individual. Each element of the list should be a list of two with name \code{X}, \code{Y}.
#' @param metric A function that calculate the distance between random objects.
#' @param nPerm Number of permutations. Default: 400
#' @return The \eqn{p}-value based on permutations.
#' @export
#'

profile.test <- function(Data,metric,nPerm=400){
  n <- length(Data)
  Dist_X <- compute_dist_mat(Data, "X", metric)
  Dist_Y <- compute_dist_mat(Data, "Y", metric)

  T_n <- Get_Dn_rcpp(Dist_X,Dist_Y)
  T_perm<-c()
  for (i in 1:nPerm) {
    if(n %% 2 == 0){
      A<-(sample(n,floor(n/2) ))
      A_c<- sample((setdiff(1:n, A)))
    }else if(n %% 2 == 1){
      A<-(sample(n,floor(n/2) ))
      A_c<- sample((setdiff(1:n, A)))[-1]
    }
    T_perm[i]<-Get_Dn_rcpp(Dist_X[A,A],Dist_Y[A_c,A_c])
  }
  return(sum(T_n<=T_perm)/(nPerm+1))
}





