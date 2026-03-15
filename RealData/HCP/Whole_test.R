library(R.matlab)
library(ODP)
library(expm)
library(energy)
library(Rcpp)
####Please load the related functions from Simulation Folder
sourceCpp("utlis_test.cpp")
source("profile.test.R")
source("utlis.R")
####
dF_alpha <- function(A, B, alpha, tol = 1e-10) {
  # Input checks
  if (!is.matrix(A) || !is.matrix(B)) stop("Both A and B must be matrices.")
  if (!all(dim(A) == dim(B))) stop("A and B must have the same dimensions.")
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0)
    stop("alpha must be a positive number.")
  
  # helper: symmetric PSD matrix power via eigen-decomposition
  mat_power <- function(M, alpha, tol) {
    # numerically symmetrize and decompose
    Msym <- (M + t(M)) / 2
    eig  <- eigen(Msym, symmetric = TRUE)
    vals <- eig$values
    vecs <- eig$vectors
    
    # allow tiny negative eigenvalues from roundoff, but fail on truly negative
    if (any(vals < -tol)) stop("Matrix is not positive semi-definite (eigenvalues < 0).")
    vals_pos <- pmax(vals, 0)        # clamp tiny negatives to 0
    Dalpha   <- diag(vals_pos ^ alpha)
    vecs %*% Dalpha %*% t(vecs)
  }
  
  A_alpha <- mat_power(A, alpha, tol)
  B_alpha <- mat_power(B, alpha, tol)
  
  # Frobenius norm of the difference
  diff <- A_alpha - B_alpha
  sqrt(sum(diff * diff))
}
SPD_met <- function(A, B) {
  # Ensure the matrices are square and positive definite
  if (!is.matrix(A) || !is.matrix(B) || nrow(A) != ncol(A) || nrow(B) != ncol(B)) {
    stop("Both inputs must be square matrices of the same size.")
  }
  
  # Check if the matrices are positive definite
  if (!isSymmetric(A) || !isSymmetric(B)) {
    stop("Both matrices must be symmetric and positive definite.")
  }
  
  # Calculate A^(-1) * B
  invA_B <- solve(A) %*% B
  
  # Calculate the matrix logarithm of A^(-1) * B
  log_invA_B <- logm(invA_B)
  
  # Compute the Frobenius norm of the matrix logarithm
  distance <- norm(log_invA_B, type = "F")
  
  return(distance)
}
F_met<-function(A,B){
  return(norm(A-B,type = "F"))
}
CheL_met<-function(A_s,B_s){
  A<-t(chol(A_s))
  B<-t(chol(B_s))
  A_L<-A-diag(diag(A));B_L<-B-diag(diag(B))
  return(sqrt(norm(A_L-B_L,"F")^2+ sum(log(diag(A))-log(diag(B)))^2))
}
bures_wasserstein_distance <- function(X, Y) {
  # Check if both matrices are square and same size
  if (!all(dim(X) == dim(Y))) {
    stop("X and Y must be the same dimensions.")
  }
  
  # Ensure symmetry
  X <- (X + t(X)) / 2
  Y <- (Y + t(Y)) / 2
  
  # Eigen-decomposition of X
  eig_X <- eigen(X)
  sqrtX <- eig_X$vectors %*% diag(sqrt(pmax(eig_X$values, 0))) %*% t(eig_X$vectors)
  
  # Compute intermediate product: sqrtX * Y * sqrtX
  middle <- sqrtX %*% Y %*% sqrtX
  
  # Ensure symmetry
  middle <- (middle + t(middle)) / 2
  
  # Eigen-decomposition of the middle matrix
  eig_mid <- eigen(middle)
  sqrt_mid <- eig_mid$vectors %*% diag(sqrt(pmax(eig_mid$values, 0))) %*% t(eig_mid$vectors)
  
  # Compute the Bures-Wasserstein distance
  dist_squared <- sum(diag(X + Y - 2 * sqrt_mid))
  dist <- sqrt(max(dist_squared, 0))  # Ensure non-negative due to numerical errors
  
  return(dist)
}
####
n<-209
nPerm<-500
# met<-SPD_met #choose different met function
met<-function(A,B){dF_alpha(A, B, alpha=1/3)}
####
data_rest_raw <- readMat("Connect_resting_whole.mat")$subjects
Resting<-list()
for (i in 1:n) {
  Resting[[i]]<-data_rest_raw[i,2][[1]][[1]]
}
D_rest <- GetPairDist( data = Resting,met)
####
Out<-matrix(0,2,3)
data_motor_raw <- readMat("Connect_motor_whole_subM.mat")$subjects
for (region_of_Int in 1:3) {
  Motor<-list()
  for (i in 1:n) {
    Motor[[i]]<-data_motor_raw[i,1,region_of_Int+2][[1]][[1]]
  }
  D_motor <- GetPairDist( data = Motor,met)
  
  Data<-list()
  for (i in 1:n) {
    Data[[i]]<-list(X=Resting[[i]],Y=Motor[[i]])
  }
  
  
  #### Left ####
  set.seed(2025)
  Out[1,region_of_Int]<-profile.test(Data,met,nPerm)
  Out[2,region_of_Int]<-dcov.test(D_rest,D_motor,R=nPerm)$p.value
  
  
}




