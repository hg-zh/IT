library(Rcpp)
sourceCpp("utlis_cond_test.cpp")
source("utlis.R")
source("conditional.test.R")
#### generate sphere data ####
#### H0 ####
n<-200
set.seed(1)
Data <- vector("list", n)  # initialize list of length n
rho<-0 #H0, X and Y are independent
for (i in 1:n) {
  Z <- runif(1, 0, 1)
  X<-rnorm(3,0,1)
  Y<-rnorm(3,0,1)
  X[1]<-Z+X[1]
  Y[1]<-Z+rho*log(4*X[1]^2)+rnorm(1,0,1)
  X<-X/norm(X,"2")
  Y<-Y/norm(Y,"2")
  Data[[i]] <- list(Z = Z, X = X, Y = Y)
}
met_sphere<-function(a,b){
  return(acos(max(-1,min(t(a)%*%b,1))   ) )
}
set.seed(1)
#### perform the permutation test ####
p_0<-conditional.test(Data,0.18,seq(0,pi,length=201),met_sphere,50)  #for nPerm=50 will use 35s)
p_0
#### H1 ####
set.seed(1)
rho<-1  #H1, X and Y are independent
for (i in 1:n) {
  Z <- runif(1, 0, 1)
  X<-rnorm(3,0,1)
  Y<-rnorm(3,0,1)
  X[1]<-Z+X[1]
  Y[1]<-Z+rho*log(4*X[1]^2)+rnorm(1,0,1)
  X<-X/norm(X,"2")
  Y<-Y/norm(Y,"2")
  Data[[i]] <- list(Z = Z, X = X, Y = Y)
}
met_sphere<-function(a,b){
  return(acos(max(-1,min(t(a)%*%b,1))   ) )
}
set.seed(1)
#### perform the permutation test ####
p_1<-conditional.test(Data,0.18,seq(0,pi,length=201),met_sphere,50)  #for nPerm=50 will use 35s)
p_1





