library(Rcpp)
sourceCpp("utlis_test.cpp")
source("profile.test.R")
source("utlis.R")
#### generate R1 data in Supplement####
#### H0 ####
n<-200;rho<-0
set.seed(1)
Data<-generate_Cir(n,rho)
p_0<-profile.test(Data,met_R1,400)

####H1####
n<-200;rho<-1
set.seed(1)
Data<-generate_Cir(n,rho)
p_1<-profile.test(Data,met_R1,400)
