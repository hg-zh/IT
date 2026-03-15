library(parallel)
Get_R<-function(r){
  p<-100
  sample_size_cand<-c(200,400,800,1600)
  set.seed(r)
  library(ODP)
  library(Ball)
  library(energy)
  library(Rcpp)
  sourceCpp("utlis_test.cpp")
  source("profile.test.R")
  source("utlis.R")
  nPerm<-500
  data_gen<-function(n,p,rho,setting=1){
    X = matrix(rnorm(n*p), n, p)
    Y = matrix(rnorm(n*p), n, p)
    Y[,1:10] = rho*log(4*X[,1:10]^2)  + rnorm(n)
    Data<-list()
    for (i in 1:n) {
      Data[[i]]<-list(X=X[i,],Y=Y[i,])
    }
    return(Data)
  }
  rho_cand<-c(0,1)
  Out<-list()
  for (s in 1:length(sample_size_cand)) {
    Out[[s]]<-list()
    n<-sample_size_cand[s]
    for (j in 1:length(rho_cand)) {
      rho<-rho_cand[j]
      Data<-data_gen(n,p,rho,setting)
      Out[[s]][[j]]<-list()
      Data_X<-list();Data_Y<-list()
      for (i in 1:n) {
        Data_X[[i]]<-Data[[i]]$X
        Data_Y[[i]]<-Data[[i]]$Y
      }
      D_x <- GetPairDist( data = Data_X,met_R1)
      D_y<- GetPairDist( data = Data_Y,met_R1)
      Out[[s]][[j]][["ball"]]<-bcov.test(D_x,D_y,num.permutations = nPerm,
                                         distance = T,num.threads = 1)$p.value
      Out[[s]][[j]][["energy"]]<-dcov.test(D_x,D_y,R=nPerm)$p.value
      Out[[s]][[j]][["proposed"]]<-profile.test(Data,met_R1,nPerm)
    }
  }
  return(Out)
}

system.time({
  cl <- makeCluster(getOption("cl.cores", 100));
  res<-parLapply(cl, 1:200,Get_R)
  stopCluster(cl)
  rm(cl)
})


save( res, file = paste0("HighD3_sample_size_10p.RData") )


