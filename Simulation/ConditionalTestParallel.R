library(parallel)
Get_R<-function(r){
  nPerm<-400
  h<-0.18
  workgrid_p <- seq(0,pi,length=201)
  set.seed(r)
  library(Rcpp)
  library(ODP)
  source("utlis.R")
  source("conditional.test.R")
  sourceCpp("utlis_cond_test.cpp")
  met_R1<-function(a,b){
    norm(a-b,"2")
  }
  met_sphere<-function(a,b){
    return(acos(max(-1,min(t(a)%*%b,1))   ) )
  }
  met_W2<-function(a,b){
    l2metric(a,b,qSup)
  }
  qSup <- seq(0,1,len=201)[-c(1,201)]
  samp_cand<-c(200)
  r_types<-c("Log")
  p_cand<-c(1)
  rho_cand<-seq(0,1,length=11)
  Out<-list()
  Out[["proposed"]]<-list()
  for (rho_t in r_types) {
    for (p in p_cand) {
      rho_p<-paste0(rho_t,p)
      Out[["proposed"]][[rho_p]]<-list()
      for (s in 1:length(samp_cand)) {
        Out[["proposed"]][[rho_p]][[s]]<-list()
        n<-samp_cand[s]
        for (j in 1:length(rho_cand)) {
          Out[["proposed"]][[rho_p]][[s]][[j]]<-list()
          rho<-rho_cand[j]
          Data <- vector("list", n)  # initialize list of length n

          for (i in 1:n) {
            Z <- runif(1, 0, 1)
            mean_X<-Z+runif(1,-1,1)
            mean_Y<-Z+rho*log(4*mean_X^2) + runif(1,-1,1)
            X<-qnorm(qSup,mean =mean_X,sd=1)
            Y<-qnorm(qSup,mean =mean_Y,sd=1)
            Data[[i]] <- list(Z = Z, X = X, Y = Y)
          }
          Out[["proposed"]][[rho_p]][[s]][[j]]<-conditional.test(Data,h,workgrid_p,met_W2,nPerm)
        }
      }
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


save( res, file = paste0("S50_Log_new2p_10_h018_200_new.RData") )


