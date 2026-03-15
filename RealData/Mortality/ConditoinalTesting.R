library(ODP)
library(ggplot2)
library(cowplot)
library(reshape2) 
library(KernSmooth)
library(parallel)
library(Rcpp)
#### Load the functions in Simulation Folder ####
sourceCpp("utlis_cond_test.cpp")
source("conditional.test.R")
source("utlis.R")
#### load the preprocessed data ####
load("pre-processedData.RData")
country_vector <-unique(sapply(Data, function(x) x[["country"]])) 
workgrid_q <- seq(0,1,length=401)
workgrid_p <- seq(0,0.2,length=201)
nPerm<-400

EE_country<-c("BGR","BLR","CZE","EST","HUN","LTU" ,"LVA" ,"POL","SVK", "SVN")
De_country<-setdiff(country_vector,EE_country)
Data_E<-list();Data_D<-list()
for (i in 1:length(Data)) {
  if(Data[[i]]$country  %in% EE_country){
    Data_E[[length(Data_E)+1]]<-Data[[i]]
  }
}
for (i in 1:length(Data)) {
  if(Data[[i]]$country  %in% De_country){
    Data_D[[length(Data_D)+1]]<-Data[[i]]
  }
}
met_l2<-function(x,y){
  return(l2metric(x,y,sup=workgrid_q))
}
####E-countries
set.seed(2025)

p_E<-conditional.test(Data_E,2,workgrid_p,met_l2,nPerm)
system.time({p_D<-conditional.test(Data_D,2,workgrid_p,met_l2,nPerm)})


