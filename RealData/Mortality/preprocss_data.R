library(KernSmooth)

Get_F<-function(x,a,b){#interplotation
  return(approx(a,b,x,rule=2)$y)
}
Get_Inverse<-function(u,y){#get inverse
  min=range(y)[1];max=range(y)[2]
  temp<-seq(min,max,length.out=length(u))
  for (i in 2:{length(u)-1}) {
    temp[i]<-uniroot((function(x) Get_F(x,a=u,b=y)-temp[i]  ),lower = range(u)[1],upper = range(u)[2])[1]$root
  }
  temp[1]<-range(u)[1]
  temp[length(u)]<- range(u)[2]
  return(temp)
}


setwd("Mortality/lt_female/fltper_1x1")
File_list_fm <- list.files(pattern="*.txt")
n<-length(File_list_fm)
Country_list<-c()
for (i in 1:n) {
  Country_list[i]<-gsub(".fltper_1x1.txt", "", File_list_fm[i])
}

Data_raw_fm<-list()
for(i in 1:n){
  Data_raw_fm[[i]]<-read.table(file = File_list_fm[i],skip=1,header = T)
}
setwd("Mortality/lt_male/mltper_1x1")
File_list_m <- list.files(pattern="*.txt")
Country_list_m<-c()
for (i in 1:n) {
  Country_list_m[i]<-gsub(".mltper_1x1.txt", "", File_list_m[i])
}
Country_list==Country_list_m
Data_raw_m<-list()
for(i in 1:n){
  Data_raw_m[[i]]<-read.table(file = File_list_m[i],skip=1,header = T)
}
Data_raw<-data.frame()
for (i in 1:n) {
  tempm<-Data_raw_m[[i]][,c(1,2,7)]
  tempm<-data.frame(tempm,gender=rep(1,length(tempm[,1])))
  tempfm<-Data_raw_fm[[i]][,c(1,2,7)]
  tempfm<-data.frame(tempfm,gender=rep(0,length(tempfm[,1])))
  temp<-rbind(tempm,tempfm)
  temp<-data.frame(temp,country=rep(Country_list[i],length(temp[,1]) ))
  Data_raw<-rbind(Data_raw,temp)
  remove(temp,tempm,tempfm)
  remove(i)
}
#####Data clean
Country_list<-unique(Data_raw$country)
n<-length(Country_list)
Year_range<-matrix(0,n,2)
for (i in 1:n) {
  Year_range[i,]<-range(Data_raw[Data_raw$country==Country_list[i],1 ])
}
max(Year_range[,1]);min(Year_range[,2])
quantile(Year_range[,1],0.9);quantile(Year_range[,2],0.9)
Out_in<-sort(c(which(Year_range[,1]>1983),which(Year_range[,2]<2017)))
Data_83to17<-Data_raw
for (i in 1:10) {
  Data_83to17<-Data_83to17[!(Data_83to17$country==Country_list[Out_in[i]]), ]
}
####
Data_male<-Data_83to17[Data_83to17$gender==1,]
Data_male<-Data_male[!(Data_male$country=="DEUTE"|Data_male$country=="DEUTW"|Data_male$country=="FRACNP"|Data_male$country=="GBR_NIR"|Data_male$country=="GBR_NP"|Data_male$country=="GBR_SCO"|Data_male$country=="GBRCENW"),]
Data_female<-Data_83to17[Data_83to17$gender==0,]
Data_female<-Data_female[!(Data_female$country=="DEUTE"|Data_female$country=="DEUTW"|Data_female$country=="FRACNP"|Data_female$country=="GBR_NIR"|Data_female$country=="GBR_NP"|Data_female$country=="GBR_SCO"|Data_female$country=="GBRCENW"),]
####
Country_list<-unique(Data_female$country)
n<-length(Country_list)
Year_range<-1983:2018;Time<-length(Year_range)
X<-0:100
x<-seq(0,100,0.25)
Data_den_f<-list()
Data_p_f<-list()
Data_q_f<-list()
for (i in 1:n) {
  den_list<-list()
  p_list<-list()
  q_list<-list()
  for (j in 1:Time){
    Data_i_j<-Data_female[(Data_female$country==Country_list[i])&(Data_female$Year==Year_range[j]), ]
    den_temp<-locpoly(X , Data_i_j$dx[1:101] , bandwidth=2, degree=1)
    den_temp$y<-den_temp$y/sum((den_temp$y)/4)
    den_list[[j]]<-den_temp$y
    den_list[[j]][1]<-0
    p_list[[j]]<-cumsum(den_list[[j]])/(cumsum(den_list[[j]])[length(x)])
    q_list[[j]]<-Get_Inverse(x/100,p_list[[j]])
  }
  Data_den_f[[i]]<-den_list
  Data_p_f[[i]]<-p_list
  Data_q_f[[i]]<-q_list
  remove(den_list,Data_i_j,den_temp,i,j,p_list,q_list)
}
Data_den_m<-list()
Data_p_m<-list()
Data_q_m<-list()
for (i in 1:n) {
  den_list<-list()
  p_list<-list()
  q_list<-list()
  for (j in 1:Time){
    Data_i_j<-Data_male[(Data_male$country==Country_list[i])&(Data_male$Year==Year_range[j]), ]
    den_temp<-locpoly(X , Data_i_j$dx[1:101] , bandwidth=2, degree=1)
    den_temp$y<-den_temp$y/sum((den_temp$y)/4)
    den_list[[j]]<-den_temp$y
    den_list[[j]][1]<-0
    p_list[[j]]<-cumsum(den_list[[j]])/(cumsum(den_list[[j]])[length(x)])
    q_list[[j]]<-Get_Inverse(x/100,p_list[[j]])
  }
  Data_den_m[[i]]<-den_list
  Data_p_m[[i]]<-p_list
  Data_q_m[[i]]<-q_list
  remove(den_list,Data_i_j,den_temp,i,j,p_list,q_list)
}
####
Data<-list()
for (i in 1:n) {
  for (j in 1:Time) {
    temp<-list()
    temp[['country']]<-Country_list[[i]]
    temp[['X']]<-Data_q_m[[i]][[j]]
    temp[['Y']]<-Data_q_f[[i]][[j]]
    temp[['Z']]<-Year_range[j]
    Data[[length(Data)+1]]<-temp
  }
}

save(Data,file="pre-processedData.RData")











