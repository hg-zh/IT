library(ODP)
library(ggplot2)
library(cowplot)
library(reshape2) 
library(KernSmooth)
ll_joint <- function(U, V, Z, hn, z, workgrid_p) {
  # Number of data points
  n <- length(U)
  # Number of grid points
  L <- length(workgrid_p)
  # Initialize output matrix
  F_hat_matrix <- matrix(0, nrow = L, ncol = L)
  
  # Epanechnikov kernel function (vectorized)
  K <- function(x) {
    k_vals <- 0.75 * (1 - x^2)
    k_vals[abs(x) > 1] <- 0  # Set values outside the support to 0
    return(k_vals)
  }
  
  # Compute kernel weights for all data points at once (vectorized)
  Z_scaled <- (Z - z) / hn
  kernel_weights <- K(Z_scaled)
  
  # Construct design matrix for local linear regression
  X_matrix <- cbind(1, Z - z)
  
  # Precompute X'WX for all grid points
  W_diag <- diag(kernel_weights)  # Diagonal weight matrix
  XtWX <- crossprod(X_matrix, W_diag %*% X_matrix)  # More efficient than t() %*% 
  
  # Check singularity (to avoid computational errors)
  if (det(XtWX) == 0) {
    return(matrix(NA, nrow = L, ncol = L))  # If singular, return NA matrix
  }
  
  # Compute X'W once for efficiency
  XtW <- crossprod(X_matrix, W_diag)
  
  # Compute regression coefficients β = (X'WX)^(-1) X'W * response efficiently
  XtWX_inv <- solve(XtWX)  # Inverse of X'WX
  
  # Loop only over grid points
  for (i in 1:L) {
    u <- workgrid_p[i]
    indicator_U <- as.numeric(U <= u)  # Precompute once
    
    for (j in 1:L) {
      v <- workgrid_p[j]
      indicator_V <- as.numeric(V <= v)
      
      # Compute response vector
      response <- indicator_U * indicator_V
      
      # Compute β coefficients efficiently
      beta_hat <- XtWX_inv %*% XtW %*% response
      
      # Store the estimated function value
      F_hat_matrix[i, j] <- beta_hat[1]  # Intercept term is the estimate
    }
  }
  
  return(F_hat_matrix)
}
ll_marginal <- function(U, Z, hn, z, workgrid_p) {
  # Number of data points
  n <- length(U)
  # Number of grid points
  L <- length(workgrid_p)
  # Initialize output vector
  F_hat_vector <- numeric(L)
  
  # Epanechnikov kernel function (vectorized)
  K <- function(x) {
    k_vals <- 0.75 * (1 - x^2)
    k_vals[abs(x) > 1] <- 0  # Set values outside the support to 0
    return(k_vals)
  }
  
  # Compute kernel weights for all data points at once (vectorized)
  Z_scaled <- (Z - z) / hn
  kernel_weights <- K(Z_scaled)
  
  # Construct design matrix for local linear regression
  X_matrix <- cbind(1, Z - z)
  
  # Precompute X'WX for efficiency
  W_diag <- diag(kernel_weights)  # Diagonal weight matrix
  XtWX <- crossprod(X_matrix, W_diag %*% X_matrix)  # Faster than t() %*%
  
  # Check for singularity (avoid computational errors)
  if (det(XtWX) == 0) {
    return(rep(NA, L))  # If singular, return NA vector
  }
  
  # Compute X'W once for efficiency
  XtW <- crossprod(X_matrix, W_diag)
  
  # Loop only over grid points
  for (i in 1:L) {
    u <- workgrid_p[i]
    
    # Compute indicator function
    indicator_U <- as.numeric(U <= u)
    
    # Compute response vector
    response <- indicator_U
    
    # Compute β coefficients efficiently
    beta_hat <- solve(XtWX) %*% XtW %*% response
    
    # Store the estimated function value
    F_hat_vector[i] <- beta_hat[1]  # Intercept term is the estimate
  }
  
  return(F_hat_vector)
}
compute_Rj <- function(workgrid_p, Fz_XY, Fz_X, Fz_Y) {
  # Number of grid points
  L <- length(workgrid_p)
  
  # Initialize integral value
  integral_value <- 0
  
  # Approximate dFz_XY(u,v) using finite differences
  dFz_XY <- matrix(0, nrow = L, ncol = L)
  
  for (i in 2:L) {
    for (j in 2:L) {
      dFz_XY[i, j] <- (Fz_XY[i, j] - Fz_XY[i - 1, j] - Fz_XY[i, j - 1] + Fz_XY[i - 1, j - 1])
    }
  }
  
  # Compute the integral using discrete summation
  for (i in 1:L) {
    for (j in 1:L) {
      # Compute the squared difference inside the integral
      integrand_value <- (Fz_XY[i, j] - Fz_X[i] * Fz_Y[j])^2
      
      # Sum up using the weight dFz_XY
      integral_value <- integral_value + integrand_value * dFz_XY[i, j]
    }
  }
  
  return(integral_value)
}

load("pre-processedData.RData")
country_vector <-unique(sapply(Data, function(x) x[["country"]])) 
workgrid_q <- seq(0,1,length=401)
workgrid_p <- seq(0,0.2,length=201)
###whole country 
R<-c();X<-c()
for (i in 1:length(Data)) {
  h<-2
  U<-c();V<-c();Z<-c()
  Z_i<-Data[[i]]$Z
  for (j in 1:length(Data)) {
    if((Data[[j]]$Z<=Z_i+h)&(Data[[j]]$Z>=Z_i-h) ){
      U[length(U)+1]<-l2metric( Data[[j]]$X,  Data[[i]]$X, workgrid_q )
      V[length(V)+1]<-l2metric( Data[[j]]$Y, Data[[i]]$Y, workgrid_q )
      Z[length(Z)+1]<-Data[[j]]$Z
    }
  }
  Mat_UV<-ll_joint(U,V,Z,h,Z_i,workgrid_p)
  Vec_U<-ll_marginal(U,Z,h,Z_i,workgrid_p)
  Vec_V<-ll_marginal(V,Z,h,Z_i,workgrid_p)
  R[i]<-compute_Rj(workgrid_p, Mat_UV, Vec_U, Vec_V)
  X[i]<-Z_i
}
###
x_grid<-seq(1983,2018,0.5)
D_all<-locpoly(X,R,bandwidth = h, degree = 1)


df <- data.frame(x = D_all$x, y = D_all$y)
df$y<-df$y*30
year_breaks <- seq(1983, 2018, by = 5)  # Custom sequence for x-axis ticks

# Create the ggplot2 line plot
p_all <- ggplot(df, aes(x = x, y = y)) +
  geom_line(color = "black", linewidth = 1.2) +ylim(c(0.002*30,0.016*30))+  # Line plot
  labs(title="All Countries/Regions",x = "Calendar Year",y="Conditional Profile  Association") +
  scale_x_continuous(breaks = year_breaks) +  # Set custom x-axis ticks
  theme_minimal()


#### East Eur counties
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

###E country 
R<-c();X<-c()
for (i in 1:length(Data_E)) {
  h<-2
  U<-c();V<-c();Z<-c()
  Z_i<-Data_E[[i]]$Z
  for (j in 1:length(Data_E)) {
    if((Data_E[[j]]$Z<=Z_i+h)&(Data_E[[j]]$Z>=Z_i-h) ){
      U[length(U)+1]<-l2metric( Data_E[[j]]$X,  Data_E[[i]]$X, workgrid_q )
      V[length(V)+1]<-l2metric( Data_E[[j]]$Y, Data_E[[i]]$Y, workgrid_q )
      Z[length(Z)+1]<-Data_E[[j]]$Z
    }
  }
  Mat_UV<-ll_joint(U,V,Z,h,Z_i,workgrid_p)
  Vec_U<-ll_marginal(U,Z,h,Z_i,workgrid_p)
  Vec_V<-ll_marginal(V,Z,h,Z_i,workgrid_p)
  R[i]<-compute_Rj(workgrid_p, Mat_UV, Vec_U, Vec_V)
  X[i]<-Z_i
}
###

D_E<-locpoly(X,R,bandwidth = h, degree = 1)


df_e <- data.frame(x = D_E$x, y = D_E$y)
df_e$y<-df_e$y*30


year_breaks <- seq(1983, 2018, by = 5)  # Custom sequence for x-axis ticks

# Create the ggplot2 line plot
p_e <- ggplot(df_e, aes(x = x, y = y)) +
  geom_line(color = "red", linewidth = 1.2) +ylim(c(0.002*30,0.016*30))+  # Line plot
  labs(title="Eastern European Group",x = "Calendar Year",y="Conditional Profile  Association") +
  scale_x_continuous(breaks = year_breaks) +  # Set custom x-axis ticks
  theme_minimal()


###D country 
R<-c();X<-c()
for (i in 1:length(Data_D)) {
  h<-2
  U<-c();V<-c();Z<-c()
  Z_i<-Data_D[[i]]$Z
  for (j in 1:length(Data_D)) {
    if((Data_D[[j]]$Z<=Z_i+h)&(Data_D[[j]]$Z>=Z_i-h) ){
      U[length(U)+1]<-l2metric( Data_D[[j]]$X,  Data_D[[i]]$X, workgrid_q )
      V[length(V)+1]<-l2metric( Data_D[[j]]$Y, Data_D[[i]]$Y, workgrid_q )
      Z[length(Z)+1]<-Data_D[[j]]$Z
    }
  }
  Mat_UV<-ll_joint(U,V,Z,h,Z_i,workgrid_p)
  Vec_U<-ll_marginal(U,Z,h,Z_i,workgrid_p)
  Vec_V<-ll_marginal(V,Z,h,Z_i,workgrid_p)
  R[i]<-compute_Rj(workgrid_p, Mat_UV, Vec_U, Vec_V)
  X[i]<-Z_i
}
###

D_D<-locpoly(X,R,bandwidth = h, degree = 1)



df_d <- data.frame(x = D_D$x, y = D_D$y)
df_d$y<-df_d$y*30
year_breaks <- seq(1983, 2018, by = 5)  # Custom sequence for x-axis ticks



# Create the ggplot2 line plot
p_d <- ggplot(df_d, aes(x = x, y = y)) +
  geom_line(color = "blue", linewidth = 1.2) + ylim(c(0.002*30,0.016*30))+ # Line plot
  labs(title="Western/Asian Group",x = "Calendar Year",y="Conditional Profile  Association") +
  scale_x_continuous(breaks = year_breaks) +  # Set custom x-axis ticks
  theme_minimal()
plot_grid(p_all,p_e,p_d,nrow = 1)


