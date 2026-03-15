library(R.matlab)
library(ODP)
library(expm)
library(ggplot2)
library(dplyr)
library(reshape2)
library(gridExtra)
####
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
####
n<-209
#### Please run the matlab preprocess script to the get the connectivity matrices####
data_rest_raw <- readMat("Connect_resting_whole.mat")$subjects ## 
Resting_whole<-list()
for (i in 1:n) {
  Resting_whole[[i]]<-data_rest_raw[i,2][[1]][[1]]
}
Whole<-list()
Whole[[1]]<-matrix(0,18,18)

for (i in 1:n) {
  Whole[[1]]<-Whole[[1]]+Resting_whole[[i]]/n
}
data_motor_raw <- readMat("Connect_motor_whole_subM.mat")$subjects
for (k in 3:5) {
  region_of_Int<-k
  Motor_whole<-list()
  for (i in 1:n) {
    Motor_whole[[i]]<-data_motor_raw[i,1,region_of_Int][[1]][[1]]
  }
  Whole[[1+k-2]]<-matrix(0,18,18)
  for (i in 1:n) {
    Whole[[1+k-2]]<-Whole[[1+k-2]]+Motor_whole[[i]]/n
  }
}
for (k in 1:4) {
  diag(Whole[[k]])<-0
}


####
prepare_heatmap_data <- function(mat, title) {
  df <- melt(mat)  # Convert matrix to long format
  colnames(df) <- c("X1", "X2", "value")
  df$title <- title  # Add title for facet
  return(df)
}

# Prepare data for ggplot
data_list <- lapply(1:4, function(i) prepare_heatmap_data(Whole[[i]], paste(i)))
plot_data <- do.call(rbind, data_list)


plot_data$column <- c(rep(c("Resting state", "Squeeze left toe", "Squeeze right toe", "Move tongue"), each = 18*18)  )

# Plot using facet_grid for better control over row and column titles
plot_data$column <- factor(plot_data$column, levels = c("Resting state", "Squeeze left toe",
                                                        "Squeeze right toe", "Move tongue"))

# Plot with the reordered column variable
plot_data <- plot_data %>%
  mutate(value = ifelse(X1 == X2, NA, value))  # Set diagonal elements to NA

# Plot with diagonal elements set to gray
ggplot(plot_data, aes(x = X1, y = X2, fill = value)) +
  geom_tile(color = "white") +
  # Horizontal line between rows 9 and 10
  geom_segment(aes(x = 0.5, xend = 18.5, y = 9.5, yend = 9.5), color = "gray30", size = 0.6, inherit.aes = FALSE) +
  # Vertical line between columns 9 and 10
  geom_segment(aes(x = 9.5, xend = 9.5, y = 0.5, yend = 18.5), color = "gray30", size = 0.6, inherit.aes = FALSE) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = median(plot_data$value, na.rm = TRUE),
    na.value = "gray"
  ) +
  facet_grid(cols = vars(column), switch = "y") +
  labs(x = NULL, y = NULL, fill = "Correlation") +
  theme_minimal() +
  scale_y_reverse() +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    strip.text.x = element_text(size = 12, face = "bold"),
    strip.text.y = element_text(size = 12, face = "bold", angle = 0),
    strip.placement = "outside",
    panel.spacing = unit(1, "lines"),
    panel.grid = element_blank()
  )



