##### Depth-based estimation in the univariate time-warping model
source("DB_est_functions_univ.R")   # depth-based estimation auxiliary functions

## Depth-based estimation in the latent deformation model
DB_est <- function(data, t, smooth=TRUE, method = "MA"){ 
          # data is a matrix or data.frame with n rows (individuals) and m columns (time points)
          # t is a vector of length m with time points
  
  # obtain strictly monotone curves
  D <- MonTrans(data,smooth=smooth, method="MA") #smoothing with moving average
  
  # Lambda estimate as the deepest curve in the monotone global sample
  L_med <- median_overall_monot(D$mon.data.nor.df, D$data.nor.df, t)
  L_hat <- L_med$median_curve
  
  # Individual warping function estimates
  h_hat <- warp_est(D, t, L_hat)

  # Registered curves
  x_reg <- registered_curves(data, h_hat, t)


return(list(D=D,L_med=L_med, L_hat=L_hat,  h_hat = h_hat, x_reg = x_reg, a=mean(D$amp)))

}
