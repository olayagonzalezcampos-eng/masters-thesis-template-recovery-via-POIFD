##### Auxiliar functions for Depth-based estimation in the Latent Deformation Model

# Monotone transformation of an individual curve (as in Dupuy, Loubes and Maza, Statistics and Computing 2011)
monot <- function(x) { 
  # x is a vector representing a single realization of a curve
  m <- length(x)
  x.mon <- x
  if(m>1){
    for (k in 2:m){
      x.mon[k]<-x.mon[k-1]+abs(x[k]-x[k-1])
    }
  }
  return(x.mon) 
}

# Moving average smoothing of a sample of curves with adaptive window length
moving_average <- function(xmat, order,thresh=10^-5){
  cmx = colMeans(xmat)
  xmat_ma = t(apply(xmat,1,forecast::ma,order=order))
  cmx_new = colMeans(xmat_ma)
  
  m=ncol(xmat)
  
  k = round(order/2)
  i1= k+1
  i2= m-k
  msre= mean( ((cmx-cmx_new)/cmx)[i1:i2]^2)
  
  if ( msre > thresh){
    or=order-1
    while(msre > thresh){
      xmat_ma = t(apply(xmat,1,forecast::ma,order=or))
      cmx_new = colMeans(xmat_ma)
      k = round(or/2)
      i1= k+1
      i2= m-k
      msre= mean( ((cmx-cmx_new)/cmx)[i1:i2]^2)

      or=or-1
    }
    or = or +1
  }else{
    or=order+1
    while(msre< thresh & or<m/3){
      xmat_ma = t(apply(xmat,1,forecast::ma,order=or, m = m))
      cmx_new = colMeans(xmat_ma)
      k = round(or/2)
      i1= k+1
      i2= m-k
      msre= mean( ((cmx-cmx_new)/cmx)[i1:i2]^2)

      or=or+1
    }
    or = or -1
  }
  
  or = ifelse(or==1,order,or)     #in case no smoothing order preserves the curves well enough, we keep the original one (m/5)
  xmat_ma = t(apply(xmat,1,mov_avg,order=or, m = m))
  
  return(xmat_ma)
}
mov_avg <- function(x, order, m = length(x)){
  x_ma <- forecast::ma(x, order = order)
  k  <- round(order/2)
  or <- k
  for (j in 1:k){ # fill in values at the extremes
    j1 <- k - j + 1
    j2 <- m - k + j
    x_ma[j1] <- mean(c(x[1:j1], x_ma[(j1+1):(j1+or)]))
    x_ma[j2] <- mean(c(x_ma[(j2-or):(j2-1)], x[j2:m]))
    or <- or - 1
  }
  x_ma[1] <- x[1]
  x_ma[m] <- x[m]
  x_ma
}

# monotone transformation and normalization of the multivariate functions, possibly including smoothing
MonTrans <- function(x,smooth=TRUE, method="MA", bw=0.01) { 
             # x is matrix or data.frame with n rows (individuals) and m columns (time points)
  
  n <- nrow(x); m <- ncol(x) # n: number of observations (curves);  m: length of time grid

  # smoothing
    if (smooth==TRUE & method=="MA"){
      x = moving_average(x,order=round(m/5))
    }
  
  # normalisation of the curves
  amp <- abs(apply(x,1,max))                                       
  amp_j_mat <- matrix(rep(amp,each=m),nrow=n, byrow=T)
  x.nor<- x/amp_j_mat

  # monotone transformation of the curves (as in Dupuy, Loubes and Maza, Statistics and Computing 2011)
  x.mon<- matrix(,n,m)
  for (i in 1:n) {
     x.mon[i,] <- monot(x.nor[i,])
  }

  return(list(mon.data.df = x.mon, mon.data.nor.df = x.mon, data.nor.df = x.nor, amp=amp, smooth=data.frame(x)))

}

# Deepest curve in the pooled monotone sample (or trimmed mean of deepest curves)
median_overall_monot <- function(xmon, x, t, trim = 0){
  # x   : n x m matrix (observed/normalized sample)
  # xmon: n x m matrix with the monotone sample
  # t   : length-m time grid (passed explicitly; do NOT rely on a global)
  n <- nrow(x); m <- ncol(x)
  
  x_fd <- roahd::fData(t, xmon)            # t is the grid argument, not base::t()
  mbd  <- roahd::MBD(x_fd)
  med  <- sort(mbd, decreasing = TRUE, index.return = TRUE)$ix[1:(trim*n + 1)]
  if (length(med) > 1){
    median_curve <- colMeans(x[med, ])     # trimmed mean of deepest curves
  } else {
    median_curve <- x[med, ]
  }
  list(median_curve = median_curve, med = med)
}

function_composition <- function(x,y,t){ #return y^-1(x(t)), y is a strictly monotone function
  #y is a vector of length m
  #x is a vector of length m
  #t is a vector of length m, with the time domain of x and y
  
  m = length(x)
  mi = min(y)
  ma = max(y)
   
  xout = mi+(ma-mi)*(x-min(x))/(max(x)-min(x))  #adjust to ensure xout and y have the same range 
  
  idd = seq(1,m,10)   #low resolution for linear interpolation to avoid problems at "almost plateaux": we sample 1 every 10 points
  tt = c(min(t),t[idd],max(t) ) 
  
  vec = c(min(xout), xout[idd], max(xout) )  #low resolution of the values in xout
  xx = unique(vec )
  idx=which(!duplicated(vec)) #which indexes in vec have been retained
  tt0 = tt[idx]
  
  zz=approx(y, t , xx, rule=2)$y  #low_res estimate of y^-1(x(t)) at tt0 by linear interpolation
  
  z <- demography::cm.spline(tt0,zz,n=m)$y  #cubic spline monotonic interpolation of  y^-1(x(t)) at t
  z[c(1,m)] <- t[c(1,m)] # We force extremes to be tied to the starting and end points of the interval 
  
  return(z)
}

# Individual warping function estimates
warp_est <- function(D, t, L_hat){ #D is the output of MonTrans; t the vector of time points; L_hat the estimated common amplitude function
  
  x <- D$mon.data.nor.df   #monotone normalized sample
  
  n <- nrow(x); m <- ncol(x) # n: number of observations (curves);  m: length of time grid

  y = monot(L_hat) #monotonized version the L_hat
  h  <- matrix(0, nrow=n, ncol=m)
  for(i in 1:n){    
      
      xout = x[i,]  # i-th monotone normalized curve 
      h[i,] <- function_composition(xout,y,t)
  }

  return(h)
}

# Registered curves
registered_curves <- function(x, h_hat, t){
  # x is matrix or data.frame with n rows (individuals) and m columns (time points)
  # h_hat is an n*m matrix with the individual warping function estimates 
  #t is a vector of length m, with the observation time poins
  
  n <- nrow(x); m <- ncol(x) # n: number of observations (curves);  m: length of time grid
  
  x_registered = matrix(0, nrow = n, ncol=m)
  for(i in 1:n){  

        h_inv = approx(h_hat[i,], t, t,rule=2)$y    #h_i^-1
        x_registered[i,] = approx(t,x[i,],h_inv,rule=2)$y        #x_ij(h_ij^-1)

    }

  return(x_registered)
}


