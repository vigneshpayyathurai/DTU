# The controllable inputs e.g. heating in this example, but not outside air temperature or solar radiation
Controllable <- c(FALSE,TRUE,FALSE) 

# Separate between the controllable (control variables) and non-controllable (disturbances) inputs, by using two input-vectors
if(Air){
  cBd <- Bd[ ,Controllable,drop=FALSE]
  ncBd <- Bd[ ,!Controllable,drop=FALSE]
}else{
  cBd <- altBd[ ,Controllable,drop=FALSE]
  ncBd <- altBd[ ,!Controllable,drop=FALSE]
}

# Set up and calculate matrices used for setting the constraints 
Phie <- NULL
Phix <- NULL
Gu <- NULL
Gd <- NULL
for (i in 1:N){
  Phix <- rbind(Phix, C %*% (Ad %^% i) )
  #Phie <- rbind(Phie, C %*% (Ad %^% (i-1)) %*% K)
  
  gu <- NULL
  gd <- NULL
  for (j in i:(-N+i+1)){
    if (j>0){
      gu <- cbind(gu, C %*% (Ad %^% (j-1)) %*% cBd)
      gd <- cbind(gd, C %*% (Ad %^% (j-1)) %*% ncBd)
    } else{
      gu <- cbind(gu, C %*% (Ad %*% cBd * 0))
      gd <- cbind(gd, C %*% (Ad %*% ncBd * 0))
    }
    
  }
  Gu <- rbind(Gu,gu)
  Gd <- rbind(Gd,gd)
}

# Set up and calculate the matrix of numeric constraint coefficients used in the lp() function
Ainq <- cbind(rbind(-Gu, Gu, matrix(0,nrow=dim(Gu)[1], ncol=dim(Gu)[2])), rbind(-diag(dim(Gu)[1]), -diag(dim(Gu)[1]), -diag(dim(Gu)[1])))
# Constraint types
dir <- rep("<=", N*3)
types <- rep("C", N*2)

### Comment out if using RGLP 
Ainq <- rbind(Ainq,cbind(diag(N),matrix(0,N,N)))
######

# Constraints when using RGLP 
Bounds <- list(lower=list(ind = seq(1L,2*N),val=numeric(2*N)), upper=list(ind=seq(1L,2*N), val=c(rep(MaxHeat,N),rep(Inf,N))))

# The matrices to be added if stochasticity in used in the MPC
Sigma <- Noise*matrix(c(exp(fit1$xm[8])/fit1$xm[4]*sqrt(dt),0,
                        0,exp(fit1$xm[9])/fit1$xm[5]*sqrt(dt)),byrow = TRUE,nrow=2)^2
Uncertainty <- sqrt(rowSums(apply(Phix%*%Sigma,2,cumsum)))

#### The function which calculates the solution to the MPC linear program minimization
control_building <- function(Price,e,T,Tmax,Tmin,Stochastic=0){
  Penalty <- 1E+12 # Penalty for violating temperature constraints
  N <- length(Price) # Predictin Horizon
  f <- t(c(Price,rep(Penalty,N)))
  
  binq <- matrix(c(-Tmin+qnorm(ViolationFraction)*Stochastic*Uncertainty+Phix%*%T+Gd%*%e,Tmax-qnorm(ViolationFraction)*Stochastic*Uncertainty-Phix%*%T-Gd%*%e,numeric(N),rep(MaxHeat,N)),ncol=1)
  #Rglpk_solve_LP(f,Ainq,dir,binq,bounds=Bounds,types=types) # Change the remaining lines for this one if using LGPK solver
  lp(objective.in = f, const.mat = Ainq, const.dir = "<=", const.rhs = binq)
}


#### Misc for plotting later
# Helping function for scaling plots
scl <- function(x, offset=0, rng=1){
  delta <- diff(range(x,na.rm=TRUE))
  if(delta == 0){
    (x-min(x,na.rm=TRUE)) + offset
  }else{
    (x-min(x,na.rm=TRUE))/ delta * rng + offset
  }
}
# Used for placing the input lines
offset <- 0.4
