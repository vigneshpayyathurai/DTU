# --------------------------------------------------------------
# Plot sliding window or plot final result
sliding <- TRUE
# How many steps to take between each sliding window plot
stepsize <- 5
# --------------------------------------------------------------

# --------------------------------------------------------------
# VARIABLES that sets up the model and MPC (change in these and run to see the result)

# Question 5:
# Maximum amount of heating (kW)
MaxHeat <- 0.5
# Control horizon
N <- 90
# Air heating or floor heating?
Air <- TRUE
# Minimum temperature
Ymin <- 23
# Maximum temperature
Ymax <- 25

# Question 6-7:
# Simulate system and measurement noise to be added
# Random generator seed
set.seed(133)
# Noise level
Noise <- 0

# Question 8:
# Last time step to run for
Tmax <- length(data$timedate)-N
# Should the prices be constant 
Price <- rep(1,Tmax+N)
# Or varying? (comment out below to generate a varying price signal)
#Price <- prbs(6,322,10)+1 
ForecastedPrice <- Price

# Question 9:
# Stochastic control 
Stochastic <- FALSE # Stochastic boundaries?
ViolationFraction <- 0.05 # How many temperature violations allowed?
# --------------------------------------------------------------


# --------------------------------------------------------------
# Set up the mpc control function "control_building()" used below
# Script setting up
source("setup_control_building.R")

# Generate the noise for both states
Bin <- cumsum(rnorm(Tmax,sd=exp(fit1$xm[8])/fit1$xm[4]*sqrt(dt)))
Bm <- cumsum(rnorm(Tmax,sd=exp(fit1$xm[9])/fit1$xm[5]*sqrt(dt)))
# Set the level with the Noise variable
BM <- Noise*rbind(Bin,Bm)

# Init for keeping the results
U <- matrix(NA, nrow=Tmax, ncol=N)
Tall <- matrix(NA, nrow=Tmax, ncol=2)
Tpred <- array(NA, c(2,Tmax,N))

# Set the starting state values
Tall[1, ] <- c(23.5, 23.5)

# Step through and calculate iteratively the control sequence for each time step, and save the result
for(i in 2:Tmax){
    # Calculate the control heating sequence 
    U[i, ] <- control_building(c(Price[i],ForecastedPrice[(i+1):(i+N-1)]), c(rbind(data$Ta[i:(i+N-1)],data$Gv[i:(i+N-1)])), Tall[(i-1), ], Ymax, Ymin, Stochastic)$solution[1:N]
    # Calculate the realized air and floor temperatures for the current time point
    Tall[i, ] <- Ad %*% Tall[(i-1), ] + cBd %*% U[i,1] + ncBd %*% c(data$Ta[i],data$Gv[i]) + t(diff(t(BM)))[,(i-1),drop=FALSE]
    # Calculate the predicted air and floor temperatures
    Tpred[ ,i,1] <- Tall[i, ]
    for(ii in 2:N){
        Tpred[ ,i,ii] <- Ad %*% Tpred[ ,i,ii-1] + cBd %*% U[i,ii] + ncBd %*% c(data$Ta[i-1+ii],data$Gv[i-1+ii])
    }
}


# --------------------------------------------------------------
# Plot the results in two different ways

if(sliding){
    #### Either: Sliding window plot
    #      - Step through the entire sequence and plot in each step the predicted control input (heating)
    #      - Only the first predicted value is realized
    for(i in seq(2,Tmax,by=stepsize)){
        # Plot the current state of the MPC at step i
        plot_sliding()
        # Wait for keyboard input (enter) in the terminal (press "s+enter" to stop)
        if( readline() == "s" ){ break() }
    }
}else{
    #### Or: Plot of final MPC result
    # Plot of all realized variables in one plot
    plot_all()
}
