#----------------------------------------------------------------
# Maximum likelihood estimation of a simple mean model
#----------------------------------------------------------------
# This exercise demonstrates the maximum likelihood (ML) principle on the
# simplest possible model: a sample from a normal distribution. The aim is to
# get a hands-on understanding of the likelihood, the negative log-likelihood,
# the optimization that finds the estimates, and the parameter uncertainty
# obtained from the curvature (Hessian / Fisher's information) of the
# log-likelihood. No data file is needed, the data is simulated.

# Two packages are needed, install them first if not already installed:
#install.packages("numDeriv")   # for the numerical Hessian (hessian())
#install.packages("animation")  # for the optimization animations (ani.pause())
library(numDeriv)
library(animation)


#----------------------------------------------------------------
# Simulate a sample from a normal distributed population
#----------------------------------------------------------------
# Specify the population parameters
mu <- 150
sigma <- 20
# Number of observations
n <- 100
# Randomly sample n observations from the normal distribution
y <- rnorm(n = n, mean = mu, sd = sigma)

# Plot the distribution of the sample
hist(y, prob=TRUE, xlim=c(0,300))
xseq <- seq(50,250,len=1000)
# Plot the distribution of the population
lines(xseq, dnorm(xseq, mean = mu, sd = sigma))

#--------
# - Change the parameters mu and sigma, see how the values in the sample change (note the fixed xlim on the histogram)
# - Change the number of observations, when is the sample distribution closer to the population distribution?
#--------


#----------------------------------------------------------------
# Maximum-likelihood function
#----------------------------------------------------------------
# Calculate the likelihood your self

# The normal pdf for the first observation is the likelihood of the first observation!
# We collect the parameters in a vector theta to make it a bit more generic. The
# standard deviation is parameterized as log(sigma), so theta = c(mu, log(sigma)).
# (the reason for the log is explained further down)
theta <- c(150, log(20))
# The likelihood (see description of the function with ?dnorm)
dnorm(y[1], mean=theta[1], sd=exp(theta[2]))

# Plot the normal pdf and the first observation and its likelihood value
xseq <- seq(-200, 400, len=1000)
val <- dnorm(y[1],mean=theta[1],sd=exp(theta[2]))
plot(xseq, dnorm(xseq, mean=theta[1], sd=exp(theta[2])), type="l", xlab="y", ylab="Normal pdf")
lines(c(y[1],y[1]), c(-1, val), col=2)
lines(c(-250,y[1]), c(val,val), col=2)
mtext("y[1]", 1, at=y[1], line=2, col=2)
mtext("L(y[1]|theta)", 2, at=val, line=2.5, col=2, padj=1)

# Finally, do this for all observations and multiply: that is the likelihood of the sample given the parameter values in theta
prod(dnorm(y, mean=theta[1], sd=exp(theta[2])))

# Take the log, the product of many small numbers underflows to zero
log(dnorm(y, mean=theta[1], sd=exp(theta[2])))
sum(log(dnorm(y, mean=theta[1], sd=exp(theta[2]))))

#--------
# - Go up and change theta, what is the likelihood? Try some different values
# - What happens with the likelihood, does it always calculate nicely? Where is it highest?
#--------


#----------------------------------------------------------------
# Negative log-likelihood is better for optimization
#----------------------------------------------------------------

# Take the negative to pass it to a minimizer
-sum(dnorm(y, mean=theta[1], sd=exp(theta[2]), log=TRUE))

#--------
# - This is the negative log-likelihood which is minimized by an optimizer
# - Its minimum is the maximum of the likelihood
#--------


#----------------------------------------------------------------
# Maximum-likelihood estimation
#----------------------------------------------------------------
# Run an optimization of the negative log-likelihood function

# Define the negative log-likelihood as a function of the parameters theta
neg_loglike <- function(theta) {
    # The mean
    mu <- theta[1]
    # The standard deviation as the exponential of theta[2]. We optimize over
    # log(sigma), which can take any value in (-Inf,Inf), while sigma=exp(theta[2])
    # stays positive (a standard deviation cannot be negative). This keeps the
    # optimizer from leaving the valid range and crashing.
    sigma <- exp(theta[2])
    # Calculate the log of the pdf for each observation, sum, and negate
    nll <- -sum(dnorm(y, mean=mu, sd=sigma, log=TRUE))
    # Another way: nll <- n*log(sigma) + 1/2 * sum((y - mu)^2/sigma^2)
    return(nll)
}

# Carry out the optimization
nlminb(start=c(0,0), objective=neg_loglike, control=list(trace=1))

#--------
# - Did it find estimates close to the population mu and sigma?
# - Should it have found the exact population mu and sigma!?
# - Have a look at the neg_loglike function to see how it takes the parameters in a vector
#--------


#----------------------------------------------------------------
# Generate an animation of the optimization
#----------------------------------------------------------------
# (Run interactively, e.g. in RStudio, to see the steps animate in the plot pane)
# Optimise the negative log-likelihood function starting at (mu=0,log(sigma)=0).
start <- c(0,0)
# nlminb outputs the current point at every iteration. The output is captured and saved in a temporary file.
ss <- capture.output(opt <- nlminb(start=start, objective=neg_loglike, control=list(trace=1)),
                     file = out.file <- tempfile())
                                        # Okay.. Load it here
trace <- read.table(out.file, stringsAsFactors=FALSE)[,-1]
colnames(trace) <- c("ll","mu","lsd")
trace$ll <- as.double(substr(trace$ll, 1L, 9L))
ymax <- dnorm(trace$mu, mean=trace$mu, sd = exp(trace$lsd))[nrow(trace)] * 1.2
# Animation running the optimisation
oopt <- ani.options(interval = .1)
xseq <- seq(-200,400,length.out=400)
opar <- par(mfrow=c(1,2), oma=c(3,3,4,0), mar=c(4,3,1,1), las=1, cex=0.8)
for (i in seq_len(nrow(trace))) {
    # The estimated distribution at iteration i
    pdf <- dnorm(x=xseq, mean=trace$mu[i], sd=exp(trace$lsd[i]))
    #
    plot(xseq, pdf, type="l", xlab = "Observations", ylab = "PDF", ylim = c(0, ymax))
    legend("topright", lty=1, col=c(1,4,2), c("Estimated","Population","Observations"))
    lines(xseq, dnorm(x=xseq, mean=mu, sd=sigma), col="blue")
    rug(y, col="red", lwd=1)
    #
    plot(seq_len(i), trace$ll[1:i], xlim = c(1,nrow(trace)), ylim = range(trace$ll), type="p",
         xlab = "Iteration", log="y", pch=16)
    #
    title(main = bquote(atop(list(Iteration == .(i),
                                  -log(L) == .(formatC(trace$ll[i], digits=1, format="f"))
                                  ),
                             list(mu    == .(formatC( trace$mu[i], digits=1, format="f")),
                                  sigma == .(formatC( exp(trace$lsd[i]), digits=1, format="f"))
                                  )
                             )
                        ), outer = TRUE)
    #
    ani.pause(0.8)
}

# Restore the plotting pars.
par(opar)

#--------
# - Try going all the way up and increase sigma to make the observations more spread on the axis (red lines)
#--------

#----------------------------------------------------------------
# Generate another animation of the optimization
#----------------------------------------------------------------
# Contour plot of the neg_loglikelihood function over the parameter space
mu_seq <- seq(-20,300, length.out=100)
lsd <- seq(0, 6, length.out=100)
#
grid <- as.matrix(expand.grid(mu = mu_seq, lsd = lsd))
#
llc <- numeric(nrow(grid))
#
for (i in seq_len(nrow(grid))) {
    llc[i] <- neg_loglike(grid[i,])
}
#
for (i in seq_len(nrow(trace))) {
    contour(x = mu_seq,
            y = lsd,
            z = matrix(log(llc),
                       ncol=length(mu_seq)),
            levels = c(seq(log(min(llc)), 8, length.out=20),
                       seq(8,20,length.out=30)),
            xlab = bquote(mu),
            ylab = bquote(log(sigma)))
    #
    points(mu,log(sigma), col="blue", pch=16)
    #
    lines(trace$mu[seq_len(i)], trace$lsd[seq_len(i)], col="red",lwd=2)
    points(trace$mu[seq_len(i)], trace$lsd[seq_len(i)], col="red",pch=16)
    #
    title(main = bquote(atop(list(Iteration == .(i),
                                  -log(L) == .(formatC(trace$ll[i], digits=1, format="f"))
                                  ),
                             list(mu    == .(formatC( trace$mu[i], digits=1, format="f")),
                                  sigma == .(formatC( exp(trace$lsd[i]), digits=1, format="f"))
                                  )
                             )
                        ))
    #
    ani.pause(0.4)
}

#--------
# - Dwell a bit over how the optimizer takes steps towards the minimum
#--------



#----------------------------------------------------------------
# The Maximum Likelihood Estimates (MLE) and compare to regression
#----------------------------------------------------------------

# The population mean
mu
# The MLE mean
opt$par[1]

# The population standard deviation
sigma
# The MLE standard deviation (remember theta[2]=log(sigma), so sigma=exp(theta[2]))
exp(opt$par[2])

# Use linear regression and compare
fit <- lm(y ~ 1)
summary(fit)
# The sigma is estimated from the residuals
sd(fit$residuals)

#--------
# - Are the estimates from the two methods exactly the same?
# - Note the exponential for the standard deviation. Because of the optimizer, the exponential was used such that the optimizer can work in the range from -Inf to Inf, while the value used for sigma stays positive (a standard deviation cannot be negative). If not, the optimizer will often crash.
#--------


#----------------------------------------------------------------
# What about the estimated uncertainty of the parameters with MLE?
#----------------------------------------------------------------
# I.e. the standard error ("Std. Error" in the regression summary)
summary(fit)

# Approximate the Hessian (second derivatives) of the negative log-likelihood at the optimum
H <- hessian(neg_loglike, opt$par)

# Fisher's information matrix is the Hessian of the negative log-likelihood, and the
# covariance matrix of the estimates is its inverse
I <- qr.solve(H)

# Correlation matrix of the estimates
cov2cor(I)

# Standard errors (standard deviations of the estimates of mu and log(sigma))
sqrt(diag(I))

#--------
# - Compare the standard error of mu with the "Std. Error" of the intercept in summary(fit)
# - This is the basis for the parameter uncertainty reported for ARMAX and grey-box models
#--------
