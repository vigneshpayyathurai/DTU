##----------------------------------------------------------------
## Init
##----------------------------------------------------------------
rm(list=ls())

## Source the scripts with functions in the "functions" folder. Just a neat way of arranging helping functions in R
files <- dir("functions", full.names=TRUE)
for(i in 1:length(files)) source(files[i])

## Read the data and pre-process by resampling to 60 minutes averages and making lagged series
X <- readdatabox()

## See the names of series (columns in the data.frame)
names(X)

## Plot the series of interest
setpar("ts", mfrow=c(4,1))
plot(X$t, X$Ph.l0, type="l")
plot(X$t, X$Ti.l0, type="l")
plot(X$t, X$Te.l0, type="l")
plot(X$t, X$Gv.l0, type="l")
axis.POSIXct(1, X$t, xaxt="s")


##----------------------------------------------------------------
## 3.1 CCF
##----------------------------------------------------------------
graphics.off()
## The cross-correlation (CCF) is the auto-correlation between two series, for example between the heat and the global vertical radiation
ccf(X$Ph, X$Gv)
## Bar at lag zero
cor(X$Ph.l0, X$Gv.l0)
## Bar at lag one
cor(X$Ph.l0, X$Gv.l1)
## Bar at lag two
cor(X$Ph.l0, X$Gv.l2)

## See also for Te
par(mfrow=c(1,2))
## The CCF between the radiator heat and the external temperature
ccf(X$Ph, X[,"Te.l0"], lag.max=100, xlim=c(0,50), ylab="CCF", main="CCF(Ph,Te)")
## The CCF between the radiator heat and the vertical global radiation
ccf(X$Ph, X[,"Gv.l0"], lag.max=100, xlim=c(0,50), ylab="CCF", main="CCF(Ph,Gv)")


##----------------------------------------------------------------
## 3.2 LM and CCF
##----------------------------------------------------------------
## Fit an linear regression model, i.e. no dynamics
fitReg <- lm(Ph.l0 ~ 0 + Ti.l0 + Te.l0 + Gv.l0, X)

## Are the parameters significantly different from zero?
summary(fitReg)

## Analyze the residuals
eps <- fitReg$residuals
## Setup a 1x3 plot
par(mfrow=c(1,3))
## The ACF
acf(eps, lag.max=50, main="ACF(eps)")
## The cross-correlation function (CCF) between the residuals and the external temperature
ccf(eps, X[,"Te.l0"], lag.max=100, xlim=c(0,50), ylab="CCF", main="CCF(eps,Te)")
## The CCF between the residuals and the vertical global radiation
ccf(eps, X[,"Gv.l0"], lag.max=100, xlim=c(0,50), ylab="CCF", main="CCF(eps,Gv)")

## Do time series plots of the residuals and the time series
setpar("ts", mfrow=c(5,1))
plot(X$t, eps, type="l", ylim=c(-30,30))
plot(X$t, X$Ti.l0, ylab="Ti", type="l", col=3, ylim=c(24.3,28.3))
plot(X$t, X$Te.l0, ylab="Te", type="l", col=4)
plot(X$t, X$Gv, type="l")
plot(X$t, X$Ph.l0, type="l", ylim=c(0,110))
lines(X$t, X$Ph.l0-eps, col=2)
axis.POSIXct(1, X$t, xaxt="s")


##----------------------------------------------------------------
## 3.3 Fit an ARX model
##----------------------------------------------------------------
## Forward model selection: start from the static model fitted in 3.2 and extend it.
##
## Step 1: include the dynamics by adding the lagged output Ph.l1. This is what
## turns the static regression model into an ARX model.
fitARX1 <- lm(Ph.l0 ~ 0 + Ph.l1 + Ti.l0 + Te.l0 + Gv.l0, X)
## Are the parameter estimates significantly different from zero?
summary(fitARX1)
## Analyse the residuals: the autocorrelation should drop markedly compared to the
## static model (no dynamics) from 3.2.
acfccfPlot(fitARX1, X)
## Time series plots in a function
tsPlots(fitARX1, X)

## Step 2: extend the model one term at a time, keeping a term only if it is
## significant and improves the residuals. Here a second output lag Ph.l2 is added.
fitARX2 <- lm(Ph.l0 ~ 0 + Ph.l1 + Ph.l2 + Ti.l0 + Te.l0 + Gv.l0, X)
## Are the parameter estimates significantly different from zero?
summary(fitARX2)
## ACF and CCF plots (open a new device to compare with the previous fit)
dev.new()
acfccfPlot(fitARX2, X)
## Time series plots in a function
tsPlots(fitARX2, X)

## Continue: copy the chunk above, add one more lagged input, save the fit in a new
## variable and re-analyse the residuals. Keep going until no significant term can be
## added and the residual ACF/CCF are close to white noise.


##----------------------------------------------------------------
## 3.4 UA and step response
##----------------------------------------------------------------
## The step response for each of the inputs
## Use your best fit
stepResponseARX(fitARX2, X, "Te")
stepResponseARX(fitARX2, X, "Ti") # Actually, this makes not much sense, since no information of the dynamics from Ti to Q is in data (Ti is constant)
stepResponseARX(fitARX2, X, "Gv")

##----------------------------------------------------------------
## Calculate the estimated HLC-value and gA-value for the box based on the estimated steady-state reponse for Ti and Te, for Gv.
## Use your best fit. See the function in the file "functions/HLC.Ph.ARX.R"
HLC.Ph.ARX(fitARX2)
