validateACF <- function(fit, residual.burnin=5){
    residuals <- fit$residuals$residuals[ ,"YTi"] / fit$residuals$sd[ ,"YTi"]
    plot(residuals, type="l")
    # Plot the auto-correlation function and cumulated periodogram in a new window
    par(mfrow=c(1,2))
    # The blue lines indicates the 95% confidence interval, meaning that if it is
    #  white noise, then approximately 19 out of 20 lag correlations will be inside.
    acf(residuals, na.action=na.pass)
    # The cumulated periodogram 
    cpgram(residuals)
}

validateObsVsInputs <- function(fit){
    plot(fit, 
         residual.vs.obs.and.inputs=TRUE)
}


validate2 <- function(fit, D, tPer = NA, newdev=TRUE, plotit=TRUE){
    # Keep the default plotting parameters for resetting the plotting device below
    def.par <- par(no.readonly=TRUE)
    # See the summary of the estimation
    summary(fit)
    
    # The time
    D$timedate <- asP("2009-02-05 14:26:00)") + D$t * 3600
    
    # Keep the residuals
    D$residuals <- NA
    D$residuals[-1] <- fit$residuals$residuals$YTi[-1]
    # D$residuals[-1] <- fit$residuals$residuals$YTi
    # D$residuals[2:3] <- NA
    
    # Cut out a period is specified
    if(!is.na(tPer[1])){
        i <- per(tPer[1],D$timedate,tPer[2])
        tmp <- D[i,]
    } else {
        tmp <- D
    }
    
    if(plotit)
    {
        # Plot the auto-correlation function and cumulated periodogram in a new window
        # if(newdev) dev.new()
        
        # par(mfrow=c(1,2))
        # The blue lines indicates the 95% confidence interval, meaning that if it is
        #  white noise, then approximately 19 out of 20 lag correlations will be inside.
        # acf(tmp$residuals, lag.max=8*24, na.action=na.pass)
        # title(main=as.character(match.call())[2],line=-2,cex.main=2)
        # The cumulated periodogram 
        # cpgram(tmp$residuals)
        # The time series plots
        
        if(newdev) dev.new()
        plotdata(tmp, plotresiduals=TRUE)
    }
    # Return the residuals
    invisible(tmp$residuals)
}
