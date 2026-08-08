plotdata <- function(D, plotresiduals=FALSE){
    # Plot the time series (see "functions/setpar.R" to see how the plot is setup)
    # Keep the default plotting parameters for resetting the plotting device below
    def.par <- par(no.readonly=TRUE)
    # 
    if(plotresiduals){
        setpar("ts", mfrow=c(5,1))
    }else{
        setpar("ts", mfrow=c(4,1))
    }
    gridSeq <- seq(asP("2009-01-01"), by="days", len=365)
    #
    if(plotresiduals){
        plot(D$timedate, D$residuals, type="n", ylab="Residuals")        
        abline(v=gridSeq, h=0, col="grey92")
        lines(D$timedate, D$residuals)
    }
    # 
    plot(D$timedate, D$YTi, type="n", ylab="YTi")
    abline(v=gridSeq, h=0, col="grey92")
    lines(D$timedate, D$YTi)
    if(plotresiduals){
        # Plot the predictions
        lines(D$timedate, D$YTi-D$residuals, col=2)
        legend("bottomright", c("Observed","Predicted"), col=1:2, lty=1)
    }
    # 
    plot(D$timedate, D$Ta, type="n", ylab="Ta")
    abline(v=gridSeq, h=0, col="grey92")
    lines(D$timedate, D$Ta)
    # 
    plot(D$timedate, D$Ph, type="n", ylab="Ph")
    abline(v=gridSeq, h=0, col="grey92")
    lines(D$timedate, D$Ph)
    # 
    plot(D$timedate, D$Ps, type="n", ylab="Ps")
    abline(v=gridSeq, h=0, col="grey92")
    lines(D$timedate, D$Ps)
    #
    plotTSXAxis(D$timedate, format="%Y-%m-%d")
    # Set the plotting parameters to default again
    par(def.par)
    layout(1)
}
