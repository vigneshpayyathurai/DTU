plot_all <- function(){
    plot(Tall[ ,1], type="l", ylim=c(Ymin-1.2,Ymax+0.1), xlab="Step", ylab="", yaxt="n", lwd=2)
    lines(Tall[ ,2],type="s",col="blue", lty=2)
    axis(2, at=seq(Ymin,Ymax,by=0.5))
    lines(c(0,Tmax), c(Ymax,Ymax), lty=2, lwd=2)
    lines(c(0,Tmax), c(Ymin,Ymin), lty=2, lwd=2)
    legend("topright", c("Air temperature","Floor mass temperature"), col=c(1,4), bg="white", lty=1:2, cex=2, lwd=2)
    # Add inputs to the plot
    # First Heating
    lines(scl(U[,1],0.2+Ymin+0.5,0.3), type="s", col="red", lwd=2)
    mtext("Heating", 2, at=0.2+Ymin+0.5, line=2.5, col="red")
    lines(scl(Price[1:Tmax],Ymin-1*offset,0.3), type="s", col="green")
    mtext("Price", 2, at=Ymin-1*offset+0.1, line=2.5, col="green")
    lines(scl(data$Gv[1:Tmax],Ymin-2*offset,0.3), type="s", col="orange")
    mtext("Solar", 2, at=Ymin-2*offset+0.1, line=2.5, col="orange")
    lines(scl(data$Ta[1:Tmax],Ymin-3*offset,0.3), type="s", col="blue")
    mtext("Ta", 2, at=Ymin-3*offset+0.1, line=2.5, col="blue")  
}
