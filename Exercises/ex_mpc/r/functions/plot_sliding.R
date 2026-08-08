plot_sliding <- function(){
    plot(Tall[ ,1], type="l", ylim=c(Ymin-1.2,Ymax+0.1), xlab="Step", ylab="", yaxt="n", lwd=2)
    # Predicted temperature
    lines(i:(i+N-1), Tpred[1,i, ], type="l", ylim=c(Ymin-1.2,Ymax+0.1), lwd=2, col="turquoise", lty=2)
    lines(i:(i+N-1), Tpred[2,i, ], type="l", ylim=c(Ymin-1.2,Ymax+0.1), lwd=2, col="blue", lty=2)
    #
    axis(2, at=seq(Ymin,Ymax,by=0.5))
    abline(v=i)
    lines(c(0,Tmax), c(Ymax,Ymax), lty=2, lwd=2)
    lines(c(0,Tmax), c(Ymin,Ymin), lty=2, lwd=2)
    legend("topright", c("Realized air temperature","Realized heating","Predicted heating","Predicted air temperature","Predicted Tfloor"), col=c(1,2,2,"turquoise","blue"), bg="white", lty=c(1,1,2,2,2), cex=2, lwd=2)
    # Add inputs to the plot
    # First Heating
    lines(i:(i+N-1), scl(U[i, ],0.2+Ymin+0.5,0.3), type="s", col="red", lty=2, lwd=2)
    lines(1:i, scl(U[1:i,1],0.2+Ymin+0.5,0.3), type="s", col="red", lwd=2)
    mtext("Heating", 2, at=0.2+Ymin+0.5, line=2.5, col="red")
    lines(scl(Price[1:Tmax],Ymin-1*offset,0.3), type="s", col="green")
    mtext("Price", 2, at=Ymin-1*offset+0.1, line=2.5, col="green")
    lines(scl(data$Gv[1:Tmax],Ymin-2*offset,0.3), type="s", col="orange")
    mtext("Solar", 2, at=Ymin-2*offset+0.1, line=2.5, col="orange")
    lines(scl(data$Ta[1:Tmax],Ymin-3*offset,0.3), type="s", col="blue")
    mtext("Ta", 2, at=Ymin-3*offset+0.1, line=2.5, col="blue")
}
