model <- function(name){
  # Initialize
  obj <- init(name)

  #----------------------------------------------------------------
  if(name == "TiTw"){
    obj$addSystem(
          dTi ~ ( 1/(Ci*Riw)*(Tw-Ti) + gA/Ci*Gv + 1/Ci*Qi )*dt + sigmaTi*dw1,
          dTw ~ ( 1/(Cw*Riw)*(Ti-Tw) + 1/(Cw*Rwe)*(Te-Tw) )*dt + sigmaTw*dw2
        )
    # Set algebraic equations and inputs
    initmore(obj)
    obj$addInput(Gv)
    # obj$setAlgebraics(Ci ~ Ci*1e5)
    # obj$setAlgebraics(Cw ~ Cw*1e6)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          # Set the initial value of the parameters for the optimization
          # Ci = c(init=5E4 ,lb=1E4   ,ub=1E7),
          # Cw = c(init=2E5 ,lb=1E4   ,ub=1E8),
          # Riw = c(init=0.1,lb=1E-5  ,ub=10),
          # Rwe = c(init=0.1,lb=1E-15  ,ub=10),
          Ci = c(init=20 ,lb=1e-5  ,ub=1e4),
          Cw = c(init=20 ,lb=1e-5  ,ub=1e4),
          Riw = c(init=1,lb=1E-5  ,ub=1e4),
          Rwe = c(init=1,lb=1E-5  ,ub=1e4),
          # 
          gA = c(init=0.1, lb=1E-5 ,ub=10),
          logsigmaTi = c(init=1, lb=-50, ub=10),
          logsigmaTw = c(init=1, lb=-50, ub=10),
          logsigmaYTi = c(init=1, lb=-50, ub=10)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Tw=D$YTi[1]),
                             p0 = 10*matrix(1,nrow=2,ncol=2)))
  }
  #----------------------------------------------------------------


  #----------------------------------------------------------------
  if(name == "TiTwSigmalevels"){
    obj$addSystem(
          dTi ~ ( 1/(Ci*Riw)*(Tw-Ti) + gA/Ci*Gv + 1/Ci*Qi )*dt + (1+(stepQi*sigmalevel))*sigmaTi*dw1,
          dTw ~ ( 1/(Cw*Riw)*(Ti-Tw) + 1/(Cw*Rwe)*(Te-Tw) )*dt + (1+(stepQi*sigmalevel))*sigmaTw*dw2
        )
    # Set algebraic equations and inputs
    initmore(obj)
    obj$addInput(stepQi,Gv)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          # Set the initial value of the parameters for the optimization
          # Ci = c(init=5E4 ,lb=1E4   ,ub=1E7),
          # Cw = c(init=2E5 ,lb=1E4   ,ub=1E8),
          # Riw = c(init=1, lb=1E-5  ,ub=10),
          # Rwe = c(init=1, lb=1E-5  ,ub=10),
          Ci = c(init=20 ,lb=1e-5  ,ub=1e4),
          Cw = c(init=20 ,lb=1e-5  ,ub=1e4),
          Riw = c(init=1,lb=1E-5  ,ub=1e4),
          Rwe = c(init=1,lb=1E-5  ,ub=1e4),
          # 
          gA = c(init=0.1, lb=1E-5 ,ub=10),
          sigmalevel= c(init=1 ,lb=0 ,ub=100),
          logsigmaTi = c(init=1, lb=-50, ub=10),
          logsigmaTw = c(init=1, lb=-50, ub=10),
          logsigmaYTi = c(init=1, lb=-50, ub=10)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1],
                                    Tw=D$YTi[1]),
                             p0 = 10*matrix(1,nrow=2,ncol=2)))
  }
  #----------------------------------------------------------------

  return(obj)
}
