model <- function(name){

    # Initialize the model
    # Do everything that is similar for all the models in this function
    obj = ctsmTMB$new()

    # Modelname
    obj$setModelname(name)

  #----------------------------------------------------------------
  if(name == "Ti"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps + 1/Ci*Ph )*dt + sigmaTi*dw1
        )
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
          Ria = c(init=20  ,lower=1E-5  ,upper=200),
          gA =  c(init=20  ,lower=1E-5  ,upper=200),
          logsigmaTi =  c(init=1  ,lower=-50  ,upper=10),
          logsigmaYTi = c(init=1  ,lower=-50 ,upper=10)
          # logsigmaYTi = c(init=-3)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0=D$YTi[1], p0=10*diag(1)))
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTh"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw1,
          dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2
        )
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
          Ch =  c(init=1   ,lower=1E-5  ,upper=200 ),
          Ria = c(init=20  ,lower=1E-5  ,upper=200),
          Rih = c(init=1   ,lower=1E-5  ,upper=200),
          gA =  c(init=20  ,lower=1E-5  ,upper=200),
          logsigmaTh =  c(init=1  ,lower=-50  ,upper=10),
          logsigmaTi =  c(init=1  ,lower=-50  ,upper=10),
          logsigmaYTi = c(init=1  ,lower=-50 ,upper=10)
          # logsigmaYTi = c(init=-3)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Th=D$YTi[1]),
                             p0 = 10*diag(2)))
  }
  #----------------------------------------------------------------

  #----------------------------------------------------------------
  if(name == "TiTs"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Ris)*(Ts-Ti) + 1/(Ci*Ria)*(Ta-Ti) + 1/Ci*Ph + gA/Ci*Ps  )*dt + sigmaTi*dw2,
          dTs ~ ( 1/(Cs*Ris)*(Ti-Ts) )*dt + sigmaTs*dw1
        )
    # Add observation equations
    obj$addObs(YTi ~ Ts)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
          Cs =  c(init=1   ,lower=1E-5  ,upper=200 ),
          Ria = c(init=20  ,lower=1E-5  ,upper=200),
          Ris = c(init=1   ,lower=1E-5  ,upper=200),
          gA =  c(init=20  ,lower=1E-5  ,upper=200),
          logsigmaTs =  c(init=1  ,lower=-1000  ,upper=10),
          logsigmaTi =  c(init=1  ,lower=-100  ,upper=10),
          logsigmaYTi = c(init=1  ,lower=-1000 ,upper=10)
          # logsigmaYTi = c(init=-3)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Ts=D$YTi[1]),
                             p0 = 10*diag(2)))
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTm"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Rim)*(Tm-Ti) + 1/(Ci*Ria)*(Ta-Ti) + 1/Ci*Ph  )*dt + sigmaTi*dw1,
          dTm ~ ( 1/(Cm*Rim)*(Ti-Tm) + gA/Cm*Ps)*dt + sigmaTm*dw2
        )
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=5   ,lower=1E-5  ,upper=200),
          Cm =  c(init=1   ,lower=1E-5  ,upper=200),
          Ria = c(init=20  ,lower=1E-5  ,upper=200),
          Rim = c(init=1   ,lower=1E-5  ,upper=200),
          gA =  c(init=20  ,lower=1E-5  ,upper=200),
          logsigmaTm =  c(init=1  ,lower=-50  ,upper=10),
          logsigmaTi =  c(init=1  ,lower=-50  ,upper=10),
          logsigmaYTi = c(init=1  ,lower=-50 ,upper=10)
          # logsigmaYTi = c(init=-3)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Tm=D$YTi[1]),
                             p0 = 10*diag(2)))
  }
  #----------------------------------------------------------------

  #----------------------------------------------------------------
  if(name == "TiTe"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Rie)*(Te-Ti) + gA/Ci*Ps + 1/Ci*Ph )*dt + exp(logsigmaTi)*dw1,
          dTe ~ ( 1/(Ce*Rie)*(Ti-Te) + 1/(Ce*Rea)*(Ta-Te) )*dt + exp(logsigmaTe)*dw2
        )
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
          Ce =  c(init=1   ,lower=1E-5  ,upper=2000 ),
          Rie = c(init=20  ,lower=1E-5  ,upper=200),
          Rea = c(init=1   ,lower=1E-5  ,upper=200),
          gA =  c(init=20  ,lower=1E-5  ,upper=200),
          logsigmaTi =  c(init=1  ,lower=-100  ,upper=10),
          logsigmaTe =  c(init=1  ,lower=-100  ,upper=10),
          logsigmaYTi = c(init=1  ,lower=-100 ,upper=10)
          # logsigmaYTi = c(init=-3)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Te=D$YTi[1]),
                             p0 = 10*diag(2)))
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiThTe"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Rie)*(Te-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw1,
          dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2,
          dTe ~ ( 1/(Ce*Rie)*(Ti-Te) + 1/(Ce*Rea)*(Ta-Te) )*dt + sigmaTe*dw3
        )
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci =  c(init=0.5 ,lower=1E-5   ,ub=200),
          Ch =  c(init=0.01,lower=1E-5   ,ub=200),
          Ce =  c(init=1   ,lower=1E-5   ,ub=2000),
          Rie = c(init=2   ,lower=1E-5   ,ub=200),
          Rih = c(init=50  ,lower=1E-5   ,ub=200),
          Rea = c(init=1   ,lower=1E-5   ,ub=200),
          gA =  c(init=5   ,lower=1E-5   ,ub=200),
          logsigmaTi =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaTh =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaTe =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaYTi = c(init=-10,lb=-50   ,ub=10)
          # logsigmaYTi = c(init=-50)
        )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Th=D$YTi[1], Te=D$YTi[1]),
                             p0 = 10*diag(3)))
  }
  #----------------------------------------------------------------

  #----------------------------------------------------------------
  if(name == "TiThTm"){
    # Add system equations
    obj$addSystem(
          dTi ~ ( 1/(Ci*Rim)*(Tm-Ti) + 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) )*dt + sigmaTi*dw1,
          dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2,
          dTm ~ ( 1/(Cm*Rim)*(Ti-Tm) + gA/Cm*Ps)*dt + sigmaTm*dw3)
    # Add observation equations
    obj$addObs(YTi ~ Ti)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
          Ci = c(init=1   ,lb=1E-5  ,ub=200),
          Ch = c(init=0.02 ,lb=1E-5  ,ub=200),
          Cm = c(init=2   ,lb=1E-5  ,ub=200),
          Rim = c(init=0.9  ,lb=1E-5  ,ub=200),
          Ria = c(init=7  ,lb=1E-5  ,ub=200),
          Rih = c(init=50  ,lb=1E-5  ,ub=200),
          gA = c(init=20  ,lb=0.01  ,ub=300),
          logsigmaTi =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaTh =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaTm =  c(init=1  ,lb=-50   ,ub=10),
          logsigmaYTi = c(init=-10  ,lb=-50   ,ub=10)
          # logsigmaYTi = c(init=-50)
          )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Th=D$YTi[1], Tm=D$YTi[1]),
                             p0 = 10*diag(3)))
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiThTs"){
    # Add system equations
    obj$addSystem(
          dTs ~ ( 1/(Cs*Ris)*(Ti-Ts) )*dt + sigmaTs*dw1,
          dTi ~ ( 1/(Ci*Ris)*(Ts-Ti) + 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw2,
          dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw3 )
    # Add observation equations
    obj$addObs(YTi ~ Ts)
    # Set observation equation variances
    obj$setVariance(YTi ~ sigmaYTi^2)
    # Set algebraics and Inputs
    initmore(obj)
    # Set the initial value for the optimization
    obj$setParameter(
          Ci = c(init=3   ,lb=1E-5  ,ub=200),
          Ch = c(init=0.1 ,lb=1E-5  ,ub=200),
          Cs = c(init=0.1 ,lb=1E-5  ,ub=200),
          Ris = c(init=10 ,lb=1E-5  ,ub=200),
          Ria = c(init=5  ,lb=1E-5  ,ub=200),
          Rih = c(init=50 ,lb=1E-5  ,ub=200),
          gA = c(init=5   ,lb=1E-5  ,ub=300),
          logsigmaTi =  c(init=1  ,lb=-1000   ,ub=10),
          logsigmaTh =  c(init=1  ,lb=-1000   ,ub=10),
          logsigmaTs =  c(init=1  ,lb=-1000   ,ub=10),
          logsigmaYTi = c(init=1. ,lb=-1000   ,ub=10)
          # logsigmaYTi = c(init=-50)
          )
    # Set initial state mean and covariance
    obj$setInitialState(list(x0 = c(Ti=D$YTi[1], Th=D$YTi[1], Ts=D$YTi[1]),
                             p0 = 10*diag(3)))
  }
  #----------------------------------------------------------------

  return(obj)
}
