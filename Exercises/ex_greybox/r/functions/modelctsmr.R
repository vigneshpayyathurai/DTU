model.ctsmr <- function(name){
  
  # Initialize the model
  obj <- init.ctsmr(name)
  
  #----------------------------------------------------------------
  if(name == "Ti"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps + 1/Ci*Ph )*dt + sigmaTi*dw1
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
      Ria = c(init=20  ,lower=1E-5  ,upper=200),
      gA =  c(init=20  ,lower=1E-5  ,upper=200),
      logsigmaTi =  c(init=1  ,lower=-50  ,upper=10),
      logsigmaYTi = c(init=1  ,lower=-50 ,upper=10)
    )
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTh"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw1
    )
    obj$addSystem(
      dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Th = c(20, 0, 100),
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
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTs"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Ris)*(Ts-Ti) + 1/(Ci*Ria)*(Ta-Ti) + 1/Ci*Ph + gA/Ci*Ps  )*dt + sigmaTi*dw2
    )
    obj$addSystem(
      dTs ~ ( 1/(Cs*Ris)*(Ti-Ts) )*dt + sigmaTs*dw1
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Ts = c(20, 0, 100),
      Ci =  c(init=5   ,lower=1E-5  ,upper=200 ),
      Cs =  c(init=1   ,lower=1E-5  ,upper=200 ),
      Ria = c(init=20  ,lower=1E-5  ,upper=200),
      Ris = c(init=1   ,lower=1E-5  ,upper=200),
      gA =  c(init=20  ,lower=1E-5  ,upper=200),
      logsigmaTs =  c(init=1  ,lower=-50  ,upper=10),
      logsigmaTi =  c(init=1  ,lower=-50  ,upper=10),
      logsigmaYTi = c(init=1  ,lower=-50 ,upper=10)
      # logsigmaYTi = c(init=-3)
    )
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTm"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Rim)*(Tm-Ti) + 1/(Ci*Ria)*(Ta-Ti) + 1/Ci*Ph  )*dt + sigmaTi*dw1
    )
    obj$addSystem(
      dTm ~ ( 1/(Cm*Rim)*(Ti-Tm) + gA/Cm*Ps)*dt + sigmaTm*dw2
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Tm = c(20, 0, 100),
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
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiTe"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Rie)*(Te-Ti) + gA/Ci*Ps + 1/Ci*Ph )*dt + exp(logsigmaTi)*dw1
    )
    obj$addSystem(
      dTe ~ ( 1/(Ce*Rie)*(Ti-Te) + 1/(Ce*Rea)*(Ta-Te) )*dt + exp(logsigmaTe)*dw2
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Te = c(20, 0, 100),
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
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiThTe"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Rie)*(Te-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw1
    )
    obj$addSystem(
      dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2
    )
    obj$addSystem(
      dTe ~ ( 1/(Ce*Rie)*(Ti-Te) + 1/(Ce*Rea)*(Ta-Te) )*dt + sigmaTe*dw3
    )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Th = c(20, 0, 100),
      Te = c(20, 0, 100),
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
      # logsigmaYTi = c(init=-3)
    )
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiThTm"){
    # Add system equations
    obj$addSystem(
      dTi ~ ( 1/(Ci*Rim)*(Tm-Ti) + 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) )*dt + sigmaTi*dw1
    )
    obj$addSystem(
      dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw2
    )
    obj$addSystem(
      dTm ~ ( 1/(Cm*Rim)*(Ti-Tm) + gA/Cm*Ps)*dt + sigmaTm*dw3
      )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Specify parameter initial values and lower/upper bounds in estimation
    obj$setParameter(
      Ti = c(20, 0, 100),
      Th = c(20, 0, 100),
      Tm = c(20, 0, 100),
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
      # logsigmaYTi = c(init=-3)
    )
  }
  #----------------------------------------------------------------
  
  #----------------------------------------------------------------
  if(name == "TiThTs"){
    # Add system equations
    obj$addSystem(
      dTs ~ ( 1/(Cs*Ris)*(Ti-Ts) )*dt + sigmaTs*dw1
    )
    obj$addSystem(
      dTi ~ ( 1/(Ci*Ris)*(Ts-Ti) + 1/(Ci*Rih)*(Th-Ti) + 1/(Ci*Ria)*(Ta-Ti) + gA/Ci*Ps  )*dt + sigmaTi*dw2
    )
    obj$addSystem(
      dTh ~ ( 1/(Ch*Rih)*(Ti-Th) + 1/Ch*Ph)*dt + sigmaTh*dw3 )
    # Set algebraics and Inputs
    initmore.ctsmr(obj)
    # Set the initial value for the optimization
    obj$setParameter(
      Ts = c(20, 0, 100),
      Ti = c(20, 0, 100),
      Th = c(20, 0, 100),
      Ci = c(init=3   ,lb=1E-5  ,ub=200),
      Ch = c(init=0.1 ,lb=1E-5  ,ub=200),
      Cs = c(init=0.1 ,lb=1E-5  ,ub=200),
      Ris = c(init=10 ,lb=1E-5  ,ub=200),
      Ria = c(init=5  ,lb=1E-5  ,ub=200),
      Rih = c(init=50 ,lb=1E-5  ,ub=200),
      gA = c(init=5   ,lb=0.01  ,ub=300),
      logsigmaTi =  c(init=1  ,lb=-50   ,ub=10),
      logsigmaTh =  c(init=1  ,lb=-50   ,ub=10),
      logsigmaTs =  c(init=1  ,lb=-50   ,ub=10),
      logsigmaYTi = c(init=1. ,lb=-50   ,ub=10)
      # logsigmaYTi = c(init=-3)
    )
  }
  #----------------------------------------------------------------
  
  return(obj)
}
