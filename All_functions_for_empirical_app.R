
###### dataset construction function 1 #####

data.con.function<-function(data){

  A<-matrix(NA,nrow=ncol(data),ncol=3)
  for (i in 1:ncol(data)) {
    A[i,1]<-colnames(data)[i]
    A[i,2]<-data[2,i]
    A[i,3]<-data[8,i]
  }
  A<-as.data.frame(A)
  colnames(A)<-c("date","ev","ev.rev")
  A$ev.rev<-as.numeric(A$ev.rev)
  A$ev<-as.numeric(gsub(",","",A$ev))
  A$date<-gsub("X","",A$date)
  A$revenue<-A$ev/A$ev.rev
  b<-c()
  for (i in 1:(nrow(A)-1)) {
    b[i]<-(A[i,4]-A[i+1,4])/A[i+1,4]
  }
  b[nrow(A)]<-0
  A$percentage<-b
  A$percentage<-round(A$percentage,3)
  return(A)
}

###### dataset construction function 3 #####

data.con.function3<-function(compData){

  Data.fff<-data.frame(date=compData$date,percentage=compData$percentage)
  
  Y <- Data.fff$percentage
  
  # data frame
  Data.fff <- data.frame(Data.fff[-1, ], Y[-length(Y)])
  colnames(Data.fff)[ncol(Data.fff)]<-"Y"
  Data.final<-as.data.frame(Data.fff)
  rownames(Data.final)<-as.character(1:nrow(Data.final))
  return(Data.final)
}

###### fitting models function #####

data.for.fitting<-function(data,from.date,to.date){ #from.date=mm.dd.yyyy format to.date=from.date-4 years
  df<-data
  start <- which(df$date == from.date ) 
  start_day <- as.numeric(1:nrow(df) == start)
  df$start_day<-start_day
  x<-df
  x$date<-as.Date(x$date,'%m.%d.%Y') 
  x<-x[which(x$date==as.Date(from.date,'%m.%d.%Y')):which(x$date==as.Date(to.date,'%m.%d.%Y')),] 
  
  ts.data<-read.zoo(x)
  ts.fit<-xts(x,order.by=x$date)
  
  output <- ts.fit
}

###### best sarima function #####

grid.search.sarima <- function(ts_data, ts_fit_df, 
                               max_p = 3, max_d = 1, max_q = 3, 
                               max_P = 2, max_D = 1, max_Q = 2, S = 4,
                               xreg_names) { 
  
  xreg=ts_fit_df[,xreg_names]
  response <- as.numeric(ts_data)
  xreg_cols <- which(colnames(ts_fit_df)==xreg_names)
  
  # Keep track of results
  results <- list()
  model_index <- 1
  
  for (p in 0:max_p) {
    for (d in 0:max_d){
      for (q in 0:max_q) {
        for (P in 0:max_P) {
          for (D in 0:max_D) {
            for (Q in 0:max_Q) {
              # Try fitting model
              try({
                
                warning_msg <- NULL
                error_msg <- NULL
                
                result <- tryCatch(
                  withCallingHandlers(
                    {
                      invisible(capture.output({
                        sarima(xdata = response,
                              p = p, d = d, q = q,
                              P = P, D = D, Q = Q, S = S,
                              xreg = xreg,details = FALSE)
                      }))
                    },
                    warning = function(w) {
                      warning_msg <<- conditionMessage(w)
                      invokeRestart("muffleWarning")
                    }
                  ),
                  error = function(e) {
                    error_msg <<- conditionMessage(e)
                    NULL
                  }
                )
                
                if(length(warning_msg)==0 && length(error_msg)==0){
                  invisible(capture.output({
                    fit <- sarima(xdata = response,
                                  p = p, d = d, q = q,
                                  P = P, D = D, Q = Q, S = S,
                                  xreg = xreg,details = FALSE)
                  }))
                  
                  # Store AIC, BIC, parameter set, xreg columns
                  results[[model_index]] <- list(
                    AIC = fit$ICs[[1]],
                    AICc = fit$ICs[[2]],
                    BIC = fit$ICs[[3]],
                    params = c(p = p, d = d, q = q, P = P, D = D, Q = Q, S = S),
                    xreg_cols = xreg_cols
                  )
                  model_index <- model_index + 1
                }
              }, silent = TRUE)
            }
          }
        }
      }
    }
  }
  
  results_df <- do.call(rbind, lapply(results, function(res) {
    data.frame(
      AIC = res$AIC,
      AICc = res$AICc,
      BIC = res$BIC,
      p = res$params["p"],
      d = res$params["d"],
      q = res$params["q"],
      P = res$params["P"],
      D = res$params["D"],
      Q = res$params["Q"],
      S = res$params["S"],
      xreg_cols = paste(res$xreg_cols, collapse = ",")  # collapse into a string
    )
  }))
  results_df <- results_df[order(results_df$AICc), ]
  rownames(results_df) <- NULL
  return(results_df)
}


###### diagnostics function #####

auto.fit<-function(dataset, #original dataset for fitting
                   data){ # dataset from automated procedure from shock effect
  df<-data.frame()
  j=1 
  response<-as.numeric(dataset$Y)
  for (i in 1:nrow(data)) {
    if(data[i,]$xreg_cols==0){ ## for pred.nothing where models without covariates might be fitted
      invisible(capture.output({
        fit<-sarima(response,data[i,4],data[i,5],data[i,6],data[i,7],data[i,8],data[i,9],data[i,10]
                    ,details = FALSE)
      }))
    }else{
      invisible(capture.output({
        fit<-sarima(response,data[i,4],data[i,5],data[i,6],data[i,7],data[i,8],data[i,9],data[i,10],
                    xreg =dataset[,as.numeric(unlist(strsplit(data[i,11], ",")))],details = FALSE )
      }))
    }
      
      pvals <- sapply(1:12, function(lag) {                                  # check  Ljung Bow test
        Box.test(fit$fit$residuals, lag = lag, type = "Ljung-Box")$p.value
      })
      if(all(pvals>0.05)){
        
        res <- fit$fit$residuals                                           # check acf
        
        # Compute ACF (without plotting)
        acf_result <- acf(res, plot = FALSE)
        pacf_result<-pacf(res, plot = FALSE)
        
        # Extract autocorrelation values and lags
        acf_values <- acf_result$acf[-1]  # exclude lag 0
        acf_lags <- acf_result$lag[-1]        # same
        # above only for acf
        
        pacf_values <- pacf_result$acf
        pacf_lags <- pacf_result$lag 
        # Calculate confidence bounds
        n <- length(res)
        conf_bound <- qnorm(0.975) / sqrt(n)  # 95% CI
        
        # Find insignificant spikes (within the bounds)
        significant_lags <- acf_lags[abs(acf_values) > conf_bound]
        significant_values <- acf_values[abs(acf_values) > conf_bound]
        
        significant_lags2 <- pacf_lags[abs(pacf_values) > conf_bound]
        significant_values2 <- pacf_values[abs(pacf_values) > conf_bound]
        
        # Combine as a data frame
        significant_df <- data.frame(
          Lag = significant_lags,
          ACF = significant_values
        )
        significant_df2 <- data.frame(
          Lag = significant_lags2,
          PACF = significant_values2
        )
        
        if(nrow(significant_df)==0 && nrow(significant_df2)==0 ){
          MA1<-TRUE
          MA2<-TRUE
          MA3<-TRUE
          SMA1<-TRUE
          SMA2<-TRUE
          is_ma2_invertible <- function(theta1, theta2) {
            roots <- polyroot(c(1, theta1, theta2))  # note: polyroot expects coeffs highest degree first
            
            # Check if all roots lie outside unit circle
            all(abs(roots) > 1)
          }
          is_ma3_invertible <- function(theta1, theta2, theta3) {
            # Get roots of 1 + θ1*z + θ2*z^2 + θ3*z^3 = 0
            roots <- polyroot(c(1, theta1, theta2, theta3))
            
            # Invertible if all roots lie outside the unit circle
            all(abs(roots) > 1)
          }
          if(data$q[i]==1){                                             #ma1 shouldn't be equal to 1
            MA1<- FALSE
            if(abs(as.numeric(fit$fit$coef["ma1"]))< 1){
              MA1<-TRUE
            }
          }
          if(data$q[i]==2){
            MA2<-FALSE
            if(is_ma2_invertible(as.numeric(fit$fit$coef["ma1"]),as.numeric(fit$fit$coef["ma2"]))){
              MA2<-TRUE
            }
          }
          if(data$q[i]==3){
            MA3<-FALSE
            if(is_ma3_invertible(as.numeric(fit$fit$coef["ma1"]),as.numeric(fit$fit$coef["ma2"]),as.numeric(fit$fit$coef["ma3"]))){
              MA3<-TRUE
            }
          }
          if(data$Q[i]==1){                                             #ma1 shouldn't be equal to 1
            SMA1<-FALSE
            if(abs(as.numeric(fit$fit$coef["sma1"]))< 1){
              SMA1<-TRUE
            }
          }
          if(data$Q[i]==2){
            SMA2<-FALSE
            if(is_ma2_invertible(as.numeric(fit$fit$coef["sma1"]),as.numeric(fit$fit$coef["sma2"]))){
              SMA2<-TRUE
            }
          }
          AR1<-TRUE
          AR2<-TRUE
          AR3<-TRUE
          SAR1<-TRUE
          SAR2<-TRUE
          
          is_ar2_stationary <- function(phi1, phi2) {
            
            # Compute the roots of the characteristic equation:
            # z^2 - phi1*z - phi2 = 0
            coefs <- c(1, -phi1, -phi2)
            roots <- polyroot(coefs)
            
            # Stationary if all roots lie outside the unit circle
            all(Mod(roots) > 1)
          }
          is_ar3_stationary <- function(phi1, phi2, phi3) {
            # Characteristic equation: z^3 - phi1*z^2 - phi2*z - phi3 = 0
            coefs <- c(1, -phi1, -phi2, -phi3)
            roots <- polyroot(coefs)
            # Stationary if all roots are outside the unit circle
            all(Mod(roots) > 1)
          }
          
          if(data$p[i]==1){                                             #ma1 shouldn't be equal to 1
            AR1<- FALSE
            if(abs(as.numeric(fit$fit$coef["ar1"]))< 1){
              AR1<-TRUE
            }
          }
          if(data$p[i]==2){
            AR2<-FALSE
            if(is_ar2_stationary(as.numeric(fit$fit$coef["ar1"]),as.numeric(fit$fit$coef["ar2"]))){
              AR2<-TRUE
            }
          }
          if(data$p[i]==3){
            AR3<-FALSE
            if(is_ar3_stationary(as.numeric(fit$fit$coef["ar1"]),as.numeric(fit$fit$coef["ar2"]),as.numeric(fit$fit$coef["ar3"]))){
              AR3<-TRUE
            }
          }
          if(data$P[i]==1){                                             #ma1 shouldn't be equal to 1
            SAR1<-FALSE
            if(abs(as.numeric(fit$fit$coef["sar1"]))<1){
              SAR1<-TRUE
            }
          }
          if(data$P[i]==2){
            SAR2<-FALSE
            if(is_ar2_stationary(as.numeric(fit$fit$coef["sar1"]),as.numeric(fit$fit$coef["sar2"]))){
              SAR2<-TRUE
            }
          }
          if(all(MA1,MA2,MA3,SMA1,SMA2) && all(AR1,AR2,AR3,SAR1,SAR2)){
            #return(fit)
            #stop("best model found")
            df[j,1]<-data[i,1]
            df[j,2]<-data[i,2]
            df[j,3]<-data[i,3]
            df[j,4]<-data[i,4]
            df[j,5]<-data[i,5]
            df[j,6]<-data[i,6]
            df[j,7]<-data[i,7]
            df[j,8]<-data[i,8]
            df[j,9]<-data[i,9]
            df[j,10]<-data[i,10]
            df[j,11]<-data[i,11]
            df[j,12]<-fit$fit$coef["start_day"]
            j=j+1
          }
        }
      }
    #}
  }
  if (nrow(df)==0){
    print("no best model found")
  }else{
    colnames(df)<-c("AIC","AICc","BIC","p","d","q","P","D","Q","S","xreg_cols","shock_est")
    return(df)
  }
  
}

###### diagnostics function 2 #####

auto.fit.2<-function(dataset, #original dataset for fitting
                   data){ # dataset from automated procedure from shock effect
  df<-data.frame()
  j=1
  response<-as.numeric(dataset$Y)
  for (i in 1:nrow(data)) {
    if(data[i,]$xreg_cols==0){ ## for pred.nothing where models without covariates might be fitted
      invisible(capture.output({
        fit<-sarima(response,data[i,4],data[i,5],data[i,6],data[i,7],data[i,8],data[i,9],data[i,10]
                    ,details = FALSE )
      }))
      }else{
        invisible(capture.output({
        fit<-sarima(response,data[i,4],data[i,5],data[i,6],data[i,7],data[i,8],data[i,9],data[i,10],
                  xreg =dataset[,as.numeric(unlist(strsplit(data[i,11], ",")))],details = FALSE )
      }))
      }
      
      pvals <- sapply(1:10, function(lag) {                                  # check  Ljung Bow test
        Box.test(fit$fit$residuals, lag = lag, type = "Ljung-Box")$p.value
      })
      if(all(pvals>0.05)){
        
        res <- fit$fit$residuals                                           # check acf
        
        # Compute ACF (without plotting)
        acf_result <- acf(res, plot = FALSE)
        pacf_result<-pacf(res, plot = FALSE)
        
        # Extract autocorrelation values and lags
        acf_values <- acf_result$acf[-1]  # exclude lag 0
        acf_lags <- acf_result$lag[-1]        # same
        # above only for acf
        
        pacf_values <- pacf_result$acf
        pacf_lags <- pacf_result$lag 
        # Calculate confidence bounds
        n <- length(res)
        conf_bound <- qnorm(0.975) / sqrt(n)  # 95% CI
        
        # Find insignificant spikes (within the bounds)
        significant_lags <- acf_lags[abs(acf_values) > conf_bound]
        significant_values <- acf_values[abs(acf_values) > conf_bound]
        
        significant_lags2 <- pacf_lags[abs(pacf_values) > conf_bound]
        significant_values2 <- pacf_values[abs(pacf_values) > conf_bound]
        
        # Combine as a data frame
        significant_df <- data.frame(
          Lag = significant_lags,
          ACF = significant_values
        )
        significant_df2 <- data.frame(
          Lag = significant_lags2,
          PACF = significant_values2
        )
        
        if(nrow(significant_df)==0 && nrow(significant_df2)==0 ){
          MA1<-TRUE
          MA2<-TRUE
          MA3<-TRUE
          SMA1<-TRUE
          SMA2<-TRUE
          is_ma2_invertible <- function(theta1, theta2) {
            # Coefficients of the polynomial: theta2 * z^2 + theta1 * z + 1 = 0
            # We solve for roots z:
            roots <- polyroot(c(1, theta1, theta2))  # note: polyroot expects coeffs highest degree first
            
            # Check if all roots lie outside unit circle
            all(abs(roots) > 1)
          }
          is_ma3_invertible <- function(theta1, theta2, theta3) {
            # Get roots of 1 + θ1*z + θ2*z^2 + θ3*z^3 = 0
            roots <- polyroot(c(1, theta1, theta2, theta3))
            
            # Invertible if all roots lie outside the unit circle
            all(abs(roots) > 1)
          }
          if(data$q[i]==1){                                             #ma1 shouldn't be equal to 1
            MA1<- FALSE
            if(abs(as.numeric(fit$fit$coef["ma1"]))< 1){
              MA1<-TRUE
            }
          }
          if(data$q[i]==2){
            MA2<-FALSE
            if(is_ma2_invertible(as.numeric(fit$fit$coef["ma1"]),as.numeric(fit$fit$coef["ma2"]))){
              MA2<-TRUE
            }
          }
          if(data$q[i]==3){
            MA3<-FALSE
            if(is_ma3_invertible(as.numeric(fit$fit$coef["ma1"]),as.numeric(fit$fit$coef["ma2"]),as.numeric(fit$fit$coef["ma3"]))){
              MA3<-TRUE
            }
          }
          if(data$Q[i]==1){                                             #ma1 shouldn't be equal to 1
            SMA1<-FALSE
            if(abs(as.numeric(fit$fit$coef["sma1"]))< 1){
              SMA1<-TRUE
            }
          }
          if(data$Q[i]==2){
            SMA2<-FALSE
            if(is_ma2_invertible(as.numeric(fit$fit$coef["sma1"]),as.numeric(fit$fit$coef["sma2"]))){
              SMA2<-TRUE
            }
          }
          AR1<-TRUE
          AR2<-TRUE
          AR3<-TRUE
          SAR1<-TRUE
          SAR2<-TRUE
          
          is_ar2_stationary <- function(phi1, phi2) {
            
            # Compute the roots of the characteristic equation:
            # z^2 - phi1*z - phi2 = 0
            coefs <- c(1, -phi1, -phi2)
            roots <- polyroot(coefs)
            
            # Stationary if all roots lie outside the unit circle
            all(Mod(roots) > 1)
          }
          is_ar3_stationary <- function(phi1, phi2, phi3) {
            # Characteristic equation: z^3 - phi1*z^2 - phi2*z - phi3 = 0
            coefs <- c(1, -phi1, -phi2, -phi3)
            roots <- polyroot(coefs)
            # Stationary if all roots are outside the unit circle
            all(Mod(roots) > 1)
          }
          
          if(data$p[i]==1){                                             #ma1 shouldn't be equal to 1
            AR1<- FALSE
            if(abs(as.numeric(fit$fit$coef["ar1"]))< 1){
              AR1<-TRUE
            }
          }
          if(data$p[i]==2){
            AR2<-FALSE
            if(is_ar2_stationary(as.numeric(fit$fit$coef["ar1"]),as.numeric(fit$fit$coef["ar2"]))){
              AR2<-TRUE
            }
          }
          if(data$p[i]==3){
            AR3<-FALSE
            if(is_ar3_stationary(as.numeric(fit$fit$coef["ar1"]),as.numeric(fit$fit$coef["ar2"]),as.numeric(fit$fit$coef["ar3"]))){
              AR3<-TRUE
            }
          }
          if(data$P[i]==1){                                             #ma1 shouldn't be equal to 1
            SAR1<-FALSE
            if(abs(as.numeric(fit$fit$coef["sar1"]))<1){
              SAR1<-TRUE
            }
          }
          if(data$P[i]==2){
            SAR2<-FALSE
            if(is_ar2_stationary(as.numeric(fit$fit$coef["sar1"]),as.numeric(fit$fit$coef["sar2"]))){
              SAR2<-TRUE
            }
          }
          if(all(MA1,MA2,MA3,SMA1,SMA2) && all(AR1,AR2,AR3,SAR1,SAR2)){
            df[j,1]<-data[i,1]
            df[j,2]<-data[i,2]
            df[j,3]<-data[i,3]
            df[j,4]<-data[i,4]
            df[j,5]<-data[i,5]
            df[j,6]<-data[i,6]
            df[j,7]<-data[i,7]
            df[j,8]<-data[i,8]
            df[j,9]<-data[i,9]
            df[j,10]<-data[i,10]
            df[j,11]<-data[i,11]
            df[j,12]<-fit$fit$coef["start_day"]
            j=j+1
          }
        }
      }
    #}
  }
  if (nrow(df)==0){
    print("no best model found")
  }else{
    colnames(df)<-c("AIC","AICc","BIC","p","d","q","P","D","Q","S","xreg_cols","shock_est")
    return(df)
  }
  
}

###### pred nothing model function #####

grid.search.sarima.pred.nothing <- function(ts_data, ts_fit_df, 
                                            max_p = 3, max_d = 1, max_q = 3, 
                                            max_P = 2, max_D = 1, max_Q = 2, S = 4) {
  
  response <- as.numeric(ts_data)
  
  # Keep track of results
  results <- list()
  model_index <- 1
  
  for (p in 0:max_p) {
    for (d in 0:max_d){
      for (q in 0:max_q) {
        for (P in 0:max_P) {
          for (D in 0:max_D) {
            for (Q in 0:max_Q) {
              
              # Try fitting model
              try({
                    
                warning_msg <- NULL
                error_msg <- NULL
                    
                result <- tryCatch(
                  withCallingHandlers(
                    {
                      invisible(capture.output({
                        sarima(xdata = response,
                                p = p, d = d, q = q,
                                P = P, D = D, Q = Q, S = S,details = FALSE)
                      }))
                    },
                    warning = function(w) {
                      warning_msg <<- conditionMessage(w)
                      invokeRestart("muffleWarning")
                    }
                  ),
                  error = function(e) {
                    error_msg <<- conditionMessage(e)
                    NULL
                  }
                )
                    
                if(length(warning_msg)==0 && length(error_msg)==0){
                  invisible(capture.output({
                    fit <- sarima(xdata = response,
                                  p = p, d = d, q = q,
                                  P = P, D = D, Q = Q, S = S,details = FALSE)
                  }))
                      
                  # Store AIC, BIC, parameter set, xreg columns
                  results[[model_index]] <- list(
                    AIC = fit$ICs[[1]],
                    AICc = fit$ICs[[2]],
                    BIC = fit$ICs[[3]],
                    params = c(p = p, d = d, q = q, P = P, D = D, Q = Q, S = S),
                    xreg_cols = 0
                  )
                  model_index <- model_index + 1
                }
              }, silent = TRUE)
            }
          }
        }
      }
    }
  }
  # Convert to data.frame and sort by AIC
  #results_df <- do.call(rbind, lapply(results, as.data.frame))
  results_df <- do.call(rbind, lapply(results, function(res) {
    data.frame(
      AIC = res$AIC,
      AICc = res$AICc,
      BIC = res$BIC,
      p = res$params["p"],
      d = res$params["d"],
      q = res$params["q"],
      P = res$params["P"],
      D = res$params["D"],
      Q = res$params["Q"],
      S = res$params["S"],
      xreg_cols = paste(res$xreg_cols, collapse = ",")  # collapse into a string
    )
  }))
  results_df <- results_df[order(results_df$AICc), ]
  rownames(results_df) <- NULL
  return(results_df)
}

##### rescale popularity trajectories to the celbrities peak befor the release date

rescale.popularity.curves <- function(data, from, to) {
  data.final <- sim.data.function(data, from = "2004/01", to = to)
  data.final$pop <- 100 * data.final$pop / max(data.final$pop)
  data.final <- data.final[which(data.final$month == from):nrow(data.final), ]
  return(data.final)
}


###### functions for similarity #####

sim.data.function<-function(data,from,to){ #from is a character variable written in the form of year/month e.g. "2013/12"
  month<-rownames(data)[-1]
  x<-data$Category..All.categories[-1]
  x[which(x=="<1")]<-"0"
  x<-as.numeric(x)
  data<-data.frame(month=month,pop=x)
  data$month<-gsub("-","/",data$month)
  data.final<-data[which(data$month==from):which(data$month==to),]
  return(data.final)
}

scale.data.function<-function(data){
  data1<-as.data.frame(data)
  colnames(data1)<-c('time',"pop")
  data1$pop.sc<-round(10*(data1$pop/max(data1$pop)),2)
  data.new<-data.frame(time=data1$time,pop=data1$pop.sc)
  data.new<-as.matrix(data.new)
  return(data.new)
}


###### shock estimators function #####

shock.estimators<-function(data,sim.data,exclude.job,exclude.name,
                           method="weights",later.than.date,pred.nothing ){
                                                       
  if (method=="weights"){
    data$weights<-NA
    for(i in 1:nrow(data)){
      for (j in 1:nrow(sim.data)) {
        if(data$name[i]==sim.data[j,1]){
          data$weights[i]<-sim.data[j,2]
        }
      }
    }
    data<-data[order(data$weights, decreasing=TRUE),]             # end of creating the data
    if (length(exclude.job)>0){
      a<-list()
      for (i in 1:length(exclude.job)){
        a[[i]]<-which(data$job==exclude.job[i])
      }
      data<-data[-c(unlist(a)),]
    }                                              # end of excluding job
    if (length(exclude.name)>0){
      a<-list()
      for (i in 1:length(exclude.name)){
        a[[i]]<-which(data$name==exclude.name[i])
      }
      data<-data[-c(unlist(a)),]
    }                                              # end of excluding name
    if (later.than.date>0 && !is.na(later.than.date)){
      index<-c()
      k=1
      for(i in 1:nrow(data)){
        if(as.numeric(gsub("\\.", "", data$date[i]))%% 10000< later.than.date){   # index<2015
          index[k]<-i
          k=k+1
        }
      }
      data<-data[-index,]
    }                                             # end of excluding date
    data<-data[,-1]
    estimator.final<-data.frame()
    for (i in 1:nrow(data)) {
      estimates<-data[1:i,]
      # adjustment estimator
      alpha_adj <- mean(estimates[, 1])
      
      # IVW estimator
      weights <- (1 / estimates[,2]) / sum(1 / estimates[, 2])
      alpha_IVW <- sum(weights * estimates[, 1])
      
      # weighted adjustment estimator
      alpha_wadj <- sum(estimates$weights/sum(estimates$weights) * estimates[,1])
      
      estimator.final[i,1]<-i
      estimator.final[i,2]<-alpha_adj
      estimator.final[i,3]<-alpha_IVW
      estimator.final[i,4]<-alpha_wadj
    }
    colnames(estimator.final)<-c("similar.donors",
                                 "alpha_adj","alpha_IVW","alpha_wadj")
    
  }                                                       # end of weights estimators 
  pred.estimators<-data.frame()
  for (i in 1:nrow(estimator.final)) {
    pred.estimators[i,1]<-estimator.final[i,1]
    for (j in 2:ncol(estimator.final)) {
      pred.estimators[i,j]<-pred.nothing+estimator.final[i,j]
    }
  }
  colnames(pred.estimators)<-c("similar.donors",
                               "alpha_adj","alpha_IVW","alpha_wadj")
  
  output <- list(donorset = data,estimators=estimator.final,pred.estimators=pred.estimators,estimator.final=estimator.final)
}

###### creating tables for results ########

pad.df <- function(df, total_rows) {
  missing <- total_rows - nrow(df)
  if (missing > 0) {
    empty_rows <- matrix(NA, nrow = missing, ncol = ncol(df))
    colnames(empty_rows) <- colnames(df)
    df <- rbind(df, empty_rows)
  }
  return(df)
}

bold.below.threshold2 <- function(df, threshold,method) {
  if ((ncol(df)-4) %% 5 != 0) {
    stop("Number of datasets with 4 columns not an integer")
  }
  df_formatted <- df  # Copy to format without altering original
  n_rows <- nrow(df)
  
  real.names<-colnames(df)
  colnames(df_formatted)<-as.character(1:ncol(df_formatted))
  
  colnames(df)<-as.character(1:ncol(df))
  
  df_formatted[-c(1,6,11)] <- lapply(df_formatted[-c(1,6,11)], function(x) { # added 11
    if (is.numeric(x)) sprintf("%.4f", x) else x
  })
  
  for (col in names(df)[-1]) {
    vec <- df[[col]]
    
    # Only process numeric columns
    if (!is.numeric(vec)) next
    
    # Find first index where value is below threshold
    idx <- which(vec < threshold)#[1]
    
    # If such an index exists and all values after it are also below threshold
    if(length(idx)>0){
      for (k in 1:length(idx)) {
        if (all(vec[(idx[k]+1):n_rows] < threshold, na.rm = TRUE)) {
          df_formatted[[col]][idx[k]:n_rows] <- 
            paste0("\\colorbox{mydarkgreen}{\\textbf{", df_formatted[[col]][idx[k]:n_rows], "}}")
          break
        }
        if (!all(vec[(idx[k]+1):n_rows] < threshold, na.rm = TRUE)) {
          df_formatted[[col]][idx[k]] <- 
            paste0("\\colorbox{mydarkgreen}{\\textcolor{gray!100}{\\textbf{", df_formatted[[col]][idx[k]], "}}}")
        }
      }
    }
  }
  
  df_formatted[] <- lapply(df_formatted, function(col) {
    col[is.na(col)] <- ""                      # real NA
    col[grepl("NA", col)] <- ""             # string "NA"
    col
  })
  
  colnames(df_formatted)<-real.names
  colnames(df_formatted) <- gsub("_", "\\\\_", colnames(df_formatted))
  
  #header_vec <- c(" " = 1)
  make_vector <- function(df, method.index) {
    k <- ncol(df) %/% 4
    out <- c()
    for (i in seq_len(k)) {
      out <- c(out, setNames(4, paste0(method.index, ".", i)))
      if (i < k) {
        out <- c(out, setNames(1, " "))
      }
    }
    out
  }
  header_vec <- make_vector(df,method.index=method)
  
  return(kable(df_formatted, 
               format = "latex", 
               booktabs = TRUE, 
               row.names = FALSE,
               escape = FALSE,
               linesep = "",
               align = "c") %>%
           column_spec(5, extra_css = "padding-right: 60px;") %>%
           add_header_above(header_vec) %>% #add_header_above(c(" " = 1, "2.2" = 3, "2.3" = 3,"2.4" = 3,"2.5" = 3)) %>%
           kable_styling(latex_options = "scale_down", 
                         full_width = FALSE, 
                         position = "center",
                         font_size = 11)
  )
  
}

bold.below.threshold3 <- function(df, threshold, method) {
  if ((ncol(df) - 4) %% 5 != 0) {
    stop("Number of datasets with 4 columns not an integer")
  }
  
  df_formatted <- df
  n_rows <- nrow(df)
  
  real.names <- colnames(df)
  colnames(df_formatted) <- as.character(seq_len(ncol(df_formatted)))
  colnames(df)           <- as.character(seq_len(ncol(df)))
  
  
  cols_to_format <- setdiff(seq_len(ncol(df_formatted)), c(1, 6))
  cols_to_format <- cols_to_format[cols_to_format <= ncol(df_formatted)]
  
  df_formatted[cols_to_format] <- lapply(df_formatted[cols_to_format], function(x) {
    if (is.numeric(x)) sprintf("%.4f", x) else x
  })
  
  for (col in names(df)[-1]) {
    vec <- df[[col]]
    if (!is.numeric(vec)) next
    
    idx <- which(vec < threshold)
    if (length(idx) > 0) {
      for (k in seq_along(idx)) {
        if (all(vec[(idx[k] + 1):n_rows] < threshold, na.rm = TRUE)) {
          df_formatted[[col]][idx[k]:n_rows] <-
            paste0("\\colorbox{mydarkgreen}{\\textbf{", df_formatted[[col]][idx[k]:n_rows], "}}")
          break
        } else {
          df_formatted[[col]][idx[k]] <-
            paste0("\\colorbox{mydarkgreen}{\\textcolor{gray!100}{\\textbf{", df_formatted[[col]][idx[k]], "}}}")
        }
      }
    }
  }
  
  
  df_formatted[] <- lapply(df_formatted, function(col) {
    col[is.na(col)] <- ""
    col[grepl("NA", col)] <- ""
    col
  })
  
  colnames(df_formatted) <- real.names
  colnames(df_formatted) <- gsub("_", "\\\\_", colnames(df_formatted))
  
  
  make_vector <- function(df, method.index) {
    k <- ncol(df) %/% 4
    out <- c()
    for (i in seq_len(k)) {
      out <- c(out, setNames(4, paste0(method.index, ".", i)))
      if (i < k) {
        out <- c(out, setNames(1, " "))
      }
    }
    out
  }
  
  header_vec <- header_vec <- setNames(ncol(df), paste0(method, ".", 3))
  
  
  kb <- kable(
    df_formatted,
    format   = "latex",
    booktabs = TRUE,
    row.names = FALSE,
    escape   = FALSE,
    linesep  = "",
    align    = "c"
  )
  
  kb %>%
    add_header_above(header_vec) %>%
    kable_styling(
      latex_options = "scale_down",
      full_width    = FALSE,
      position      = "center",
      font_size     = 11
    )
}

bold.below.threshold4 <- function(df, threshold, method) {
  # Structure assumed:
  # dataset1: col1 = char, col2 = numeric
  # spacer:   col3 = empty
  # dataset2: col4 = char, col5 = numeric
  # spacer:   col6 = empty
  # dataset3: col7 = char, col8 = numeric
  #
  # General pattern: char, num, empty, char, num, empty, ..., char, num
  # Total columns: ncol = 2 + (D - 1) * 3  =>  ncol(df) - 2 is multiple of 3
  
  if ((ncol(df) - 2) %% 3 != 0) {
    stop("Columns must follow: (char, numeric) + optional [empty, char, numeric] repeats.")
  }
  
  df_formatted <- df
  n_rows <- nrow(df)
  
  real.names <- colnames(df)
  colnames(df_formatted) <- as.character(seq_len(ncol(df_formatted)))
  colnames(df) <- as.character(seq_len(ncol(df)))
  
  # numeric columns: 2, 5, 8, ...
  num_cols_idx <- seq(2, ncol(df), by = 3)
  
  # format numeric columns to 4 decimals
  df_formatted[num_cols_idx] <- lapply(df_formatted[num_cols_idx], function(x) {
    if (is.numeric(x)) sprintf("%.4f", x) else x
  })
  
  # bolding logic for numeric columns only
  for (col_idx in num_cols_idx) {
    vec <- df[[col_idx]]
    if (!is.numeric(vec)) next
    
    idx <- which(vec < threshold)
    if (length(idx) == 0) next
    
    for (k in seq_along(idx)) {
      i <- idx[k]
      # if everything from i+1 downwards is also below threshold
      if (i == n_rows || all(vec[(i + 1):n_rows] < threshold, na.rm = TRUE)) {
        df_formatted[[col_idx]][i:n_rows] <-
          paste0("\\colorbox{mydarkgreen}{\\textbf{", df_formatted[[col_idx]][i:n_rows], "}}")
        break
      } else {
        df_formatted[[col_idx]][i] <-
          paste0("\\colorbox{mydarkgreen}{\\textcolor{gray!100}{\\textbf{",
                 df_formatted[[col_idx]][i], "}}}")
      }
    }
  }
  
  # clean NA / "NA"
  df_formatted[] <- lapply(df_formatted, function(col) {
    col[is.na(col)] <- ""
    col[grepl("NA", col)] <- ""
    col
  })
  
  colnames(df_formatted) <- real.names
  colnames(df_formatted) <- gsub("_", "\\\\_", colnames(df_formatted))
  
  # header: each dataset = 2 cols (char, numeric), with spacer between
  # ncol = 2 + (D-1)*3  => D = 1 + (ncol - 2)/3
  make_vector <- function(df, method.index) {
    D <- 1 + (ncol(df) - 2) / 3   # number of datasets
    out <- c()
    for (i in seq_len(D)) {
      # label spanning the 2 dataset columns
      out <- c(out, setNames(2, paste0(method.index, ".", i)))
      # spacer column between datasets (except after last)
      if (i < D) {
        out <- c(out, setNames(1, " "))
      }
    }
    out
  }
  
  header_vec <- make_vector(df, method.index = method)
  # sum(header_vec) == ncol(df)  --> avoids the LaTeX alignment error
  
  kable(df_formatted,
        format = "latex",
        booktabs = TRUE,
        row.names = FALSE,
        escape = FALSE,
        linesep = "",
        align = "c") %>%
    # first spacer column is column 3 in your 8-col example
    column_spec(3, extra_css = "padding-right: 60px;") %>%
    add_header_above(header_vec) %>%
    kable_styling(
      latex_options = "scale_down",
      full_width = FALSE,
      position = "center",
      font_size = 9
    )
}


remove.table.env <- function(table_str) {
  # Remove \begin{table} line
  table_str <- gsub("\\\\begin\\{table\\}\n?", "", table_str)
  # Remove \centering line
  table_str <- gsub("\\\\centering\n?", "", table_str)
  # Remove \end{table} line
  table_str <- gsub("\\\\end\\{table\\}\n?", "", table_str)
  # Trim any leading/trailing whitespace/newlines
  table_str <- trimws(table_str)
  return(table_str)
}

replace.alpha.headers <- function(latex_table) {
  latex_table <- gsub("alpha\\\\_adj", "$\\\\widehat{\\\\alpha}_{\\\\mathrm{adj}}$", latex_table)
  latex_table <- gsub("alpha\\\\_IVW", "$\\\\widehat{\\\\alpha}_{\\\\mathrm{IVW}}$", latex_table)
  latex_table <- gsub("alpha\\\\_wadj", "$\\\\widehat{\\\\alpha}_{\\\\mathrm{wadj}}$", latex_table)
  return(latex_table)
}

###### random donor shock estimators #######

random.shock.estimators.fun<-function(data,sim.data,pred.nothing){
  data$weights<-NA
  for(i in 1:nrow(data)){
    for (j in 1:nrow(sim.data)) {
      if(data$name[i]==sim.data[j,1]){
        data$weights[i]<-sim.data[j,2]
      }
    }
  }
  data<-data[,-1]
  estimator.final<-data.frame()
  for (i in 1:nrow(data)) {
    estimates<-data[1:i,]
    # adjustment estimator
    alpha_adj <- mean(estimates[, 1])
    
    # IVW estimator
    weights <- (1 / estimates[,2]) / sum(1 / estimates[, 2])
    alpha_IVW <- sum(weights * estimates[, 1])
    
    # weighted adjustment estimator
    alpha_wadj <- sum(estimates$weights/sum(estimates$weights) * estimates[,1])
    
    estimator.final[i,1]<-i
    estimator.final[i,2]<-alpha_adj
    estimator.final[i,3]<-alpha_IVW
    estimator.final[i,4]<-alpha_wadj
  }
  colnames(estimator.final)<-c("similar.donors",
                               "alpha_adj","alpha_IVW","alpha_wadj")
  # end of weights estimators 
  pred.estimators<-data.frame()
  for (i in 1:nrow(estimator.final)) {
    pred.estimators[i,1]<-estimator.final[i,1]
    for (j in 2:ncol(estimator.final)) {
      pred.estimators[i,j]<-pred.nothing+estimator.final[i,j]
    }
  }
  colnames(pred.estimators)<-c("similar.donors",
                               "alpha_adj","alpha_IVW","alpha_wadj")
  output <- list(donorset = data,estimators=estimator.final,pred.estimators=pred.estimators,estimator.final=estimator.final)
}



###### raw popularity plots ######

make_raw_plot <- function(
    person,
    show_y = FALSE,
    annotation = NULL
) {
  
  dat <- data.frame(
    time = pop.data[[person]][, 1],
    popularity = pop.data[[person]][, 2]
  )
  
  p <- ggplot(
    dat,
    aes(
      x = time,
      y = popularity
    )
  ) +
    geom_line(
      color = "blue",
      linewidth = 0.8
    ) +
    scale_x_continuous(
      breaks = seq(0, 12, by = 2)
    ) +
    scale_y_continuous(
      limits = c(0, 105),
      breaks = seq(0, 105, by = 20)
    ) +
    labs(
      title = person,
      x = "Relative time (months)",
      y = "Popularity"
    ) +
    theme.popularity
  
  if (!is.null(annotation)) {
    
    p <- p +
      annotate(
        "label",
        x = min(dat$time) +0.02 * diff(range(dat$time)),
        y = 99,
        label = annotation,
        hjust = 0,
        vjust = 1,
        fill = "white",
        linewidth = 0,
        size = 3.5
      )
  }
  
  if (!show_y) {
    
    p <- p +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank()
      )
  }
  
  p
}


###### scaled popularity plots #######

make_scaled_plot <- function(person, show_y = FALSE, show_x = FALSE) {
  
  dat <- data.frame(time = pop.data.scaled[[person]][, 1],
                    popularity = pop.data.scaled[[person]][, 2])
  
  p <- ggplot(
    dat,
    aes(x = time, y = popularity)) +
    geom_line(color = "blue",linewidth = 0.8) +
    scale_x_continuous(breaks = seq(0, 12, by = 2)) +
    labs(title = person,x = "",y = "") +
    theme.popularity
  
  if (!show_y) {
    p <- p +
      theme(axis.text.y = element_blank(),axis.ticks.y = element_blank())
  }
  
  if (!show_x) {
    p <- p +
      theme(axis.text.x = element_blank(),axis.ticks.x = element_blank())
  }
  p
}

###### ZO plots #######

make_ZO_plot <- function(person, show_y = FALSE, show_x = TRUE) {
  
  dat <- data.frame(time = pop.data.ZO[[person]][, 1],popularity = pop.data.ZO[[person]][, 2])
  
  p <- ggplot(dat,aes(x = time, y = popularity)) +
    geom_line(color = "blue",linewidth = 0.8) +
    scale_x_continuous(breaks = pretty(dat$time)) +
    labs(title = person,x = "",y = "") +
    theme.popularity
  
  if (!show_y) {
    p <- p +
      theme(axis.text.y = element_blank(),
            axis.ticks.y = element_blank())
  }
  if (!show_x) {
    p <- p +
      theme(axis.text.x = element_blank(), 
            axis.ticks.x = element_blank())
  }
  p
}


######### ZO plots for Frechet Vs Edit plot  ##########

make_ZO_plot_2 <- function(person,show_y = FALSE,annotation = NULL) {
  
  dat <- data.frame(time = pop.data.ZO[[person]][, 1],
                    popularity = pop.data.ZO[[person]][, 2])
  
  p <- ggplot(
    dat,
    aes(x = time,y = popularity)
    ) +
    geom_line(color = "blue",linewidth = 0.8
    ) +
    scale_x_continuous(limits = c(0, 8),
                       breaks = seq(0, 8, by = 2),
                       expand = c(0, 0)
    ) +
    labs(title = person,x = "Observation index",y = "Popularity"
    ) +
    theme.popularity
  
  # Distance annotation
  if (!is.null(annotation)) {
    
    p <- p +
      annotate("label",
               x = min(dat$time) + 0.04 * diff(range(dat$time)),
               y = max(dat$popularity) - 0.08 * diff(range(dat$popularity)),
               label = annotation,
               hjust = 0,
               vjust = 1,
               fill = "white",
               linewidth = 0,
               size = 3.5)
  }
  
  # Only first column shows y tick labels
  if (!show_y) {
    p <- p + theme(axis.text.y = element_blank(),axis.ticks.y = element_blank())
  }
  p
}




