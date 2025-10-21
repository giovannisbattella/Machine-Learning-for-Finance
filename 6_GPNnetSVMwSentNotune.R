#################################################
##Nnet, SVM, GP forecasting. To test if 
## exogenous variables quantifying sentiments Bearish 
## or Bullish extracted from news about an asset
## do make an improvement in the forecasting 
## power of the models.         ###
#################################################
rm(list=ls())
##################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)
# Libraries
library(e1071) ##svm regressor
library(nnet)  ## for feed forward 1-layer neural networks
library(neuralnet) ##has func for nnet with > 1 hidden layer
library(kernlab) ## GP process gausspr()
library(quantmod)
#require(forecast)
#library(caret) ##for some data handling functions
library(Metrics)##Measures of prediction error:mse, mae
library(xts)

########################################
## Functions
## For Best-parameter-Fit of SVM, NNet and GP
##SVM parameters to tune: gamma & cost; and those of the kernels
##Kernels 4 SVM to try: linear, polynomial,radial basis,sigmoid (here we fix to radial)
##Nnet Parameters to tune: size and decay (number of hidden layers if using neuralnet -not done)
##GP: tune kernel_type <- c("rbfdot","polydot","vanilladot","tanhdot","laplacedot","besseldot","anovadot","splinedot")
##NOTE: train & test datasets should contain target in column 1
########################################
##Range of values (suggested) for parameters to tune
#parameters  gamma & cost for SVM:
# u = seq(-4,4,1) ; w = seq(-1,4,1)
# gamma_vals = 10^u ; cost_vals= 10^w
## The higher the cost produce less support vectors, increases accuracy
## However we may overfit

##parameters size and decay for Nnet:
##For size I follow this advice: https://www.heatonresearch.com/2017/06/01/hidden-layers.html
# N=30 ##Below N=ncol(training)  the inputs
# C = seq(0.2,1.8,0.2)
# size_vals=ceiling(N*C)
# decay_vals=seq(0.1,1,0.1)

##parameter kernel for GP
# kernel_type <- c("rbfdot","polydot","vanilladot","tanhdot","laplacedot","besseldot","anovadot","splinedot")
########################################

# Load and set up data
##frequency of sampling
#tau=1 #data is daily. Try tau=20 (month), tau=60 (quarterly)
x <- read.csv('dataSent/AAPL.csv', sep = ",", header = TRUE)
x<-x[,-1]
##use Date as index
data <- as.xts(zoo(as.matrix(x[,-1]), as.Date(as.character(x[,1]))))

## Target :  Adj.Close Price 
target <- data$Adj.Close

## Target: simple Return
#target <- diff(target) ##

## Analyse separately two different epochs
epoc1<-'2018-01/2019-03'
epoc2<-'2019-04/2020-05'
epocs <- c(epoc1, epoc2)

##List of tables for storing results
table <- array(0, dim=c(2,3))
rownames(table) <- c("epoc1", "epoc2")
colnames(table) <- cbind("NNET", "SVM", "GP")


#################################
# Analysis of the bearish variables
#################################

# Define bearish set
negativeP= na.omit(data$negativePartscr)
uncertaintyP= na.omit(data$uncertaintyPartscr)
findownP= na.omit(data$findownPartscr)

bearish <- merge(na.trim(lag(negativeP,1)),na.trim(lag(negativeP,2)),na.trim(lag(negativeP,3)),
                 na.trim(lag(uncertaintyP,1)),na.trim(lag(uncertaintyP,2)),na.trim(lag(uncertaintyP,3)),
                 na.trim(lag(findownP,1)),na.trim(lag(findownP,2)),na.trim(lag(findownP,3)),
                 all=FALSE)
bearnames <- c("NegP.1","NegP.2","NegP.3",
               "uncerP.1","uncerP.2","uncerP.3",
               "findP.1","findP.2","findP.3")


#Features: lags 1,2,3 of target with lags 1,2,3 of sentiments
feat = merge(na.trim(lag(target,1)),na.trim(lag(target,2)),na.trim(lag(target,3)),
            bearish,
             #add other features here,
            all=FALSE)

datasetALL = merge(target,feat,all=FALSE)
colnames(datasetALL) = c("TARGET",
                         "lag.1", "lag.2", "lag.3",
                         bearnames
                         #names of other features
                         )


##Run Forecasting Backtesting
resultstable <- list("nrmse"= table)

## ANALYSIS  by epochs (1,2)
## TO DO: parallelise 
for(i in 1:length(epocs)){
  dataset<-datasetALL[epocs[i]] 
  
  ## Divide data into training (75%) and testing (25%). 
  T<-nrow(dataset)
  p=0.75
  T_trn <- round(p*T)
  trainindex <- 1:T_trn
  ## Process class sets as data frames and scale the data 
   #training = as.data.frame(dataset[trainindex,])
   #testing = as.data.frame(dataset[-trainindex,])
  
  ## Sometimes is necessary to scale data (substract mean, divide by std). 
  ## Caveat: if want to get/plot actual predictions need to recover original scale 
  ## re-do without scaling and observe if differences in results
  training =  scale(as.data.frame(dataset[trainindex,]))
  testing = scale(as.data.frame(dataset[-trainindex,]))
  
  rownames(training) = NULL
  rownames(testing) = NULL
  set.seed(.Random.seed)
  
  ################################
  ##Fiting SVM, NNet and GP (To DO: tune parameters)
  #---------------------------------------------------------------------------------------------#
  #  SUPPORT VECTOR MACHINE --------------------------------------------------------------------#
  #---------------------------------------------------------------------------------------------#
  ##svmTune (ToDO)
  
  svmFit <- svm(x=training[,-1],
                  y=training[,1],
                  type="eps-regression",
                  kernel="radial",
                  gamma=1e-03,
                  cost=100
                  )
  
  #---------------------------------------------------------------------------------------------#
  #  NEURAL NETWORK ----------------------------------------------------------------------------#
  #---------------------------------------------------------------------------------------------#
  # C = seq(0.2,1.8,0.2)
  # size_vals=ceiling(ncol(training)*C)
  # decay_vals=seq(0.1,1,0.1)
  # nnetTune 
  
  nnetFit <- nnet(x=training[,-1],
                    y=training[,1],
                    skip=FALSE,
                    maxit=10^4,
                    trace=FALSE,
                    linout=TRUE,
                    size=16,
                    decay=0.2
                  )
  
  #---------------------------------------------------------------------------------------------#
  #  GAUSSIAN PROCESS ----------------------------------------------------------------------------#
  #---------------------------------------------------------------------------------------------#
  gpfit = gausspr(training[,-1], y=training[,1],
                    type="regression",
                    kernel="laplacedot",
                    #kpar = list(sigma = 1.5), #list of kernel hyper-parameters 
                    ## if you make it constant value then does not make mle estimation of sigma
                    var = 0.002 # the initial noise variance: 0.001 default
                    )
  
  #---------------------------------------------------------------------------------------------#
  # PREDICTION ---------------------------------------------------------------------------------#
  #---------------------------------------------------------------------------------------------#
  predsvm  <- as.vector(predict(svmFit, testing[,-1]))
  prednet <- as.vector(predict(nnetFit, testing[,-1], type="raw"))
  predgp <- as.vector(predict(gpfit, testing[,-1]))
  
  actual <- testing[,1]
  
  ##predsvm = as.vector(predict(svmFit, testing[,-1],interval="prediction")) ##prediction interval does not seem to work on svm
  ##prednet = as.vector(predict(nnetFit,testing[,-1],type="raw",interval="confidence")) ##"confidence" does not seem to work on nnet
  #####################################
  ##measure error prediction for all models
  MSE.nn <- sum((prednet -actual)^2)/nrow(testing)
  MSE.svm <- sum((predsvm-actual)^2)/nrow(testing)
  MSE.gp <- sum((predgp -actual)^2)/nrow(testing)
  
  ###FURTHER EVALUATION
  ##1. Evaluation for TARGET prediction. Residual sum of squares
  ssr.nn=sum((prednet - actual)^2)
  ssr.svm = sum((predsvm - actual)^2)
  ssr.gp = sum((predgp - actual)^2)
  ##Normalize Residual Mean Square Error (NRMSE) = ratio of performance against sample mean
  ##if < 1 methods outperforms sample mean, ow forget it
  nrmse.nn = sqrt(ssr.nn/((length(actual)-1)*var(actual)))
  nrmse.svm = sqrt(ssr.svm/((length(actual)-1)*var(actual)))
  nrmse.gp = sqrt(ssr.gp/((length(actual)-1)*var(actual)))
  ##percentage of outperforming direct sample mean (sample expected value)
  
  resultstable$nrmse[i,] <- cbind(round(nrmse.nn,3), round(nrmse.svm,3),round(nrmse.gp,3))
  
} ##end-for

##Print results of all epochs for bearish features
bearishtable <-resultstable

##Plot predictions (of last epoch) against actual values
##WARNING: If you've scaled data you must recover back original series
attributes(testing)
##recover the scale (sca) factor and center (cen) for targets
sca <- attr(testing,'scaled:scale')["TARGET"]
cen <- attr(testing,'scaled:center')["TARGET"]

# par( mfrow = c( 1, 2 ) ) #this to put in different adjacent boxes
# par(mar=c(2.5,2.5,2.5,2.5)) 
plot(actual*sca+cen,t='l',col='gray20', ylab='', xlab ='',lty=3, main='Lags $ Bearish - epoch 2', cex.main=0.75)
lines(predsvm*sca+cen,t='l',col='blue',lwd=2)
lines(prednet*sca+cen,col='tomato',lwd=2)
lines(predgp*sca+cen,col='green',lwd=2)
legend('bottomright',legend = c('target','SVM','NNet','GP'),col=c('gray20','blue','tomato','green'),lty=c(3,1,1,1),cex=.7)


#######################################
#Do same Analysis for Bullish set
######################################
# Define Bullish set

positiveP= na.omit(data$positivePartscr)
certaintyP= na.omit(data$certaintyPartscr)
finupP= na.omit(data$finupPartscr)

bullish <- merge(na.trim(lag(positiveP,1)),na.trim(lag(positiveP,2)),na.trim(lag(positiveP,3)),
                 na.trim(lag(certaintyP,1)),na.trim(lag(certaintyP,2)),na.trim(lag(certaintyP,3)),
                 na.trim(lag(finupP,1)),na.trim(lag(finupP,2)),na.trim(lag(finupP,3)),
                 all=FALSE)
bullishnames <- c("PosP.1","PosP.2","PosP.3",
                  "cerP.1","cerP.2","cerP.3",
                  "findPp.1","findPp.2","findPp.3")

# Add lags of target and target itself

feat = merge(na.trim(lag(target,1)),na.trim(lag(target,2)),na.trim(lag(target,3)),
             bullish,
             #bullishP,
             #add other features here,
             all=FALSE)

datasetALL = merge(target,feat,all=FALSE)
colnames(datasetALL) = c("TARGET",
                         "lag.1", "lag.2", "lag.3",
                         bullishnames
                         #names of other features
                          )

##Run Forecasting Backtesting (Go to line 109)

bullishtable <- resultstable

#########################################
#Construct same table, but now only for lags of target
########################################
# Define dataset

feat = merge(na.trim(lag(target,1)),na.trim(lag(target,2)),na.trim(lag(target,3)),
             all=FALSE)

datasetALL = merge(target,feat,all=FALSE)
colnames(datasetALL) = c("TARGET","lag.1", "lag.2", "lag.3")

##Run Forecasting Backtesting (Go to line 109)

lagstable <- resultstable

lagstable
bearishtable  
bullishtable

##Plot
##recover the scale (sca) factor and center (cen) for targets
sca <- attr(testing,'scaled:scale')["TARGET"]
cen <- attr(testing,'scaled:center')["TARGET"]

par(mar=c(2.5,2.5,2.5,2.5))
plot(actual*sca+cen,t='l',col='gray20', ylab='', xlab ='',lty=3, main='Lags only - epoch 2', cex.main=0.75)
lines(predsvm*sca+cen,t='l',col='blue',lwd=2)
lines(prednet*sca+cen,col='tomato',lwd=2)
lines(predgp*sca+cen,col='green',lwd=2)
legend('bottomright',legend = c('target','SVM','NNet','GP'),col=c('gray20','blue','tomato','green'),lty=c(3,1,1,1),cex=.7)


