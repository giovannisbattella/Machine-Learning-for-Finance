##################################
##ML Models: NNET,SVM, GaussProc modeling of PRICE or RETURN
###### Testing Shiller&Campbell hyp: PE10 --> S&P500
##################################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)

########Nonlinear models#############################
####### SVM and Neural networks ############
library(e1071) ##for svm
library(neuralnet) #for nnet multilayer, act.fct="logistic","tanh" 
library(nnet) ##other lib for Nnet, only 1-layer, only act.fct="logistic"
library(kernlab) ##for GP
library(quantmod); require(forecast)
library(caret) ##for some data handling functions
#library(Metrics)##Measures of prediction error:mse, mae
library(xts) ## handling time series
library(fBasics) ## Heaviside function

##Evaluation Msrs for TARGET prediction.  
##sum of squares errors function
ssr <-function(actual,pred){
  sum((actual - pred)^2)
}
##Normalize Residual Mean Square Error (NRMSE) funct
nrmse <- function(actual,pred){
  sqrt(ssr(actual,pred)/((length(actual)-1)*var(actual)))
} 
##percentage of outperforming direct sample mean (sample expected value)
pcorrect<- function(actual,pred){
  (1-nrmse(actual,pred))*100
}
##Data:sp500m the S&P500, Dividend, PE other indices monthly readings from Jan. 1990 to Jan. 2012
#sp500m = readRDS("./data/2/sp500m.rds")
#plot(sp500m['1910/1990'])

##frequency of sampling
tau=1 #data is monthly. Try tau=12 (year), tau=3 (quarterly)

sp500 = as.xts(read.zoo('../data/SP500_shiller.csv',sep=',',header=T, format='%Y-%m-%d'))
data=sp500['1930/2012']
plot(data$SP500)
##1. Target and Feature as plain Price
target <- data$SP500
sp500PE = na.omit(data$P.E10) ##feature:P/E MA(10)

##2. Target and Feature as Returns (Omit this if just want price)
sp500PE = diff(log(sp500PE),diff=tau)
target=diff(log(data$SP500),diff=tau)  ##compute tau-period returns
target=na.trim(target-mean(na.omit(target)))

##Model Inputs:
##Define matrix of features (each column is a feature)
#Features: lags 1,2,3 with (or w/o) PE10 and lags 1,2
feat = merge(na.trim(lag.xts(target,1)),na.trim(lag.xts(target,2)),na.trim(lag.xts(target,3)),
             sp500PE,
             na.trim(lag.xts(sp500PE,1)),na.trim(lag.xts(sp500PE,2)),#na.trim(lag.xts(sp500PE,3)),
             #add other features here,
             all=FALSE)

##add TARGET. We want to predict PRICE or RETURN
dataset = merge(feat,target,all=FALSE)
colnames(dataset) = c("lag.1", "lag.2", "lag.3",
                      "PE10",
                      "PE10.1","PE10.2",  #"PE10.3",
                      #names of other features,
                      "TARGET")

##Divide data into training (75%) and testing (25%). 
T<-nrow(dataset)
p=0.75
T_trn <- round(p*T)
trainindex <- 1:T_trn
##process class sets as data frames
training = as.data.frame(dataset[trainindex,])
rownames(training) = NULL
testing = as.data.frame(dataset[-trainindex,])
rownames(testing) = NULL

##############################################
##OPTION LAZY: one svm, one nnet built w/o tuning  (or tune by hand)
##Model 1: SVM
#type="C" ##classification
type="eps-regression" ##regression
#parameters that can be tuned: kernel parameters (gamma); 
# the cost C (regularization term in Lagrangian); 
# epsilon in the insensitive-loss function 
u= -2 ## -3,-2,-1,0,1,2,3
gam=10^{u}; 
w= 2  #4.5 ##1.5,-1,0.5,2,3,4
cost=10^{w}
e=-1 ## -3,-2,-1,0
eps=10^{e}
##The higher the cost produce less support vectors, increases accuracy
##However we may overfit
##svm(features,target,type, ...)
svmFit = svm (training[,-ncol(training)], training[,ncol(training)],
              type=type,
              kernel= "radial", #"sigmoid", "polynomial", "linear"
              gamma=gam, ##parameter for kernels radial, sigmoid, polynomial
              epsilon = eps, ##epsilon in the insensitive-loss function 
              cost=cost
)
summary(svmFit)
##build predictor
predsvm = predict(svmFit, testing[,-ncol(testing)])

##Model 2: NNET (multilayer--NNET 1-- or one layer--NNET 2)
##NNET 1: Using neuralnet with multiple hidden layer with c(size,size...) many nodes; Max training iteration stepmax= 10^4,
## neuralnet uses a symbolic description of the model to be fitted (formula f)
n <- names(training)
f <- as.formula(paste("training$TARGET ~", paste(n[!n %in% "TARGET"], collapse = " + ")))

##Try to write your own activation funct:
myActfunc <- function(x) log(1 + exp(x)) ##a soft (differentiable) approx to ReLu = max(0,x)
myActfunc <- function(x) Heaviside(x)
#relu <- function(x) {x * (x>=0)}
####
##Parameters to tune: size and learning factor
size=20  
nnetFit1 <- neuralnet(f,data=training[,-ncol(training)],
                      hidden= c(size,size,size), # c(size),
                      stepmax = 1e+05,rep=1,
                      err.fct = 'sse',
                      act.fct = 'logistic',#myActfunc, #'tanh', # ,  #,
                      linear.output=F)
##plot the Nnet (nice picture)
plot(nnetFit1)

##build predictor (in neuralnet the funct is compute)
pred<-compute(nnetFit1,testing[,-ncol(testing)])
prednet <- pred$net.result

##NNET 2: Alternative using nnet with one hidden layer with size many nodes + skip layer (skip=TRUE). Max iteration 10^4,
##Parameters to tune: size, weight decay (a regularization of tyoe L2 in penalty funct that shrinks weights)
size=100;
decay=10^{-2}
nnetFit = nnet(training[,-ncol(training)], training[,ncol(training)],
               size=size,skip=FALSE, maxit=10^4,
               decay=decay,trace=F,linout=T)
summary(nnetFit) ##gives description w/weights
##build predictor type="raw"
prednet<-predict(nnetFit,testing[,-ncol(testing)],type="raw")

##Model 3: GP 
##Kernel: vanilla is non-stationary; tanh, rbf are stationary
gpfit = gausspr(TARGET~., data=training,
                type="regression",
                #kernel="tanhdot", #"rbfdot", #
                kernel= "rbfdot", #
                #kernel= "vanilladot",  
                #kpar = list(sigma = 0.4), #list of kernel hyper-parameters for rbf
                ## if you make it constant value then does not make mle estimation of sigma
                #kpar=list(scale=2,offset=2), ##for tanh
                var = 0.003 # the initial noise variance: 0.001 default min value
)
gpfit

##build predictor (predict on test data)
GPpredict <- predict(gpfit,testing)

############Some useful methods of gausspr object gpfit 
# fitted(gpfit) #returns the fitted values
# type(gpfit) #returns type of learning: regression, classif
# error(gpfit) #returns training.error
### to see available kernels
# ?rbfdot
################################################

################end of Option Lazy ##############################
### HW: TO DO MODEL SELECTION !!!

###EVALUATION
actualTS=testing[,ncol(testing)] ##the true series to predict
### Evaluation Results
res <- list("SVM"=pcorrect(actualTS,predsvm),"NNet"=pcorrect(actualTS,prednet),"GP"=pcorrect(actualTS,GPpredict))
unlist(res)

##For visual comparison
##choose appropriate Model prediction to evaluate
#predicTS=predsvm 
# predicTS = prednet
 predicTS = GPpredict
yl=c(min(actualTS,predicTS),max(actualTS,predicTS)) #set y limits
plot(actualTS,predicTS,ylim=yl)

##Forecasting: Target= Returns or PRICE, draw the simulations of price
#par( mfrow = c( 1, 2 ) )
#par(mar=c(2.5,2.5,2.5,2.5))
plot(actualTS,t='l',col='gray20', ylab='', xlab ='',lty=3, main='SVM, Nnet, GP predictions', cex.main=0.75)
lines(predsvm,t='l',col='blue',lwd=2)
lines(prednet,col='tomato',lwd=2)
lines(GPpredict,col='green',lwd=2)
legend('bottomright',legend = c('target','SVM','NNet','GP'),col=c('gray20','blue','tomato','green'),lty=c(3,1,1,1),cex=.7)

################ END ##############################
##Extra tutorial for use of neuralnet
#  https://rpubs.com/ranvirkumarsah/Intro2ANN
