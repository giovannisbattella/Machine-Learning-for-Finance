
##Algorithmic Trading Backtesting 
## with Sentimental indicators
## Note (2023): performance msrs consider transaction costs
## Ref. https://rpubs.com/johnakwei/207852
##################################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)

library(xts)
library(zoo)
library(quantmod) # data, plotting, quant modelling
library(PerformanceAnalytics) # performance and risk management
library(matrixStats)
library(doParallel)

##Performance Measures for Trading strategies
Performance <- function(x,ntrades=1,cost=0) {
  cumRetx = Return.cumulative(x,geometric = TRUE) -ntrades*cost
  #annRetx = Return.annualized(x, scale=252,geometric = T) -ntrades*cost
  annRetx = (cumRetx +1)^{252/length(x)} -1
  #sharpex = SharpeRatio.annualized(x, scale=252)
  sharpex = annRetx/sd.annualized(x,scale=252)
  winpctx = length(x[x > 0])/length(x[x != 0])
  annSDx = sd.annualized(x, scale=252)
  DDs <- findDrawdowns(x)
  maxDDx = min(DDs$return)
  maxLx = max(DDs$length)
  
  Perf = c(cumRetx, annRetx, sharpex, winpctx, annSDx, maxDDx, maxLx, ntrades)
  names(Perf) = c("Cumulative Return", "Annual Return","Annualized Sharpe Ratio","Win %", 
                  "Annualized Volatility", "Maximum Drawdown", "Max Length Drawdown","n.trades")
  return(Perf)
}

##Test MA crossover Strategy.
##inputs: stock price history, ts=ev (explanatory variable for signallig trade, if none given use the stok),
# parameters of MA strategy: s>m,longshort= 0 (long-only), -1 (long and short)
# consider number of trades to compute transaction costs (runs of signal vector. funct rle)
# consider basic constant tcost=transaction cost per share (regardless of price)
# the simulations are for 1 unit of share, so tcost=0.01 .. 0.05
testMAStrategy <- function(myStock,ts =myStock,s=5, m=20,longshort=0,tcost=0) {
  ##Create signal: for s<m, MA(s)>MA(m) long (1), else short (-1) (if no shorting allow use 0 instead of -1)
  # Lag so yesterday's signal is applied to today's returns
  myPosition <- sig <- Lag(ifelse(SMA(ts,s)>SMA(ts,m), 1, longshort),1)
  ##compute runs of different signals (1,0 or -1). The number of these runs give number of trades
  runs<-rle(as.vector(na.omit(sig)))
  lruns <- length(runs$lengths)
  bmkReturns <- dailyReturn(myStock, type = "arithmetic")
  myReturns <- bmkReturns*sig
  names(bmkReturns) <- 'BH'
  names(myReturns) <- 'MAx'
  tt <- na.omit(merge(bmkReturns,myReturns))
  ##Performance
  #charts.PerformanceSummary(cbind(tt$MAx,tt$BH), main=paste(names(ts),".on.",names(myStock)," MAcrossover",sep=""))
  cbind(MAx=Performance(tt$MAx,lruns,tcost),BH=Performance(tt$BH,2,tcost))
}


##Average Performance of MA crossover over short (1 yr, 6 mon) fixed length periods
##using Rolling windows. Window size 252 (a year of daily data) or 252/2 for 6 mon
## step-size fixed to 1 day (ToDo: make stepsize variable; include transaction costs)
RollingTestMAStrategy <- function(myStock,ts =myStock,s=5, m=20,longshort=0,w_size=252) {
  myPosition <- sig <- Lag(ifelse(SMA(ts,s)>SMA(ts,m), 1, longshort),1)
  bmkReturns <- dailyReturn(myStock, type = "arithmetic")
  myReturns <- bmkReturns*sig
  names(bmkReturns) <- 'BH'
  names(myReturns) <- 'Me'  ## paste(names(ts),".on.",names(myStock),sep="")
  tt <- na.omit(merge(bmkReturns,myReturns))
  n_windows = nrow(tt) - w_size
  if(n_windows<1) stop("Window size too large")
  
  perform = foreach(i=1:n_windows, .combine = rbind) %do%{
    bhStra = tt$BH[i:(w_size+i-1),]
    myStra = tt$Me[i:(w_size+i-1),]
    per=rbind(BH=Performance(bhStra),Me=Performance(myStra))
    return(per)
  }
  
  bhindx = seq(1,2*n_windows,2); meindx = seq(2,2*n_windows,2)
  BHmeans = colMeans2(perform,rows = bhindx)
  MEmeans = colMeans2(perform,rows = meindx)
  MeanPerf=rbind(BHmeans,MEmeans)
  colnames(MeanPerf)=colnames(perform)
  rownames(MeanPerf)=c("BH","Me")
  return(list("AvgPerf"=MeanPerf,"NumWindows"=n_windows))
}

# Load and set up data
##frequency of sampling
tau=1 #data is daily. Try tau=20 (month), tau=60 (quarterly)
x <- read.csv('dataSent/DB.csv', sep = ",", header = TRUE)
x<-x[,-1]
#x<-x[,-c(2,3)] ##remove ticker and ISIN (non-numerics)
# x<-x[,-c(1,9)] #for assets CVI, EURUSD
##use Date as index
data <- as.xts(zoo(as.matrix(x[,-1]), as.Date(as.character(x[,1]))))

## Target :  Adj.Close Price 
target <- data$Adj.Close
names(target) <- "DB"

##Indicators for use in trade-signals:
# Bearish sentiment indicators
negativeP= na.omit(data$negativePartscr)
names(negativeP)<- "negative"
uncertaintyP= na.omit(data$uncertaintyPartscr)
findownP= na.omit(data$findownPartscr)

## Bullish sentiment indicators
positiveP= na.omit(data$positivePartscr)
names(positiveP)<- "positive"
certaintyP= na.omit(data$certaintyPartscr)
finupP= na.omit(data$finupPartscr)

##Combinations
BULL = .33*(positiveP+certaintyP+finupP); 
BEAR= .33*(negativeP+uncertaintyP+findownP); 
names(BULL)<-"BULL"; names(BEAR)<-"BEAR"
# Bull-Bear ratio: NAs are interpolated with  leftmost and rightmost non-NA value
##(NAs can be produced when BULL=BEAR=0)
BBr<- na.fill(100*BULL/(BULL+BEAR),"extend")
names(BBr)<-"BBr"
# BBlog<- 0.5*log((BULL+1)/(BEAR+1))

#PNr <-na.fill(100*positiveP/(positiveP+negativeP),"extend")
PNlog<- 0.5*log((positiveP+1)/(negativeP+1))
names(PNlog)<-"PNr"

##Test Performance of Trading strategy against BH
##MA crossover strategy: parameters s<m (short-long periods)
##Rule: MA(s)>MA(m) buy, else sell
# the explanatory variable
ev <-BULL; #PNlog #BBr; #positiveP; #negativeP;  BEAR; PNr
# ev <- BEAR
##Run tests for ev = {positiveP,negativeP,BULL,BEAR,BBr,PNr}
## (s,m) = {5,10,15,20}x{25,50,100}

##Full period test. Tune s, m, longshort=0,-1
res<-testMAStrategy(target,ts=ev,s=30,m=100,longshort = -1,tcost = 0.05)
res
res<-testMAStrategy(target,ts=ev,s=10,m=25,longshort = 0,tcost = 0.01)
res
##base the strategy on price
res<-testMAStrategy(target,ts=target,s=10,m=25,longshort = -1,tcost = 0.01)
res

##Plot the MA(10) blue, MA(25) red, crossover for price (change to ev)
plot(SMA(target,10),col="blue",main = " ",lty=2)  
lines(SMA(target,25),col="red")

##Average Performance of MA crossover over fixed length periods (window_size= 1 yr, 6 mon) 
##using Rolling windows. Window size 252 (a year of daily data) or 252/2 for 6 mon
##Number of windows = full_period - window_size
meanperf = RollingTestMAStrategy(myStock=target,ts =ev,s=10, m=25,longshort=-1,w_size=252/2)
View(meanperf$AvgPerf)  
meanperf$NumWindows


