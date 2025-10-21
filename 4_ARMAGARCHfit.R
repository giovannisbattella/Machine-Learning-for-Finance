##################################
#TS Models I: ARIMA, ARCH, GARCH 
## Data (Goyal-Welch financial indicators)
##################################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)

##################################
## Decomposition of Additive Time Series:
## Xt = Trend_t + Seasonal_t + Random_t
## use decompose {stats}. Example: monthly readings of CO2 from 1959 to 1997
require(graphics)
m <- decompose(co2)
plot(m)

## Note: stock's price ts have seldom seasonality or trend hence decompose(ts) will not work
## try with quarterly earnings
####################################################################

library(quantmod);
library(fBasics);
require(TSA);require(forecast);require(tseries)
######################################################
## 4.1. ARIMA(p,d,q) modelling
###  Fit ARIMA to EURUSD
######################################################
#getFX("EUR/USD") #shortcut to download exchange rates (Forex) 
## (uses getSymbol) EUR/USD rates from oanda.com
EURUSD = readRDS("../data/1/eurusd.rds")
head(EURUSD)
tail(EURUSD)
dev.off()
plot(EURUSD)
chartSeries(EURUSD)
acf(EURUSD) #AutoCovarianceFunct: exponential decay?  in any case looks veeery slow: "long memory"
pacf(EURUSD) # AR(1)?

##Compute same AR(1)
ar1=arima(EURUSD,c(1,0,0),method="ML")
summary(ar1)

predict(ar1,n.ahead=5,n.back=80) 
### The series may not be stationary
##Augmented Dickey-Fuller Unit-root test. 
##The null Ho: ts data has a unit root (hence the AR-model no stationary)
##Interpretation: if statistics p-value exceeds critical values, 
## say c(.01,.05,.1) for 99%, 95% or 90% precision
##then a possible AR-model fit to ts is not stationary: we cannot reject Ho 
adf.test(EURUSD)  
##take difference
dif=diff(EURUSD)
chartSeries(dif)
adf.test(na.omit(dif))

acf(na.omit(dif))
pacf(na.omit(dif))
##automatic fit using AIC
arima11=auto.arima(dif)
predict(arima11,n.ahead=5,n.back=80)

################ MODEL SELECTION ############################
##Fit best ARMA using AIC criterion. 

library(xts)
library(lubridate) ##to handle Date in weird formats (e.g to convert integer 199204 to %Y-%m-%d)
##upload data and convert to ts object

##original Goyal-Welch up to 2005 with correct Date format
#sp500 = as.xts(read.zoo('../data/2/GoyalMonthly2005.csv',sep=',',header=TRUE, format='%Y-%m-%d'))
#mt=sp500['1927/2005']

##NEW Goyal-Welch (2022) with date as int yyyymm. Need lubridate to convert to correct Date
#1. Upload data as plain csv
GYm<-read.csv('../data/2/goyal-welch2022Monthly.csv',sep=',',header=TRUE)
str(GYm)
##Index is char must change to numeric
GYm$Index = as.numeric(GYm$Index)
#2. convert yyyymm to Date format
GYm$yyyymm <-ym(GYm$yyyymm) ##ym() {lubridate}
##note GYm$yyyymm is char and to convert to xts cannot be part of data or else make all char (as xts can only be of one type)
GYm <- as.xts(GYm[-1],order.by = GYm$yyyymm)
head(GYm)

mt=GYm['1927/2005']
##Predictor variables (features)
# dividend-price ratio (dp)
dp <- log(mt$D12) - log(mt$Index)
# earnings to price
ep <- log(mt$E12) - log(mt$Index)

ts<-ep;

##ARMA model selection:
miarma=auto.arima(ts)
summary(miarma)
##slower method that tries all models, and exact information criteria (not approximate)
miarma2=auto.arima(ts,stepwise = FALSE,approximation = FALSE)
summary(miarma2)

##Which one is the best fitted model? 
## Test ACF/PACF of model residuals (expected - predicted) 
## best should be closer to white noise: mean= 0; sigma constant; no significant autocorrelations
## use Ljung-Box test of independence (small p-value signal possible dependency)
checkresiduals(miarma)
checkresiduals(miarma2)

##test of normality for the residuals
shapiro.test(miarma$residuals)
shapiro.test(miarma2$residuals)

########################################
#### 4.2. GARCH(1,1) fit
### Fit an ARMA+GARCH(1,1) model for the series of returns of 
### Shiller's PE10 series.
library(xts)
library(fGarch)
##upload data and convert to ts object
sp500 = as.xts(read.zoo('../data/SP500_shiller.csv',sep=',',header=T, format='%Y-%m-%d'))
sp500X=sp500['1900/2012'] ##cut to significant portion (no NA)
sp500PE = na.omit(sp500X$P.E10)
ts = na.omit(diff(log(sp500PE)))  ##compute log returns
ts=ts-mean(ts)

##we check for ARCH effect: test for dependency with lags
Box.test(ts^2, type = "Ljung-Box")
##p-value < 0.001. Hence, proceed with Garch fit for the conditional variance
## plus ARMA(2,2) for conditional expectation (since previous experiment show this to be best ARMA)
armaGarch = garchFit(formula=~arma(2,2)+garch(1,1),data=ts)
summary(armaGarch)
##the joint estimation gives an ARMA(2,2)+GARCH(1,1)
##how good is it?
#tsdisplay(armaGarch@residuals)
plot(armaGarch)

predict(armaGarch,n.ahead=2,n.back=50)
## predict  with plotting (95% confidence level)
dev.off()
predict(armaGarch,n.ahead=2,n.back=50,plot=TRUE)

######################################################
