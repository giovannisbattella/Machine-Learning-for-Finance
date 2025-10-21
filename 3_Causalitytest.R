##################################
#Causality of financial time series
##################################
## Granger causality
## 2 packages, 2 functions: grangertest {lmtest}; granger_causality {bruceR}
library("lmtest") 
library("AER") ##Econometric data
data("USMoney")
colnames(USMoney)
##in case you don't have install AER :
USMoney = readRDS("../data/2/USMoney.rds"); ##from AER
##A quarterly multiple time series from 1950 to 1985 with 3 variables: 
# gnp (nominal Gross Nation Product), m1 (measure of money stock), 
# deflator (implicit price deflator for GNP): A measure of inflation in the prices of goods and services produced in the United States, including exports

##Is corr motive for causation? see plots and corr:
plot(USMoney)
cor(USMoney)

## C. Sims experiment:
##To know if money causes gnp
grangertest(gnp~m1, order=3,data=USMoney)
##To know if gnp causes money
grangertest(m1~gnp, order=3,data=USMoney)

##alternative (to last test)
grangertest(USMoney[,1],USMoney[,2],order=3)
##gnp is in column 1, m1 in column 2, so it reads: gnp causes m1

##To only get the p-value save results in enviroment var
GT<-grangertest(gnp~m1, order=3,data=USMoney)
GT$`Pr(>F)`[2]

## Estimating the optimal lag: using VARselect over all data give optimal for all pairs.
library("vars")
p <- VARselect(USMoney,lag.max=10,type="none")$selection["HQ(n)"]
##Then more correctly is to do: 
h <-p
# m1 --> gnp
grangertest(USMoney[,2],USMoney[,1],order=h)$`Pr(>F)`[2]
# gnp --> m1
grangertest(USMoney[,1],USMoney[,2],order=h)$`Pr(>F)`[2]
##and explore causality at each lag h= 1, ..., p
##Try values from 8-15 of lag.max. What you observe?

### granger_causality {bruceR} is better as it does all multivariate (granger) test at once:
## testing predictability of one var to another, conditioned to the presence of a third (or more)
##Causality test 1: C. Sims, money vs GNP
library(bruceR)
granger_causality(VAR(USMoney,p))

##Do causality analysis for monthly readings of SP500 returns and sqr returns
##monthly reading of SP500 from 1900 to 2012
library(quantmod)
sp500m = readRDS("../data/SP500.rds");
# ##inspect data
head(sp500m); tail(sp500m)
# plot(sp500m['1990/2012'])
# ##compute simple returns, remove first one since is 0
sp500R<- periodReturn(sp500m)[-1]
# 
# ##sum of square returns (as proxy of volatility)
spRc2<-na.omit(cumsum(sp500R^2))
# 
data<- na.omit(merge(sp500R,spRc2))
names(data)<-c("sp500R","spR2cum")
p <- VARselect(data,lag.max=15,type="none")$selection["HQ(n)"]

GC <- granger_causality(VAR(data,p))$result
GC
##grab significant causalities at level alpha, and at lags 1:p
alpha= 0.05
signif = GC$Causality[GC$p.F<alpha]

##run for all lags h=1,...,p (use lapply)
##consider different sample periods, different epochs

