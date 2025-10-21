#####################################################
#Causality of financial time series
#######################################################

library("xts"); library("quantmod");library("vars");library(lubridate)
##library("lmtest") comes with vars
# Import variables, transform predicted variable
#sp500 = as.xts(read.zoo('../data/2/GoyalMonthly2005.csv',sep=',',header=TRUE, format='%Y-%m-%d'))
#names(sp500)
#mt=sp500['1927/2005']
##NEW Goyal-Welch (2022) with date as int yyyymm. Need lubridate to convert to correct Date
#1. Upload data as plain csv
GYm<-read.csv('C:/ML FOR FINANCE/4/goyal_welch2022Monthly.csv',sep=',',header=TRUE)
str(GYm)
##Index is char must change to numeric
GYm$Index = as.numeric(GYm$Index)
#2. convert yyyymm to Date format
GYm$yyyymm <-ym(GYm$yyyymm) ##ym() {lubridate}
##note GYm$yyyymm is char and to convert to xts cannot be part of data or else make all char (as xts can only be of one type)
GYm <- as.xts(GYm[-1],order.by = GYm$yyyymm)
head(GYm)

mt=GYm['1927/2021']
##compute log equity premium (GSPCep), 
## log returns of SP500 (logret)
logret =diff(log(mt$Index))
IndexDiv = mt$Index + mt$D12
#logretdiv <- log(IndexDiv) - log(mt$Index)
logretdiv =diff(log(IndexDiv))
logRfree = log(mt$Rfree + 1)
GSPCep <- logretdiv - logRfree
names(GSPCep) = "GSPCep"; 
#Target + Features: lags 1,2,3 of return and sqr rets
#Z = merge(GSPCep,na.trim(lag.xts(GSPCep,1)),na.trim(lag.xts(GSPCep,2)),na.trim(lag.xts(GSPCep,3)),
#             na.trim(lag.xts(GSPCep^2,1)),na.trim(lag.xts(GSPCep^2,2)),
             #add other features here,
 #            all=FALSE)

#write.csv2(Z,file="GSPCep_data.csv")

##Predictor (wanna-be) variables
# dividend-price ratio (dp)
dp <- log(mt$D12) - log(mt$Index)
# dividend-payout ratio (de)
de <- log(mt$D12) - log(mt$E12)
# earnings to price
ep <- log(mt$E12) - log(mt$Index)
## dividend yield (remove 1st since lag puts NA in 1st entry)
dy <- log(mt$D12[-1]) - log(lag.xts(mt$Index,1)[-1])
# Default yield spread (dfy)= BAA-AAA rated corporate bond yields:
dfy <- mt$BAA -mt$AAA

## from the table consider stock variance (svar), Book-to-Market (b.m)
## net equity expansion (ntis, start 1926), inflation (infl)
# Treasury Bill rates (tbl, 1920)
svar = mt$svar
bm <-mt$b.m
ntis <- mt$ntis
infl <-mt$infl
tbl <- mt$tbl

names(GSPCep) = "GSPCep"; 
names(ep) = "ep"; names(bm) = "bm"   
names(dp) = "dp"; names(svar) = "svar"  
names(dy) = "dy"; names(de) = "de"   
names(ntis) = "ntis"; names(infl) = "infl"  
names(tbl) = "tbl"; names(dfy) ="dfy"  

###############################################################################
# We analyse Causality of dividend price ratio (dp) and stock variance (svar)
# on SP500 (GSPCep) at different epochs [1927/1932], [1933/1970],[1971/1997], [1998/2005].
# The above selection of epochs is arbitrary. To be more precise:
# plot target and vars and consider periods of common smooth behaviour: between two break points
# keep in mind: data is monthly so need 4-5 years for enough data for tests
###############################################################################
library(bruceR) ##for granger_causality

plot(GSPCep)
plot(GSPCep["1927/1931"])
plot(ep["1927/1931"])

# Merge predicted with predictors
Z = merge(GSPCep,dp,svar)

# Loop for granger test in specified date intervals
Zp =Z['1927/1932']
## select the maximun significant lag p
p <- VARselect(na.omit(Zp),lag.max=15,type="none")$selection["HQ(n)"]
p
caus1<- lapply(1:p,function(h){granger_causality(VAR(na.omit(Zp),h))$result})
caus1
##grab significant causalities at level alpha, and at lags 1:p
alpha= 0.05
sig1=caus1[[1]]$Causality[caus1[[1]]$p.F<alpha]
sig2=caus1[[2]]$Causality[caus1[[2]]$p.F<alpha]
sig3=caus1[[3]]$Causality[caus1[[3]]$p.F<alpha]
##... and so on.. should use a vector sig[i] and for loop

Zp =Z['1933/1970']
## select the maximun significant lag p
p <- VARselect(na.omit(Zp),lag.max=15,type="none")$selection["HQ(n)"]
p
caus2<- lapply(1:p,function(h){granger_causality(VAR(na.omit(Zp),h))$result})
caus2
##grab significant causalities at level alpha, and at lags 1:p (see above)

Zp =Z['1971/1997']
## select the maximun significant lag p
p <- VARselect(na.omit(Zp),lag.max=15,type="none")$selection["HQ(n)"]
p
caus3<- lapply(1:p,function(h){granger_causality(VAR(na.omit(Zp),h))$result})
caus3

Zp =Z['1998/2005']
## select the maximun significant lag p
p <- VARselect(na.omit(Zp),lag.max=15,type="none")$selection["HQ(n)"]
p
caus4<- lapply(1:p,function(h){granger_causality(VAR(na.omit(Zp),h))$result})
caus4


##Other time series feature analysis
## Compute correlation and distance correlation among predictors to check for independence
require(energy) ##for dcor 
MP = merge(ep,dp,de,dy,dfy,bm,svar,ntis,infl,tbl)

per= '1971/1997'
cor(na.omit(MP[per]))

dcor(ep[per],dp[per])
dcor(ep[per],de[per])
dcor(ep[per],svar[per])
##compare to pearson-cor:
cor(ep[per],svar[per])

##test neglected nonlinearity 
require(tseries)
##The null is the hypotheses of linearity in "mean". 
##test for existence of linearity relation (if rejected then possibly nonlinear)
##between one variable and target
terasvirta.test(ep[per],GSPCep[per])

##between all variables and target
terasvirta.test(MP[per],GSPCep[per])
###############################################################################
