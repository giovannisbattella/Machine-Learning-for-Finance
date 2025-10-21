#######################################################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)

require(PortfolioAnalytics)
require(GenSA)
require(DEoptim)
require(quantmod)
require(plyr)

##Example portfolio
symbols=c('GE','KO','AAPL','MCD','HAL','OXY','JPM')
##retrieve ts from google
#getSymbols(symbols,from="2012-02-01",to="2017-02-01") ##src='google' ##default is yahoo. 
## NOTE: See Warning section of '?getSymbols.yahoo' for changes in Yahoo finance data: e.g.  The adjusted close column appears to no longer include dividend adjustments

##or from your disk if it's already there
 GE=readRDS("../data/1/GE.rds");AAPL=readRDS("../data/1/AAPL.rds");
KO = readRDS("../data/1/KO.rds"); MCD = readRDS("../data/1/MCD.rds");
 JPM = readRDS("../data/1/JPM.rds"); 
 HAL = readRDS("../data/1/HAL.rds"); OXY = readRDS("../data/1/OXY.rds");
#obtain adjusted closed
GEad= GE$GE.Adjusted;AAPLad=AAPL$AAPL.Adjusted;
KOad=KO$KO.Adjusted; MCDad = MCD$MCD.Adjusted
 JPMad = JPM$JPM.Adjusted; ##JPM$JPM.Close; if obtained from google, then has no Adjusted, use Close
 HALad=HAL$HAL.Adjusted;   
 OXYad = OXY$OXY.Adjusted
 ## Compute daily returns for above AdjClose time series 
 geRd= periodReturn(GEad,period="daily")
 koRd= periodReturn(KOad,period="daily")
 apRd= periodReturn(AAPLad,period="daily")
 mcdRd= periodReturn(MCDad,period="daily")
 jpmRd= periodReturn(JPMad,period="daily")
 halRd= periodReturn(HALad,period="daily")
 oxyRd= periodReturn(OXYad,period="daily")
 ## Put in a matrix (of xts objects)
 returns=merge(geRd,koRd,apRd,mcdRd,halRd,oxyRd,jpmRd, all = FALSE)
 colnames(returns) = c("GE.ret","KO.ret","AAPL.ret","MCD.ret","HAL.ret","OXY.ret","JPM.ret")
 
##select the period of analysis
 dI <- "2012-02-02"; dF <- "2012-04-30"
 retP <- returns[paste(dI,"/",dF,sep="")]
 
# initialize portfolio
init.portfolio <- portfolio.spec(assets = symbols)
print.default(init.portfolio)

##Add some constraints: long-only 
init.portfolio <- add.constraint(portfolio = init.portfolio, type = "long_only")
##OPTIONAL: long-short constraints (to solve this long_short need GenSA. The DEoptim gets stuck in initial values)
# Use Box
init.portfolio <- add.constraint(init.portfolio, type = "box", min = -0.9, max = 0.99)

##Sum weight = 1 constraint
init.portfolio <- add.constraint(init.portfolio, type="weight_sum",
                        min_sum=0.99, max_sum=1.01)

###OPtional Hard-problem: Cardinality Constrained Portfolio###########################
# this should define the cardinality constraints on having at most K assets (max_pos)
##E.g. for the minvar portfolio include this after long-only constraint, as an additional constraint
K=3
init.portfolio <- add.constraint(portfolio = init.portfolio, type = "position_limit",
                                 max_pos = K)
##Must use solver DEoptim (it should also work with GenSA but it doesn't)

##MinVar Portfolio
# Add objective for portfolio to minimize portfolio standard deviation
minSD.portfolio <- add.objective(portfolio=init.portfolio,
                                 type="risk",
                                 name="StdDev")
print(minSD.portfolio)

# Run the optimization for the minimum standard deviation portfolio
#optimize_method: "DEoptim"(differential evolution: good for position limit but not for short),"random",
#   "ROI"(R Optimization Infrastructure):Rglpk,quadprog,
#  "pso"(particle swarm optimization),"GenSA"(generalized simulated annealing, good for short but not for position limit) 

minSD.opt <- optimize.portfolio(R = retP, portfolio = minSD.portfolio,
                                optimize_method = "DEoptim", #,"ROI", , GenSA
                                trace = TRUE)

print(minSD.opt)
##prints weights that give optimal (minimum) std of the portfolio 
##to compute respective return at last date of period
minSD.opt$R["2012-04-30"]%*%minSD.opt$weights

##HW: Plot Efficient Frontier
## Plot the optimal weights and the optimal portfolio in risk-return space
##to get xy-limits compute stdDev and mean for all assets
dev.off()
stDevAll=llply(retP,sd)
meanAll=llply(retP,mean)
d=2
ylb= min(unlist(meanAll))*d; yUb=max(unlist(meanAll))*d
xlb= 0; xUb=max(unlist(stDevAll))
plot(minSD.opt,risk.col="StdDev", chart.assets=TRUE,main="Min SD Optimization",
     ylim=c(ylb,yUb), xlim=c(xlb,xUb))


#Max Return per unit ES
##Create new portfolio object with same initial portfolio and constraints, 
## but different objective: To maximize mean per unit ES (Expected Shortfall)
meanES.portfolio <- add.objective(portfolio=init.portfolio, 
                                  type="return", 
                                  name="mean")
meanES.portfolio <- add.objective(portfolio=meanES.portfolio, 
                                  type="risk", 
                                  name="ES")
print(meanES.portfolio)

# Run the optimization for the maximize mean per unit ES

  meanES.opt <- optimize.portfolio(R = retP, portfolio = meanES.portfolio, 
                                 optimize_method ="DEoptim",  #"GenSA", 
                                 trace = TRUE)

print(meanES.opt)

stDevAll=llply(retP,sd)
meanAll=llply(retP,mean)
d=2
ylb= min(unlist(meanAll))*d; yUb=max(unlist(meanAll))*d
xlb= 0; xUb=max(unlist(stDevAll)) 
plot(meanES.opt, chart.assets=TRUE,main="Mean ES Optimization",
     ylim=c(ylb,yUb), xlim=c(xlb,xUb))


###############################END#############################
