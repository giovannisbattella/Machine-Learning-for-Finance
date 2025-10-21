##Rlab : Optimization Heuristics 
## Simulated Annealing for estimating GARCH model
##################################
## Set working directory to current script's location.
fileloc <- dirname(rstudioapi::getSourceEditorContext()$path)
setwd(fileloc)
rm(fileloc)
library(fBasics)
library(fGarch)
library(xts)
####1. Simmulated Annealing
### Maximum Likelihood methods for GARCH(1,1), and SANN (Simulated Annealing)
######
##psi = c(a0,a1,b1,mu) #coef to maximize
## r = c(r1,r2,..., rn) ##log return series
## the objective function (Likelihood func.)
fn <- function(psi,r){
  a0 = psi[1]
  a1 = psi[2]
  b1 = psi[3]
  mu = mean(r) ##psi[4] ##omit mu as parameter ?
  n = length(r)
  v = rep(0,n)  
  A = rep(0,n)
  v[1] = r[1]^2
  A[1] = r[1]-mu
  sum = log(v[1]) + A[1]^2/v[1]
  for (i in 2:n){
    A[i] = r[i]-mu
    v[i] = a0 + a1*A[i-1]^2 + b1*v[i-1]
    sum = sum + log(v[i]) + (A[i]^2/v[i])
  }
  return(-sum)
}

##Set up an indicator function for the GARC(1,1) constraints for parameters
I <- function(psi){
  if(psi[1] > 0 && psi[2]>= 0 && psi[3] >= 0 && psi[2]+psi[3] < 1)
  {return(1)}
  else {return(0)}
}

LI <- function(psi,r){
  return(fn(psi,r)*I(psi))
}

##follow optimization method, use with specific r and initial parameters parinit
sp500 = as.xts(read.zoo('../data/SP500_shiller.csv',sep=',',header=T, format='%Y-%m-%d'))
sp500X=sp500['1980/2012'] ##cut to some portion (no NA)
##Option 1. THE PE series
sp500PE = na.omit(sp500X$P.E10)
r = na.omit(diff(log(sp500PE)))

##Option 2. Other series
r = na.omit(diff(log(sp500X$SP500)))


mu = mean(r)
parinit = c(0.1,0.1,0.1) ##,mu)
##For demostration purpose choose small number of iterations
##but theory says that adecuate maxiteration=10000
miteration<- 1000 
system.time(
  opt <- optim(parinit,LI,r=r,method = "SANN", control= list(fnscale=-1,maxit=miteration))
  )
opt$par
opt$value ##returns the value of fn corresponding to par
SAom= opt$par[1]; SAa1=opt$par[2]; SAb1=opt$par[3]
##with 5000 iterations results in (after approx 4 min). 
## Same result with 8000 iter (approx 12 min)
# opt$par --> omega= 0.0009578309, a1= 0.2111997020, b1= 0.1676129456
# opt$value = 2208.307

##Exercise: You should reconstruct the Garch model from the 
##obtained parameters and simulate. Compare with original data. (see below)

##To know the current (or day n) estimated variance, we must know variance on day n-1:
# n = length(r)
# sigma2[n]= opt$par[1] + opt$par[2]*(r[n-1]-mu)^2 + opt$par[3]*sigma2[n-1]
##To annualize this estimated today's volatility
# sigan= sqrt(252)*sqrt(sigma2[n])

##Instead we are contempt with a mean (or long-run average) volatility per day:
Vl = sqrt(opt$par[1]/(1-opt$par[2]-opt$par[3]))
Vl

##Warning: have in mind that another run will give different coef. due to random nature of SANN method
##The important thing is that Vl has value in (.025, 0.03)
##This seem to be better attained with mu= mean(r) (constant) or mu as parameter
##All experiments above are compared to  built-in garch function. 

m2=garchFit(~garch(1,1),data=r,trace=F, cond.dist="norm")
summary(m2)
m2@fit$coef
m2mu= m2@fit$coef[1]; om= m2@fit$coef[2]; alfa1= m2@fit$coef[3]; beta1= m2@fit$coef[4]
##Results om, alfa1, beta1. Compute volatility Vll
Vll = sqrt(om/(1-alfa1-beta1))
Vll; Vl

##Recall that we are only modeling the variance, hence mu remains constant
##The residuals of this garchfit (obtained by max. likelihood)
m2Res=as.xts(m2@residuals,order.by = index(r)) ##fitted residuals

##Simulate garch(1,1) with parameters obtained from SA (SAom, SAa1, SAb1), use 
## mu from m2, and compare residuals.  (use garchSim)
spec = garchSpec(model = list(mu=m2mu, omega = SAom, alpha = SAa1, beta = SAb1))
SAg11 <- garchSim(spec, n = length(r))
SAg11Res = as.xts(as.numeric(SAg11-m2mu),order.by=index(r))
##graphical comparison (not informative)
plot(SAg11Res)
lines(m2Res,col="red")

library(forecast)
checkresiduals(m2@residuals)
checkresiduals(as.numeric(SAg11Res))

error = mean(abs(SAg11Res - m2Res))
error
#####################################################
##Notes: (from Help--> optim) 
##optim: By default performs minimization, but it will maximize 
##if control$fnscale is negative (or input negative of fn)
##The stopping criteria for SANN is max number of iterations 
##(control$maxit) default is 10000. The starting temperature
## is 10 (default), you can set it with control$temp
######################################################
