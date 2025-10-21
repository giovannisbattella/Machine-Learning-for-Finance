##################################
#Bootstrap and The stationary bootstrap
##################################
library(boot); 

##Basic (parametric) bootstrap.
# requires the statistic to be written as function of 2 arguments: t(sample,index)
## boot resamples the vector of indices
## Example 1: Bootstrap the mean of iid observations
## define the statistic for the mean:
mean.boot <- function(x,ind){mean(x[ind])}

##the iid data, and for the record compute (true) mean
x = rexp(30,rate=10); mean(x)
##botstrap mean
b=boot(x,mean.boot,999)
mean(b$t)
##original mean, bias:mean(b$t)-mean(x) & std error
b

#########################
###Example 2:  Significance of distance correlation (who's distribution is unknown)
### the  bootstrap test is programmed in library energy as dcor.test
library(energy)
x = rexp(30,rate=10)
y = x^2
dcor(x,y)
##seems highly dependent. How significant this is?
##dcor.test Null: independent, if pvalue < alpha you can reject with that level alpha of confidence
dct <- dcor.test(x,y,R=299)
dct$p.value

##consider other z possibly independent from x
z = rexp(30, rate=3)
dcor(z,x)
dcor.test(z,x,R=299)
##WARNING: consider the random nature of z and x, hence dcor should be run many times

###################################################
##Block Bootstrap (for time series)
##Example from Ch. 8.3 of Davison & Hinkley p 394 
data(sunspot.year)
plot(sunspot.year)
#### To stabilize the variance apply the following transformation to data
sun=2*(sqrt(sunspot.year+1)-1)
ts.plot(sun)
##Want to fit an AR(p). Check for autcorrelations to determine p
acf(sun)
pacf(sun)# ar(9)???
sun.ar=ar(sun)# AR {basic} fits ar with best AIC (like arimaFit but this does not give order)
sun.ar$order  
#Let's see how well is the computed order. 
## Consider model-based simulations from AR(9) model. Bootstrap.

##Function to produce AR models up to order 25, outputing order, mean and the replicate series
sun.fun=function(tsb){
  ar.fit=ar(tsb,order.max=25)
  c(ar.fit$order,mean(tsb),tsb)
}
####### Block resampling with fixed blocks of length 20
n=length(sun);n
sun.1=tsboot(sun,sun.fun,R=999,l=sqrt(n),sim="fixed") #order,media,serie
ts.plot(sun,sun.1$t[2,3:291],lty=c(1,2),
        main="Original & a sample block, l=sqrt(n)") ## the 2nd of simulations

table(sun.1$t[,1]) ### one can see that the AR(p) of order 9 is less frequent
var(sun.1$t[2,3:291]) ; var(sun) ##compare var of one bootstrap with the original series 
##compare the average var of all bootstrap replicates with var of original
mean(apply(sun.1$t[,3:291],1,var)) ; var(sun)
##compare the means
mean(sun.1$t[,2]); mean(sun)

#########Stationary bootstrap: block resampling of random lengths geometrically distributed
sun.2=tsboot(sun,sun.fun,R=999,l=sqrt(n),sim="geom") #order,media,serie
ts.plot(sun,sun.2$t[9,3:291],lty=c(1,3),main="Original & Stationary Bootstrap block") ## one of the simulations
table(sun.2$t[,1]) ### the orders vary less, order 9 is more frequent, but 3 seems to be a winner!... 
##compare the average var of all bootstrap replicates with var of original
mean(apply(sun.2$t[,3:291],1,var)) ; var(sun)
##compare the means
mean(sun.2$t[,2]); mean(sun)

##Check: reducing block length increases error (obviously want to fit a regression with at least 9 terms, using l<10 is not sufficient for the fit)


