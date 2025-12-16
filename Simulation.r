# all countries, aggregated arms, all years

#---- prepare data ----
rm(list=ls())

#---estimate the bivariate model without constraints----
require(extraDistr)
require(mclust)
source("est_HurdleBvPoisSN_Dyn_multi_MISS.R")
source("updHurdleBvPoisSN_MISS.R")
source("JHurdleBvPoisSN1_MISS.R")
source("JHurdleBvPoisSN2_MISS.R")
source("dJHurdleBvPoisSN1_MISS.R")
source("dJHurdleBvPoisSN2_MISS.R")
source("draw_HurdleSBM.R")

n = 100   #number of nodes
TT = 5    #number of time occasions
R = 2     #number of layers
k = 2     #number of blocks

k = 2
piv = c(0.5,0.5) #Initial probabilities
Pi = matrix(c(0.9,0.1,0.2,0.8),k,k,byrow=TRUE) #Transition probabilities
#Parameters of Poisson and Hurdle components
Be = Ga = P00 = P01=P10=P11 =  array(0,c(k,k,R))
Be[, , 1] <- matrix(c(3.0, 1.5,
                      1.2, 2.0), nrow = k, byrow = TRUE)

Ga[, , 1] <- matrix(c(1.5, 0.5,
                      0.5, 1.0), nrow = k, byrow = TRUE)

P00[, , 1]  <- matrix(0.5,k,k)
diag(P00[, , 1]) <- 0.1

P01[,,1] <- matrix(c(0.10,0.20,0.10,0.15), k,k,byrow=TRUE)

P10[, , 1] <- t(P01[,,1])

P11[,,1] <- 1 - (P00[,,1] + P01[,,1] + P10[,,1])

#Layer 2 
Be[, , 2] <- matrix(c(2.0, 0.8,
                      1.4, 1.8), nrow = k, byrow = TRUE)

Ga[, , 2] <- matrix(c(0.8, 0.3,
                      0.3, 0.7), nrow = k, byrow = TRUE)

P00[, , 2] <- matrix(0.6,k,k)
diag(P00[, , 2])<- 0.2

P01[, , 2] <- matrix(c(0.15, 0.25, 
  0.05, 0.10), nrow = k, byrow = TRUE)

P10[, , 2] <- t(P01[,,2])

P11[, , 2] <-  1 - (P00[,,2] + P01[,,2] + P10[,,2])


file.name="scenarioBenchmark.RData"
B=2

#---- estimate models ----
sim = est_sim =  list()
for(b in 1:B){
  cat("sample",b)
  set.seed(b+100)
  sim[[b]]<- draw_HurdleSBM(piv,Pi,Be,Ga,n,TT,R,P00,P10,P01,P11)
  Y = sim[[b]]$Y
  for(t in 1:TT) for(r in 1:R) diag(Y[,,t,r]) = NA
  est_sim[[b]] = list()
  est_sim[[b]]$est = list()
  for(u in 1:(k+1)){
    time=proc.time()
    est_sim[[b]]$est[[u]] <- est_HurdleBvPoisSN_Dyn_multi_MISS(Y,O=array(1,c(n,n,TT,R)),k=u,aggr=TRUE)
    time = proc.time()-time
    est_sim[[b]]$est[[u]]$time = time[3]
    Jv = est_sim[[b]]$est[[u]]$J
    
    est_sim[[b]]$est[[u]]$Jv = Jv
    
    save.image(file.name)
  }
  
}
save.image(file.name)