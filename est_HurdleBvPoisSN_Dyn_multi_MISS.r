est_HurdleBvPoisSN_Dyn_multi_MISS <- function(Y,O,k,reltol=10^-10,rand.start=FALSE,UV0=NULL,Be0=NULL,Ga0=NULL,P00_0=NULL,P01_0=NULL,
                                              P11_0=NULL,maxit=10000,aggr=FALSE){
  
  # Variational inference for the Multilayer Dynamic Hurdle SBM model under MAR assumption
  #
  # INPUT:
  # Y          = array of data of dimension n x n x T x R
  # O          = array of offsets of dimension n x n x T x R
  # k          = number of blocks
  # reltol     = relative tollerance at convergence
  # rand.start = for random starting initialization
  # UV0       = initial classification
  # Be0       = initial values for Be
  # Ga0       = initial values for Ga
  # P00_0     = initial values for P00
  # P01_0     = initial values for P01
  # P11_0      = initial values for P11
  # maxit      = maximum number of steps
  # aggr       = to work with aggregate data
  #
  # OUTPUT:
  # J   = final value of the target function
  # piv = estimate of initial probability vector
  # Pi  = estimate of the transition matrix
  # Be  = estimate of the beta parameters
  # Ga  = estimate of the gamma parameters
  # P00 = estimate of the matrix of probabilities of the 0,0 components
  # P10 = estimate of the matrix of probabilities of the TruncPoisson,0 components
  # P01 = estimate of the matrix of probabilities of the 0,TruncPoisson components
  # P11 = estimate of the matrix of probabilities of the TruncBvPoisson components
  # Tau = estimate of the array of posterior probabilities
  # CL  = matrix of the final clustering
  # EBe = estimate of the expected values
  # Rho = estimate of the correlation coefficients
  # ICL = value of ICL for model selection
  
  #---- preliminaries ----
  sY = dim(Y)
  n = sY[1]
  TT = sY[3]
  if(length(sY)==3){
    R = 1
    Y = array(Y,c(sY,1))
    if(length(dim(O))==3) O = array(O,c(sY,1))
  } 
  else R = sY[4]
  Yl = array(0,c(n*(n-1)/2*TT,2,R))
  Ol = matrix(0,n*(n-1)/2*TT,R)
  for(r in 1:R){
    h = 0
    for(t in 1:TT) for(i in 1:(n-1)) for(j in (i+1):n){
      h = h+1
      Yl[h,1,r] = Y[i,j,t,r]; Yl[h,2,r] = Y[j,i,t,r]
      Ol[h,r] = O[i,j,t,r]
    }   
  }
  
  #---- aggregate data ----
  YOlnu = vector("list",R) 
  if(aggr){
    for(r in 1:R){
      Tmp = cbind(Yl[,,r],Ol[,r])
      Tmpu = unique(Tmp)
      YOlnu[[r]]$Ylu = Tmpu[,1:2]; YOlnu[[r]]$Olu = Tmpu[,3]
      YOlnu[[r]]$nu = nrow(Tmpu)
      cat("Layer: ",r,", Number of distinct response configurations: ",YOlnu[[r]]$nu,sep="","\n")
      YOlnu[[r]]$indu = vector("list",YOlnu[[r]]$nu)
      tmp = rep(1,nrow(Tmp))
      for(j in 1:YOlnu[[r]]$nu) YOlnu[[r]]$indu[[j]] = which(apply(Tmp==tmp%o%Tmpu[j,],1,all))
    }
  }else{
    for(r in 1:R){
      YOlnu[[r]]$Ylu = Yl[,,r]
      YOlnu[[r]]$Olu = Ol[,r]
    }
  }
  
  #---- starting values ----
  if(k>1 & !rand.start & is.null(UV0)){
    YY = cbind(rowMeans(Y[,,1,1]/O[,,1,1],na.rm=TRUE),colMeans(Y[,,1,1]/O[,,1,1],na.rm=TRUE))
    if(R>1) for(r in 2:R) YY = cbind(YY,rowMeans(Y[,,1,r]/O[,,1,r],na.rm=TRUE),colMeans(Y[,,1,r]/O[,,1,r],na.rm=TRUE))
    if(TT>1) for(t in 2:TT){
      tmp = cbind(rowMeans(Y[,,t,1]/O[,,t,1],na.rm=TRUE),colMeans(Y[,,t,1]/O[,,t,1],na.rm=TRUE))
      if(R>1) for(r in 2:R) tmp = cbind(tmp,rowMeans(Y[,,t,r]/O[,,t,r],na.rm=TRUE),colMeans(Y[,,t,r]/O[,,t,r],na.rm=TRUE))
      YY = rbind(YY,tmp)
    }
    YY1 = YY; YY1[is.nan(YY1)] = 0
    cl = kmeans(YY1, k, nstart=100*k)$cl
    print(table(cl))
    CL = matrix(cl,n,TT)
    #CL = Mclust(YY,G=k)$z
    # out = kmeansSBMlong(Y/O,k=k)
    # CL = out$CL
  }
  
  if(k==1){
    Tau = array(1,c(n,1,TT))
    piv = 1
    Pi = 1
  }else{
    if(rand.start){
      Tau = array(0, c(n,k,TT))
      for(t in 1:TT){
        for(i in 1:n){
          tmp = rgamma(k,1,1)
          Tau[i,,t] = tmp/sum(tmp)
        }
      } 
    }else{
      if(is.null(UV0)) UV0 = CL
      Tau = array(0, c(n,k,TT))
      for(t in 1:TT) for(i in 1:n) Tau[i,UV0[i,t],t]  = 1 
    }
    piv = colSums(Tau[,,1])/n
    piv = pmax(piv,10^-300)
    Pi = matrix(0,k,k)
    for(u in 1:k){
      for(v in 1:k) for(t in 2:TT) Pi[u,v] = Pi[u,v]+sum(Tau[,u,t-1]*Tau[,v,t])
      Pi[u,] = Pi[u,]/sum(Pi[u,])
    }
    Pi = pmax(Pi,10^-300)
  }
  
  Be = Ga = P00 = P01 = P10 = P11 = array(0,c(k,k,R))
  for(r in 1:R){
    cat("variable",r,"\n")
    if(is.null(Be0)) Be[,,r] = pmax(matrix(mean(Y[,,,r]/O[,,,r],na.rm=TRUE),k,k),10^-6)
    else Be[,,r] = Be0[,,r]
    if(is.null(Ga0)) Ga[,,r] = matrix(10^-6,k,k)
    else Ga[,,r] = Ga0[,,r]
    if(is.null(P00_0)){
      P00[,,r] = P01[,,r] = P10[,,r] = P11[,,r] = matrix(0.25,k,k)
    } 
    else{
      P00[,,r] = P00_0[,,r]
      P01[,,r] = P01_0[,,r]
      P10[,,r] = t(P01_0[,,r])
      P11[,,r] = P11_0[,,r]
    }
    Ber = matrix(Be[,,r],k,k); Gar = matrix(Ga[,,r],k,k)
    P00r = matrix(P00[,,r],k,k); P01r = matrix(P01[,,r],k,k)
    P10r = matrix(P10[,,r],k,k); P11r = matrix(P11[,,r],k,k)
    print(Gar)
    print(piv)
    out = updHurdleBvPoisSN_MISS(YOlnu[[r]]$Yl,YOlnu[[r]]$Ol,Tau,Ber,Gar,P00r,
                                 P01r,P01r,P11r,k,n,TT,reltol,indu=YOlnu[[r]]$indu,aggr=aggr)
    Be[,,r] = out$Be; Ga[,,r] = out$Ga
    P00[,,r] = out$P00; P01[,,r] = out$P01; P10[,,r] = out$P10; P11[,,r] = out$P11
  }
  cat("\n")
  
  #---- compute function J ----
  J = 0
  for(u in 1:k) for(v in 1:k){
    tmp = rep(1,n*(n-1)/2*TT)
    if(k>1){
      ind = 0
      for(t in 1:TT) for(i in 1:(n-1)){
        ind = max(ind)+(1:(n-i))
        tmp[ind] = Tau[i,u,t]*Tau[(i+1):n,v,t]
      }
    }
    for(r in 1:R){
      Olla1 = Ol[,r]*Be[u,v,r]; Olla2 = Ol[,r]*Be[v,u,r]; Olla0 = Ol[,r]*Ga[u,v,r]
      ind00 = which(Yl[,1,r]==0 & Yl[,2,r]==0)
      ind01 = which(Yl[,1,r]==0 & Yl[,2,r]>0)
      ind10 = which(Yl[,1,r]>0 & Yl[,2,r]==0)
      ind11 = which(Yl[,1,r]>0 & Yl[,2,r]>0)
      den = 1-exp(-(Olla2[ind11]+Olla0[ind11]))-exp(-(Olla1[ind11]+Olla0[ind11]))+exp(-(Olla1[ind11]+Olla2[ind11]+Olla0[ind11]))
      lpm = rep(0,nrow(Yl))
      lpm[ind00] = log(P00[u,v,r]) 
      lpm[ind01] = log(P01[u,v,r])
      lpm[ind10] = log(P10[u,v,r])
      lpm[ind11] = log(P11[u,v,r])
      lpm[ind01] = lpm[ind01] + dpois(Yl[ind01,2,r],(Olla2+Olla0)[ind01],log=TRUE)-log(1-exp(-(Olla2+Olla0)[ind01]))
      lpm[ind10] = lpm[ind10] + dpois(Yl[ind10,1,r],(Olla1+Olla0)[ind10],log=TRUE)-log(1-exp(-(Olla1+Olla0)[ind10]))
      lpm[ind11] = lpm[ind11] + dbvpois(Yl[ind11,1,r],Yl[ind11,2,r],Olla1[ind11],Olla2[ind11],Olla0[ind11],log=TRUE)-log(den)
      J = J+sum(tmp*lpm)
      if(is.nan(J)) browser()
    }
  }
  if(k>1){
    J = J+sum(colSums(Tau[,,1])*log(piv))
    for(i in 1:n) for(t in 1:TT) J = J-sum(Tau[i,,t]*log(pmax(Tau[i,,t],10^-300)))
    for(i in 1:n) for(t in 2:TT) J = J+c(Tau[i,,t-1]%*%log(Pi)%*%Tau[i,,t])
    if(is.nan(J)) browser()
  }
  
  #---- iterate until convergence ----
  cat("------------|-------------|-------------|-------------|-------------|\n")
  cat("      k     | rand.start  |     step    |     J       |    J-Jo     |\n")
  cat("------------|-------------|-------------|-------------|-------------|\n")
  cat(sprintf("%11g", c(k, rand.start, 0, J)), "\n", sep = " | ")
  Jo = J; it = 0
  while((abs(J-Jo)/abs(Jo)>reltol | it==0) & it<maxit){
    Jo = J; it = it+1
    # t0 = proc.time()
    #E-step
    if(k>1){
      for(i in 1:n){
        for(t in 1:TT){
          if(t==1){
            ltau = log(piv)
            for(v in 1:k) ltau = ltau+log(Pi[,v])*Tau[i,v,2]
          }else if(t==TT){
            ltau = rep(0,k)
            for(v in 1:k) ltau = ltau+log(Pi[v,])*Tau[i,v,TT-1]
          }else{
            ltau = rep(0,k)
            for(v in 1:k) ltau = ltau+log(Pi[v,])*Tau[i,v,t-1]+log(Pi[,v])*Tau[i,v,t+1]
          }
          tmp = rep(0,k)
          for(u in 1:k){
            tmp1 = 0
            for(v in 1:k){
              for(r in 1:R){
                Yi = cbind(Y[i,-i,t,r],Y[-i,i,t,r])
                oi = O[i,-i,t,r]
                Olla1 = oi*Be[u,v,r]; Olla2 = oi*Be[v,u,r]; Olla0 = oi*Ga[u,v,r]
                p00 = P00[u,v,r]; p01 = P01[u,v,r]; p10 = P10[u,v,r]; p11 = P11[u,v,r]
                ind00 = which(Yi[,1]==0 & Yi[,2]==0)
                ind01 = which(Yi[,1]==0 & Yi[,2]>0)
                ind10 = which(Yi[,1]>0 & Yi[,2]==0)
                ind11 = which(Yi[,1]>0 & Yi[,2]>0)
                den = 1-exp(-(Olla2[ind11]+Olla0[ind11]))-exp(-(Olla1[ind11]+Olla0[ind11]))+
                  exp(-(Olla1[ind11]+Olla2[ind11]+Olla0[ind11]))
                lpmi = rep(0,n-1)
                lpmi[ind00] = log(p00)
                lpmi[ind01] = log(p01)
                lpmi[ind10] = log(p10)
                lpmi[ind11] = log(p11)
                lpmi[ind01] = lpmi[ind01]+dpois(Yi[ind01,2],(Olla2+Olla0)[ind01],log=TRUE)-log(1-exp(-(Olla2+Olla0)[ind01]))
                lpmi[ind10] = lpmi[ind10]+dpois(Yi[ind10,1],(Olla1+Olla0)[ind10],log=TRUE)-log(1-exp(-(Olla1+Olla0)[ind10]))
                lpmi[ind11] = lpmi[ind11]+dbvpois(Yi[ind11,1],Yi[ind11,2],Olla1[ind11],Olla2[ind11],Olla0[ind11],log=TRUE)-log(den)
                tmp1 = tmp1+sum(Tau[-i,v,t]*lpmi)
              }
              tmp[u] = ltau[u]+tmp1
            }
            #tmp = ltau
          }
          tmp = tmp-max(tmp)
          Tau[i,,t] = exp(tmp)/sum(exp(tmp))
        }
      }
    }
    Tau = pmax(Tau,10^-300)
    if(any(is.nan(Tau))) browser()
    # print(proc.time()-t0)
    
    #M-step
    if(k>1){
      piv = colSums(Tau[,,1])/n
      piv = pmax(piv,10^-300)
      Pi = matrix(0,k,k)
      for(u in 1:k) for(v in 1:k) Pi[u,v] = Pi[u,v]+sum(Tau[,u,1:(TT-1)]*Tau[,v,2:TT])
      Pi = Pi/rowSums(Pi)
      Pi = pmax(Pi,10^-300)
    }
    
    for(r in 1:R){
      Ber = matrix(Be[,,r],k,k); Gar = matrix(Ga[,,r],k,k)
      P00r = matrix(P00[,,r],k,k); P01r = matrix(P01[,,r],k,k)
      P10r = matrix(P10[,,r],k,k); P11r = matrix(P11[,,r],k,k)
      # out = updHurdleBvPoisSN_MISS(Yl[,,r],Ol[,r],Tau,Ber,Gar,P00r,P01r,P10r,P11r,k,n,TT,reltol)#,method="BFGS",disp=TRUE)
      out = updHurdleBvPoisSN_MISS(YOlnu[[r]]$Yl,YOlnu[[r]]$Ol,Tau,Ber,Gar,P00r,
                                   P01r,P01r,P11r,k,n,TT,reltol,indu=YOlnu[[r]]$indu,aggr=aggr)
      
      Be[,,r] = out$Be; Ga[,,r] = out$Ga
      P00[,,r] = out$P00; P01[,,r] = out$P01; P10[,,r] = out$P10; P11[,,r] = out$P11
    }
    # print(proc.time()-t0)
    
    # compute function J
    J = 0
    for(u in 1:k) for(v in 1:k){
      tmp = rep(1,n*(n-1)/2*TT)
      if(k>1){
        ind = 0
        for(t in 1:TT) for(i in 1:(n-1)){
          ind = max(ind)+(1:(n-i))
          tmp[ind] = Tau[i,u,t]*Tau[(i+1):n,v,t]
        }
      }
      for(r in 1:R){
        Olla1 = Ol[,r]*Be[u,v,r]; Olla2 = Ol[,r]*Be[v,u,r]; Olla0 = Ol[,r]*Ga[u,v,r]
        ind00 = which(Yl[,1,r]==0 & Yl[,2,r]==0)
        ind01 = which(Yl[,1,r]==0 & Yl[,2,r]>0)
        ind10 = which(Yl[,1,r]>0 & Yl[,2,r]==0)
        ind11 = which(Yl[,1,r]>0 & Yl[,2,r]>0)
        den = 1-exp(-(Olla2[ind11]+Olla0[ind11]))-exp(-(Olla1[ind11]+Olla0[ind11]))+
          exp(-(Olla1[ind11]+Olla2[ind11]+Olla0[ind11]))
        lpm = rep(0,nrow(Yl))
        lpm[ind00] = log(P00[u,v,r])
        lpm[ind01] = log(P01[u,v,r])
        lpm[ind10] = log(P10[u,v,r])
        lpm[ind11] = log(P11[u,v,r])
        lpm[ind01] = lpm[ind01] + dpois(Yl[ind01,2,r],(Olla2+Olla0)[ind01],log=TRUE)-log(1-exp(-(Olla2+Olla0)[ind01]))
        lpm[ind10] = lpm[ind10] + dpois(Yl[ind10,1,r],(Olla1+Olla0)[ind10],log=TRUE)-log(1-exp(-(Olla1+Olla0)[ind10]))
        lpm[ind11] = lpm[ind11] + dbvpois(Yl[ind11,1,r],Yl[ind11,2,r],Olla1[ind11],Olla2[ind11],Olla0[ind11],log=TRUE)-log(den)
        J = J+sum(tmp*lpm)
        if(is.nan(J)) browser()
      }
    }
    if(k>1){
      J = J+sum(colSums(Tau[,,1])*log(piv))
      for(i in 1:n) for(t in 1:TT) J = J-sum(Tau[i,,t]*log(pmax(Tau[i,,t],10^-300)))
      for(i in 1:n) for(t in 2:TT) J = J+c(Tau[i,,t-1]%*%log(Pi)%*%Tau[i,,t])
      if(is.nan(J)) browser()
    }
    cat(sprintf("%11g", c(k, rand.start, it, J, J-Jo)), "\n", sep = " | ")
    # print(proc.time()-t0)
    
  }
  cat("------------|-------------|-------------|-------------|-------------|\n")
  
  #---- output ----
  EBe = Be+Ga
  Rho = array(0,c(k,k,R))
  if(k==1) CL = matrix(1,n,TT) else CL = apply(Tau, c(1,3), which.max)
  for(r in 1:R) for(u in 1:k) for(v in 1:k) Rho[u,v,r] = Ga[u,v,r]/sqrt(EBe[u,v,r]*EBe[v,u,r])
  lkc = 0
  for(r in 1:R) for(u in 1:k) for(v in 1:k){
    tmp = rep(1,n*(n-1)/2*TT)
    if(k>1){
      ind = 0
      for(t in 1:TT) for(i in 1:(n-1)){
        ind = max(ind)+(1:(n-i))
        tmp[ind] = 1*(CL[i,t]==u)*(CL[(i+1):n,t]==v)
      }
    }
    Olla1 = Ol[,r]*Be[u,v,r]; Olla2 = Ol[,r]*Be[v,u,r]; Olla0 = Ol[,r]*Ga[u,v,r]
    ind00 = which(Yl[,1,r]==0 & Yl[,2,r]==0)
    ind01 = which(Yl[,1,r]==0 & Yl[,2,r]>0)
    ind10 = which(Yl[,1,r]>0 & Yl[,2,r]==0)
    ind11 = which(Yl[,1,r]>0 & Yl[,2,r]>0)
    den = 1-exp(-(Olla2[ind11]+Olla0[ind11]))-exp(-(Olla1[ind11]+Olla0[ind11]))+
      exp(-(Olla1[ind11]+Olla2[ind11]+Olla0[ind11]))
    lpm = rep(0,nrow(Yl))
    lpm[ind00] = log(P00[u,v,r])
    lpm[ind01] = log(P01[u,v,r])
    lpm[ind10] = log(P10[u,v,r])
    lpm[ind11] = log(P11[u,v,r])
    lpm[ind01] = lpm[ind01] + dpois(Yl[ind01,2,r],(Olla2+Olla0)[ind01],log=TRUE)-log(1-exp(-(Olla2+Olla0)[ind01]))
    lpm[ind10] = lpm[ind10] + dpois(Yl[ind10,1,r],(Olla1+Olla0)[ind10],log=TRUE)-log(1-exp(-(Olla1+Olla0)[ind10]))
    lpm[ind11] = lpm[ind11] + dbvpois(Yl[ind11,1,r],Yl[ind11,2,r],Olla1[ind11],Olla2[ind11],Olla0[ind11],log=TRUE)-log(den)
    lkc = lkc+sum(tmp*lpm)
  }
  if(k>1) {
    lkc = lkc+sum(table(factor(CL[,1],levels=1:k))*log(piv))
    for(i in 1:n) for(t in 2:TT) for(u in 1:k) for(v in 1:k) lkc = lkc+1*(CL[i,t-1]==u)*(CL[i,t]==v)*log(Pi[u,v])
  }
  ICL = lkc-(R*2*(k^2+k*(k+1)/2))*log(sum(!is.na(Y)))/2-(k-1)/2*log(n)-(k*(k-1))/2*log(n*(TT-1))

  #---- output ----
  out = list(J=J,piv=piv,Pi=Pi,Be=Be,Ga=Ga,P00=P00,P01=P01,P10=P10,P11=P11,
             Tau=Tau,CL=CL,EBe=EBe,Rho=Rho,ICL=ICL)
  
}