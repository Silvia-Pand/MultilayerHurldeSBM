updHurdleBvPoisSN_MISS <- function(Yl,Ol,Tau,Be,Ga,P00,P01,P10,P11,k,n,TT,reltol=10^-10,disp=FALSE,
                                   method="Nelder-Mead",maxit=1,indu=NULL,aggr=FALSE){
  
  # update parameters of the Hurdle Bivariate Poisson distribution
  
  #---- preliminaries ----
  ind00 = which(Yl[,1]==0 & Yl[,2]==0)
  ind01 = which(Yl[,1]==0 & Yl[,2]>0)
  ind10 = which(Yl[,1]>0 & Yl[,2]==0)
  ind11 = which(Yl[,1]>0 & Yl[,2]>0)
  
  #---- iterate among blocks ----
  for(u in 1:k) for(v in u:k){
    if(disp) cat(c(u,v),method)
    if(u==v){
      ind = 0
      wv = rep(1,n*(n-1)/2*TT)
      for(t in 1:TT) for(i in 1:(n-1)){
        ind = max(ind)+(1:(n-i))
        wv[ind] = Tau[i,u,t]*Tau[(i+1):n,v,t]
      }
      if(aggr){
        nu = length(indu)
        wvu = rep(0,nu)
        for(j in 1:nu) wvu[j] = sum(wv[indu[[j]]])
      }else{
        wvu = wv
      }
      pv = c(sum(wvu[ind00]),sum(wvu[ind01]),sum(wvu[ind10]),sum(wvu[ind11]))
      pv = pmax(pv,10^-10)
      pv = pv/sum(pv)
      pv = pmax(pv,10^-10)
      pv = pv/sum(pv)
      P00[u,v] = pv[1]
      P01[u,v] = P10[u,v] = (pv[2]+pv[3])/2
      P11[u,v] = pv[4]
      
      # #      check der
      #      
      #       th = c(log(Be[u,v]),log(Ga[u,v]))
      #       J = JHurdleBvPoisSN1(th,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv)
      #       dJ = dJHurdleBvPoisSN1(th,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv)
      #       print(J)
      #       dJn = rep(0,2)
      #       for(j in 1:2){
      #         th1 = th; th1[j] = th[j]+10^-6
      #         dJn[j] = 10^6*(JHurdleBvPoisSN1(th1,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv)-J)
      #       }
      #       print(cbind(dJ,dJn,dJ-dJn))
      #       browser()
      # # end check der
      
      #   if(method=="Nelder-Mead")
      out = optim(par=c(log(Be[u,v]),log(Ga[u,v])),method="Nelder-Mead",
                  JHurdleBvPoisSN1_MISS,control=list(fnscale=-1,trace=0,reltol=reltol),
                  pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv=wvu,
                  ind00=ind00,ind01=ind01,ind10=ind10,ind11=ind11)
      out = optim(par=out$par,method="BFGS",
                  JHurdleBvPoisSN1_MISS,gr=dJHurdleBvPoisSN1_MISS,control=list(fnscale=-1,trace=0,reltol=reltol),
                  pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv=wvu,
                  ind00=ind00,ind01=ind01,ind10=ind10,ind11=ind11)
      
      # if(method=="BFGS") out = optim(par=c(log(Be[u,v]),log(Ga[u,v])),method="BFGS",
      #                                 JHurdleBvPoisSN1,gr=dJHurdleBvPoisSN1,control=list(fnscale=-1,trace=0,reltol=reltol),
      #                                pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv=wv)
      Be[u,v] = exp(out$par[1]); Ga[u,v] = exp(out$par[2])
    }else{
      ind = 0
      wv1 = wv2 = rep(0,n*(n-1)/2*TT)
      for(t in 1:TT) for(i in 1:(n-1)){
        ind = max(ind)+(1:(n-i))
        wv1[ind] = Tau[i,u,t]*Tau[(i+1):n,v,t]
        wv2[ind] = Tau[i,v,t]*Tau[(i+1):n,u,t]
      }
      if(aggr){
        nu = length(indu)
        wv1u = wv2u = rep(0,nu)
        for(j in 1:nu){
          wv1u[j] = sum(wv1[indu[[j]]])
          wv2u[j] = sum(wv2[indu[[j]]])
        }
      }else{
        wv1u = wv1
        wv2u = wv2
      }
      
      # ind00 = which(Yl[,1]==0 & Yl[,2]==0)
      # ind01 = which(Yl[,1]==0 & Yl[,2]>0)
      # ind10 = which(Yl[,1]>0 & Yl[,2]==0)
      # ind11 = which(Yl[,1]>0 & Yl[,2]>0)
      pv = c(sum(wv1u[ind00]),sum(wv1u[ind01]),
             sum(wv1u[ind10]),sum(wv1u[ind11]))+
        c(sum(wv2u[ind00]),sum(wv2u[ind10]),
          sum(wv2u[ind01]),sum(wv2u[ind11]))
      pv = pmax(pv,10^-10)
      pv = pv/sum(pv)
      pv = pmax(pv,10^-10)
      pv = pv/sum(pv)
      P00[u,v] = P00[v,u] = pv[1]
      P01[u,v] = P10[v,u] = pv[2]
      P10[u,v] = P01[v,u] = pv[3]
      P11[u,v] = P11[v,u] = pv[4]
      #      check der
      # th = c(log(Be[u,v]),log(Be[v,u]),log(Ga[u,v]))
      # J = JHurdleBvPoisSN2(th,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv1,wv2)
      # dJ = dJHurdleBvPoisSN2(th,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv1,wv2)
      # print(J)
      # dJn = rep(0,3)
      # for(j in 1:3){
      #   th1 = th; th1[j] = th[j]+10^-6
      #   dJn[j] = 10^6*(JHurdleBvPoisSN2(th1,c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl,Ol,wv1,wv2)-J)
      # }
      # print(cbind(dJ,dJn,dJ-dJn))
      # browser()
      # end check der
      
      #  if(method=="Nelder-Mead")
      out = optim(par=c(log(Be[u,v]),log(Be[v,u]),log(Ga[u,v])),method="Nelder-Mead",
                  JHurdleBvPoisSN2_MISS,control=list(fnscale=-1,trace=0,reltol=reltol),
                  pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv1=wv1u,wv2=wv2u,
                  ind00=ind00,ind01=ind01,ind10=ind10,ind11=ind11)
      out = optim(par=out$par,method="BFGS",
                  JHurdleBvPoisSN2_MISS,gr=dJHurdleBvPoisSN2_MISS,control=list(fnscale=-1,trace=0,reltol=reltol),
                  pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv1=wv1u,wv2=wv2u,
                  ind00=ind00,ind01=ind01,ind10=ind10,ind11=ind11)
      # if(method=="BFGS") out = optim(par=c(log(Be[u,v]),log(Be[v,u]),log(Ga[u,v])),method="BFGS",
      #                                     JHurdleBvPoisSN2,gr=dJHurdleBvPoisSN2,control=list(fnscale=-1,trace=0,reltol=reltol),
      #                                     pv=c(P00[u,v],P01[u,v],P10[u,v],P11[u,v]),Yl=Yl,Ol=Ol,wv1=wv1,wv2=wv2)
      Be[u,v] = exp(out$par[1]); Be[v,u] = exp(out$par[2]); Ga[u,v] = Ga[v,u] = exp(out$par[3])
    }
  }
  
  #---- output ----
  out = list(Be=Be,Ga=Ga,P00=P00,P01=P01,P10=P10,P11=P11)
  
}