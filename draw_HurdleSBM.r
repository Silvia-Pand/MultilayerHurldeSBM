draw_HurdleSBM <- function(piv,Pi,Be,Ga,n,TT,R,P00,P10,P01,P11){
  
  U = matrix(0,n,TT)
  for(i in 1:n){
    U[i,1] = which(rmultinom(1,1,piv)==1)
    for(t in 2:TT){
      U[i,t] = which(rmultinom(1,1,Pi[U[i,t-1],])==1)
    }
  }
  Y = array(0,c(n,n,TT,R))
  
  for(r in 1:R) for(t in 1:TT) for(i in (1:n)) for(j in ((1:n)[-i])){
    Ybiv = rbvpois(1,Be[U[i,t],U[j,t],r],Be[U[j,t],U[i,t],r],Ga[U[i,t],U[j,t],r])
    it = 0
    while(any(Ybiv==0)){
      it = it+1
      Ybiv = rbvpois(1,Be[U[i,t],U[j,t],r],Be[U[j,t],U[i,t],r],Ga[U[i,t],U[j,t],r])
      # print(it)
    }
    Y[i,j,t,r] = Ybiv[1]
    Y[j,i,t,r] = Ybiv[2]
    
    pv = c(P00[U[i,t],U[j,t],r],P01[U[i,t],U[j,t],r],P10[U[i,t],U[j,t],r],P11[U[i,t],U[j,t],r])
    if(any(pv<0)) browser()
    ind = which(rmultinom(1,1,pv)==1)
    
    if(ind==1) Y[i,j,t,r] = Y[j,i,t,r] = 0
    if(ind==2) Y[i,j,t,r] = 0
    if(ind==3) Y[j,i,t,r] = 0
    #print(ind)
  }
  out = list(U=U,Y=Y)
}