JHurdleBvPoisSN1_MISS <- function(llav,pv,Yl,Ol,wv,ind00,ind01,ind10,ind11){
  
  #---- preliminaries ----
  la1 = exp(llav[1]); la0 = exp(llav[2])
  Olla1 = Ol*la1; Olla0 = Ol*la0
  p00 = pv[1]; p01 = pv[2]; p10 = pv[3]; p11 = pv[4]
  
  #---- compute J ----
  tmp1 = Olla1[ind11]; tmp2 = Olla0[ind11]
  den = 1-2*exp(-(tmp1+tmp2))+exp(-(2*tmp1+tmp2))
  tmp3 = (Olla1+Olla0)[ind01]; tmp4 = (Olla1+Olla0)[ind10]
  J = sum(wv[ind00])*log(p00) + sum(wv[ind01])*log(p01) + sum(wv[ind10])*log(p10) + sum(wv[ind11])*log(p11) +
    sum(wv[ind01]*(dpois(Yl[ind01,2],tmp3,log=TRUE)-log(1-exp(-tmp3)))) +
    sum(wv[ind10]*(dpois(Yl[ind10,1],tmp4,log=TRUE)-log(1-exp(-tmp4)))) +
    sum(wv[ind11]*(dbvpois(Yl[ind11,1],Yl[ind11,2],tmp1,tmp1,tmp2,log=TRUE)-log(den)))
  
  #---- return result ----
  return(J)
  
}