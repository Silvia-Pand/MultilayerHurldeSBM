JHurdleBvPoisSN2_MISS <- function(llav,pv,Yl,Ol,wv1,wv2,ind00,ind01,ind10,ind11){
  
  #---- preliminaries ----
  la1 = exp(llav[1]); la2 = exp(llav[2]); la0 = exp(llav[3])
  Olla1 = Ol*la1; Olla2 = Ol*la2; Olla0 = Ol*la0
  p00 = pv[1]; p01 = pv[2]; p10 = pv[3]; p11 = pv[4]
  
  #---- compute J ----
  tmp1 = Olla2[ind11]; tmp2 = Olla0[ind11]; tmp3 = Olla1[ind11]
  den = 1-exp(-(tmp1+tmp2))-exp(-(tmp3+tmp2))+exp(-(tmp3+tmp1+tmp2))
  tmp4 = (Olla2+Olla0)[ind01]; tmp5 = (Olla1+Olla0)[ind10]
  tmp8 = Yl[ind01,2]; tmp9 = Yl[ind10,1]; tmp10 = Yl[ind11,1]; tmp11 = Yl[ind11,2]
  J = sum(wv1[ind00])*log(p00) + sum(wv1[ind01])*log(p01) + sum(wv1[ind10])*log(p10) + sum(wv1[ind11])*log(p11) +
    sum(wv1[ind01]*(dpois(tmp8,tmp4,log=TRUE)-log(1-exp(-tmp4)))) +
    sum(wv1[ind10]*(dpois(tmp9,tmp5,log=TRUE)-log(1-exp(-tmp5)))) +
    sum(wv1[ind11]*(dbvpois(tmp10,tmp11,tmp3,tmp1,tmp2,log=TRUE)-log(den)))
  tmp6 = (Olla1+Olla0)[ind01]; tmp7 = (Olla2+Olla0)[ind10]
  J = J+sum(wv2[ind00])*log(p00) + sum(wv2[ind01])*log(p10) + sum(wv2[ind10])*log(p10) + sum(wv2[ind11])*log(p11) +
    sum(wv2[ind01]*(dpois(tmp8,tmp6,log=TRUE)-log(1-exp(-tmp6)))) +
    sum(wv2[ind10]*(dpois(tmp9,tmp7,log=TRUE)-log(1-exp(-tmp7)))) +
    sum(wv2[ind11]*(dbvpois(tmp10,tmp11,tmp1,tmp3,tmp2,log=TRUE)-log(den)))
  
  #---- return retult ----
  return(J)
  
}