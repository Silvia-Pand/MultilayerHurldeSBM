dJHurdleBvPoisSN1_MISS <- function(llav,pv,Yl,Ol,wv,ind00,ind01,ind10,ind11){
  
  #---- preliminaries ----
  la1 = exp(llav[1]); la0 = exp(llav[2])
  Olla1 = Ol*la1; Olla0 = Ol*la0
  p00 = pv[1]; p01 = pv[2]; p10 = pv[3]; p11 = pv[4]
  
  #---- compute derivative ----
  tmp1 = Olla1[ind11]; tmp2 = Olla0[ind11]
  den = 1-2*exp(-(tmp1+tmp2))+exp(-(2*tmp1+tmp2)) 
  dJ = rep(0,2)
  tmp3 = Olla1[ind01] + Olla0[ind01]; tmp4 = Ol[ind01]
  tmp8 = sum(wv[ind01]*(Yl[ind01,2]/tmp3-1-exp(-tmp3)/(1-exp(-tmp3)))*tmp4)
  dJ[1] = tmp8*la1
  dJ[2] = tmp8*la0
  tmp5 = Olla1[ind10]+Olla0[ind10]; tmp6 = Ol[ind10]
  tmp9 = sum(wv[ind10]*(Yl[ind10,1]/tmp5-1-exp(-tmp5)/(1-exp(-tmp5)))*tmp6)
  dJ[1] = dJ[1]+tmp9*la1
  dJ[2] = dJ[2]+tmp9*la0
  tmp10 = Yl[ind11,1]; tmp11 = Yl[ind11,2]
  lpr = dbvpois(tmp10,tmp11,tmp1,tmp1,tmp2,log=TRUE)
  tmp7 = Ol[ind11]*wv[ind11]
  dJ[1] = dJ[1]+la1*sum((exp(dbvpois(tmp10-1,tmp11,tmp1,tmp1,tmp2,log=TRUE)-lpr)-1)*tmp7)
  dJ[1] = dJ[1]+la1*sum((exp(dbvpois(tmp10,tmp11-1,tmp1,tmp1,tmp2,log=TRUE)-lpr)-1)*tmp7)
  dJ[2] = dJ[2]+la0*sum((exp(dbvpois(tmp10-1,tmp11-1,tmp1,tmp1,tmp2,log=TRUE)-lpr)-1)*tmp7)
  tmp12 = la1*sum(((exp(-(tmp1+tmp2))-exp(-(2*tmp1+tmp2)))/den)*tmp7)
  dJ[1] = dJ[1]-2*tmp12
  dJ[2] = dJ[2]-la0*sum(((exp(-(tmp1+tmp2))+exp(-(tmp1+tmp2))-exp(-(2*tmp1+tmp2)))/den)*tmp7)
  
  #---- return result ----
  return(dJ)
  
}