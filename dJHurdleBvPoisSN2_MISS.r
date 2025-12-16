dJHurdleBvPoisSN2_MISS <- function(llav,pv,Yl,Ol,wv1,wv2,ind00,ind01,ind10,ind11){
  
  #---- preliminaries ----
  la1 = exp(llav[1]); la2 = exp(llav[2]); la0 = exp(llav[3])
  Olla1 = Ol*la1; Olla2 = Ol*la2; Olla0 = Ol*la0
  p00 = pv[1]; p01 = pv[2]; p10 = pv[3]; p11 = pv[4]
  
  #---- compute derivative ----
  tmp1 = Olla2[ind11]; tmp2 = Olla0[ind11]; tmp3 = Olla1[ind11]
  tmp10 = tmp3+tmp1+tmp2; tmp21 = tmp1+tmp2; tmp22 = tmp3+tmp2
  den = 1-exp(-tmp21)-exp(-tmp22)+exp(-tmp10)
  dJ = rep(0,3)
  tmp4 = Olla1[ind10]+Olla0[ind10]; tmp5 = Ol[ind10]
  tmp11 = Yl[ind10,1]; tmp12 = wv1[ind10]
  tmp20 = sum(tmp12*(tmp11/tmp4-1-exp(-tmp4)/(1-exp(-tmp4)))*tmp5)
  dJ[1] = tmp20*la1
  tmp6 = Olla2[ind01]+Olla0[ind01]; tmp7 = Ol[ind01]
  tmp13 = sum(wv1[ind01]*(Yl[ind01,2]/tmp6-1-exp(-tmp6)/(1-exp(-tmp6)))*tmp7)
  dJ[2] = tmp13*la2
  dJ[3] = tmp13*la0+tmp20*la0
  tmp8 = Olla1[ind01]+Olla0[ind01]
  tmp14 = sum(wv2[ind01]*(Yl[ind01,2]/tmp8-1-exp(-tmp8)/(1-exp(-tmp8)))*tmp7)
  dJ[1] = dJ[1]+tmp14*la1
  tmp9 = Olla2[ind10]+Olla0[ind10]
  tmp15 = sum(wv2[ind10]*(tmp11/tmp9-1-exp(-tmp9)/(1-exp(-tmp9)))*tmp5)
  dJ[2] = dJ[2]+tmp15*la2
  dJ[3] = dJ[3]+tmp14*la0+tmp15*la0
  tmp16 = Yl[ind11,1]; tmp17 = Yl[ind11,2]
  lpr1 = dbvpois(tmp16,tmp17,tmp3,tmp1,tmp2,log=TRUE)
  lpr2 = dbvpois(tmp16,tmp17,tmp1,tmp3,tmp2,log=TRUE)
  tmp18 = Ol[ind11]*wv1[ind11]
  dJ[1] = dJ[1]+la1*sum(tmp18*(exp(dbvpois(tmp16-1,tmp17,tmp3,tmp1,tmp2,log=TRUE)-lpr1)-1))
  dJ[2] = dJ[2]+la2*sum(tmp18*(exp(dbvpois(tmp16,tmp17-1,tmp3,tmp1,tmp2,log=TRUE)-lpr1)-1))
  dJ[3] = dJ[3]+la0*sum(tmp18*(exp(dbvpois(tmp16-1,tmp17-1,tmp3,tmp1,tmp2,log=TRUE)-lpr1)-1))
  tmp19 = Ol[ind11]*wv2[ind11]
  dJ[1] = dJ[1]+la1*sum(tmp19*(exp(dbvpois(tmp16,tmp17-1,tmp1,tmp3,tmp2,log=TRUE)-lpr2)-1))
  dJ[1] = dJ[1]+la2*sum(tmp19*(exp(dbvpois(tmp16-1,tmp17,tmp1,tmp3,tmp2,log=TRUE)-lpr2)-1))
  dJ[3] = dJ[3]+la0*sum(tmp19*(exp(dbvpois(tmp16-1,tmp17-1,tmp1,tmp3,tmp2,log=TRUE)-lpr2)-1))
  dJ[1] = dJ[1]-la1*sum(tmp18*((exp(-tmp22)-exp(-tmp10))/den))
  dJ[2] = dJ[2]-la2*sum(tmp18*((exp(-tmp21)-exp(-tmp10))/den))
  dJ[3] = dJ[3]-la0*sum(tmp18*((exp(-tmp21)+exp(-tmp22)-exp(-tmp10))/den))
  dJ[1] = dJ[1]-la1*sum(tmp19*((exp(-tmp21)-exp(-tmp10))/den))
  dJ[2] = dJ[2]-la2*sum(tmp19*((exp(-tmp22)-exp(-tmp10))/den))
  dJ[3] = dJ[3]-la0*sum(tmp19*((exp(-tmp22)+exp(-tmp21)-exp(-tmp10))/den))
  
  #---- return result ---
  return(dJ)
  
}