#####################################################################################
#================================== - Illustration 3 - ==============================
#####################################################################################

GomT=function(vdParameters){    # - Model for the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp(a + b * (target_ds$EntAge - mean(target_ds$EntAge)) + d_ben * target_ds$BG + d1 * target_ds$C1 + d2 * target_ds$C2) * (exp(b * target_ds$TObs)-1)/b + target_ds$Status * (a + b * (target_ds$EntAge - mean(target_ds$EntAge) + target_ds$TObs) + d_ben * target_ds$BG + d1 * target_ds$C1 + d2 * target_ds$C2)
  
  return(-(sum(logL)))
}

GomH=function(vdParameters){    # - Model for the held-out dataset - For out of sample
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp(a + b * (heldout_ds$EntAge - mean(target_ds$EntAge)) + d_ben * heldout_ds$BG + d1 * heldout_ds$C1 + d2 * heldout_ds$C2) * (exp(b * heldout_ds$TObs)-1)/b + heldout_ds$Status * (a + b * (heldout_ds$EntAge - mean(target_ds$EntAge) + heldout_ds$TObs) + d_ben * heldout_ds$BG + d1 * heldout_ds$C1 + d2 * heldout_ds$C2)
  
  return(-(sum(logL)))
}
GomH_fold=function(vdParameters){    # - Model for the held-out dataset - For out of sample
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp(a + b * (fold_out$EntAge - mean(target_ds$EntAge)) + d_ben * fold_out$BG + d1 * fold_out$C1 + d2 * fold_out$C2) * (exp(b * fold_out$TObs)-1)/b + fold_out$Status * (a + b * (fold_out$EntAge - mean(target_ds$EntAge) + fold_out$TObs) + d_ben * fold_out$BG + d1 * fold_out$C1 + d2 * fold_out$C2)
  
  return(-(sum(logL)))
}



GomS=function(vdParameters){    # - Model for the source dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp(a + b * (source_ds$EntAge - mean(source_ds$EntAge)) + d_ben * source_ds$BG + d1 * source_ds$C1 + d2 * source_ds$C2) * (exp(b * source_ds$TObs)-1)/b + source_ds$Status * (a + b * (source_ds$EntAge - mean(source_ds$EntAge) + source_ds$TObs) + d_ben * source_ds$BG + d1 * source_ds$C1 + d2 * source_ds$C2)
  
  return(-(sum(logL)))
}

GomM=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (target_ds$EntAge - mean(target_ds$EntAge)) + (d_ben + est_Source$estimate[3]) * target_ds$BG + (d1 + est_Source$estimate[4]) * target_ds$C1 + (d2 + est_Source$estimate[5]) * target_ds$C2) * (exp((b + est_Source$estimate[2]) * target_ds$TObs)-1)/(b + est_Source$estimate[2]) + target_ds$Status * ((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (target_ds$EntAge - mean(target_ds$EntAge) + target_ds$TObs) + (d_ben + est_Source$estimate[3]) * target_ds$BG + (d1 + est_Source$estimate[4]) * target_ds$C1 + (d2 + est_Source$estimate[5]) * target_ds$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d_ben^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}

GomM_bts=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp((a + theta_source_rnd[b,1]) + (b + theta_source_rnd[b,2]) * (target_ds$EntAge - mean(target_ds$EntAge)) + (d_ben + theta_source_rnd[b,3]) * target_ds$BG + (d1 + theta_source_rnd[b,4]) * target_ds$C1 + (d2 + theta_source_rnd[b,5]) * target_ds$C2) * (exp((b + theta_source_rnd[b,2]) * target_ds$TObs)-1)/(b + theta_source_rnd[b,2]) + target_ds$Status * ((a + theta_source_rnd[b,1]) + (b + theta_source_rnd[b,2]) * (target_ds$EntAge - mean(target_ds$EntAge) + target_ds$TObs) + (d_ben + theta_source_rnd[b,3]) * target_ds$BG + (d1 + theta_source_rnd[b,4]) * target_ds$C1 + (d2 + theta_source_rnd[b,5]) * target_ds$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d_ben^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}


GomM_fold=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (fold_4in$EntAge - mean(target_ds$EntAge)) + (d_ben + est_Source$estimate[3]) * fold_4in$BG + (d1 + est_Source$estimate[4]) * fold_4in$C1 + (d2 + est_Source$estimate[5]) * fold_4in$C2) * (exp((b + est_Source$estimate[2]) * fold_4in$TObs)-1)/(b + est_Source$estimate[2]) + fold_4in$Status * ((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (fold_4in$EntAge - mean(target_ds$EntAge) + fold_4in$TObs) + (d_ben + est_Source$estimate[3]) * fold_4in$BG + (d1 + est_Source$estimate[4]) * fold_4in$C1 + (d2 + est_Source$estimate[5]) * fold_4in$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d_ben^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}



Gom_strat=function(vdParameters){    # - Stratified model for the combined dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  as=vdParameters[6]
  bs=vdParameters[7]
  ds_ben=vdParameters[8]
  ds1=vdParameters[9]
  ds2=vdParameters[10]
  
  logL <-  -exp(a + as*dset$strata + (b + bs*dset$strata) * (dset$EntAge - mean(dset$EntAge[dset$strata==1])) + (d_ben + ds_ben * dset$strata) * dset$BG + (d1 + ds1 * dset$strata) * dset$C1 + (d2 + ds2 * dset$strata) * dset$C2) * (exp((b + bs*dset$strata) * dset$TObs)-1)/(b + bs*dset$strata) + dset$Status * (a + as*dset$strata + (b + bs*dset$strata) * (dset$EntAge - mean(dset$EntAge[dset$strata==1]) + dset$TObs) + (d_ben + ds_ben * dset$strata) * dset$BG + (d1 + ds1 * dset$strata) * dset$C1 + (d2 + ds2 * dset$strata) * dset$C2)
  
  return(-(sum(logL)))
}


Gom_sat=function(b){    # - Saturated model for the target dataset
  
  logL <- -target_ds$Status * b/(exp(b * target_ds$TObs) - 1)
  
  return(-(sum(logL)))
}

pvl <- function(parameters){
  iota <- 0.01
  annuity <- rep(0, nrow(heldout_ds))
  age_bar <-  mean(target_ds$EntAge)
  eta <- with(heldout_ds, parameters[1] + parameters[2] * (EntAge - age_bar) + parameters[3] * BG + parameters[4] * C1 + parameters[5] * C2)
  
  for(i in 1:nrow(heldout_ds)){
    integrand <- function(t){
      exp(-iota * t - ((exp(parameters[2] * t) - 1)/parameters[2]) * exp(eta[i])) 
    }
    annuity[i] = heldout_ds$Benefit[i] * integrate(integrand, lower=0, upper=120-heldout_ds$EntAge[i])$value
  }
  return(sum(annuity))  
}




GomDS=function(vdParameters){    # - Model for the source dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d_ben=vdParameters[3]
  d1=vdParameters[4]
  d2=vdParameters[5]
  
  logL <-  -exp(a + b * DS_C$StdAge + d_ben * DS_C$BG + d1 * DS_C$C1 + d2 * DS_C$C2) * (exp(b * DS_C$TOStd)-1)/b + DS_C$Status * (a + b * (DS_C$StdAge + DS_C$TOStd) + d_ben * DS_C$BG + d1 * DS_C$C1 + d2 * DS_C$C2)
  
  return(-(sum(logL)))
}
full_ds_pe <- nlm(GomDS, p=c(-10, 0.1, 0, 0, 0), typsize=c(-10, 0.1, 0, 0, 0), hessian=T, iterlim=1000)$estimate
