library(mvtnorm)

n_sim <- 100

# - Experiment storage
par_est_M <- matrix(NA, n_sim, 5) # - parameter estimates + regularization parameter
par_est_Tonly <- matrix(NA, n_sim, 4)
par_est_Source <- matrix(NA, n_sim, 4)
par_est_strat <- matrix(NA, n_sim, 4)

st_err_M <- matrix(NA, n_sim, 4)
st_err_Tonly <- matrix(NA, n_sim, 4)
st_err_Source <- matrix(NA, n_sim, 4)
st_err_strat <- matrix(NA, n_sim, 4)


PVL <- matrix(NA, n_sim, 4) # - Present value of the liabilities
V_PVL <- matrix(NA, n_sim, 4) # - Variance of the present value of the liabilities
E_PVL <- matrix(NA, n_sim, 4) # - Expected value of the present value of the liabilities
Q_PVL <- matrix(NA, n_sim, 4) # - Quantile of the pvl

n_eval <- 1000 # number of portfolio evaluations

PVL_storage <- rep(0, n_eval)
par_storage <- matrix(NA, n_eval, 4)

par_est_lambda <- matrix(NA, 100, 6)
st_err_lambda <- matrix(NA, 100, 4)

# - In sample only
AIC <- matrix(NA, n_sim, 8)
AE_am <- matrix(NA, n_sim, 4)
AES_am <- matrix(NA, n_sim, 4)

# - Number bootstrap samples
n_bts <- round(200 * qnorm(.05/8)^2,0)
pe_bts <- matrix(NA, n_bts, 4)
theta_source_rnd <- matrix(NA, n_bts, 4)

#=========
DS_C$CntAge <- DS_C$EntAge + DS_C$TObs - mean(DS_C$EntAge + DS_C$TObs)
source_ds <- DS_C[DS_C$BG==0,]
tg_index <- which(DS_C$BG==1)
tg_perc <- round(0.2 * nrow(DS_C),0)

# - =============== - Source - ====================
est_Source <- nlm(GomS, p=c(-10, 0.1, 0, 0), typsize=c(-10, 0.1, 0, 0), hessian=T, iterlim=1000)
par_est_Source[sim,] <- est_Source$estimate
vcov_Source <- solve(est_Source$hessian)

st_err_Source <- sqrt(diag(vcov_Source))


for(sim in 1:100){
  
  # - creation target-heldout
#  target_ix <- sample(tg_index, size=tg_perc, replace=FALSE)
#  target_ds <- DS_C[target_ix,]
#  heldout_ix <- setdiff(tg_index, target_ix)
#  heldout_ds <- DS_C[heldout_ix,]
  
  
# - creation of target-heldout 2
  target_ix <- sample(tg_index, size=round(0.1 * nrow(DS_C),0), replace=FALSE)
  target_ds <- DS_C[target_ix,]
  heldout_ix <- setdiff(tg_index, target_ix)
  heldout_sample <- sample(heldout_ix, size = round(0.05 * nrow(DS_C),0), replace=FALSE)
  heldout_ds <- DS_C[heldout_sample,]
  
  #=======================
  
  target_ds$strata <- 1
  
  source_ds$strata=0
  
  dset <- rbind(target_ds, source_ds)
  
  est_Tonly <- nlm(GomT, p=c(-10, 0.1, 0, 0), typsize=c(-10, 0.1, 0, 0), hessian=T, iterlim=1000)
  par_est_Tonly[sim,] <- est_Tonly$estimate
  vcov_Tonly <- solve(est_Tonly$hessian)
  st_err_Tonly[sim,] <- sqrt(diag(vcov_Tonly))

  AIC[sim,1] <- -est_Tonly$minimum
  AIC[sim,5] <- -GomH(est_Tonly$estimate)
  AE_am[sim,1] <-  sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (1 - exp(-exp(est_Tonly$estimate[1] + est_Tonly$estimate[2] * heldout_ds$CntAge + est_Tonly$estimate[3] * heldout_ds$C1 + est_Tonly$estimate[4] * heldout_ds$C2) * (exp(est_Tonly$estimate[2] * heldout_ds$TObs)-1)/est_Tonly$estimate[2])))
  AES_am[sim,1] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (         exp(est_Tonly$estimate[1] + est_Tonly$estimate[2] * heldout_ds$CntAge + est_Tonly$estimate[3] * heldout_ds$C1 + est_Tonly$estimate[4] * heldout_ds$C2) * (exp(est_Tonly$estimate[2] * heldout_ds$TObs)-1)/est_Tonly$estimate[2]))
  
  # - Actuarial analysis for the Tonly case
  PVL[sim,1] <- pvl(est_Tonly$estimate)
  vcov <- solve(est_Tonly$hessian)
  
  for(i in 1:n_eval){
    p_vec <- rmvnorm(1, mean = est_Tonly$estimate, sigma = vcov)
    PVL_storage[i] <- pvl(p_vec)
  }
  V_PVL[sim,1] <- sd(PVL_storage) # - Variance of the present value of the liabilities
  E_PVL[sim,1] <- mean(PVL_storage) # - Expected value of the present value of the liabilities
  Q_PVL[sim,1] <- quantile(PVL_storage, prob=0.995) # - Quantile of the pvl
  
  # - Use of source estimate
  AIC[sim,2] <- -GomT(est_Source$estimate)
  AIC[sim,6] <- -GomH(est_Source$estimate)
  AE_am[sim,2] <-  sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (1 - exp(-exp(est_Source$estimate[1] + est_Source$estimate[2] * heldout_ds$CntAge + est_Source$estimate[3] * heldout_ds$C1 + est_Source$estimate[4] * heldout_ds$C2) * (exp(est_Source$estimate[2] * heldout_ds$TObs)-1)/est_Source$estimate[2])))
  AES_am[sim,2] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit *          (exp(est_Source$estimate[1] + est_Source$estimate[2] * heldout_ds$CntAge + est_Source$estimate[3] * heldout_ds$C1 + est_Source$estimate[4] * heldout_ds$C2) * (exp(est_Source$estimate[2] * heldout_ds$TObs)-1)/est_Source$estimate[2]))
  
  # - Actuarial analysis for the Source case
  PVL[sim,2] <- pvl(est_Source$estimate)
  
  for(i in 1:n_eval){
    p_vec <- rmvnorm(1, mean = est_Source$estimate, sigma = vcov)
    PVL_storage[i] <- pvl(p_vec)
  }
  V_PVL[sim,2] <- sd(PVL_storage) # - st.dev. of the present value of the liabilities
  E_PVL[sim,2] <- mean(PVL_storage) # - Expected value of the present value of the liabilities
  Q_PVL[sim,2] <- quantile(PVL_storage, prob=0.995) # - Quantile of the pvl
  
  # - =============== - Stratified - ====================
  
  est_strat <- nlm(Gom_strat, p=c(-4, 0.1, 0, 0, 0,0,0,0), typsize=c(-4, 0.1, 0, 0, 0,0,0,0), hessian=T, iterlim=1000)
  par_est_strat[sim,] <- est_strat$estimate[1:4] + est_strat$estimate[5:8]
  vcov_strat <- solve(est_strat$hessian)
  # Build transformation matrix A
  A <- cbind(diag(4), diag(4))
  # Compute covariance of Y
  Sigma_Y <- A %*% vcov_strat %*% t(A)
  st_err_strat[sim,] <- sqrt(diag(Sigma_Y))
#  vcov_h_strat[sim,1:4] <- Sigma_Y[2:5,1]
#  vcov_h_strat[sim,5:7] <- Sigma_Y[3:5,2]
#  vcov_h_strat[sim,8:9] <- Sigma_Y[4:5,3]
#  vcov_h_strat[sim,10] <- Sigma_Y[5,4]
  
  AIC[sim,3] <- -GomT(est_strat$estimate[1:4] + est_strat$estimate[5:8]) 
  AIC[sim,7] <- -GomH(est_strat$estimate[1:4] + est_strat$estimate[5:8])
  AE_am[sim,3] <-  sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (1 - exp(-exp(par_est_strat[sim,1] + par_est_strat[sim,2] * heldout_ds$CntAge + par_est_strat[sim,3] * heldout_ds$C1 + par_est_strat[sim,4] * heldout_ds$C2) * (exp(par_est_strat[sim,2] * heldout_ds$TObs)-1)/par_est_strat[sim,2])))
  AES_am[sim,3] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit *          (exp(par_est_strat[sim,1] + par_est_strat[sim,2] * heldout_ds$CntAge + par_est_strat[sim,3] * heldout_ds$C1 + par_est_strat[sim,4] * heldout_ds$C2) * (exp(par_est_strat[sim,2] * heldout_ds$TObs)-1)/par_est_strat[sim,2]))
  
  # - Actuarial analysis for the stratified case
  PVL[sim,3] <- pvl(est_strat$estimate[1:4] + est_strat$estimate[5:8])
  
  for(i in 1:n_eval){
    p_vec <- rmvnorm(1, mean = (est_strat$estimate[1:4] + est_strat$estimate[5:8]), sigma = Sigma_Y)
    PVL_storage[i] <- pvl(p_vec)
  }
  V_PVL[sim,3] <- sd(PVL_storage) # - Variance of the present value of the liabilities
  E_PVL[sim,3] <- mean(PVL_storage) # - Expected value of the present value of the liabilities
  Q_PVL[sim,3] <- quantile(PVL_storage, prob=0.995) # - Quantile of the pvl
  
  # - =============== - L1 Regularization - ====================
  
  # - Method application
  lambda_max <- GomT(est_Source$estimate) - GomT(est_Tonly$estimate)
  lambda_max_vc[sim] <- lambda_max
  
  lambda_seq <- lambda_max * (0.0001 ^ (c(1:100) / 100)) # 0 line below for a warm starting point
  lambda <- lambda_max
  est_M_lambda <- nlm(GomM, p=est_Tonly$estimate-est_Source$estimate, typsize=est_Tonly$estimate-est_Source$estimate, hessian=T, iterlim=1000)
  log_lik_null <- - GomT(est_Source$estimate)
  log_lik_sat <- - Gom_sat(est_Tonly$estimate[2])
  
  par_est_lambda <- matrix(NA, 100, 6)
  fold_mat <- matrix(NA, 5, 2)
  fold_mat[1,] <- c(1,round(nrow(target_ds)/5,0))
  fold_mat[2,] <- c(round(nrow(target_ds)/5,0)+1, round(nrow(target_ds)/5,0)*2)
  fold_mat[3,] <- c(round(nrow(target_ds)/5,0)*2+1, round(nrow(target_ds)/5,0)*3)
  fold_mat[4,] <- c(round(nrow(target_ds)/5,0)*3+1, round(nrow(target_ds)/5,0)*4)
  fold_mat[5,] <- c(round(nrow(target_ds)/5,0)*4+1, nrow(target_ds))
  
  i <- 1
  for(lambda in lambda_seq){
    lambda <- lambda_seq[i]
    par_est_lambda[i,1] <- lambda
    est_M_lambda <- nlm(GomM, p=est_M_lambda$estimate, typsize=est_M_lambda$estimate, hessian=T, iterlim=1000)
    par_est_lambda[i,2:5] <- est_M_lambda$estimate
    
    #======= - Introduce change and the cross-validation out of sample log-likelihood
    par_est_lambda[i,6] <- 0
    
    for(fold in 1:5){
      # - Step 1: Create the five folds:
      fold_4in <- target_ds[-c(fold_mat[fold,1]:fold_mat[fold,2]),]
      fold_out <- target_ds[c(fold_mat[fold,1]:fold_mat[fold,2]),]
      
      # - Step 2:
      ## - Step 2.1: Estimate parameters (regularized log-likelihood) on the 4 folds
      par_est_fold <- nlm(GomM_fold, p=est_M_lambda$estimate, typsize=est_M_lambda$estimate, hessian=T, iterlim=1000)$estimate
      
      ## - Step 2.2: Calculate log-likelihood on the leave-one-out fold (eventually clarify whether this log-likelihood should be penalized or not)
      par_est_lambda[i,6] <- par_est_lambda[i,6] - GomH_fold(est_Source$estimate + par_est_fold) / 5
    }
    
    i <- i+1 
    
    #========================= - Check stopping rule - ==================
    
    log_lik_beta <- - GomT(est_Source$estimate + est_M_lambda$estimate)
    #====================================================================
    if((-log_lik_beta + log_lik_null) >= 0.99 * (log_lik_sat - log_lik_null)){
      break
    }
  }
  
  #  par_est_lambda <- par_est_lambda[!apply(is.na(par_est_lambda), 1, all), ]
  
  par_est_M[sim,1:4] <- par_est_lambda[which.min(par_est_lambda[,6]),2:5]
  par_est_M[sim,5] <- par_est_lambda[which.min(par_est_lambda[,6]),1]
  
  PVL[sim,4] <- pvl(par_est_M[sim,1:4] + est_Source$estimate)
  
  AIC[sim,4] <- -GomT(est_Source$estimate + par_est_M[sim,1:4])
  AIC[sim,8] <- -GomH(est_Source$estimate + par_est_M[sim,1:4])
  
  #================ - Bootstrap estimation of std. errors - ===============
  
  # - Implement the change due to the paired parameter uncertainty. In the pair, need to account for the negative correlation
  lambda <- par_est_M[sim,5]
  
  AE_am[sim,4]  <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (1 - exp(-exp(a_par + b_par * heldout_ds$CntAge + d1_par * heldout_ds$C1 + d2_par * heldout_ds$C2) * (exp(b_par * heldout_ds$TObs)-1)/b_par)))
  AES_am[sim,4] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (         exp(a_par + b_par * heldout_ds$CntAge + d1_par * heldout_ds$C1 + d2_par * heldout_ds$C2) * (exp(b_par * heldout_ds$TObs)-1)/b_par))
  
  for(b in 1:n_bts){
    ## - Generation of a sample from the posterior parameter distribution
    
    a_par <- par_est_M[sim,1] + est_Source$estimate[1]
    b_par <- par_est_M[sim,2] + est_Source$estimate[2]
    d1_par <- par_est_M[sim,3] + est_Source$estimate[3]
    d2_par <- par_est_M[sim,4] + est_Source$estimate[4]
    
    ## - Generation of the bootstrapped dataset
    U_unif <- runif(nrow(target_ds), 0, 1)
    target_ds$TObs <- log(1 - (b_par * log(U_unif)) / exp(a_par + b_par * target_ds$CntAge + d1_par * target_ds$C1 + d2_par * target_ds$C2)) / b_par
    target_ds$Status <- ifelse(target_ds$TObs >= obs_per, 0, 1)
    target_ds$TObs <- ifelse(target_ds$Status ==1, target_ds$TObs, obs_per)
    
    theta_source_rnd[b,] <- rmvnorm(1, mean = est_Source$estimate, sigma = vcov_Source)
    
    ## - Parameter re-estimation
    pe_bts[b,] <- nlm(GomM_bts, p=par_est_M[sim,1:4], typsize=par_est_M[sim,1:4], hessian=T, iterlim=1000)$estimate
    
    #    PVL_storage[b] <- pvl(est_Source$estimate + pe_bts[b,])
    PVL_storage[b] <- pvl(theta_source_rnd[b,] + pe_bts[b,])
    
  }
  V_PVL[sim,4] <- sd(PVL_storage[1:n_bts]) # - Variance of the present value of the liabilities
  E_PVL[sim,4] <- mean(PVL_storage[1:n_bts]) # - Expected value of the present value of the liabilities
  Q_PVL[sim,4] <- quantile(PVL_storage[1:n_bts], prob=0.995) # - Quantile of the pvl
  
  
  #======================================================================
  
  st_err_M[sim,] <- sqrt(diag(cov(pe_bts + theta_source_rnd))) #st_err_lambda[which.min(par_est_lambda[,7]),]

  print(sim)
  #save.image("C:/Users/z3532149/Dropbox/L20 Special Issue/Analysis_BaseRate1_L.RData")
#  save.image("~/Dropbox/L20 Special Issue/Base mortality/BR2_IT.RData")
  
}

save.image("~/Dropbox/L20 Special Issue/Base mortality/BR2_IT.RData")

#========== - Create relevant functions - ===========

#####################################################################################
#================================== - Illustration 3 - ==============================
#####################################################################################

GomT=function(vdParameters){    # - Model for the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp(a + b * target_ds$CntAge + d1 * target_ds$C1 + d2 * target_ds$C2) * (exp(b * target_ds$TObs)-1)/b + target_ds$Status * (a + b * (target_ds$CntAge + target_ds$TObs) + d1 * target_ds$C1 + d2 * target_ds$C2)
  
  return(-(sum(logL)))
}

GomH=function(vdParameters){    # - Model for the held-out dataset - For out of sample
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp(a + b * heldout_ds$CntAge + d1 * heldout_ds$C1 + d2 * heldout_ds$C2) * (exp(b * heldout_ds$TObs)-1)/b + heldout_ds$Status * (a + b * (heldout_ds$CntAge + heldout_ds$TObs) + d1 * heldout_ds$C1 + d2 * heldout_ds$C2)
  
  return(-(sum(logL)))
}

GomH_fold=function(vdParameters){    # - Model for the held-out dataset - For out of sample
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp(a + b * (fold_out$EntAge - mean(target_ds$EntAge)) + d1 * fold_out$C1 + d2 * fold_out$C2) * (exp(b * fold_out$TObs)-1)/b + fold_out$Status * (a + b * (fold_out$CntAge + fold_out$TObs) + d1 * fold_out$C1 + d2 * fold_out$C2)
  
  return(-(sum(logL)))
}



GomS=function(vdParameters){    # - Model for the source dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp(a + b * source_ds$CntAge + d1 * source_ds$C1 + d2 * source_ds$C2) * (exp(b * source_ds$TObs)-1)/b + source_ds$Status * (a + b * (source_ds$CntAge + source_ds$TObs) + d1 * source_ds$C1 + d2 * source_ds$C2)
  
  return(-(sum(logL)))
}

GomM=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * target_ds$CntAge + (d1 + est_Source$estimate[3]) * target_ds$C1 + (d2 + est_Source$estimate[4]) * target_ds$C2) * (exp((b + est_Source$estimate[2]) * target_ds$TObs)-1)/(b + est_Source$estimate[2]) + target_ds$Status * ((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (target_ds$CntAge + target_ds$TObs) + (d1 + est_Source$estimate[3]) * target_ds$C1 + (d2 + est_Source$estimate[4]) * target_ds$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}

GomM_bts=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp((a + theta_source_rnd[b,1]) + (b + theta_source_rnd[b,2]) * target_ds$CntAge + (d1 + theta_source_rnd[b,3]) * target_ds$C1 + (d2 + theta_source_rnd[b,4]) * target_ds$C2) * (exp((b + theta_source_rnd[b,2]) * target_ds$TObs)-1)/(b + theta_source_rnd[b,2]) + target_ds$Status * ((a + theta_source_rnd[b,1]) + (b + theta_source_rnd[b,2]) * (target_ds$CntAge + target_ds$TObs) + (d1 + theta_source_rnd[b,3]) * target_ds$C1 + (d2 + theta_source_rnd[b,4]) * target_ds$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}


GomM_fold=function(vdParameters){    # - Model for the approach applied on the target dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * fold_4in$CntAge + (d1 + est_Source$estimate[3]) * fold_4in$C1 + (d2 + est_Source$estimate[4]) * fold_4in$C2) * (exp((b + est_Source$estimate[2]) * fold_4in$TObs)-1)/(b + est_Source$estimate[2]) + fold_4in$Status * ((a + est_Source$estimate[1]) + (b + est_Source$estimate[2]) * (fold_4in$CntAge + fold_4in$TObs) + (d1 + est_Source$estimate[3]) * fold_4in$C1 + (d2 + est_Source$estimate[4]) * fold_4in$C2) - lambda * (sqrt(a^2 + 1e-10) + sqrt(b^2 + 1e-10) + sqrt(d1^2 + 1e-10)+ sqrt(d2^2+1e-10))                     
  
  return(-(sum(logL)))
}



Gom_strat=function(vdParameters){    # - Stratified model for the combined dataset
  
  a=vdParameters[1]
  b=vdParameters[2]
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  as=vdParameters[5]
  bs=vdParameters[6]
  ds1=vdParameters[7]
  ds2=vdParameters[8]
  
  logL <-  -exp(a + as*dset$strata + (b + bs*dset$strata) * dset$CntAge + (d1 + ds1 * dset$strata) * dset$C1 + (d2 + ds2 * dset$strata) * dset$C2) * (exp((b + bs*dset$strata) * dset$TObs)-1)/(b + bs*dset$strata) + dset$Status * (a + as*dset$strata + (b + bs*dset$strata) * (dset$CntAge + dset$TObs) + (d1 + ds1 * dset$strata) * dset$C1 + (d2 + ds2 * dset$strata) * dset$C2)
  
  return(-(sum(logL)))
}


Gom_sat=function(b){    # - Saturated model for the target dataset
  
  logL <- -target_ds$Status * b/(exp(b * target_ds$TObs) - 1)
  
  return(-(sum(logL)))
}

pvl <- function(parameters){
  iota <- 0.01
  annuity <- rep(0, nrow(heldout_ds))

  eta <- with(heldout_ds, parameters[1] + parameters[2] * CntAge + parameters[3] * C1 + parameters[4] * C2)
  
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
  d1=vdParameters[3]
  d2=vdParameters[4]
  
  logL <-  -exp(a + b * DS_C$CntAge + d1 * DS_C$C1 + d2 * DS_C$C2) * (exp(b * DS_C$TObs)-1)/b + DS_C$Status * (a + b * (DS_C$CntAge + DS_C$TObs) + d1 * DS_C$C1 + d2 * DS_C$C2)
  
  return(-(sum(logL)))
}
nlm(GomDS, p=c(-10, 0.1, 0, 0), typsize=c(-10, 0.1, 0, 0), hessian=T, iterlim=1000)





