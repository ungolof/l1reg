###########################################################################
####################### - Base rates for pension scheme data - ############
###########################################################################

library(mvtnorm)

source("BR_functions.R")

n_sim <- 100 # number of simulation

# - Parameter estimates storage
par_est_M <- matrix(NA, n_sim, 6) # - parameter estimates + regularization parameter (M: Method)
par_est_Tonly <- matrix(NA, n_sim, 5)
par_est_Source <- matrix(NA, n_sim, 5)
par_est_strat <- matrix(NA, n_sim, 5)

# - Standard errors storage
st_err_M <- matrix(NA, n_sim, 5)
st_err_Tonly <- matrix(NA, n_sim, 5)
st_err_Source <- matrix(NA, n_sim, 5)
st_err_strat <- matrix(NA, n_sim, 5)

# - Covariance matrix of par. estimates storage
vcov_h_M <- matrix(NA, n_sim, 10)
vcov_h_Tonly <- matrix(NA, n_sim, 10)
vcov_h_Source <- matrix(NA, n_sim, 10)
vcov_h_strat <- matrix(NA, n_sim, 10)

# - Dataset summary statistics
sum_stats <- matrix(NA, n_sim, 10) #  - Avg age, Censoring %, Ben H. %., Geo 1 %, Geo 2% (Tg and Test)

PVL <- matrix(NA, n_sim, 4) # - Present value of the liabilities
V_PVL <- matrix(NA, n_sim, 4) # - Variance of the present value of the liabilities
E_PVL <- matrix(NA, n_sim, 4) # - Expected value of the present value of the liabilities
Q_PVL <- matrix(NA, n_sim, 4) # - Quantile of the pvl

n_eval <- 1000 # number of portfolio evaluations

PVL_storage <- rep(0, n_eval)
par_storage <- matrix(NA, n_eval, 5)

par_est_lambda <- matrix(NA, 100, 7)
st_err_lambda <- matrix(NA, 100, 5)

# - Loglikelihood
loglik <- matrix(NA, n_sim, 8)

# - ActualExpected (amount weghted)
AES_am <- matrix(NA, n_sim, 4)

# - Number bootstrap samples
n_bts <- round(200 * qnorm(.05/10)^2,0)
pe_bts <- matrix(NA, n_bts, 5)
theta_source_rnd <- matrix(NA, n_bts, 5)

# - Simulation settings:
DS_C$BG <- ifelse(DS_C$Benefit>8500,1,0)
obs_per <- 17.13661


#======= - Creation of the dataset split - =====

library(dplyr)

dat <- DS_C[,c('Status', "TObs", 'EntAge', "GeoGroup", "BG", 'Benefit', "C1", "C2")]
dat$Ben <- ifelse(dat$BG==0, "Low", "High")

dat <- dat %>%
  mutate(
    stratum = paste0(Ben,"_",GeoGroup)
  )

# - Scenario 3
set.seed(123)

target_prop <- c(
  Low_0  = 0.04,
  High_0 = 0.075,
  Low_1  = 0.115,
  High_1 = 0.315,
  Low_2  = 0.205,
  High_2 = 0.25
)
# - General function
make_split <- function(dat,
                       target_size = 0.10,
                       holdout_size = 0.05,
                       target_prop){
  
  dat <- dat %>%
    mutate(stratum = paste0(Ben,"_",GeoGroup))
  
  n <- nrow(dat)
  
  n_target <- round(target_size*n)
  n_holdout <- round(holdout_size*n)
  
  target_ids <- c()
  holdout_ids <- c()
  
  for(s in names(target_prop)){
    
    idx <- which(dat$stratum == s)
    
    nt <- round(target_prop[s]*n_target)
    nh <- round(target_prop[s]*n_holdout)
    
    sampled <- sample(idx, nt+nh, replace=FALSE)
    
    target_ids <- c(target_ids,
                    sampled[1:nt])
    
    holdout_ids <- c(holdout_ids,
                     sampled[(nt+1):(nt+nh)])
  }
  
  source_ids <- setdiff(
    1:n,
    c(target_ids, holdout_ids)
  )
  
  list(
    target  = dat[target_ids,],
    holdout = dat[holdout_ids,],
    source  = dat[source_ids,]
  )
}

for(sim in 1:100){
  
  split <- make_split(dat, target_size = 0.10, holdout_size = 0.05, target_prop = target_prop)
  
  target_ds <- split$target
  source_ds <- split$source
  heldout_ds <- split$holdout
  
  #========= - Code for the split in Setting S3 - ======
  
  #    n <- nrow(dat)
  #  
  #    id_holdout <- sample(1:n, round(0.05*n), replace = FALSE)
  
  #    heldout_ds <- dat[id_holdout,]
  
  #    remaining <- dat[-id_holdout,]
  
  #    id_target <- sample(1:nrow(remaining), round(0.25*n), replace = FALSE)
  
  #    target_ds <- remaining[id_target,]
  #    source_ds <- remaining[-id_target,]
  
  
  #=======================
  
  target_ds$strata <- 1
  
  source_ds$strata=0
  
  dset <- rbind(target_ds, source_ds)
  
  sum_stats[sim,] <- c(mean(target_ds$EntAge), mean(target_ds$Status), mean(target_ds$BG), mean(target_ds$C1), mean(target_ds$C2),
                       mean(heldout_ds$EntAge), mean(heldout_ds$Status), mean(heldout_ds$BG), mean(heldout_ds$C1), mean(heldout_ds$C2)) #  - Avg age, Censoring %, Ben H. %., Geo 1 %, Geo 2% (Tg and Test)
  
  
  # - Record summary statistics
  est_Tonly <- nlm(GomT, p=c(-10, 0.1, 0, 0, 0), typsize=c(-10, 0.1, 0, 0, 0), hessian=T, iterlim=1000)
  par_est_Tonly[sim,] <- est_Tonly$estimate
  vcov_Tonly <- solve(est_Tonly$hessian)
  st_err_Tonly[sim,] <- sqrt(diag(vcov_Tonly))
  vcov_h_Tonly[sim,1:4] <- vcov_Tonly[2:5,1]
  vcov_h_Tonly[sim,5:7] <- vcov_Tonly[3:5,2]
  vcov_h_Tonly[sim,8:9] <- vcov_Tonly[4:5,3]
  vcov_h_Tonly[sim,10] <- vcov_Tonly[5,4]
  
  loglik[sim,1] <- -est_Tonly$minimum
  loglik[sim,5] <- -GomH(est_Tonly$estimate)
  AES_am[sim,1] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (exp(est_Tonly$estimate[1] + est_Tonly$estimate[2] * (heldout_ds$EntAge - mean(target_ds$EntAge)) + est_Tonly$estimate[3] * heldout_ds$BG + est_Tonly$estimate[4] * heldout_ds$C1 + est_Tonly$estimate[5] * heldout_ds$C2) * (exp(est_Tonly$estimate[2] * heldout_ds$TObs)-1)/est_Tonly$estimate[2]))
  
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
  
  # - =============== - Source - ====================
  est_Source <- nlm(GomS, p=c(-10, 0.1, 0, 0, 0), typsize=c(-10, 0.1, 0, 0, 0), hessian=T, iterlim=1000)
  par_est_Source[sim,] <- est_Source$estimate
  vcov_Source <- solve(est_Source$hessian)
  
  st_err_Source[sim,] <- sqrt(diag(vcov_Source))
  vcov_h_Source[sim,1:4] <- vcov_Source[2:5,1]
  vcov_h_Source[sim,5:7] <- vcov_Source[3:5,2]
  vcov_h_Source[sim,8:9] <- vcov_Source[4:5,3]
  vcov_h_Source[sim,10] <- vcov_Source[5,4]
  
  loglik[sim,2] <- -GomT(est_Source$estimate)
  loglik[sim,6] <- -GomH(est_Source$estimate)
  AES_am[sim,2] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (exp(est_Source$estimate[1] + est_Source$estimate[2] * (heldout_ds$EntAge - mean(source_ds$EntAge)) + est_Source$estimate[3] * heldout_ds$BG + est_Source$estimate[4] * heldout_ds$C1 + est_Source$estimate[5] * heldout_ds$C2) * (exp(est_Source$estimate[2] * heldout_ds$TObs)-1)/est_Source$estimate[2]))
  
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
  
  est_strat <- nlm(Gom_strat, p=c(-4, 0.1, 0, 0, 0,0,0,0,0,0), typsize=c(-4, 0.1, 0, 0, 0,0,0,0,0,0), hessian=T, iterlim=1000)
  par_est_strat[sim,] <- est_strat$estimate[1:5] + est_strat$estimate[6:10]
  vcov_strat <- solve(est_strat$hessian)
  # Build transformation matrix A
  A <- cbind(diag(5), diag(5))
  # Compute covariance of Y
  Sigma_Y <- A %*% vcov_strat %*% t(A)
  st_err_strat[sim,] <- sqrt(diag(Sigma_Y))
  vcov_h_strat[sim,1:4] <- Sigma_Y[2:5,1]
  vcov_h_strat[sim,5:7] <- Sigma_Y[3:5,2]
  vcov_h_strat[sim,8:9] <- Sigma_Y[4:5,3]
  vcov_h_strat[sim,10] <- Sigma_Y[5,4]
  
  loglik[sim,3] <- -GomT(est_strat$estimate[1:5] + est_strat$estimate[6:10])
  loglik[sim,7] <- -GomH(est_strat$estimate[1:5] + est_strat$estimate[6:10])
  AES_am[sim,3] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (exp(par_est_strat[sim,1] + par_est_strat[sim,2] * (heldout_ds$EntAge - mean(dset$EntAge)) + par_est_strat[sim,3] * heldout_ds$BG + par_est_strat[sim,4] * heldout_ds$C1 + par_est_strat[sim,5] * heldout_ds$C2) * (exp(par_est_strat[sim,2] * heldout_ds$TObs)-1)/par_est_strat[sim,2]))
  
  # - Actuarial analysis for the stratified case
  PVL[sim,3] <- pvl(est_strat$estimate[1:5] + est_strat$estimate[6:10])
  
  for(i in 1:n_eval){
    p_vec <- rmvnorm(1, mean = (est_strat$estimate[1:5] + est_strat$estimate[6:10]), sigma = Sigma_Y)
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
  
  par_est_lambda <- matrix(NA, 100, 7)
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
    #    est_M_lambda <- nlm(GomM, p=est_Tonly$estimate-est_Source$estimate, typsize=est_Tonly$estimate-est_Source$estimate, hessian=T, iterlim=1000)
    est_M_lambda <- nlm(GomM, p=est_M_lambda$estimate, typsize=est_M_lambda$estimate, hessian=T, iterlim=1000)
    par_est_lambda[i,2:6] <- est_M_lambda$estimate
    
    #======= - Introduce change and the cross-validation out of sample log-likelihood
    par_est_lambda[i,7] <- 0
    
    for(fold in 1:5){
      # - Step 1: Create the five folds:
      fold_4in <- target_ds[-c(fold_mat[fold,1]:fold_mat[fold,2]),]
      fold_out <- target_ds[c(fold_mat[fold,1]:fold_mat[fold,2]),]
      
      # - Step 2:
      ## - Step 2.1: Estimate parameters (regularized log-likelihood) on the 4 folds
      par_est_fold <- nlm(GomM_fold, p=est_M_lambda$estimate, typsize=est_M_lambda$estimate, hessian=T, iterlim=1000)$estimate
      
      ## - Step 2.2: Calculate log-likelihood on the leave-one-out fold (eventually clarify whether this log-likelihood should be penalized or not)
      par_est_lambda[i,7] <- par_est_lambda[i,7] - GomH_fold(est_Source$estimate + par_est_fold) / 5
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
  
  par_est_M[sim,1:5] <- par_est_lambda[which.min(par_est_lambda[,7]),2:6]
  par_est_M[sim,6] <- par_est_lambda[which.min(par_est_lambda[,7]),1]
  
  PVL[sim,4] <- pvl(par_est_M[sim,1:5] + est_Source$estimate)
  
  loglik[sim,4] <- -GomT(est_Source$estimate + par_est_M[sim,1:5])
  loglik[sim,8] <- -GomH(est_Source$estimate + par_est_M[sim,1:5])
  
  #================ - Bootstrap estimation of std. errors - ===============
  
  # - Implement the change due to the paired parameter uncertainty. In the pair, need to account for the negative correlation
  lambda <- par_est_M[sim,6]
  
  AES_am[sim,4] <- sum(heldout_ds$Status * heldout_ds$Benefit) / sum(heldout_ds$Benefit * (         exp(a_par + b_par * (heldout_ds$EntAge - mean(target_ds$EntAge)) + c_par * heldout_ds$BG + d1_par * heldout_ds$C1 + d2_par * heldout_ds$C2) * (exp(b_par * heldout_ds$TObs)-1)/b_par))
  
  for(b in 1:n_bts){
    ## - Generation of a sample from the posterior parameter distribution
    
    a_par <- par_est_M[sim,1] + est_Source$estimate[1]
    b_par <- par_est_M[sim,2] + est_Source$estimate[2]
    c_par <- par_est_M[sim,3] + est_Source$estimate[3]
    d1_par <- par_est_M[sim,4] + est_Source$estimate[4]
    d2_par <- par_est_M[sim,5] + est_Source$estimate[5]
    
    ## - Generation of the bootstrapped dataset
    U_unif <- runif(nrow(target_ds), 0, 1)
    target_ds$TObs <- log(1 - (b_par * log(U_unif)) / exp(a_par + b_par * (target_ds$EntAge-mean(target_ds$EntAge)) + c_par * target_ds$BG + d1_par * target_ds$C1 + d2_par * target_ds$C2)) / b_par
    target_ds$Status <- ifelse(target_ds$TObs >= obs_per, 0, 1)
    target_ds$TObs <- ifelse(target_ds$Status ==1, target_ds$TObs, obs_per)
    
    theta_source_rnd[b,] <- rmvnorm(1, mean = est_Source$estimate, sigma = vcov_source)
    
    ## - Parameter re-estimation
    pe_bts[b,] <- nlm(GomM_bts, p=par_est_M[sim,1:5], typsize=par_est_M[sim,1:5], hessian=T, iterlim=1000)$estimate
    
    #    PVL_storage[b] <- pvl(est_Source$estimate + pe_bts[b,])
    PVL_storage[b] <- pvl(theta_source_rnd[b,] + pe_bts[b,])
    
  }
  V_PVL[sim,4] <- sd(PVL_storage[1:n_bts]) # - Variance of the present value of the liabilities
  E_PVL[sim,4] <- mean(PVL_storage[1:n_bts]) # - Expected value of the present value of the liabilities
  Q_PVL[sim,4] <- quantile(PVL_storage[1:n_bts], prob=0.995) # - Quantile of the pvl
  
  
  #======================================================================
  
  st_err_M[sim,] <- sqrt(diag(cov(pe_bts + theta_source_rnd))) #st_err_lambda[which.min(par_est_lambda[,7]),]
  vcov_h_M[sim,1:4] <- (cov(pe_bts + theta_source_rnd))[2:5,1]
  vcov_h_M[sim,5:7] <- (cov(pe_bts + theta_source_rnd))[3:5,2]
  vcov_h_M[sim,8:9] <- (cov(pe_bts + theta_source_rnd))[4:5,3]
  vcov_h_M[sim,10] <- (cov(pe_bts + theta_source_rnd))[5,4]
  
  print(sim)
  #save.image(".../BR_S1.RData")
}

