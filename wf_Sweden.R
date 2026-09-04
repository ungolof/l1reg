## - Choice of country

source("Poisson0.R")

D_SWE <- as.matrix(Dm_list[['SWE']])
E_SWE <- as.matrix(Em_list[['SWE']])

# - Get log rates
mum_xt_SWE <- D_SWE / E_SWE
qm_xt_SWE <- 1 - exp(-mum_xt_SWE)
logm_xt_SWE <- log(mum_xt_SWE)

# - Get source data excluding Italy
Dm_Src_SWE <- Dm_EU - D_SWE
Em_Src_SWE <- Em_EU - E_SWE


# - Source for SWE
AgeRange <- 60:95
X_matrix <- matrix(NA, nrow=length(AgeRange), ncol=3)
xbar <- mean(AgeRange)
sdx <- sd(AgeRange) * sqrt((length(AgeRange) - 1) / length(AgeRange))
sbar <- mean((AgeRange-xbar)^2)
sds <- sd((AgeRange - xbar)^2) * sqrt((length(AgeRange) - 1) / length(AgeRange))
X_matrix[,1] <- 1
X_matrix[,2] <- (AgeRange-xbar) / sdx
X_matrix[,3] <- ((AgeRange - xbar)^2 - sbar) / sds


# - First year data for a warm starting value for the initial state
d_1961_S_SWE <- Dm_Src_SWE[,'1961']
E_1961_S_SWE <- Em_Src_SWE[,'1961']
m_1961_S_SWE <- d_1961_S_SWE / E_1961_S_SWE
q_1961_S_SWE <- 1 - exp(-m_1961_S_SWE)
logm_1961_S_SWE <- log(m_1961_S_SWE)

df_1961_SWE <- data.frame(y_var = logm_1961_S_SWE, x_var = X_matrix[,2:3])
fit_y0 <- lm(y_var ~ x_var.1 + x_var.2, data=df_1961_SWE)

## - Fit the model (data from 1961 to 2014)
mum_xt_S_SWE <- Dm_Src_SWE / Em_Src_SWE
qm_xt_S_SWE <- 1 - exp(-mum_xt_S_SWE)
logm_xt_S_SWE <- log(mum_xt_S_SWE)

# - Training set (1961-2009)
logm_xt_S_SWE_Tr <- logm_xt_S_SWE[,1:49]
logm_xt_S_SWE_Va <- logm_xt_S_SWE[,50:54]
logm_xt_S_SWE_FT <- logm_xt_S_SWE[,1:54] # - Full dataset for training
logm_xt_S_SWE_Te <- logm_xt_S_SWE[,55:59]
logm_xt_SWE_Tr <- logm_xt_SWE[,1:49]
logm_xt_SWE_Va <- logm_xt_SWE[,50:54]
logm_xt_SWE_FT <- logm_xt_SWE[,1:54]
logm_xt_SWE_Te <- logm_xt_SWE[,55:59]

D_S_SWE_Tr <- Dm_Src_SWE[,1:49]
D_S_SWE_Va <- Dm_Src_SWE[,50:54]
D_S_SWE_FT <- Dm_Src_SWE[,1:54] # - Full dataset for training
E_S_SWE_FT <- Em_Src_SWE[,1:54] # - Full dataset for training
D_S_SWE_Te <- Dm_Src_SWE[,55:59]
D_SWE_Tr <- D_SWE[,1:49]
D_SWE_Va <- D_SWE[,50:54]
D_SWE_FT <- D_SWE[,1:54]
E_SWE_FT <- E_SWE[,1:54]
D_SWE_Te <- D_SWE[,55:59]


fit_S_EU_SWE <- co_asc_M7_S(rates=logm_xt_S_SWE_FT, D_obs=D_S_SWE_FT, x0=fit_y0$coefficients)
X_filt_EU_SWE <- X_filt_S(fit_S_EU_SWE$par_est$x0, fit_S_EU_SWE$par_est$kappa, fit_S_EU_SWE$par_est$sigma_dg, fit_S_EU_SWE$par_est$Sigma_cov, logm_xt_S_SWE_FT, D_obs=D_S_SWE_FT)$X_t[,2:55]
colnames(X_filt_EU_SWE) <- 1961:2014
X_filt_EU_SWE_Tr <- X_filt_EU_SWE[,1:49]

# - Tonly case
# - Fit the model using the target data only
## - Target only (use the same function as for the source dataset)
fit_Tonly_SWE <- co_asc_M7_S(rates=logm_xt_SWE_FT, D_obs=D_SWE_FT, x0=fit_y0$coefficients, kappa=fit_S_EU_SWE$par_est$kappa, sigma_dg = fit_S_EU_SWE$par_est$sigma_dg)
X_filt_Tonly_full_SWE <- X_filt_S(fit_Tonly_SWE$par_est$x0, fit_Tonly_SWE$par_est$kappa, fit_Tonly_SWE$par_est$sigma_dg, fit_Tonly_SWE$par_est$Sigma_cov, logm_xt_SWE_FT, D_obs=D_SWE_FT)
Xt_f_Tonly_SWE <- X_filt_Tonly_full_SWE$X_t[,2:55]
colnames(Xt_f_Tonly_SWE) <- c(1961:2014)


#=========================== - Estimate parameters using methodology - =========================

## - Italy

# - Use the methodology
##  - Step 1: find lambda_max
# - loglikelihood function for the Tonly to be used to compute the max lambda parameter
logl_Tonly_SWE <- -nLL_M7_S(fit_Tonly_SWE$par_est$x0, fit_Tonly_SWE$par_est$kappa, cov2par(c(fit_Tonly_SWE$par_est$sigma_dg^2, fit_Tonly_SWE$par_est$Sigma_cov))$dg_l_Sigma_chol, cov2par(c(fit_Tonly_SWE$par_est$sigma_dg^2, fit_Tonly_SWE$par_est$Sigma_cov))$odg_Sigma_chol, logm_xt_SWE_Tr, D_obs = D_SWE_Tr)

## - find the reduced (or null) model (i.e. the model for which neither X(0) or kappa are estimated, and are set to the source values)
#fit_red_SWE = co_asc_M7_S_red(rates=logm_xt_SWE_Tr, D_obs=D_SWE_Tr, x0=fit_S_EU_SWE$par_est$x0, kappa = fit_S_EU_SWE$par_est$kappa)

logl_null_SWE <- -nLL_M7_S(fit_S_EU_SWE$par_est$x0, fit_S_EU_SWE$par_est$kappa, log(fit_S_EU_SWE$par_est$sigma_dg), c(0,0,0), logm_xt_SWE_Tr, D_obs = D_SWE_Tr)

lambda_max_SWE <- logl_Tonly_SWE - logl_null_SWE

## - Step 2: Get the lambda path
lambda_set_SWE <- lambda_max_SWE * (0.0001 ^ (c(1:100) / 100))

log_SWE_star <- logm_xt_SWE_Tr - X_matrix %*% X_filt_EU_SWE_Tr
# - Get unrestricted model (just for comparison), using warm starting values
fit_t2_unr_SWE <- co_asc_M7_Tg(rates=log_SWE_star, D_obs = D_SWE_Tr, x0=(fit_Tonly_SWE$par_est$x0 - fit_S_EU_SWE$par_est$x0), kappa=(fit_Tonly_SWE$par_est$kappa - fit_S_EU_SWE$par_est$kappa), sigma_dg=(fit_Tonly_SWE$par_est$sigma_dg/fit_S_EU_SWE$par_est$sigma_dg), sigma_dg_S = fit_S_EU_SWE$par_est$sigma_dg, lambda=0)
Xt_T_SWE <- X_filt_T(fit_t2_unr_SWE$par_est$x0, fit_t2_unr_SWE$par_est$kappa, fit_t2_unr_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg, rates=log_SWE_star, D_obs = D_SWE_Tr)
Xt_filt_T_SWE <- Xt_T_SWE$X_t[,2:50]
colnames(Xt_filt_T_SWE) <- c(1961:2009)

# - Flag on the addition of the additional correlation matrix - maybe take the Difference in mortality rates
## - Project ahead values of X(t) for source
Xt_EU_SWE_prj <- outer(fit_S_EU_SWE$par_est$kappa, 1:5) + X_filt_EU_SWE_Tr[,'2009']
Xt_SWE_prj <- outer(fit_t2_unr_SWE$par_est$kappa, 1:5) + X_filt_EU_SWE_Tr[,'2009']

# - Create the validation dataset for calculation of the out of sample loglikelihood
oos_SWE <- logm_xt_SWE_Va - X_matrix %*% Xt_EU_SWE_prj

Sigma_tg <- diag((fit_t2_unr_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg)^2)

logl_outosample_SWE <- loglik_M7_Tg(Xt_SWE_prj[,1], fit_t2_unr_SWE$par_est$kappa, fit_t2_unr_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg, rates=oos_SWE, D_obs=D_SWE_Va, P_ti=Xt_T_SWE$S_t[,148:150] + Sigma_tg)

# - fit males target dataset
log_lik_vec_SWE <- rep(0, 100)
par_tb_T_SWE <- matrix(NA, 100, 11)
colnames(par_tb_T_SWE) <- c('lambda', 'X0_1', "X0_2", "X0_3", 'kappa_1', 'kappa_2', 'kappa_3', 'sigma_1', 'sigma_2', 'sigma_3', 'loglik')

p_estT2_SWE <- co_asc_M7_Tg(rates=log_SWE_star, D_obs = D_SWE_Tr, x0=(fit_Tonly_SWE$par_est$x0 - fit_S_EU_SWE$par_est$x0), kappa=(fit_Tonly_SWE$par_est$kappa - fit_S_EU_SWE$par_est$kappa), sigma_dg=(fit_Tonly_SWE$par_est$sigma_dg/fit_S_EU_SWE$par_est$sigma_dg), sigma_dg_S = fit_S_EU_SWE$par_est$sigma_dg, lambda=lambda_max_SWE)

i <- 0
log_lik_is <- 0

for(lambda in lambda_set_SWE){
  i <- i+1
  
  # - Report lambda
  par_tb_T_SWE[i,1] <- lambda
  # - Estimate the model in sample based on the values of lambda
  p_estT2_SWE <- co_asc_M7_Tg(rates=log_SWE_star, D_obs = D_SWE_Tr, x0=p_estT2_SWE$par_est$x0, kappa=p_estT2_SWE$par_est$kappa, sigma_dg=p_estT2_SWE$par_est$sigma_dg, sigma_dg_S = fit_S_EU_SWE$par_est$sigma_dg, lambda=lambda) # - fit the model until 2016
  
  # - Report the parameters
  par_tb_T_SWE[i,2:4] <- p_estT2_SWE$par_est$x0
  par_tb_T_SWE[i,5:7] <- p_estT2_SWE$par_est$kappa
  par_tb_T_SWE[i,8:10] <- p_estT2_SWE$par_est$sigma_dg
  
  # - Take the filtered values of the latent factor
  Xt_T <- X_filt_T(p_estT2_SWE$par_est$x0, p_estT2_SWE$par_est$kappa, p_estT2_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg, rates=log_SWE_star, D_obs = D_SWE_Tr)
  
  # - evaluate log-likelihood on 2017-2019 data (alternatively, we can look at the Mean Squared error)
  Sigma_tg <- diag((p_estT2_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg)^2)
  
  par_tb_T_SWE[i,11] <- loglik_M7_Tg(Xt_T$X_t[,50] + p_estT2_SWE$par_est$kappa, p_estT2_SWE$par_est$kappa, p_estT2_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg, rates=oos_SWE, D_obs=D_SWE_Va, P_ti=Xt_T$S_t[,148:150] + Sigma_tg)
  
  #========================= - Check stopping rule - ==================
  
  logl_beta_SWE <- -nLL_M7_S(p_estT2_SWE$par_est$x0, p_estT2_SWE$par_est$kappa, p_estT2_SWE$par_est$sigma_dg*fit_S_EU_SWE$par_est$sigma_dg, c(0,0,0), log_SWE_star, D_obs = D_SWE_Tr)
  logl_sat_SWE <- -nLL_sat(D_SWE_Tr)
  #====================================================================
  
  
  #  if((logl_beta_SWE - logl_null_SWE) >= 0.99 * (logl_sat_SWE - logl_null_SWE)){
  if(((-logl_beta_SWE + logl_null_SWE) >= 0.99 * (logl_sat_SWE - logl_null_SWE)) | abs(log_lik_is - p_estT2_SWE$log_lik) < 0.001 ){
    break
  }else{
    log_lik_is <- p_estT2_SWE$log_lik
  }
  
  print(i)
  save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PE_SWE.RData") # - Par_estimation
  #save.image("C:/Users/z3532149/Dropbox/L20 Special Issue/PE_SWE.RData")
}

# - Additional estimation step including Training + Validation
lambda_hat_SWE <- par_tb_T_SWE[which.max(par_tb_T_SWE[,'loglik']),'lambda']
x0_T_hat_SWE <- par_tb_T_SWE[which.max(par_tb_T_SWE[,'loglik']),c('X0_1', 'X0_2', 'X0_3')]
kappa_T_hat_SWE <- par_tb_T_SWE[which.max(par_tb_T_SWE[,'loglik']),c('kappa_1', 'kappa_2', 'kappa_3')]
sigma_T_hat_SWE <- par_tb_T_SWE[which.max(par_tb_T_SWE[,'loglik']),c('sigma_1', 'sigma_2', 'sigma_3')]

## - Get log_SWE* for the period 2014
log_SWE_star <- logm_xt_SWE_FT - X_matrix %*% X_filt_EU_SWE
p_est_fin_SWE <- co_asc_M7_Tg(rates=log_SWE_star, D_obs=D_SWE_FT, x0=x0_T_hat_SWE, kappa=kappa_T_hat_SWE, sigma_dg=sigma_T_hat_SWE*fit_S_EU_SWE$par_est$sigma_dg, sigma_dg_S = fit_S_EU_SWE$par_est$sigma_dg, lambda=lambda_hat_SWE) # - fit the model until 2016

x0_T_hat_SWE <- p_est_fin_SWE$par_est$x0
kappa_T_hat_SWE <- p_est_fin_SWE$par_est$kappa
sigma_T_hat_SWE <- p_est_fin_SWE$par_est$sigma_dg

pe_T_SWE <- c(lambda_hat_SWE, x0_T_hat_SWE, kappa_T_hat_SWE, sigma_T_hat_SWE)

Xt_T_SWE <- X_filt_T(x0_T_hat_SWE, kappa_T_hat_SWE, sigma_T_hat_SWE*fit_S_EU_SWE$par_est$sigma_dg, rates=log_SWE_star, D_obs = D_SWE_FT)


save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PE_SWE.RData") # - Parameter estimation and of latent states

#===================== - EM Bootstrap estimation std. err. (paired) - ===========================


{
  ### - Step 0: Get input
  n_bts <- 500 # n_bts# round(200 * qnorm(.05/16)^2,0)
  x0=fit_S_EU_SWE$par_est$x0
  kappa=fit_S_EU_SWE$par_est$kappa
  sigma_dg=fit_S_EU_SWE$par_est$sigma_dg
  Sigma_cov=fit_S_EU_SWE$par_est$Sigma_cov
  Exposures = E_S_SWE_FT
  n_BS=n_bts
  max_it=50
  tolerance_lev=0.1
  
  ### - Step 1: Create tables
  n_ages <- nrow(Exposures)
  n_years <- ncol(Exposures)
  n_factors <- length(kappa)
  X_filt_EU_bts <- array(NA, dim = c(n_factors, n_years, n_bts))
  
  D_bts <- matrix(NA, nrow=n_ages, ncol=n_years)
  n_factors <- length(kappa)
  
  par_table <- matrix(NA, n_BS, length(c(x0, kappa, sigma_dg, Sigma_cov)))
  colnames(par_table) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33')
  n_factors <- length(kappa)
  
  ### - Step 2: looping and parameter table
  
  for(i in 1:n_bts){
    
    for(t in 1:ncol(Exposures)){
      for(x in 1:nrow(Exposures)){
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp(X_filt_EU_SWE[,t] %*% X_matrix[x,])))
      }
    } 
    
    ## - 4.4) Get bootstrapped parameter estimates
    par_est_BS_i <- co_asc_EM_S(rates=log(D_bts / Exposures), D_obs=D_bts, x0, kappa, sigma_dg, Sigma_cov, max_iter=max_it, tol_lik=tolerance_lev)
    par_table[i,1:3] <- par_est_BS_i$par_est$x0
    par_table[i,4:6] <- par_est_BS_i$par_est$kappa
    par_table[i,7:12] <- c(par_est_BS_i$par_est$Sigma$sigma_11, par_est_BS_i$par_est$Sigma$sigma_21, par_est_BS_i$par_est$Sigma$sigma_22, par_est_BS_i$par_est$Sigma$sigma_31, par_est_BS_i$par_est$Sigma$sigma_32, par_est_BS_i$par_est$Sigma$sigma_33)
    X_filt_EU_bts[,,i] <- X_filt_S(par_est_BS_i$par_est$x0, par_est_BS_i$par_est$kappa, c(par_est_BS_i$par_est$Sigma$sigma_11, par_est_BS_i$par_est$Sigma$sigma_22, par_est_BS_i$par_est$Sigma$sigma_33), c(par_est_BS_i$par_est$Sigma$sigma_21, par_est_BS_i$par_est$Sigma$sigma_31, par_est_BS_i$par_est$Sigma$sigma_32), log(D_bts / Exposures), D_bts)$X_t[,2:55]
    
    print(i)
  }
}

save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_SWE.RData")

# - Tonly
{
  ### - Step 0: Get input
  n_bts <- 500 # n_bts# round(200 * qnorm(.05/16)^2,0)
  x0=fit_Tonly_SWE$par_est$x0
  kappa=fit_Tonly_SWE$par_est$kappa
  sigma_dg=fit_Tonly_SWE$par_est$sigma_dg
  Sigma_cov=fit_Tonly_SWE$par_est$Sigma_cov
  Exposures = E_SWE_FT
  n_BS=n_bts
  t_ex = 4
  max_it=50
  tolerance_lev=0.1
  
  ### - Step 1: Create tables
  n_ages <- nrow(Exposures)
  n_years <- ncol(Exposures)
  n_factors <- length(kappa)
  D_bts <- matrix(NA, nrow=n_ages, ncol=n_years)
  
  par_table_To_SWE <- matrix(NA, n_BS, length(c(x0, kappa, sigma_dg, Sigma_cov)))
  colnames(par_table_To_SWE) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33')
  res_table <- matrix(NA, n_ages, n_years)
  n_factors <- length(kappa)
  
  ### - Step 2: looping and parameter table
  
  for(i in 1:n_bts){
    
    for(t in 1:ncol(Exposures)){
      for(x in 1:nrow(Exposures)){
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp(Xt_f_Tonly_SWE[,t] %*% X_matrix[x,])))
      }
    } 
    
    ## - 4.4) Get bootstrapped parameter estimates
    par_est_BS_i <- co_asc_EM_S(rates=log(D_bts / Exposures), D_obs=D_bts, x0 = x0, kappa=kappa, sigma_dg=sigma_dg, Sigma_cov=Sigma_cov, max_iter=200, tol_lik=0.1)
    par_table_To_SWE[i,1:3] <- par_est_BS_i$par_est$x0
    par_table_To_SWE[i,4:6] <- par_est_BS_i$par_est$kappa
    par_table_To_SWE[i,7:12] <- c(par_est_BS_i$par_est$Sigma$sigma_11, par_est_BS_i$par_est$Sigma$sigma_21, par_est_BS_i$par_est$Sigma$sigma_22, par_est_BS_i$par_est$Sigma$sigma_31, par_est_BS_i$par_est$Sigma$sigma_32, par_est_BS_i$par_est$Sigma$sigma_33)
    print(i)
  }
}

save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_SWE.RData")


{
  
  x0=x0_T_hat_SWE
  kappa=kappa_T_hat_SWE
  sigma_dg=sigma_T_hat_SWE
  lambda=lambda_hat_SWE
  Exposures = E_SWE_FT
  
  max_it=200
  tolerance_lev=0.1
  
  ### - Step 1: Create tables
  n_ages <- nrow(Exposures)
  n_years <- ncol(Exposures)
  n_factors <- length(kappa)
  
  D_bts <- matrix(NA, nrow=n_ages, ncol=n_years)
  
  par_table_T_SWE <- matrix(NA, n_bts, length(c(x0, kappa, sigma_dg)))
  colnames(par_table_T_SWE) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), sprintf("sigma_%d", c(1:n_factors)))
  
  for(i in 1:n_bts){
    
    for(t in 1:ncol(Exposures)){
      for(x in 1:nrow(Exposures)){
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp((X_filt_EU_SWE[,t] + Xt_T_SWE$X_t[,t+1]) %*% X_matrix[x,])))
      }
    } 
    
    ## - 4.4) Get bootstrapped parameter estimates
    par_est_BS_i <- co_asc_EM_T(rates=log(D_bts / Exposures) - X_matrix %*% X_filt_EU_bts[,,i], D_obs=D_bts, x0 = x0, kappa=kappa, sigma_dg=sigma_dg, sigma_dg_S = par_table[i,c(7,9,12)], lambda=lambda, max_iter=200, tol_lik=0.1)
    
    par_table_T_SWE[i,1:3] <- par_est_BS_i$par_est$x0
    par_table_T_SWE[i,4:6] <- par_est_BS_i$par_est$kappa
    par_table_T_SWE[i,7:9] <- par_est_BS_i$par_est$sigma
    
    print(i)
  }
}
save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_SWE.RData")


#===================== - Analysis for paper - ===========================

#================== - Goodness of fit (in sample and out of sample) - ===============

X_filt_tg_SWE <- Xt_T_SWE$X_t[,2:55]
colnames(X_filt_tg_SWE) <- c(1961:2014)

# - Model comparison
## - In sample

### - likely not the case to display the results for the Source method
### - RMSE
logm_xt_SWE_isM_hat <- X_matrix %*% (X_filt_EU_SWE + X_filt_tg_SWE)
logm_xt_SWE_isT_hat <- X_matrix %*% Xt_f_Tonly_SWE
#logm_xt_SWE_isS_hat <- X_matrix %*% X_filt_EU_SWE

RMSE_SWE_isM <- sqrt(sum((logm_xt_SWE_isM_hat - logm_xt_SWE_FT[,1:54])^2))
RMSE_SWE_isT <- sqrt(sum((logm_xt_SWE_isT_hat - logm_xt_SWE_FT[,1:54])^2))
#RMSE_SWE_isS <- sqrt(sum((logm_xt_SWE_isS_hat - logm_xt_SWE_FT[,1:54])^2))

wRMSE_SWE_isM <- sqrt(sum(E_SWE[,1:54] * (logm_xt_SWE_isM_hat - logm_xt_SWE_FT[,1:54])^2) / sum(E_SWE[,1:54]))
wRMSE_SWE_isT <- sqrt(sum(E_SWE[,1:54] * (logm_xt_SWE_isT_hat - logm_xt_SWE_FT[,1:54])^2) / sum(E_SWE[,1:54]))
#wRMSE_SWE_isS <- sqrt(sum(E_SWE[,1:54] * (logm_xt_SWE_isS_hat - logm_xt_SWE_FT[,1:54])^2) / sum(E_SWE[,1:54]))

## - Out sample
#Xt_SWE_Sprj <- outer(fit_S_EU_SWE$par_est$kappa, 1:5) + X_filt_EU_SWE[,'2014']
Xt_SWE_Mprj <- outer(kappa_T_hat_SWE+fit_S_EU_SWE$par_est$kappa, 1:5) + (X_filt_EU_SWE[,'2014']+X_filt_tg_SWE[,'2014'])
Xt_SWE_Tprj <- outer(fit_Tonly_SWE$par_est$kappa, 1:5) + Xt_f_Tonly_SWE[,'2014']

### - RMSE
logm_xt_SWE_osM_hat <- X_matrix %*% Xt_SWE_Mprj
logm_xt_SWE_osT_hat <- X_matrix %*% Xt_SWE_Tprj
#logm_xt_SWE_osS_hat <- X_matrix %*% Xt_SWE_Sprj

RMSE_SWE_osM <- sqrt(sum((logm_xt_SWE_osM_hat - logm_xt_SWE[,55:59])^2))
RMSE_SWE_osT <- sqrt(sum((logm_xt_SWE_osT_hat - logm_xt_SWE[,55:59])^2))
#RMSE_SWE_osS <- sqrt(sum((logm_xt_SWE_osS_hat - logm_xt_SWE[,55:59])^2))

wRMSE_SWE_osM <- sqrt(sum(E_SWE[,55:59] * (logm_xt_SWE_osM_hat - logm_xt_SWE[,55:59])^2) / sum(E_SWE[,55:59]))
wRMSE_SWE_osT <- sqrt(sum(E_SWE[,55:59] * (logm_xt_SWE_osT_hat - logm_xt_SWE[,55:59])^2) / sum(E_SWE[,55:59]))
#wRMSE_SWE_osS <- sqrt(sum(E_SWE[,55:59] * (logm_xt_SWE_osS_hat - logm_xt_SWE[,55:59])^2) / sum(E_SWE[,55:59]))

# - Plots for reporting results
## - log q-rates by years 2002 and 2014
par(mfrow=c(5,3), mar = c(4.5,4,1,0.5))


plot(c(60:95), log((1-exp(-Dm_Src_SWE / Em_Src_SWE))[,'2002']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='2002')
lines(c(60:95), log(1-exp(-exp(X_filt_EU_SWE[,'2002'] %*% t(X_matrix)))) , lwd=2)
legend('topleft', legend=c('Empirical', "Fitted"), pch=c(1,NA), lty=c(NA,1), lwd=c(NA,2), col=c("black", 'black'), bty='n')

plot(c(60:95), log((1-exp(-Dm_Src_SWE / Em_Src_SWE))[,'2012']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='2012')
lines(c(60:95), log(1-exp(-exp(X_filt_EU_SWE[,'2012'] %*% t(X_matrix)))) , lwd=2)
legend('topleft', legend=c('Empirical', "Fitted"), pch=c(1,NA), lty=c(NA,1), lwd=c(NA,2), col=c("black", 'black'), bty='n')

plot(c(60:95), log((1-exp(-Dm_Src_SWE / Em_Src_SWE))[,'2018']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='2018')
Xt_EU_SWE_Sprj <- outer(fit_S_EU_SWE$par_est$kappa, 1:5) + X_filt_EU_SWE[,'2014']
lines(c(60:95), log(1-exp(-exp(Xt_EU_SWE_Sprj[,4] %*% t(X_matrix)))), lwd=2)
legend('topleft', legend=c('Empirical', "Fitted"), pch=c(1,NA), lty=c(NA,1), lwd=c(NA,2), col=c("black", 'black'), bty='n')

plot(c(60:95), log((1-exp(-D_SWE / E_SWE))[,'2002']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='Italy, 2002')
lines(c(60:95), log(1-exp(-exp((X_filt_EU_SWE[,'2002'] + X_filt_tg_SWE[,'2002']) %*% t(X_matrix)) )), lwd=2)
lines(c(60:95), log(1-exp(-exp((Xt_f_Tonly_SWE[,'2002'] %*% t(X_matrix))))), lwd=2, lty=2, col='grey')
legend('topleft', legend=c('Empirical', "L1-Reg","Tonly"), pch=c(1,NA,NA), lty=c(NA,1,2), lwd=c(NA,2,2), col=c("black", 'black', 'grey'), bty='n')

plot(c(60:95), log((1-exp(-D_SWE / E_SWE))[,'2012']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='Italy, 2012')
lines(c(60:95), log(1-exp(-exp((X_filt_EU_SWE[,'2012'] + X_filt_tg_SWE[,'2012']) %*% t(X_matrix)) )), lwd=2)
lines(c(60:95), log(1-exp(-exp((Xt_f_Tonly_SWE[,'2012'] %*% t(X_matrix))))), lwd=2, lty=2, col='grey')
legend('topleft', legend=c('Empirical', "L1-Reg","Tonly"), pch=c(1,NA,NA), lty=c(NA,1,2), lwd=c(NA,2,2), col=c("black", 'black', 'grey'), bty='n')

plot(c(60:95), log((1-exp(-D_SWE / E_SWE))[,'2018']), cex=0.75, ylab='log(q)', xlab='Age', pch=1, main='Italy, 2018')
lines(c(60:95), log(1-exp(-exp(Xt_SWE_Mprj[,4] %*% t(X_matrix)))), lwd=2)
lines(c(60:95), log(1-exp(-exp(Xt_SWE_Tprj[,4] %*% t(X_matrix)))), lwd=2, lty=2, col='grey')
legend('topleft', legend=c('Empirical', "L1-Reg","Tonly"), pch=c(1,NA,NA), lty=c(NA,1,2), lwd=c(NA,2,2), col=c("black", 'black', 'grey'), bty='n')


## - k_t factor
par(mfrow=c(4,3), mar = c(4.5,4,1,0.5))
plot(c(1961:2014), X_filt_EU_SWE[1,], cex=0.75, ylim=c(-3.2,-2.1), ylab='kappa1_t', xlab='Year')
points(c(1961:2014), X_filt_EU_SWE[1, ] + X_filt_tg_SWE[1,], pch=16, cex=0.75)
points(c(1961:2014), Xt_f_Tonly_SWE[1,], pch=16, cex=0.75, col='grey')
legend('bottomleft', legend=c("Source", "Tonly", "L1-Reg"), pch=c(1,16,16), col=c("black", 'grey', 'black'), bty='n')

plot(c(1961:2014), X_filt_EU_SWE[2,], cex=0.75, ylim=c(0.90,1.25), ylab='kappa2_t', xlab='Year')
points(c(1961:2014), X_filt_EU_SWE[2, ] + X_filt_tg_SWE[2,], pch=16, cex=0.75)
points(c(1961:2014), Xt_f_Tonly_SWE[2,], pch=16, cex=0.75, col='grey')
legend('bottomright', legend=c("Source", "Tonly", "L1-Reg"), pch=c(1,16,16), col=c("black", 'grey', 'black'), bty='n')

plot(c(1961:2014), X_filt_EU_SWE[3,], cex=0.75, ylab='kappa3_t', xlab='Year')
points(c(1961:2014), X_filt_EU_SWE[3, ] + X_filt_tg_SWE[3,], pch=16, cex=0.75)
points(c(1961:2014), Xt_f_Tonly_SWE[3,], pch=16, cex=0.75, col='grey')
legend('bottomright', legend=c("Source", "Tonly", "L1-Reg"), pch=c(1,16,16), col=c("black", 'grey', 'black'), bty='n')


## - Empirical vs fitted log(q) rates by age
par(mfrow=c(1,2), mar = c(4.5,4,1,0.5))
rownames(X_matrix) <- AgeRange

plot(c(1961:2014),log((1-exp(-Dm_Src_SWE / Em_Src_SWE))['65',1:54]), pch=1, cex=0.5, xlab='Year', ylab='log(q) rates', main="Italy, Age 65", ylim=c(-4.6,-3.3))
points(c(1961:2014),log((1-exp(-D_SWE / E_SWE))['65',1:54]), pch=16, cex=0.5)
lines(c(1961:2014), log(1-exp(-exp(X_filt_EU_SWE[1,] + X_filt_EU_SWE[2,] * X_matrix['65',2] + X_filt_EU_SWE[3,] * X_matrix['65',3]))), lty=2, lwd=1)
lines(c(1961:2014), log(1-exp(-exp(X_filt_EU_SWE[1,] + X_filt_tg_SWE[1,] + (X_filt_EU_SWE[2,] + X_filt_tg_SWE[2,]) * X_matrix['65',2] + (X_filt_EU_SWE[3,] + X_filt_tg_SWE[3,]) * X_matrix['65',3]))), lty=1, lwd=2)
lines(c(1961:2014), log(1-exp(-exp(Xt_f_Tonly_SWE[1,] + Xt_f_Tonly_SWE[2,] * X_matrix['65',2] + Xt_f_Tonly_SWE[3,] * X_matrix['65',3]))), lty=2, lwd=2, col='grey')

plot(c(1961:2014),log((1-exp(-Dm_Src_SWE / Em_Src_SWE))['85',1:54]), pch=1, cex=0.5, xlab='Year', ylab='log(q) rates', main="Italy, Age 85", ylim=c(-2.4,-1.7))
points(c(1961:2014),log((1-exp(-D_SWE / E_SWE))['85',1:54]), pch=16, cex=0.5)
lines(c(1961:2014), log(1-exp(-exp(X_filt_EU_SWE[1,] + X_filt_EU_SWE[2,] * X_matrix['85',2] + X_filt_EU_SWE[3,] * X_matrix['85',3]))), lty=2, lwd=1)
lines(c(1961:2014), log(1-exp(-exp(X_filt_EU_SWE[1,] + X_filt_tg_SWE[1,] + (X_filt_EU_SWE[2,] + X_filt_tg_SWE[2,]) * X_matrix['85',2] + (X_filt_EU_SWE[3,] + X_filt_tg_SWE[3,]) * X_matrix['85',3]))), lty=1, lwd=2)
lines(c(1961:2014), log(1-exp(-exp(Xt_f_Tonly_SWE[1,] + Xt_f_Tonly_SWE[2,] * X_matrix['85',2] + Xt_f_Tonly_SWE[3,] * X_matrix['85',3]))), lty=2, lwd=2, col='grey')



# - Option 1: No stochastic state

## Current age
age0 <- 60
# Average age used in CBD centering
xbar <- mean(AgeRange)
# Projection horizon
H <- 36
# Number of bootstrap replicates
B <- n_bts
M <- 1000


## - Data and year range specific to country
year_SWE <- 1961:2014

data_SWE <- logm_xt_SWE[,1:54]

range_EU_SWE <- 1:54



# - Storage
surv_all_m_PU <- array(NA, dim = c(B, M, H))
annfact_m05_PU <- matrix(NA, nrow=B, ncol=M)
annfact_m01_PU <- matrix(NA, nrow=B, ncol=M)

surv_all_To_PU <- array(NA, dim = c(B, M, H))
annfact_To05_PU <- matrix(NA, B,M)
annfact_To01_PU <- matrix(NA, B,M)



for(b in 1:n_bts){
  
  Xt_f_Tonly_SWE_s <- X_filt_S(par_table_To_SWE[b,1:3], par_table_To_SWE[b,4:6], par_table_To_SWE[b,c(7,9,12)], par_table_To_SWE[b,c(8,10,11)], data_SWE, D_obs = D_SWE_FT)
  Xt_f_Tonly_SWE_s <- Xt_f_Tonly_SWE_s$X_t[,2:55]
  colnames(Xt_f_Tonly_SWE_s) <- year_SWE
  
  # - Filtering with L1 method
  X_filt_tg_SWE_s <- X_filt_T(par_table_T_SWE[b,1:3], par_table_T_SWE[b,4:6], par_table_T_SWE[b,7:9]*par_table[b,c(7,9,12)], rates=log_SWE_star, D_obs = D_SWE_FT)$X_t[,2:55]
  X_filt_tg_SWE_s <- X_filt_tg_SWE_s + X_filt_EU_bts[,range_EU_SWE,b]
  colnames(X_filt_tg_SWE_s) <- year_SWE
  
  SigmaM_hat <- diag((par_table_T_SWE[b,7:9]*par_table[b,c(7,9,12)])^2)
  
  SigmaS_hat <- matrix(c(
    par_table[b,7]^2, par_table[b,8],   par_table[b,10],
    par_table[b,8],   par_table[b,9]^2, par_table[b,11],
    par_table[b,10],  par_table[b,11],  par_table[b,12]^2), 3, 3)
  
  SigmaTo_hat <- matrix(c(
    par_table_To_SWE[b,7]^2, par_table_To_SWE[b,8],   par_table_To_SWE[b,10],
    par_table_To_SWE[b,8],   par_table_To_SWE[b,9]^2, par_table_To_SWE[b,11],
    par_table_To_SWE[b,10],  par_table_To_SWE[b,11],  par_table_To_SWE[b,12]^2), 3, 3)
  
  for(m in 1:M){
    
    
    ########################################################
    # STEP 2: Simulate future kappas
    ########################################################
    etaM  <- mvrnorm(H, mu = c(0,0,0), Sigma = SigmaM_hat)# + SigmaS_hat)
    etaTo <- mvrnorm(H, mu = c(0,0,0), Sigma = SigmaTo_hat)
    
    for(cum in 2:H){
      etaM[cum,] <- etaM[cum,] + etaM[cum-1,]
      etaTo[cum,] <- etaTo[cum,] + etaTo[cum-1,]
    }
    
    kappaM_SWE <- X_filt_tg_SWE_s[,'2014'] + outer((par_table_T_SWE[b,4:6] + par_table[b,4:6]), 1:H) + t(etaM)
    
    kappaTo_SWE <- Xt_f_Tonly_SWE_s[,'2014'] + outer(par_table_To_SWE[b,4:6], 1:H) + t(etaTo)
    
    ########################################################
    # STEP 3: Construct q-rates
    ########################################################
    
    logM_q <- rowSums(t(kappaM_SWE) * X_matrix)
    pvecM_SWE <- exp(-exp(logM_q))
    
    logTo_q <- rowSums(t(kappaTo_SWE) * X_matrix)
    pvecTo_SWE <- exp(-exp(logTo_q))
    
    ########################################################
    # STEP 4: Cohort survival curve
    ########################################################
    
    surv_all_m_PU[b,m,] <- cumprod(pvecM_SWE)
    annfact_m05_PU[b,m] <- sum(surv_all_m_PU[b,m,] / (1.05^c(1:H)))
    annfact_m01_PU[b,m] <- sum(surv_all_m_PU[b,m,] / (1.01^c(1:H)))
    
    surv_all_To_PU[b,m,] <- cumprod(pvecTo_SWE)
    annfact_To05_PU[b,m] <- sum(surv_all_To_PU[b,m,] / (1.05^c(1:H)))
    annfact_To01_PU[b,m] <- sum(surv_all_To_PU[b,m,] / (1.01^c(1:H)))
    
    
  }
  
}

round(mean(annfact_To01_PU),2)
#round(sd(annfact_To01_PU),2)
round(mean(annfact_m01_PU),2)
#round(sd(annfact_m01_PU),2)

round(mean(annfact_To05_PU),2)
#round(sd(annfact_To05_PU),2)
round(mean(annfact_m05_PU),2)
#round(sd(annfact_m05_PU),2)

# - Variance decomposition
round(sd(rowMeans(annfact_To01_PU))*100,2)
round(sd(rowMeans(annfact_m01_PU))*100,2)
round(sd(rowMeans(annfact_To05_PU))*100,2)
round(sd(rowMeans(annfact_m05_PU))*100,2)


save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/Fin_SWE.RData")


# Mean survival curve
surv_mean_m_PU <- apply(surv_all_m_PU, 3, mean)
# 95% intervals
surv_lower_m_PU <- apply(surv_all_m_PU, 3, quantile, 0.025)
surv_upper_m_PU <- apply(surv_all_m_PU, 3, quantile, 0.975)
# Mean survival curve
surv_mean_To_PU <- apply(surv_all_To_PU, 3, mean)
# 95% intervals
surv_lower_To_PU <- apply(surv_all_To_PU, 3, quantile, 0.025)
surv_upper_To_PU <- apply(surv_all_To_PU, 3, quantile, 0.975)

#surv_mat_m_PU <- surv_mat_To_PU <- surv_all_To_PU <- surv_all_m_PU <- NULL

#======= - Get empirical rates - =======
q_emp <- 1-exp(-exp(logm_xt_SWE))
age0  <- 60
year0 <- 2015
ages  <- as.numeric(rownames(q_emp))
years <- as.numeric(colnames(q_emp))
i_age  <- which(ages  == age0)
i_year <- which(years == year0)
n <- min(nrow(q_emp) - i_age + 1, ncol(q_emp) - i_year + 1)
q_cohort <- sapply(0:(n-1), function(h) q_emp[i_age+h, i_year+h])
surv_emp <- c(1, cumprod(1 - q_cohort))


############################################################
# PLOT
############################################################

plot(60:95, c(1,surv_mean_m_PU[1:35]), type = "l", ylim = c(0,1), xlab = "Age", ylab = "Cohort S(t)", main='Italy')
lines(60:95, c(1,surv_lower_m_PU[1:35]), lty = 2)
lines(60:95, c(1,surv_upper_m_PU[1:35]), lty = 2)
lines(60:95, c(1,surv_mean_To_PU[1:35]), col='grey')
lines(60:95, c(1,surv_lower_To_PU[1:35]), lty = 2, col='grey')
lines(60:95, c(1,surv_upper_To_PU[1:35]), lty = 2, col='grey')
legend('bottomleft', legend=c('Empirical', "Fitted L1-Reg","Fitted Tonly"), pch=c(1,NA,NA), lty=c(NA,1,2), lwd=c(NA,2,2), col=c("black", 'black', 'grey'), bty='n')

lines(60:95, c(1,surv_mean_m_PUa[1:35]), lty=1, col='red')
lines(60:95, c(1,surv_lower_m_PUa[1:35]), lty = 3, col='red')
lines(60:95, c(1,surv_upper_m_PUa[1:35]), lty = 3, col='red')
lines(60:95, c(1,surv_mean_To_PUa[1:35]), col='palevioletred')
lines(60:95, c(1,surv_lower_To_PUa[1:35]), lty = 3, col='palevioletred')
lines(60:95, c(1,surv_upper_To_PUa[1:35]), lty = 3, col='palevioletred')


