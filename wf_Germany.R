source("Poisson0.R")

# - Load Germany 
D_GER <- readHMDweb(CNTRY = 'DEUTNP', item = "Deaths_1x1", username = username, password = password)
# Exposures
E_GER <- readHMDweb(CNTRY = 'DEUTNP', item = "Exposures_1x1", username = username, password = password)

# Keep relevant columns
Dm_GER <- D_GER[, c("Year", "Age", "Male")]
Em_GER <- E_GER[, c("Year", "Age", "Male")]

Dm_GER <- subset(Dm_GER, Age  >= age_range[1] & Age <= age_range[2] & Year >= 1990 & Year <= 2019)
# restrict exposures
Em_GER <- subset(Em_GER, Age  >= age_range[1] & Age <= age_range[2] & Year >= 1990 & Year <= 2019)

# create matrices
Dm_GER <- xtabs(Male ~ Age + Year, data = Dm_GER)
Em_GER <- xtabs(Male ~ Age + Year, data = Em_GER)

D_GER <- as.matrix(Dm_GER)
E_GER <- as.matrix(Em_GER)

# - Get log rates
mum_xt_GER <- D_GER / E_GER
qm_xt_GER <- 1 - exp(-mum_xt_GER)
logm_xt_GER <- log(mum_xt_GER)

# - Get source data excluding Germany
Dm_Src_GER <- Dm_EU
Em_Src_GER <- Em_EU

# - Source for GER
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
d_1961_S_GER <- Dm_Src_GER[,'1961']
E_1961_S_GER <- Em_Src_GER[,'1961']
m_1961_S_GER <- d_1961_S_GER / E_1961_S_GER
q_1961_S_GER <- 1 - exp(-m_1961_S_GER)
logm_1961_S_GER <- log(m_1961_S_GER)

df_1961_GER <- data.frame(y_var = logm_1961_S_GER, x_var = X_matrix[,2:3])
fit_y0 <- lm(y_var ~ x_var.1 + x_var.2, data=df_1961_GER)

## - Fit the model (data from 1990 to 2014)
mum_xt_S_GER <- Dm_Src_GER / Em_Src_GER
qm_xt_S_GER <- 1 - exp(-mum_xt_S_GER)
logm_xt_S_GER <- log(mum_xt_S_GER)

# - Training set (1990-2009)
logm_xt_S_GER_Tr <- logm_xt_S_GER[,1:49]
logm_xt_S_GER_Va <- logm_xt_S_GER[,50:54]
logm_xt_S_GER_FT <- logm_xt_S_GER[,1:54] # - Full dataset for training
logm_xt_S_GER_Te <- logm_xt_S_GER[,55:59]
logm_xt_GER_Tr <- logm_xt_GER[,1:20]
logm_xt_GER_Va <- logm_xt_GER[,21:25]
logm_xt_GER_FT <- logm_xt_GER[,1:25]
logm_xt_GER_Te <- logm_xt_GER[,26:30]

D_S_GER_Tr <- Dm_Src_GER[,1:49]
E_S_GER_Tr <- Em_Src_GER[,1:49]
D_S_GER_Va <- Dm_Src_GER[,50:54]
D_S_GER_FT <- Dm_Src_GER[,1:54] # - Full dataset for training
E_S_GER_FT <- Em_Src_GER[,1:54] # - Full dataset for training
D_S_GER_Te <- Dm_Src_GER[,55:59]
D_GER_Tr <- D_GER[,1:20]
E_GER_Tr <- E_GER[,1:20]
D_GER_Va <- D_GER[,21:25]
D_GER_FT <- D_GER[,1:25]
E_GER_FT <- E_GER[,1:25]
D_GER_Te <- D_GER[,26:30]


fit_S_EU_GER <- co_asc_M7_S(rates=logm_xt_S_GER_FT, D_obs=D_S_GER_FT, x0=fit_y0$coefficients)
X_filt_EU_GER <- X_filt_S(fit_S_EU_GER$par_est$x0, fit_S_EU_GER$par_est$kappa, fit_S_EU_GER$par_est$sigma_dg, fit_S_EU_GER$par_est$Sigma_cov, logm_xt_S_GER_FT, D_obs=D_S_GER_FT)$X_t[,2:55]
colnames(X_filt_EU_GER) <- 1961:2014
X_filt_EU_GER_Tr <- X_filt_EU_GER[,1:49]

# - Tonly case
# - Fit the model using the target data only
## - Target only (use the same function as for the source dataset)
fit_Tonly_GER <- co_asc_M7_S(rates=logm_xt_GER_FT, D_obs=D_GER_FT, x0=fit_y0$coefficients, kappa=fit_S_EU_GER$par_est$kappa, sigma_dg = fit_S_EU_GER$par_est$sigma_dg)
X_filt_Tonly_full_GER <- X_filt_S(fit_Tonly_GER$par_est$x0, fit_Tonly_GER$par_est$kappa, fit_Tonly_GER$par_est$sigma_dg, fit_Tonly_GER$par_est$Sigma_cov, logm_xt_GER_FT, D_obs=D_GER_FT)
Xt_f_Tonly_GER <- X_filt_Tonly_full_GER$X_t[,2:26]
colnames(Xt_f_Tonly_GER) <- c(1990:2014)


#=========================== - Estimate parameters using methodology - =========================

## - Germany

# - Use the methodology
##  - Step 1: find lambda_max
# - loglikelihood function for the Tonly to be used to compute the max lambda parameter
logl_Tonly_GER <- -nLL_M7_S(fit_Tonly_GER$par_est$x0, fit_Tonly_GER$par_est$kappa, cov2par(c(fit_Tonly_GER$par_est$sigma_dg^2, fit_Tonly_GER$par_est$Sigma_cov))$dg_l_Sigma_chol, cov2par(c(fit_Tonly_GER$par_est$sigma_dg^2, fit_Tonly_GER$par_est$Sigma_cov))$odg_Sigma_chol, logm_xt_GER_Tr, D_obs = D_GER_Tr)

## - find the reduced (or null) model (i.e. the model for which neither X(0) or kappa are estimated, and are set to the source values)
#fit_red_GER = co_asc_M7_S_red(rates=logm_xt_GER_Tr, D_obs=D_GER_Tr, x0=fit_S_EU_GER$par_est$x0, kappa = fit_S_EU_GER$par_est$kappa)

logl_null_GER <- -nLL_M7_S(fit_S_EU_GER$par_est$x0, fit_S_EU_GER$par_est$kappa, log(fit_S_EU_GER$par_est$sigma_dg), c(0,0,0), logm_xt_GER_Tr, D_obs = D_GER_Tr)

lambda_max_GER <- logl_Tonly_GER - logl_null_GER

## - Step 2: Get the lambda path
lambda_set_GER <- lambda_max_GER * (0.0001 ^ (c(1:100) / 100))

log_GER_star <- logm_xt_GER_Tr - X_matrix %*% X_filt_EU_GER_Tr[,30:49]
# - Get unrestricted model (just for comparison), using warm starting values
fit_t2_unr_GER <- co_asc_M7_Tg(rates=log_GER_star, D_obs = D_GER_Tr, x0=(fit_Tonly_GER$par_est$x0 - fit_S_EU_GER$par_est$x0), kappa=(fit_Tonly_GER$par_est$kappa - fit_S_EU_GER$par_est$kappa), sigma_dg=(fit_Tonly_GER$par_est$sigma_dg/fit_S_EU_GER$par_est$sigma_dg), sigma_dg_S = fit_S_EU_GER$par_est$sigma_dg, lambda=0)
Xt_T_GER <- X_filt_T(fit_t2_unr_GER$par_est$x0, fit_t2_unr_GER$par_est$kappa, fit_t2_unr_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg, rates=log_GER_star, D_obs = D_GER_Tr)
Xt_filt_T_GER <- Xt_T_GER$X_t[,2:21]
colnames(Xt_filt_T_GER) <- c(1990:2009)

# - Flag on the addition of the additional correlation matrix - maybe take the Difference in mortality rates
## - Project ahead values of X(t) for source
Xt_EU_GER_prj <- outer(fit_S_EU_GER$par_est$kappa, 1:5) + X_filt_EU_GER_Tr[,'2009']
Xt_GER_prj <- outer(fit_t2_unr_GER$par_est$kappa, 1:5) + X_filt_EU_GER_Tr[,'2009']

# - Create the validation dataset for calculation of the out of sample loglikelihood
oos_GER <- logm_xt_GER_Va - X_matrix %*% Xt_EU_GER_prj

Sigma_tg <- diag((fit_t2_unr_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg)^2)

logl_outosample_GER <- loglik_M7_Tg(Xt_GER_prj[,1], fit_t2_unr_GER$par_est$kappa, fit_t2_unr_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg, rates=oos_GER, D_obs=D_GER_Va, P_ti=Xt_T_GER$S_t[,61:63] + Sigma_tg)

# - fit males target dataset
log_lik_vec_GER <- rep(0, 100)
par_tb_T_GER <- matrix(NA, 100, 11)
colnames(par_tb_T_GER) <- c('lambda', 'X0_1', "X0_2", "X0_3", 'kappa_1', 'kappa_2', 'kappa_3', 'sigma_1', 'sigma_2', 'sigma_3', 'loglik')

p_estT2_GER <- co_asc_M7_Tg(rates=log_GER_star, D_obs = D_GER_Tr, x0=(fit_Tonly_GER$par_est$x0 - fit_S_EU_GER$par_est$x0), kappa=(fit_Tonly_GER$par_est$kappa - fit_S_EU_GER$par_est$kappa), sigma_dg=(fit_Tonly_GER$par_est$sigma_dg/fit_S_EU_GER$par_est$sigma_dg), sigma_dg_S = fit_S_EU_GER$par_est$sigma_dg, lambda=lambda_max_GER)

i <- 0
log_lik_is <- 0

for(lambda in lambda_set_GER){
  i <- i+1
  
  # - Report lambda
  par_tb_T_GER[i,1] <- lambda
  # - Estimate the model in sample based on the values of lambda
  p_estT2_GER <- co_asc_M7_Tg(rates=log_GER_star, D_obs = D_GER_Tr, x0=p_estT2_GER$par_est$x0, kappa=p_estT2_GER$par_est$kappa, sigma_dg=p_estT2_GER$par_est$sigma_dg, sigma_dg_S = fit_S_EU_GER$par_est$sigma_dg, lambda=lambda) # - fit the model until 2016
  
  # - Report the parameters
  par_tb_T_GER[i,2:4] <- p_estT2_GER$par_est$x0
  par_tb_T_GER[i,5:7] <- p_estT2_GER$par_est$kappa
  par_tb_T_GER[i,8:10] <- p_estT2_GER$par_est$sigma_dg
  
  # - Take the filtered values of the latent factor
  Xt_T <- X_filt_T(p_estT2_GER$par_est$x0, p_estT2_GER$par_est$kappa, p_estT2_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg, rates=log_GER_star, D_obs = D_GER_Tr)
  
  # - evaluate log-likelihood on 2017-2019 data (alternatively, we can look at the Mean Squared error)
  Sigma_tg <- diag((p_estT2_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg)^2)
  
  par_tb_T_GER[i,11] <- loglik_M7_Tg(Xt_T$X_t[,21] + p_estT2_GER$par_est$kappa, p_estT2_GER$par_est$kappa, p_estT2_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg, rates=oos_GER, D_obs=D_GER_Va, P_ti=Xt_T$S_t[,61:63] + Sigma_tg)
  
  #========================= - Check stopping rule - ==================
  
  logl_beta_GER <- -nLL_M7_S(p_estT2_GER$par_est$x0, p_estT2_GER$par_est$kappa, p_estT2_GER$par_est$sigma_dg*fit_S_EU_GER$par_est$sigma_dg, c(0,0,0), log_GER_star, D_obs = D_GER_Tr)
  logl_sat_GER <- -nLL_sat(D_GER_Tr)
  
  #====================================================================
  
  
  #  if((logl_beta_GER - logl_null_GER) >= 0.99 * (logl_sat_GER - logl_null_GER)){
  if(((-logl_beta_GER + logl_null_GER) >= 0.99 * (logl_sat_GER - logl_null_GER)) | abs(log_lik_is - p_estT2_GER$log_lik) < 0.001 ){
    break
  }else{
    log_lik_is <- p_estT2_GER$log_lik
  }
  
  print(i)
  save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PE_GER.RData") # - Par_estimation
  #save.image("C:/Users/z3532149/Dropbox/L20 Special Issue/Analysis_CMI.RData")
}

lambda_hat_GER <- par_tb_T_GER[which.max(par_tb_T_GER[,'loglik']),'lambda']

# - Additional estimation step including Training + Validation
lambda_hat_GER <- par_tb_T_GER[which.max(par_tb_T_GER[,'loglik']),'lambda']
x0_T_hat_GER <- par_tb_T_GER[which.max(par_tb_T_GER[,'loglik']),c('X0_1', 'X0_2', 'X0_3')]
kappa_T_hat_GER <- par_tb_T_GER[which.max(par_tb_T_GER[,'loglik']),c('kappa_1', 'kappa_2', 'kappa_3')]
sigma_T_hat_GER <- par_tb_T_GER[which.max(par_tb_T_GER[,'loglik']),c('sigma_1', 'sigma_2', 'sigma_3')]

## - Get log_GER* for the period 2014
log_GER_star <- logm_xt_GER_FT - X_matrix %*% X_filt_EU_GER[,30:54]
p_est_fin_GER <- co_asc_M7_Tg(rates=log_GER_star, D_obs=D_GER_FT, x0=x0_T_hat_GER, kappa=kappa_T_hat_GER, sigma_dg=sigma_T_hat_GER, sigma_dg_S = fit_S_EU_GER$par_est$sigma_dg, lambda=lambda_hat_GER) # - fit the model until 2016

x0_T_hat_GER <- p_est_fin_GER$par_est$x0
kappa_T_hat_GER <- p_est_fin_GER$par_est$kappa
sigma_T_hat_GER <- p_est_fin_GER$par_est$sigma_dg

pe_T_GER <- c(lambda_hat_GER, x0_T_hat_GER, kappa_T_hat_GER, sigma_T_hat_GER)

Xt_T_GER <- X_filt_T(x0_T_hat_GER, kappa_T_hat_GER, sigma_T_hat_GER*fit_S_EU_GER$par_est$sigma_dg, rates=log_GER_star, D_obs = D_GER_FT)
save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PE_GER.RData") # - Par_estimation

#===================== - Analysis for paper - ===========================

#================== - Goodness of fit (in sample and out of sample) - ===============

X_filt_tg_GER <- Xt_T_GER$X_t[,2:26]
colnames(X_filt_tg_GER) <- c(1990:2014)

# - Model comparison
## - In sample

### - likely not the case to display the results for the Source method
### - RMSE
logm_xt_GER_isM_hat <- X_matrix %*% (X_filt_EU_GER[,30:54] + X_filt_tg_GER)
logm_xt_GER_isT_hat <- X_matrix %*% Xt_f_Tonly_GER
#logm_xt_GER_isS_hat <- X_matrix %*% X_filt_EU_GER[,30:54]

RMSE_GER_isM <- sqrt(sum((logm_xt_GER_isM_hat - logm_xt_GER_FT[,1:25])^2))
RMSE_GER_isT <- sqrt(sum((logm_xt_GER_isT_hat - logm_xt_GER_FT[,1:25])^2))
#RMSE_GER_isS <- sqrt(sum((logm_xt_GER_isS_hat - logm_xt_GER_FT[,1:25])^2))

wRMSE_GER_isM <- sqrt(sum(E_GER[,1:25] * (logm_xt_GER_isM_hat - logm_xt_GER_FT[,1:25])^2) / sum(E_GER[,1:25]))
wRMSE_GER_isT <- sqrt(sum(E_GER[,1:25] * (logm_xt_GER_isT_hat - logm_xt_GER_FT[,1:25])^2) / sum(E_GER[,1:25]))
#wRMSE_GER_isS <- sqrt(sum(E_GER[,1:25] * (logm_xt_GER_isS_hat - logm_xt_GER_FT[,1:25])^2) / sum(E_GER[,1:25]))

## - Out sample
Xt_GER_Sprj <- outer(fit_S_EU_GER$par_est$kappa, 1:5) + X_filt_EU_GER[,'2014']
Xt_GER_Mprj <- outer(kappa_T_hat_GER+fit_S_EU_GER$par_est$kappa, 1:5) + (X_filt_EU_GER[,'2014']+X_filt_tg_GER[,'2014'])
Xt_GER_Tprj <- outer(fit_Tonly_GER$par_est$kappa, 1:5) + Xt_f_Tonly_GER[,'2014']

### - RMSE
logm_xt_GER_osM_hat <- X_matrix %*% Xt_GER_Mprj
logm_xt_GER_osT_hat <- X_matrix %*% Xt_GER_Tprj
logm_xt_GER_osS_hat <- X_matrix %*% Xt_GER_Sprj

RMSE_GER_osM <- sqrt(sum((logm_xt_GER_osM_hat - logm_xt_GER[,26:30])^2))
RMSE_GER_osT <- sqrt(sum((logm_xt_GER_osT_hat - logm_xt_GER[,26:30])^2))
RMSE_GER_osS <- sqrt(sum((logm_xt_GER_osS_hat - logm_xt_GER[,26:30])^2))

wRMSE_GER_osM <- sqrt(sum(E_GER[,26:30] * (logm_xt_GER_osM_hat - logm_xt_GER[,26:30])^2) / sum(E_GER[,26:30]))
wRMSE_GER_osT <- sqrt(sum(E_GER[,26:30] * (logm_xt_GER_osT_hat - logm_xt_GER[,26:30])^2) / sum(E_GER[,26:30]))
wRMSE_GER_osS <- sqrt(sum(E_GER[,26:30] * (logm_xt_GER_osS_hat - logm_xt_GER[,26:30])^2) / sum(E_GER[,26:30]))


#===================== - EM Bootstrap estimation std. err. (paired) - ===========================


{
  ### - Step 0: Get input
  n_bts <- 500 # n_bts# round(200 * qnorm(.05/16)^2,0)
  x0=fit_S_EU_GER$par_est$x0
  kappa=fit_S_EU_GER$par_est$kappa
  sigma_dg=fit_S_EU_GER$par_est$sigma_dg
  Sigma_cov=fit_S_EU_GER$par_est$Sigma_cov
  Exposures = E_S_GER_FT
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
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp(X_filt_EU_GER[,t] %*% X_matrix[x,])))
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

save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_GER.RData")

# - Tonly
{
  ### - Step 0: Get input
  n_bts <- 500 # n_bts# round(200 * qnorm(.05/16)^2,0)
  x0=fit_Tonly_GER$par_est$x0
  kappa=fit_Tonly_GER$par_est$kappa
  sigma_dg=fit_Tonly_GER$par_est$sigma_dg
  Sigma_cov=fit_Tonly_GER$par_est$Sigma_cov
  Exposures = E_GER_FT
  n_BS=n_bts
  t_ex = 4
  max_it=50
  tolerance_lev=0.1
  
  ### - Step 1: Create tables
  n_ages <- nrow(Exposures)
  n_years <- ncol(Exposures)
  n_factors <- length(kappa)
  D_bts <- matrix(NA, nrow=n_ages, ncol=n_years)
  
  par_table_To_GER <- matrix(NA, n_BS, length(c(x0, kappa, sigma_dg, Sigma_cov)))
  colnames(par_table_To_GER) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33')
  res_table <- matrix(NA, n_ages, n_years)
  n_factors <- length(kappa)
  
  ### - Step 2: looping and parameter table
  
  for(i in 1:n_bts){
    
    for(t in 1:ncol(Exposures)){
      for(x in 1:nrow(Exposures)){
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp(Xt_f_Tonly_GER[,t] %*% X_matrix[x,])))
      }
    } 
    
    ## - 4.4) Get bootstrapped parameter estimates
    par_est_BS_i <- co_asc_EM_S(rates=log(D_bts / Exposures), D_obs=D_bts, x0 = x0, kappa=kappa, sigma_dg=sigma_dg, Sigma_cov=Sigma_cov, max_iter=200, tol_lik=0.1)
    par_table_To_GER[i,1:3] <- par_est_BS_i$par_est$x0
    par_table_To_GER[i,4:6] <- par_est_BS_i$par_est$kappa
    par_table_To_GER[i,7:12] <- c(par_est_BS_i$par_est$Sigma$sigma_11, par_est_BS_i$par_est$Sigma$sigma_21, par_est_BS_i$par_est$Sigma$sigma_22, par_est_BS_i$par_est$Sigma$sigma_31, par_est_BS_i$par_est$Sigma$sigma_32, par_est_BS_i$par_est$Sigma$sigma_33)
    print(i)
  }
}

save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_GER.RData")


{
  
  x0=x0_T_hat_GER
  kappa=kappa_T_hat_GER
  sigma_dg=sigma_T_hat_GER
  lambda=lambda_hat_GER
  Exposures = E_GER_FT
  
  max_it=200
  tolerance_lev=0.1
  
  ### - Step 1: Create tables
  n_ages <- nrow(Exposures)
  n_years <- ncol(Exposures)
  n_factors <- length(kappa)
  
  D_bts <- matrix(NA, nrow=n_ages, ncol=n_years)
  
  par_table_T_GER <- matrix(NA, n_bts, length(c(x0, kappa, sigma_dg)))
  colnames(par_table_T_GER) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), sprintf("sigma_%d", c(1:n_factors)))
  
  for(i in 1:n_bts){
    
    for(t in 1:ncol(Exposures)){
      for(x in 1:nrow(Exposures)){
        D_bts[x,t] <- rpois(1, lambda=(Exposures[x,t] * exp((X_filt_EU_GER[,t+29] + Xt_T_GER$X_t[,t+1]) %*% X_matrix[x,])))
      }
    } 
    
    ## - 4.4) Get bootstrapped parameter estimates
    par_est_BS_i <- co_asc_EM_T(rates=log(D_bts / Exposures) - X_matrix %*% X_filt_EU_bts[,30:54,i], D_obs=D_bts, x0 = x0, kappa=kappa, sigma_dg=sigma_dg, sigma_dg_S = par_table[i,c(7,9,12)], lambda=lambda, max_iter=200, tol_lik=0.1)
    
    par_table_T_GER[i,1:3] <- par_est_BS_i$par_est$x0
    par_table_T_GER[i,4:6] <- par_est_BS_i$par_est$kappa
    par_table_T_GER[i,7:9] <- par_est_BS_i$par_est$sigma
    
    print(i)
  }
}
save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/PoiEM_GER.RData")

#=========== - Financial analysis - ===============

X_filt_tg_GER <- Xt_T_GER$X_t[,2:26]
colnames(X_filt_tg_GER) <- c(1990:2014)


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
year_GER <- 1990:2014

data_GER <- logm_xt_GER[,1:25]

range_EU_GER <- 30:54


# - Storage
surv_all_m_PU <- array(NA, dim = c(B, M, H))
annfact_m05_PU <- matrix(NA, nrow=B, ncol=M)
annfact_m01_PU <- matrix(NA, nrow=B, ncol=M)

surv_all_To_PU <- array(NA, dim = c(B, M, H))
annfact_To05_PU <- matrix(NA, B,M)
annfact_To01_PU <- matrix(NA, B,M)



for(b in 1:n_bts){
  
  Xt_f_Tonly_GER_s <- X_filt_S(par_table_To_GER[b,1:3], par_table_To_GER[b,4:6], par_table_To_GER[b,c(7,9,12)], par_table_To_GER[b,c(8,10,11)], data_GER, D_obs = D_GER_FT)
  Xt_f_Tonly_GER_s <- Xt_f_Tonly_GER_s$X_t[,2:26]
  colnames(Xt_f_Tonly_GER_s) <- year_GER
  
  # - Filtering with L1 method
  X_filt_tg_GER_s <- X_filt_T(par_table_T_GER[b,1:3], par_table_T_GER[b,4:6], par_table_T_GER[b,7:9]*par_table[b,c(7,9,12)], rates=log_GER_star, D_obs = D_GER_FT)$X_t[,2:26]
  X_filt_tg_GER_s <- X_filt_tg_GER_s + X_filt_EU_bts[,range_EU_GER,b]
  colnames(X_filt_tg_GER_s) <- year_GER
  
  SigmaM_hat <- diag((par_table_T_GER[b,7:9]*par_table[b,c(7,9,12)])^2)
  
  SigmaS_hat <- matrix(c(
    par_table[b,7]^2, par_table[b,8],   par_table[b,10],
    par_table[b,8],   par_table[b,9]^2, par_table[b,11],
    par_table[b,10],  par_table[b,11],  par_table[b,12]^2), 3, 3)
  
  SigmaTo_hat <- matrix(c(
    par_table_To_GER[b,7]^2, par_table_To_GER[b,8],   par_table_To_GER[b,10],
    par_table_To_GER[b,8],   par_table_To_GER[b,9]^2, par_table_To_GER[b,11],
    par_table_To_GER[b,10],  par_table_To_GER[b,11],  par_table_To_GER[b,12]^2), 3, 3)
  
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
    
    kappaM_GER <- X_filt_tg_GER_s[,'2014'] + outer((par_table_T_GER[b,4:6] + par_table[b,4:6]), 1:H) + t(etaM)
    
    kappaTo_GER <- Xt_f_Tonly_GER_s[,'2014'] + outer(par_table_To_GER[b,4:6], 1:H) + t(etaTo)
    
    ########################################################
    # STEP 3: Construct q-rates
    ########################################################
    
    logM_q <- rowSums(t(kappaM_GER) * X_matrix)
    pvecM_GER <- exp(-exp(logM_q))
    
    logTo_q <- rowSums(t(kappaTo_GER) * X_matrix)
    pvecTo_GER <- exp(-exp(logTo_q))
    
    ########################################################
    # STEP 4: Cohort survival curve
    ########################################################
    
    surv_all_m_PU[b,m,] <- cumprod(pvecM_GER)
    annfact_m05_PU[b,m] <- sum(surv_all_m_PU[b,m,] / (1.05^c(1:H)))
    annfact_m01_PU[b,m] <- sum(surv_all_m_PU[b,m,] / (1.01^c(1:H)))
    
    surv_all_To_PU[b,m,] <- cumprod(pvecTo_GER)
    annfact_To05_PU[b,m] <- sum(surv_all_To_PU[b,m,] / (1.05^c(1:H)))
    annfact_To01_PU[b,m] <- sum(surv_all_To_PU[b,m,] / (1.01^c(1:H)))
    
    
  }
  
}

round(mean(annfact_To01_PU),2)
round(mean(annfact_m01_PU),2)

round(mean(annfact_To05_PU),2)
round(mean(annfact_m05_PU),2)

# - Variance decomposition
sd(rowMeans(annfact_To01_PU)) * 100
sd(rowMeans(annfact_m01_PU)) * 100
sd(rowMeans(annfact_To05_PU)) * 100
sd(rowMeans(annfact_m05_PU)) * 100


save.image("~/Library/CloudStorage/Dropbox/L20 Special Issue/HMD/HMD0/HMD10e-4/Fin2_GER.RData")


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
q_emp <- 1-exp(-exp(logm_xt_GER))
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

plot(60:95, c(1,surv_mean_m_PU[1:35]), type = "l", ylim = c(0,1), xlab = "Age", ylab = "Cohort S(t)", main='GERly')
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






