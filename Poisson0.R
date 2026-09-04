cov2par <- function(Sigma_el){
  n_factors <- (-1 + sqrt(1 + 8 * length(Sigma_el))) * 0.5
  
  Sigma_diffusion <- matrix(diag(Sigma_el[1:n_factors]), n_factors, n_factors)
  Sigma_diffusion <- Sigma_diffusion + low_trg_fill_0diag(Sigma_el[(n_factors+1):length(Sigma_el)]) + t(low_trg_fill_0diag(Sigma_el[(n_factors+1):length(Sigma_el)]))
  
  Low_Sigma <- t(chol(Sigma_diffusion))
  odg_Sigma_chol <- rep(0, length(Sigma_el) - n_factors)
  
  count_vec <- 1
  for(row in 2:n_factors){
    for(col in 1:(row-1)){
      odg_Sigma_chol[count_vec] <- Low_Sigma[row,col]
      count_vec <- count_vec + 1
    }
  }
  
  return(list(dg_l_Sigma_chol=log(diag(Low_Sigma)), odg_Sigma_chol=odg_Sigma_chol))
}

low_trg_fill <- function(par_vector){
  n_factors <- (-1 + sqrt(1 + 8 * length(par_vector))) * 0.5
  par_matrix <- matrix(0, n_factors, n_factors) # - lower triangular matrix of delta coefficients
  count_vec <- 1
  for(row in 1:n_factors){
    for(col in 1:row){
      par_matrix[row,col] <- par_vector[count_vec]
      count_vec <- count_vec + 1
    }
  }
  return(par_matrix)
}

# - Fill lower triangular matrix with 0s on the main diagonal (this is also useful when coding Sigma)
low_trg_fill_0diag <- function(par_vector){
  n_factors <- (1 + sqrt(1 + 8 * length(par_vector))) * 0.5
  par_matrix <- matrix(0, n_factors, n_factors) # - lower triangular matrix of delta coefficients
  count_vec <- 1
  for(row in 2:n_factors){
    for(col in 1:(row-1)){
      par_matrix[row,col] <- par_vector[count_vec]
      count_vec <- count_vec + 1
    }
  }
  return(par_matrix)
}

parest2cov <- function(dg_l_Sigma_chol, odg_Sigma_chol){
  n_factors <- (-1 + sqrt(1 + 8 * (length(dg_l_Sigma_chol) + length(odg_Sigma_chol)))) * 0.5
  
  Low_Chol <- matrix(0, n_factors, n_factors)
  diag(Low_Chol) <- exp(dg_l_Sigma_chol)
  Low_Chol <- Low_Chol + low_trg_fill_0diag(odg_Sigma_chol)
  
  Sigma_diffusion <- matrix(NA, n_factors, n_factors)
  Sigma_diffusion <- Low_Chol %*% t(Low_Chol)
  diag(Sigma_diffusion) <- sqrt(diag(Sigma_diffusion))
  
  Sigma_el <- rep(0, (length(dg_l_Sigma_chol) + length(odg_Sigma_chol)))
  count_vec <- 1
  for(row in 1:n_factors){
    for(col in 1:row){
      Sigma_el[count_vec] <- Sigma_diffusion[row,col]
      count_vec <- count_vec + 1
    }
  }
  
  return(Sigma_el)
}




# - Cairns/Begin
### - Negative log-likelihood function for the source dataset
nLL_M7_S <- function(x0, kappa, dg_l_Sigma_chol, odg_Sigma_chol, rates, D_obs){
  
  design <- X_matrix
  
  n_factors <- length(kappa)
  
  n_ages <- nrow(rates)   # - Number of ages
  n_years <- ncol(rates)  # - Number of years
  
  v_ti <- matrix(0, nrow(rates), ncol(rates))
  F_ti <- matrix(1, nrow(rates), ncol(rates))
  
  # - Initialize X and Sigma
  # - kappa will be the drift parameter
  # - Build diffusion process
  ## - Build lower cholesky factor
  Low_chol <- low_trg_fill_0diag(odg_Sigma_chol)
  diag(Low_chol) <- exp(dg_l_Sigma_chol)
  
  # - Get Sigma (covariance matrix of the RWD)
  Sigma <- Low_chol %*% t(Low_chol) # matrix(0, n_factors, n_factors)
  
  # - Initialize X and Sigma
  x_ti <- x0 #init_X
  P_ti <- 1e-10 * diag(1, n_factors)
  
  for(t in 1:n_years){
    
    # - First observation
    x_ti <- kappa + x_ti    # - x_{1,t} *************
    P_ti <- P_ti + Sigma     # - P_{1,t}
    v_ti[1,t] <- rates[1,t] - design[1,] %*% x_ti
    F_ti[1,t] <- design[1,] %*% P_ti %*% design[1,] + log((D_obs[1,t]+1) / D_obs[1,t])
    
    for(i in 2:n_ages){
      x_ti <- x_ti + P_ti %*% design[i-1,] %*% (1 / F_ti[i-1,t]) %*% v_ti[i-1,t]
      
      # - Joseph formula univariate
      K_ti <- P_ti %*% design[i-1,] / F_ti[i-1,t]
      P_ti <- (diag(1, n_factors) - K_ti %*% design[i-1,]) %*% P_ti %*% t(diag(1, n_factors) - K_ti %*% design[i-1,]) + K_ti %*% (log((D_obs[i-1,t]+1) / D_obs[i-1,t])) %*% t(K_ti)
      
      # - log-likelihood values from Koopman and Durbin
      F_ti[i,t] <- t(design[i,]) %*% P_ti %*% design[i,] + log((D_obs[i,t]+1) / D_obs[i,t])
      v_ti[i,t] <- rates[i,t] - design[i,] %*% x_ti
      
    }
  }
  
  log_lik <- sum(log(F_ti) + (v_ti^2) / F_ti)
  return(log_lik)
}


# - Filter
X_filt_S <- function(x0, kappa, sigma_dg, Sigma_cov, rates, D_obs){
  
  n_factors <- length(kappa)
  
  n_ages <- nrow(rates)   # - Number of ages
  n_years <- ncol(rates)  # - Number of years
  design <- X_matrix
  v_ti <- rates
  F_ti <- rates
  
  # - Def. variables
  ## - State variables
  X_t <- matrix(NA, n_factors, (n_years+1)) # - state (including state at t=0)
  X_t_c <- matrix(NA, n_factors, (n_years+1)) # - conditional state (including state at t=0; conditional to t-1)
  
  #colnames(X_t) <- colnames(X_t_c) <- c(0, colnames(rates))
  S_t <- matrix(NA, n_factors, n_factors * (n_years + 1)) # - covariance matrix of factors
  S_t_c <- matrix(NA, n_factors, n_factors * (n_years + 1)) # - cond'l covariance matrix of factors
  
  # - Initial values of states and of covariance
  X_t_c[,1] <- x0
  X_t[,1] <- x0
  
  # - Initialize X and Sigma
  x_ti <- x0 #init_X
  P_ti <- diag(1, n_factors) * 1e-10
  
  S_t_c[,(1:n_factors)] <- diag(1, n_factors) * 1e-10
  S_t[,(1:n_factors)] <- diag(1, n_factors) * 1e-10
  
  Sigma <- matrix(c(sigma_dg[1]^2,Sigma_cov[1],Sigma_cov[2], 
                    Sigma_cov[1], sigma_dg[2]^2,Sigma_cov[3],
                    Sigma_cov[2],Sigma_cov[3], sigma_dg[3]^2),3,3)
  
  for(t in 1:n_years){
    
    # - First observation
    x_ti <- kappa + x_ti    # - x_{1,t} *************
    P_ti <- P_ti + Sigma     # - P_{1,t}
    v_ti[1,t] <- rates[1,t] - design[1,] %*% x_ti
    F_ti[1,t] <- design[1,] %*% P_ti %*% design[1,] + log((D_obs[1,t]+1) / D_obs[1,t])
    
    X_t_c[,t+1] <- x_ti
    S_t_c[,(t * n_factors + 1):((t+1) * n_factors)] <- P_ti
    
    for(i in 2:n_ages){
      x_ti <- x_ti + P_ti %*% design[i-1,] %*% (1 / F_ti[i-1,t]) %*% v_ti[i-1,t]
      
      # - Joseph formula univariate
      K_ti <- P_ti %*% design[i-1,] / F_ti[i-1,t]
      P_ti <- (diag(1, n_factors) - K_ti %*% design[i-1,]) %*% P_ti %*% t(diag(1, n_factors) - K_ti %*% design[i-1,]) + K_ti %*% (log((D_obs[i-1,t]+1) / D_obs[i-1,t])) %*% t(K_ti)
      
      # - log-likelihood values from Koopman and Durbin
      F_ti[i,t] <- t(design[i,]) %*% P_ti %*% design[i,] + log((D_obs[i,t]+1) / D_obs[i,t])
      v_ti[i,t] <- rates[i,t] - design[i,] %*% x_ti
      
    }
    
    X_t[,t+1] <- x_ti
    S_t[,(t * n_factors + 1):((t+1) * n_factors)] <- P_ti
  }
  
  return(list(X_t=X_t, X_t_c=X_t_c, S_t=S_t, S_t_c=S_t_c))
}

### - Call estimation - coordinate ascent algorithm for the source dataset
co_asc_M7_S <- function(rates, D_obs, x0=fit_y0$coefficients, kappa=c(-0.01, 0.01, 0), sigma_dg=c(0.1, 0.1,0.1), Sigma_cov=c(0,0,0), max_iter=200, tol_lik=0.1, workdir=0){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(x0, kappa, sigma_dg, Sigma_cov))+1)
  colnames(CA_par) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33', "log_lik")
  
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  
  x0_par <- x0
  kappa_par <- kappa
  dg_l_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$dg_l_Sigma_chol
  odg_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$odg_Sigma_chol
  
  iter_count <- 1
  repeat{
    
    x0_opt <- optim(x0_par, nLL_M7_S, rates=rates, D_obs = D_obs, kappa=kappa_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    x0_par <- x0_opt$par
    
    kappa_opt <- optim(kappa_par, nLL_M7_S, rates=rates, D_obs = D_obs, x0=x0_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    kappa_par <- kappa_opt$par
    
    dg_l_Sigma_chol_opt <- optim(dg_l_Sigma_chol_par, nLL_M7_S, rates=rates, D_obs = D_obs, kappa=kappa_par, x0=x0_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    dg_l_Sigma_chol_par <- dg_l_Sigma_chol_opt$par
    
    odg_Sigma_chol_opt <- optim(odg_Sigma_chol_par, nLL_M7_S, rates=rates, D_obs = D_obs, kappa=kappa_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, x0=x0_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    odg_Sigma_chol_par <- odg_Sigma_chol_opt$par
    
    # - Store par_est
    CA_par[iter_count,1:length(c(x0, kappa, sigma_dg, Sigma_cov))] <- c(x0_par, kappa_par, parest2cov(dg_l_Sigma_chol_par, odg_Sigma_chol_par))
    CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1] <- -0.5 * nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - 0.5 * nrow(rates) * ncol(rates)
    
    if (abs(nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs)
      
      print(paste("log_lik", round(CA_par[iter_count, length(c(x0, kappa, sigma_dg, Sigma_cov))+1],2)))
      print(paste("Iteration ", iter_count))
      print(paste("---------------------------------"))
      
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(x0=CA_par[iter_count,c(1:3)], kappa=CA_par[iter_count,c(4:6)], sigma_dg=CA_par[iter_count,c(7,9,12)], Sigma_cov=CA_par[iter_count,c(8,10,11)]), log_lik = CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1], CA_table = CA_par[1:iter_count,]))
}


### - Negative log-likelihood function for the target dataset
nLL_M7_Tg <- function(x0, kappa, l_Sigma2, sigma_dg_S, lambda, rates, D_obs){
  
  design <- X_matrix
  
  n_factors <- length(kappa)
  
  n_ages <- nrow(rates)   # - Number of ages
  n_years <- ncol(rates)  # - Number of years
  
  v_ti <- matrix(0, nrow(rates), ncol(rates))
  F_ti <- matrix(1, nrow(rates), ncol(rates))
  
  # - Get Sigma (covariance matrix of the RWD)
  Sigma <- diag((sigma_dg_S ^ 2) * exp(l_Sigma2))
  
  # - Initialize X and Sigma
  x_ti <- x0 #init_X
  P_ti <- 1e-10 * diag(1, n_factors)
  
  for(t in 1:n_years){
    
    # - First observation
    x_ti <- kappa + x_ti    # - x_{1,t} *************
    P_ti <- P_ti + Sigma     # - P_{1,t}
    v_ti[1,t] <- rates[1,t] - design[1,] %*% x_ti
    F_ti[1,t] <- design[1,] %*% P_ti %*% design[1,] + log((D_obs[1,t]+1) / D_obs[1,t])
    
    for(i in 2:n_ages){
      x_ti <- x_ti + P_ti %*% design[i-1,] %*% (1 / F_ti[i-1,t]) %*% v_ti[i-1,t]
      
      # - Joseph formula univariate
      K_ti <- P_ti %*% design[i-1,] / F_ti[i-1,t]
      P_ti <- (diag(1, n_factors) - K_ti %*% design[i-1,]) %*% P_ti %*% t(diag(1, n_factors) - K_ti %*% design[i-1,]) + K_ti %*% (log((D_obs[i-1,t]+1) / D_obs[i-1,t])) %*% t(K_ti)
      
      # - log-likelihood values from Koopman and Durbin
      F_ti[i,t] <- t(design[i,]) %*% P_ti %*% design[i,] + log((D_obs[i,t]+1) / D_obs[i,t])
      v_ti[i,t] <- rates[i,t] - design[i,] %*% x_ti
      
    }
  }
  
  log_lik <- sum(log(F_ti) + (v_ti^2) / F_ti) + lambda * (sum(sqrt(kappa^2 + 10e-10)) + sum(sqrt(x0^2 + 10e-10)) + sum(sqrt(l_Sigma2^2 + 10e-10)))
  return(log_lik)
}


co_asc_M7_Tg <- function(rates, D_obs, x0=c(-0.1,0.1, 0), kappa=c(-0.1,-0.1, 0), sigma_dg=c(0.1, 0.1, 0.1), sigma_dg_S, lambda=0.4, max_iter=200, tol_lik=0.1, workdir=0){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(x0, kappa, sigma_dg))+1)
  colnames(CA_par) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), sprintf("sigma_%d", c(1:n_factors)), "log_lik")
  
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  
  x0_par <- x0
  kappa_par <- kappa
  l_Sigma2_par <- log(sigma_dg^2)
  
  iter_count <- 1
  repeat{
    
    x0_opt <- optim(x0_par, nLL_M7_Tg, rates=rates, D_obs=D_obs, kappa=kappa_par, l_Sigma2=l_Sigma2_par, sigma_dg_S=sigma_dg_S, lambda=lambda, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    x0_par <- x0_opt$par
    
    kappa_opt <- optim(kappa_par, nLL_M7_Tg, rates=rates, D_obs=D_obs, x0=x0_par, l_Sigma2=l_Sigma2_par, sigma_dg_S=sigma_dg_S, lambda=lambda, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    kappa_par <- kappa_opt$par
    
    l_Sigma2_opt <- optim(l_Sigma2_par, nLL_M7_Tg, rates=rates, D_obs=D_obs, kappa=kappa_par, x0=x0_par, sigma_dg_S=sigma_dg_S, lambda=lambda, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    l_Sigma2_par <- l_Sigma2_opt$par
    
    # - Store par_est
    CA_par[iter_count,1:length(c(x0, kappa, sigma_dg))] <- c(x0_par, kappa_par, sqrt(exp(l_Sigma2_par)))
    CA_par[iter_count,length(c(x0, kappa, sigma_dg))+1] <- -0.5 * nLL_M7_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, lambda, rates, D_obs) + lambda * (sum(sqrt(kappa^2 + 10e-10)) + sum(sqrt(x0^2 + 10e-10)) + sum(sqrt(l_Sigma2_par^2 + 10e-10)))
    
    #    if(workdir != 0){
    #      setwd(dir = workdir)
    #      part_l <- CA_par[1:iter_count,]
    #      save(part_l, file="M7fit_Table.RData")
    #    }
    
    if (abs(nLL_M7_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, lambda, rates, D_obs) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- nLL_M7_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, lambda, rates, D_obs)
      
      print(paste("log_lik", round(CA_par[iter_count, length(c(x0, kappa, sigma_dg))+1],2)))
      print(paste("Iteration ", iter_count))
      print(paste("---------------------------------"))
      
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(x0=CA_par[iter_count,c(1:3)], kappa=CA_par[iter_count,c(4:6)], sigma_dg=CA_par[iter_count,c(7:9)]), log_lik = CA_par[iter_count,length(c(x0, kappa, sigma_dg))+1], CA_table = CA_par[1:iter_count,]))
}


loglik_M7_Tg <- function(x0, kappa, sigma_dg, rates, D_obs, P_ti){
  
  
  design <- X_matrix
  
  n_factors <- length(kappa)
  
  n_ages <- nrow(rates)   # - Number of ages
  n_years <- ncol(rates)  # - Number of years
  
  v_ti <- matrix(0, nrow(rates), ncol(rates))
  F_ti <- matrix(1, nrow(rates), ncol(rates))
  
  Sigma <- diag(sigma_dg^2)
  
  # - Initialize X and Sigma
  x_ti <- x0 #init_X
  P_ti <- 1e-10 * diag(1, n_factors)
  
  for(t in 1:n_years){
    
    # - First observation
    x_ti <- kappa + x_ti    # - x_{1,t} *************
    P_ti <- P_ti + Sigma     # - P_{1,t}
    v_ti[1,t] <- rates[1,t] - design[1,] %*% x_ti
    F_ti[1,t] <- design[1,] %*% P_ti %*% design[1,] + log((D_obs[1,t]+1) / D_obs[1,t])
    
    for(i in 2:n_ages){
      x_ti <- x_ti + P_ti %*% design[i-1,] %*% (1 / F_ti[i-1,t]) %*% v_ti[i-1,t]
      
      # - Joseph formula univariate
      K_ti <- P_ti %*% design[i-1,] / F_ti[i-1,t]
      P_ti <- (diag(1, n_factors) - K_ti %*% design[i-1,]) %*% P_ti %*% t(diag(1, n_factors) - K_ti %*% design[i-1,]) + K_ti %*% (log((D_obs[i-1,t]+1) / D_obs[i-1,t])) %*% t(K_ti)
      
      # - log-likelihood values from Koopman and Durbin
      F_ti[i,t] <- t(design[i,]) %*% P_ti %*% design[i,] + log((D_obs[i,t]+1) / D_obs[i,t])
      v_ti[i,t] <- rates[i,t] - design[i,] %*% x_ti
      
    }
  }
  
  log_lik <- -sum(log(F_ti) + (v_ti^2) / F_ti)
  return(log_lik)
}


## - needed to get the last value for the state (discrepancy)
X_filt_T <- function(x0, kappa, sigma_dg, rates, D_obs){
  
  n_factors <- length(kappa)
  
  n_ages <- nrow(rates)   # - Number of ages
  n_years <- ncol(rates)  # - Number of years
  design <- X_matrix
  v_ti <- rates
  F_ti <- rates
  
  # - Def. variables
  ## - State variables
  X_t <- matrix(NA, n_factors, (n_years+1)) # - state (including state at t=0)
  X_t_c <- matrix(NA, n_factors, (n_years+1)) # - conditional state (including state at t=0; conditional to t-1)
  
  #colnames(X_t) <- colnames(X_t_c) <- c(0, colnames(rates))
  S_t <- matrix(NA, n_factors, n_factors * (n_years + 1)) # - covariance matrix of factors
  S_t_c <- matrix(NA, n_factors, n_factors * (n_years + 1)) # - cond'l covariance matrix of factors
  
  # - Initial values of states and of covariance
  X_t_c[,1] <- x0
  X_t[,1] <- x0
  
  # - Initialize X and Sigma
  x_ti <- x0 #init_X
  P_ti <- diag(1, n_factors) * 1e-10
  
  S_t_c[,(1:n_factors)] <- diag(1, n_factors) * 1e-10
  S_t[,(1:n_factors)] <- diag(1, n_factors) * 1e-10
  
  Sigma <- diag(sigma_dg^2)
  
  for(t in 1:n_years){
    
    # - First observation
    x_ti <- kappa + x_ti    # - x_{1,t} *************
    P_ti <- P_ti + Sigma     # - P_{1,t}
    v_ti[1,t] <- rates[1,t] - design[1,] %*% x_ti
    F_ti[1,t] <- design[1,] %*% P_ti %*% design[1,] + log((D_obs[1,t]+1) / D_obs[1,t])
    
    X_t_c[,t+1] <- x_ti
    S_t_c[,(t * n_factors + 1):((t+1) * n_factors)] <- P_ti
    
    for(i in 2:n_ages){
      x_ti <- x_ti + P_ti %*% design[i-1,] %*% (1 / F_ti[i-1,t]) %*% v_ti[i-1,t]
      
      # - Joseph formula univariate
      K_ti <- P_ti %*% design[i-1,] / F_ti[i-1,t]
      P_ti <- (diag(1, n_factors) - K_ti %*% design[i-1,]) %*% P_ti %*% t(diag(1, n_factors) - K_ti %*% design[i-1,]) + K_ti %*% (log((D_obs[i-1,t]+1) / D_obs[i-1,t])) %*% t(K_ti)
      
      # - log-likelihood values from Koopman and Durbin
      F_ti[i,t] <- t(design[i,]) %*% P_ti %*% design[i,] + log((D_obs[i,t]+1) / D_obs[i,t])
      v_ti[i,t] <- rates[i,t] - design[i,] %*% x_ti
      
    }
    
    X_t[,t+1] <- x_ti
    S_t[,(t * n_factors + 1):((t+1) * n_factors)] <- P_ti
  }
  
  return(list(X_t=X_t, X_t_c=X_t_c, S_t=S_t, S_t_c=S_t_c))
}


#### - Call estimation - coordinate ascent algorithm for the source dataset
co_asc_M7_S_red <- function(rates, D_obs, x0, kappa, sigma_dg=c(0.1, 0.1, 0.1), Sigma_cov=c(0,0,0), max_iter=200, tol_lik=0.1, workdir=0){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(sigma_dg, Sigma_cov))+1)
  colnames(CA_par) <- c('sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33', "log_lik")
  
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  
  dg_l_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$dg_l_Sigma_chol
  odg_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$odg_Sigma_chol
  
  iter_count <- 1
  repeat{
    
    dg_l_Sigma_chol_opt <- optim(dg_l_Sigma_chol_par, nLL_M7_S, x0=x0, kappa=kappa, rates=rates, D_obs=D_obs, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    dg_l_Sigma_chol_par <- dg_l_Sigma_chol_opt$par
    
    odg_Sigma_chol_opt <- optim(odg_Sigma_chol_par, nLL_M7_S, x0=x0, kappa=kappa, rates=rates, D_obs=D_obs, dg_l_Sigma_chol=dg_l_Sigma_chol_par, gr = NULL, method = "Nelder-Mead", hessian = TRUE, control=list(maxit = 10000))
    odg_Sigma_chol_par <- odg_Sigma_chol_opt$par
    
    # - Store par_est
    CA_par[iter_count,1:length(c(sigma_dg, Sigma_cov))] <- c(parest2cov(dg_l_Sigma_chol_par, odg_Sigma_chol_par))
    CA_par[iter_count,length(c(sigma_dg, Sigma_cov))+1] <- -0.5 * nLL_M7_S(x0, kappa, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - 0.5 * nrow(rates) * ncol(rates)
    
    if (abs(nLL_M7_S(x0, kappa, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- nLL_M7_S(x0, kappa, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs)
      
      print(paste("log_lik", round(CA_par[iter_count, length(c(sigma_dg, Sigma_cov))+1],2)))
      print(paste("Iteration ", iter_count))
      print(paste("---------------------------------"))
      
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(sigma_dg=CA_par[iter_count,c(1,3,6)], Sigma_cov=CA_par[iter_count,c(2,4,5)]), log_lik = CA_par[iter_count,length(c(sigma_dg, Sigma_cov))+1], CA_table = CA_par[1:iter_count,]))
}


nLL_sat <- function(D_obs){
  
  n_ages <- nrow(D_obs)   # - Number of ages
  n_years <- ncol(D_obs)  # - Number of years
  
  loglik <- 0  
  for(t in 1:n_years){
    for(i in 1:n_ages){
      loglik <- loglik + log(log((D_obs[i,t]+1) / D_obs[i,t]))
    }}
  
  return(loglik)
}



# - Bootstrap EM implementation for the bootstrap algorithm
# - Here, we estimate the parameters for the source model, and then,
#conditional to the outcome for the source data, we estimate the parameters for
# - the target dataset

co_asc_BS_S <- function(rates, D_obs, x0, kappa, sigma_dg, Sigma_cov, max_iter=200, tol_lik=0.1){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(x0, kappa, sigma_dg, Sigma_cov))+1)
  colnames(CA_par) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33', "log_lik")
  
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  
  x0_par <- x0
  kappa_par <- kappa
  dg_l_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$dg_l_Sigma_chol
  odg_Sigma_chol_par <- cov2par(c(sigma_dg^2, Sigma_cov))$odg_Sigma_chol
  
  iter_count <- 1
  repeat{
    
    x0_opt_BSd_KD <- optim(x0_par, nLL_M7_S, rates=rates, D_obs=D_obs, kappa=kappa_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "BFGS", hessian = FALSE, control=list(maxit = 10000))
    x0_par <- x0_opt_BSd_KD$par
    
    kappa_opt_BSd_KD <- optim(kappa_par, nLL_M7_S, rates=rates, D_obs=D_obs, x0=x0_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "BFGS", hessian = FALSE, control=list(maxit = 10000))
    kappa_par <- kappa_opt_BSd_KD$par
    
    dg_l_Sigma_chol_opt_BSd_KD <- optim(dg_l_Sigma_chol_par, nLL_M7_S, rates=rates, D_obs=D_obs, kappa=kappa_par, x0=x0_par, odg_Sigma_chol=odg_Sigma_chol_par, gr = NULL, method = "BFGS", hessian = FALSE, control=list(maxit = 10000))
    dg_l_Sigma_chol_par <- dg_l_Sigma_chol_opt_BSd_KD$par
    
    odg_Sigma_chol_opt_BSd_KD <- optim(odg_Sigma_chol_par, nLL_M7_S, rates=rates, D_obs=D_obs, kappa=kappa_par, dg_l_Sigma_chol=dg_l_Sigma_chol_par, x0=x0_par, gr = NULL, method = "BFGS", hessian = FALSE, control=list(maxit = 10000))
    odg_Sigma_chol_par <- odg_Sigma_chol_opt_BSd_KD$par
    
    # - Store par_est
    CA_par[iter_count,1:length(c(x0, kappa, sigma_dg, Sigma_cov))] <- c(x0_par, kappa_par, parest2cov(dg_l_Sigma_chol_par, odg_Sigma_chol_par))
    CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1] <- -0.5 * nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - 0.5 * nrow(rates) * ncol(rates)
    
    if (abs(nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- nLL_M7_S(x0_par, kappa_par, dg_l_Sigma_chol_par, odg_Sigma_chol_par, rates, D_obs)
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(x0=CA_par[iter_count,c(1:3)], kappa=CA_par[iter_count,c(4:6)], Sigma=list(sigma_11 = CA_par[iter_count,7], sigma_21 = CA_par[iter_count,8], sigma_22 = CA_par[iter_count,9], sigma_31 = CA_par[iter_count,10], sigma_32 = CA_par[iter_count,11], sigma_33 = CA_par[iter_count,12])), log_lik = CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1], CA_table = CA_par[1:iter_count,]))
}


RTS_sm_bas <- function(X_t, X_t_c, S_t, S_t_c, n_years){
  
  n_factors <- nrow(X_t)
  X_t_sm <- matrix(NA, n_factors, n_years)
  S_t_sm <- matrix(NA, n_factors, n_factors * n_years)
  G_t <- matrix(NA, n_factors, n_factors * n_years)   # G_t goes is for t = 0,...,T-1
  Cov_t_c_sm <- matrix(NA, n_factors, n_factors * (n_years-1))
  
  # - Set last value
  X_t_sm[,n_years] <- X_t[,n_years] # because it goes from t=0 to t=T, hence this line reads X_T_sm = X_T
  S_t_sm[,(n_factors * (n_years - 1) + 1):(n_factors * n_years)] <- S_t[,(n_factors * (n_years - 1) + 1):(n_factors * n_years)]
  
  # - Smoothing recursions
  for(t in (n_years-1):1){
    # - G_t (Calculated through P_t and P_t+1). It starts from T-1. Hence, this routine takes G_{T-1, T-2,...,0}
    G_t[,(t * n_factors + 1):((t + 1) * n_factors)] <- S_t[,((t-1) * n_factors + 1):(t * n_factors)] %*% solve(S_t_c[,(t * n_factors + 1):((t + 1) * n_factors)])
    # - X_t smoothing, calculating X_{t-1}, X_{t-2},..., X_0
    X_t_sm[,t] <- X_t[,t] + G_t[,(t * n_factors + 1):((t + 1) * n_factors)] %*% (X_t_sm[,t+1] - X_t_c[,t+1]) # - Update step
    # - Var(X_t) smoothing, calculating Var(X_{t-1}), Var(X_{t-2}),..., Var(X_0)
    S_t_sm[,((t-1) * n_factors + 1):(t * n_factors)] <- S_t[,((t-1) * n_factors + 1):(t * n_factors)] + G_t[,(t * n_factors + 1):((t + 1) * n_factors)] %*% (S_t_sm[,(t * n_factors + 1):((t+1) * n_factors)] - S_t_c[,(t * n_factors + 1):((t+1) * n_factors)]) %*% t(G_t[,(t * n_factors + 1):((t + 1) * n_factors)])
    # - Cov(X_t, X_t+1) = G_t * P_s_{t+1}
    Cov_t_c_sm[,((t-1) * n_factors + 1):(t * n_factors)] <- G_t[,(t * n_factors + 1):((t + 1) * n_factors)] %*% S_t_sm[,(t * n_factors + 1):((t+1) * n_factors)]
  }
  return(list(X_t_sm=X_t_sm, S_t_sm=S_t_sm, Cov_sm=Cov_t_c_sm))
}


# - EM algorithm implementation
E_neglogL <- function(x0, kappa, Sigma_T, X_t_smoothing, lambda){
  
  n_factors <- length(kappa)
  
  m_t <- X_t_smoothing$X_t_sm
  P_t <- X_t_smoothing$S_t_sm
  C_t <- X_t_smoothing$Cov_sm
  n_years <- ncol(m_t)
  
  # - Initialize sums
  ## - Second moments of k_t
  A <- P_t[,1:n_factors] + m_t[,1] %*% t(m_t[,1]) # matrix(0, n_factors, n_factors)
  
  ## - Second moments of k_{t-1}
  B <- matrix(0, n_factors, n_factors)
  
  ## - Cross-products + Covariance factor Cov(X_t, X_t+1) = G_t * P_s_{t+1}
  C <- matrix(0, n_factors, n_factors)
  
  ## - Terms for the drift (and for first term)
  D <- n_years * (kappa %*% t(kappa)) + x0 %*% t(x0) - m_t[,1] %*% t(x0) - x0 %*% t(m_t[,1]) - kappa %*% t(m_t[,1]) - m_t[,1] %*% t(kappa) + kappa %*% t(x0) + x0 %*% t(kappa)
  
  for(t in 2:n_years){
    A <- A + P_t[,((t - 1) * n_factors + 1):(t * n_factors)] + m_t[,t] %*% t(m_t[,t])
    B <- B + P_t[,((t - 2) * n_factors + 1):((t - 1) * n_factors)] + m_t[,t-1] %*% t(m_t[,t-1])
    C <- C + m_t[,t] %*% t(m_t[,t-1]) + t(C_t[,((t-2) * n_factors + 1):((t-1) * n_factors)])
    D <- D - kappa %*% t(m_t[,t] - m_t[,t-1]) - (m_t[,t] - m_t[,t-1]) %*% t(kappa)
  }
  
  # - sum second moments
  log_lik <- sum(diag( solve(Sigma_T) %*% (A + B - C - t(C) + D)))
  
  return(sum(log_lik) + lambda * (sum(sqrt(kappa^2 + 10e-10)) + sum(sqrt(x0^2 + 10e-10))))
}

E_neglogL_Tg <- function(x0, kappa, l_Sigma2, sigma_dg_S, X_t_smoothing, lambda){
  
  n_factors <- length(kappa)
  
  m_t <- X_t_smoothing$X_t_sm
  P_t <- X_t_smoothing$S_t_sm
  C_t <- X_t_smoothing$Cov_sm
  n_years <- ncol(m_t)
  
  # - Initialize sums
  ## - Second moments of k_t
  A <- P_t[,1:n_factors] + m_t[,1] %*% t(m_t[,1]) # matrix(0, n_factors, n_factors)
  
  ## - Second moments of k_{t-1}
  B <- matrix(0, n_factors, n_factors)
  
  ## - Cross-products + Covariance factor Cov(X_t, X_t+1) = G_t * P_s_{t+1}
  C <- matrix(0, n_factors, n_factors)
  
  ## - Terms for the drift (and for first term)
  D <- n_years * (kappa %*% t(kappa)) + x0 %*% t(x0) - m_t[,1] %*% t(x0) - x0 %*% t(m_t[,1]) - kappa %*% t(m_t[,1]) - m_t[,1] %*% t(kappa) + kappa %*% t(x0) + x0 %*% t(kappa)
  
  for(t in 2:n_years){
    A <- A + P_t[,((t - 1) * n_factors + 1):(t * n_factors)] + m_t[,t] %*% t(m_t[,t])
    B <- B + P_t[,((t - 2) * n_factors + 1):((t - 1) * n_factors)] + m_t[,t-1] %*% t(m_t[,t-1])
    C <- C + m_t[,t] %*% t(m_t[,t-1]) + t(C_t[,((t-2) * n_factors + 1):((t-1) * n_factors)])
    D <- D - kappa %*% t(m_t[,t] - m_t[,t-1]) - (m_t[,t] - m_t[,t-1]) %*% t(kappa)
  }
  
  # - sum second moments
  log_lik <- sum(diag( diag(1 / ((sigma_dg_S^2) * exp(l_Sigma2))) %*% (A + B - C - t(C) + D))) + n_years * sum(l_Sigma2)
  
  return(sum(log_lik) + lambda * (sum(sqrt(kappa^2 + 10e-10)) + sum(sqrt(x0^2 + 10e-10)) + sum(sqrt(l_Sigma2^2 + 10e-10))))
}

E_nlogL_Sigma <- function(x0, kappa, X_t_smoothing){
  
  n_factors <- length(kappa)
  
  m_t <- X_t_smoothing$X_t_sm
  P_t <- X_t_smoothing$S_t_sm
  C_t <- X_t_smoothing$Cov_sm
  n_years <- ncol(m_t)
  
  # - Initialize sums
  ## - Second moments of k_t
  A <- P_t[,1:n_factors] + m_t[,1] %*% t(m_t[,1]) # matrix(0, n_factors, n_factors)
  
  ## - Second moments of k_{t-1}
  B <- matrix(0, n_factors, n_factors)
  
  ## - Cross-products + Covariance factor Cov(X_t, X_t+1) = G_t * P_s_{t+1}
  C <- matrix(0, n_factors, n_factors)
  
  ## - Terms for the drift (and for first term)
  D <- n_years * (kappa %*% t(kappa)) + x0 %*% t(x0) - m_t[,1] %*% t(x0) - x0 %*% t(m_t[,1]) - kappa %*% t(m_t[,1]) - m_t[,1] %*% t(kappa) + kappa %*% t(x0) + x0 %*% t(kappa)
  
  for(t in 2:n_years){
    A <- A + P_t[,((t - 1) * n_factors + 1):(t * n_factors)] + m_t[,t] %*% t(m_t[,t])
    B <- B + P_t[,((t - 2) * n_factors + 1):((t - 1) * n_factors)] + m_t[,t-1] %*% t(m_t[,t-1])
    C <- C + m_t[,t] %*% t(m_t[,t-1]) + t(C_t[,((t-2) * n_factors + 1):((t-1) * n_factors)])
    D <- D - kappa %*% t(m_t[,t] - m_t[,t-1]) - (m_t[,t] - m_t[,t-1]) %*% t(kappa)
  }
  
  # - sum second moments
  Sigma_T <- (A + B - C - t(C) + D)/ n_years
  
  return(Sigma_T)
}


co_asc_EM_S <- function(rates, D_obs, x0, kappa, sigma_dg, Sigma_cov, max_iter=200, tol_lik=0.1){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(x0, kappa, sigma_dg, Sigma_cov))+1)
  colnames(CA_par) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), 'sigma_11', 'sigma_21', 'sigma_22', 'sigma_31', 'sigma_32', 'sigma_33', "log_lik")
  
  n_years <- ncol(rates)
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  # - Initialize parameters to be updated throughout
  x0_par <- x0
  kappa_par <- kappa
  sigma_dg_par <- sigma_dg
  Sigma_cov_par <- Sigma_cov
  Sigma_T_par <- matrix(c(sigma_dg_par[1]^2,Sigma_cov_par[1],Sigma_cov_par[2], 
                          Sigma_cov_par[1], sigma_dg_par[2]^2,Sigma_cov_par[3],
                          Sigma_cov_par[2],Sigma_cov_par[3], sigma_dg_par[3]^2),3,3) 
  
  iter_count <- 1
  repeat{
    
    # - Filtering step at the current values of the parameters
    X_t_EM_filt <- X_filt_S(x0=x0_par, kappa=kappa_par, sigma_dg=sigma_dg_par, Sigma_cov=Sigma_cov_par, rates=rates, D_obs=D_obs)
    # - Smoothing step taking as input the outcome of the filtering stage
    X_t_smoothing <- RTS_sm_bas(X_t_EM_filt$X_t[,2:(n_years+1)], X_t_EM_filt$X_t_c[,2:(n_years+1)], X_t_EM_filt$S_t[,4:((n_years+1)*3)], X_t_EM_filt$S_t_c[,4:((n_years+1)*3)], n_years=ncol(rates))
    
    x0_opt    <- optim(x0_par, E_neglogL, kappa=kappa_par, Sigma_T=Sigma_T_par, X_t_smoothing=X_t_smoothing, lambda=0, gr = NULL, method = "BFGS", hessian = FALSE, control=list(maxit = 10000))
    x0_par    <- x0_opt$par
    
    kappa_opt <- optim(kappa_par, E_neglogL, x0=x0_par, Sigma_T=Sigma_T_par, X_t_smoothing=X_t_smoothing, lambda=0, gr = NULL, method = "Nelder-Mead", hessian = FALSE, control=list(maxit = 10000))
    kappa_par <- kappa_opt$par
    
    Sigma_T_par <- E_nlogL_Sigma(x0=x0_par, kappa=kappa_par, X_t_smoothing=X_t_smoothing)
    
    sigma_dg_par <- sqrt(diag(Sigma_T_par))
    Sigma_cov_par <- c(Sigma_T_par[2,1], Sigma_T_par[3,1], Sigma_T_par[3,2])
    
    # - Store par_est
    CA_par[iter_count,1:length(c(x0, kappa, sigma_dg, Sigma_cov))] <- c(x0_par, kappa_par, sigma_dg_par, Sigma_cov_par)
    CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1] <- -0.5 * (E_neglogL(x0_par, kappa_par, Sigma_T_par, X_t_smoothing, lambda=0)) - 0.5 * nrow(rates) * ncol(rates)
    
    if (abs(E_neglogL(x0_par, kappa_par, Sigma_T_par, X_t_smoothing, lambda=0) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- E_neglogL(x0_par, kappa_par, Sigma_T_par, X_t_smoothing, lambda=0)
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(x0=CA_par[iter_count,c(1:3)], kappa=CA_par[iter_count,c(4:6)], Sigma=list(sigma_11 = CA_par[iter_count,7], sigma_21 = CA_par[iter_count,10], sigma_22 = CA_par[iter_count,8], sigma_31 = CA_par[iter_count,11], sigma_32 = CA_par[iter_count,12], sigma_33 = CA_par[iter_count,9])), log_lik = CA_par[iter_count,length(c(x0, kappa, sigma_dg, Sigma_cov))+1], CA_table = CA_par[1:iter_count,]))
}

co_asc_EM_T <- function(rates, D_obs, x0, kappa, sigma_dg, sigma_dg_S, lambda, max_iter=200, tol_lik=0.1){
  
  # - Matrix for parameter estimates storage
  n_factors <- length(kappa)
  CA_par <- matrix(NA, nrow=max_iter, ncol=length(c(x0, kappa, sigma_dg))+1)
  colnames(CA_par) <- c(sprintf("x0_%d", c(1:n_factors)), sprintf("kappa_%d", c(1:n_factors)), sprintf("sigma_%d", c(1:n_factors)), "log_lik")
  n_years <- ncol(rates)
  
  # - Initialize log-likelihood
  neg_loglikelihood <- 0
  # - Initialize parameters to be updated throughout
  x0_par <- x0
  kappa_par <- kappa
  l_Sigma2_par <- log(sigma_dg^2)
  
  iter_count <- 1
  repeat{
    
    # - Filtering step at the current values of the parameters
    X_t_EM_filt <- X_filt_T(x0=x0_par, kappa=kappa_par, sigma_dg=sqrt(exp(l_Sigma2_par))*sigma_dg_S, rates=rates, D_obs=D_obs)
    # - Smoothing step taking as input the outcome of the filtering stage
    X_t_smoothing <- RTS_sm_bas(X_t_EM_filt$X_t[,2:(n_years+1)], X_t_EM_filt$X_t_c[,2:(n_years+1)], X_t_EM_filt$S_t[,4:((n_years+1)*3)], X_t_EM_filt$S_t_c[,4:((n_years+1)*3)], n_years=ncol(rates))
    
    x0_opt <- optim(x0_par, E_neglogL_Tg, kappa=kappa_par, lambda=lambda, l_Sigma2=l_Sigma2_par, sigma_dg_S=sigma_dg_S, X_t_smoothing=X_t_smoothing, gr = NULL, method = "Nelder-Mead", hessian = FALSE, control=list(maxit = 10000))
    x0_par <- x0_opt$par
    
    kappa_opt <- optim(kappa_par, E_neglogL_Tg, lambda=lambda, x0=x0_par, l_Sigma2=l_Sigma2_par, sigma_dg_S=sigma_dg_S, X_t_smoothing=X_t_smoothing, gr = NULL, method = "Nelder-Mead", hessian = FALSE, control=list(maxit = 10000))
    kappa_par <- kappa_opt$par
    
    l_Sigma2_opt <- optim(l_Sigma2_par, E_neglogL_Tg, lambda=lambda, x0=x0_par, kappa=kappa_par, sigma_dg_S=sigma_dg_S, X_t_smoothing=X_t_smoothing, gr = NULL, method = "Nelder-Mead", hessian = FALSE, control=list(maxit = 10000))
    l_Sigma2_par <- l_Sigma2_opt$par
    
    # - Store par_est
    CA_par[iter_count,1:length(c(x0, kappa, sigma_dg))] <- c(x0_par, kappa_par, sqrt(exp(l_Sigma2_par)))
    CA_par[iter_count,length(c(x0, kappa, sigma_dg))+1] <- -0.5 * (E_neglogL_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, X_t_smoothing, lambda)) - 0.5 * nrow(rates) * ncol(rates)
    
    if (abs(E_neglogL_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, X_t_smoothing, lambda) - neg_loglikelihood) < tol_lik  | (iter_count==max_iter) ){
      break
    }else{
      # - Update log-likelihood
      neg_loglikelihood <- E_neglogL_Tg(x0_par, kappa_par, l_Sigma2_par, sigma_dg_S, X_t_smoothing, lambda)
      iter_count <- iter_count + 1
    }
  }
  
  return(list(par_est = list(x0=CA_par[iter_count,c(1:3)], kappa=CA_par[iter_count,c(4:6)], sigma=CA_par[iter_count,c(7:9)]), log_lik = CA_par[iter_count,length(c(x0, kappa, sigma_dg))+1], CA_table = CA_par[1:iter_count,]))
}





