library(ncvreg)
library(Matrix)
library(doParallel)
library(survival)
library(MASS)
library(ncvreg)

path = setwd("E:/R/R语言代码文件存放") 
# path = setwd("E:/R/R-4.4.1") 

source('COX_Functions/COXFunctions_evaluation.R')
source('COX_Functions/COXFunctions_regularizer.R')
source('COX_Functions/COXFunctions_other_models.R')
source('COX_Functions/COXFunctions_PerFL-COX.R')

generate_federated_data <- function(M, n, p, betam, seed, target_censor_rate = 0.2, tol = 0.01) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  
  lambda_vec <- numeric(M)
  
  for (m in 1:M) {
    # 1. 生成 X 与真实生存时间 T
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    S_t <- runif(n)
    T <- -log(S_t) / (0.3 * exp(lin_pred))  # 生存时间
    
    # 2. 二分查找 lambda
    lambda_low <- 1e-6
    lambda_high <- 10
    max_iter <- 500
    iter <- 0
    best_lambda <- lambda_low
    best_diff <- 1
    
    while (iter < max_iter) {
      lambda_mid <- (lambda_low + lambda_high) / 2
      C_temp <- rexp(n, rate = lambda_mid)
      censor_rate <- mean(T > C_temp)
      diff <- abs(censor_rate - target_censor_rate)
      
      if (diff < best_diff) {
        best_lambda <- lambda_mid
        best_diff <- diff
      }
      
      if (diff <= tol) break
      
      if (censor_rate > target_censor_rate) {
        lambda_high <- lambda_mid
      } else {
        lambda_low <- lambda_mid
      }
      
      iter <- iter + 1
    }
    
    lambda_vec[m] <- best_lambda
    
    # 3. 正确生成每个样本的删失时间 C
    C <- rexp(n, rate = best_lambda)
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)
    
    # 存储数据
    data_list[[m]] <- list(
      X = X,
      time = observed_time,
      status = status,
      censor_rate = mean(status == 0),
      lambda = best_lambda
    )
  }
  
  return(data_list)
}



##### tune proportion #####
PMfitCox_simu <- function(data, regularizer = "lasso", omega0, lambda1, lambda2, proportion, itermax = 500, OMEGA = OMEGA) {
  M <- length(data)
  np <- c(nrow(data[[1]]$X), ncol(data[[1]]$X))
  
  mse <- lagrg <- coxloss <- object <- numeric()
  
  diff <- iter <- 1
  gamma <- rep(1,nrow(OMEGA))   
  nu <- rep(1,length(omega0))   
  # ************************
  # 1. 记录 omega 变化的矩阵
  # ************************
  omega_history <- matrix(NA, nrow = itermax, ncol = length(omega0))  # 预分配矩阵，存储 omega
  while (iter <= itermax & diff > 1e-3) {
    mse[iter] <- norm(omega0-c(betam), type = "2")
    
    delta <- threshold(regularizer, OMEGA %*% omega0 + gamma/rho, lambda1, rho, iota)
    eta <- threshold(regularizer, omega0 + nu/rho, lambda2, rho, iota)
    gamma <- gamma + rho * (OMEGA %*% omega0 - delta)
    nu <- nu + rho * (omega0 - eta)
    
    # calculate the vaules of objective function and Lagrangian function
    neg_log_likelihood <- 0
    for (m in 1:M) {
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:np[2])+(m-1)*np[2]]
      neg_log_likelihood <- neg_log_likelihood + cox_log_likelihood(beta, X, time, status)
    }
    coxloss[iter]<- neg_log_likelihood/M/np[1]
    object[iter] <- coxloss[iter] + regularization(regularizer, delta, lambda1, iota) +
      regularization(regularizer, eta, lambda2, iota)  
    lagrg[iter] <- object[iter] +
      sum(gamma*(OMEGA %*% omega0 - delta)) + rho/2*sum((OMEGA %*% omega0 - delta)^2) +
      sum(nu*(omega0 - eta)) + rho/2*sum((omega0 - eta)^2)   #(2)式
    
    # calcultate the transfer information from server to clients
    Delta_omega <- as.vector(H %*% omega0 / r) -
      as.vector(tau / r * ( - rho*t(OMEGA) %*% (delta - gamma/rho) - rho*eta + nu))
    
    # sample clients
    client_sample <- sort(sample(M, M * proportion))
    
    # calculate gradient on each client
    grad <- rep(0, length(omega0))
    
    
    for (m in client_sample) {
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:np[2]) + (m-1) * np[2]]   
      
      gradient <- cox_gradient(beta, X, time, status)
      grad[(1:np[2]) + (m-1) * np[2]] <-  as.vector(-gradient)
    }
    # update model weights
    omega <- Delta_omega - tau / r * grad/M/np[1]    
    # *******************
    # 2. 记录 omega 变化
    # *******************
    omega_history[iter, ] <- omega
    diff <- norm(omega - omega0, "2")
    
    iter <- iter + 1
    omega0 <- omega
  }
  
  omega <- round(omega, 2)
  
  return(list(mse = mse,object = object,lagrgian = lagrg, omega = omega, iter = iter,omega_history = omega_history[1:(iter - 1), ] ))
}



M=10
np = c(100, 15)

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)


data <- generate_federated_data(M, n, p, betam, seed = 2023, target_censor_rate = 0.2)

i <- rep(1:(M-1),(M-1):1)
j <- numeric()
for (m in 2:M) j <- c(j,m:M)
nM <- M*(M-1)/2
E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
                  x=c(rep(1,nM),rep(-1,nM)))
OMEGA <- kronecker(E,diag(1,np[2]))
ATA <- t(OMEGA) %*% OMEGA

rho <- 1     # rho <- 2
tau <- 0.1     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1

H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA

props <- c(0.1, 0.3, 0.5, 0.7, 0.9,1) 
iter_num <- 200     # 最大迭代次数
simu_num <- 10      # 仿真次数



simu6.4 <- function(seed) {
  set.seed(seed)
  M=10
  n=50
  p=15
  data <- generate_federated_data(M, n, p, betam, seed = seed, target_censor_rate = 0.2)
  # # 数据生成过程
  # data <- list()
  # for (m in 1:M) {
  #   X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  #   lin_pred <- X %*% betam[,m]
  #   T <- rexp(n, rate = exp(lin_pred))
  #   C <- rexp(n, rate = 1/1.8)
  #   observed_time <- pmin(T, C)
  #   status <- as.integer(T <= C)
  #   data[[m]] <- list(X = X, time = observed_time, status = status)
  # }
  
  Ufit <- UnitfitCox(data)
  
  mse_list <- list()
  score_list <- list()
  fit_MCP <- list()
  
  # Grid search for lambda1 and lambda2 using score method
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:6)]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:6)]
  
  fit_MCP <- fit_SCAD <- list()
  eval_MCP <- eval_SCAD <- list()
  
  
  BIC_MCP <- BIC_SCAD <- NULL
  
  n_total <- sum(sapply(data, function(d) length(d$time)))
  M <- length(data)
  
  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      # Ufit <- UnitfitCox(data)
      
      # PMfitCox 使用 Cox 模型 + 非凸正则
      fit2 <-PMfitCox(data, regularizer = "MCP", omega0=Ufit$beta[, 1], lambda1 =lambda1, lambda2 = lambda1, proportion = 1, OMEGA = OMEGA)
      
      omega2 <- matrix(fit2$omega, ncol = M)
      
      loglik2 <- 0
      
      for (m in 1:M) {
        d <- data[[m]]
        loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
      }
      
      df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
      
      bic2 <- 2 * loglik2 + log(n_total) * df2
      
      idx <- (i - 1) * length(lambdaSL2) + j
      BIC_MCP[idx] <- bic2
      
      fit_MCP[[idx]] <- omega2
    }
  }
  
  # 选择 BIC 最小
  idx_mcp <- which.min(BIC_MCP)
  
  beta.PMMCP <- fit_MCP[[idx_mcp]]
  
  # --- 返回最优的lambda1, lambda2组合 --- #
  i_mcp <- (idx_mcp - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_mcp - 1) %% length(lambdaSL2) + 1
  
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]

  
  # Initialize empty lists to store results for different proportions
  fit2_list <- list()
  
  # Loop over different proportions
  for (prop_idx in seq_along(props)) {
    prop <- props[prop_idx]
    
    # Fit the PMfitCox model with the optimal lambda values found by score minimization
    fit2 <- PMfitCox_simu(
      data, 
      regularizer = "MCP", 
      lambda1 = lambda1_opt_MCP, 
      lambda2 = lambda2_opt_MCP, 
      omega0 = Ufit$beta[, 2], 
      proportion = prop, 
      OMEGA = OMEGA,
      itermax = 200
    )
    
    # Store the MSE results for each proportion
    mse_list[[prop_idx]] <- fit2$mse
    fit2_list[[prop_idx]] <- fit2
  }
  
  # Assign names to the lists for easy reference
  names(fit2_list) <- props
  names(mse_list) <- props
  
  # results <- list(
  #   mse_list = mse_list,
  #   lambda1_opt_MCP = lambda1_opt_MCP,
  #   lambda2_opt_MCP = lambda2_opt_MCP,
  # )
  return(mse_list)
}


# 设置参数
m <- 100  

cl <- makeCluster(8)
registerDoParallel(cl)

# 并行执行
results <- foreach(i = 1:m, .errorhandling = 'pass',
                   .packages = c("MASS", "dplyr","ncvreg", "survival", "Matrix")) %dopar% simu6.4(seed=2023+i)


# 关闭并行
stopCluster(cl)

save.image('COX-simulation6.4-results/proportion_bic.Rdata')

load("E:/R/R语言代码文件存放/COX-simulation6.4-results/proportion_bic.Rdata")

# --- 整理结果 ---
all_data <- list()
for (simu in 1:m) {
  for (prop_idx in seq_along(props)) {
    prop <- props[prop_idx]
    mse_vec <- results[[simu]][[prop_idx]]
    
    if (all(is.na(mse_vec))) next
    
    # 检查是否需要补齐
    if (length(mse_vec) < iter_num) {
      last_mse <- mse_vec[length(mse_vec)]
      mse_vec <- c(mse_vec, rep(last_mse, iter_num - length(mse_vec)))
    }
    
    tmp <- data.frame(
      Simulation = simu,
      Proportion = prop,
      Iteration = 1:iter_num,  # << 这里一定是补到 itermax 次
      MSE = mse_vec
    )
    all_data[[length(all_data)+1]] <- tmp
  }
}
df_all <- bind_rows(all_data)
df_all <- df_all %>% mutate(logMSE = log(MSE))

# --- 检查数据结构 ---
head(df_all)

# --- 作图 ---
proportion <- ggplot(df_all, aes(x=Iteration, y=logMSE, color=factor(Proportion), linetype=factor(Proportion))) +
  stat_summary(fun = mean, geom = "line", size=1.5) +
  xlab('Iteration Number') +
  ylab('log(MSE)') +
  ggtitle('Cox Model: Proportion vs Iteration - MSE') +
  theme_bw(base_size=18) +
  theme(
    legend.title=element_text(size=16),
    legend.text=element_text(size=14),
    plot.title=element_text(hjust=0.5, size=20)
  ) +
  scale_color_brewer(palette="Set2", name="Proportion") +
  scale_linetype_manual(values=1:6, name="Proportion")
ggsave(filename = "../R-4.4.1/My_simulation/不同比例对比.png", plot =proportion , width = 12, height = 8, dpi = 300)
