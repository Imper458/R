####用BIC选最优的lambda1，lambda2组合，虽然bic小，但是omega准确度很差
# simu6.1 <- function(np, seed) {
#   
#   set.seed(123)
#   ##### data generation #####
#   
#   data <- list()
#   omega0 <- numeric(0)
#   # 设置协方差矩阵（例如单位对角+0.3相关性）
#   Sigma <- matrix(0.3, nrow = p, ncol = p)
#   diag(Sigma) <- 1
#   for (m in 1:M) {
#     X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)  # 使用 mvrnorm 生成特征
#     lin_pred <- X %*% betam[,m]
#     T <- rexp(n, rate = exp(lin_pred))  # 生存时间，rexp（）生成指数分布随机数，参数为rate（就是指数分布中的λ）
#     # 生成右删失时间 C，从指数分布中抽取，参数为 1.8
#     C <- rexp(n, rate = 1/1.8)
#     # 计算实际观察到的生存时间和事件指示变量（delta）
#     observed_time <- pmin(T, C)  # 观察到的生存时间是生存时间与删失时间的最小值
#     status <- as.integer(T <= C)  # as.integer（）TRUE返回1,。事件发生指示：T <= C 表示事件发生，1 表示发生事件，0 表示删失
#     
#     
#     data[[m]] <- list(X = X, time = observed_time, status = status)
#   }
#   
#   
#   ##### Fitting by each unit #####
#   Ufit <- UnitfitCox(data)
#   #######################################新加的代码
#   o <- matrix(Ufit$beta[,2], nrow = np[2], ncol = M)
#   print(o)
#   ##### FedAvg #####
#   fit2_avg <- fedavgcox(data, regularizer = "MCP",
#                      omega0 = Ufit$beta[,2], 
#                      lambda = 0.01, proportion=1, itermax = 200)
#   fit3_avg <- fedavgcox(data, regularizer = "SCAD",
#                      omega0 = Ufit$beta[,2],
#                      lambda = 0.01, proportion=1, itermax = 200)
#   
#   ##### Proposed method with fixed lambdas #####
#   fit2_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2],
#                        lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
#   fit3_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2],
#                        lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
#   ######################################
#   # omega_matrix <- matrix(fit2_fix$omega, nrow = np[2], ncol = M)
#   # print(omega_matrix)
#   # matplot(fit2_fix$omega_history, type = "l", lty = 1, col = rainbow(ncol(fit2_fix$omega_history)),
#   #         main = "omega 变化曲线", xlab = "迭代次数", ylab = "omega 值")
#   
#   
#   ##### BIC for Cox #####
#   lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -6), length = 10))
#   lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -6), length = 10))
#   
#   
#   fit_MCP <- fit_SCAD <- list()
#   BIC_MCP <- BIC_SCAD <- NULL
#   
#   for (i in 1:length(lambdaSL1)) {
#     for (j in 1:length(lambdaSL2)) {
#       lambda1 <- lambdaSL1[i]
#       lambda2 <- lambdaSL2[i]
#       
#       fit2 <- PMfitCox(data, regularizer = "MCP",
#                        lambda1 = lambda1, lambda2 = lambda2,
#                        omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
#       fit3 <- PMfitCox(data, regularizer = "SCAD",
#                        lambda1 = lambda1, lambda2 = lambda2,
#                        omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
#       
#       omega2 <- matrix(fit2$omega, ncol = M)
#       omega3 <- matrix(fit3$omega, ncol = M)
#       
#       loglik2 <- loglik3 <- 0
#       df2 <- df3 <- 0
#       
#       for (m in 1:M) {
#         X <- data[[m]]$X
#         time <- data[[m]]$time
#         status <- data[[m]]$status
#   
#         #计算偏似然
#         fit2_m <- cox_log_likelihood(beta=omega2, X, time, status)
#         
#         fit3_m <- cox_log_likelihood(beta=omega3, X, time, status)
#         
#         loglik2 <- loglik2 + fit2_m
#         loglik3 <- loglik3 + fit3_m
#       }
#       
#       # 计算自由度：全局唯一非零参数数
#       df2 <- sum(apply(omega2, 1, function(x) length(unique(round(x, 6))) > 1))
#       df3 <- sum(apply(omega3, 1, function(x) length(unique(round(x, 6))) > 1))
#       
#       n_total <- M * np[1]
#       BIC_MCP[(i - 1) * length(lambdaSL2) + j] <- -2 * loglik2 + log(n_total) * df2
#       BIC_SCAD[(i - 1) * length(lambdaSL2) + j] <- -2 * loglik3 + log(n_total) * df3
#       
#       fit_MCP[[(i - 1) * length(lambdaSL2) + j]] <- fit2$omega
#       fit_SCAD[[(i - 1) * length(lambdaSL2) + j]] <- fit3$omega
#     }
#   }
#   
#   #选出 BIC 最小对应的 β
#   beta.PMMCP <- fit_MCP[[which.min(BIC_MCP)]]
#   beta.PMSCAD <- fit_SCAD[[which.min(BIC_SCAD)]]
#   
#   idx_min <- which.min(BIC_MCP)
#   i <- (idx_min - 1) %/% length(lambdaSL2) + 1     #只保留“商”的整数部分
#   j <- (idx_min - 1) %% length(lambdaSL2) + 1      #取余数
#   
#   lambda1_opt <- lambdaSL1[i]
#   lambda2_opt <- lambdaSL2[j]
#   
#   return(list(eval = rbind(Ufit$eval,
#                            AvgMCP = evallong(rep(fit2_avg$beta,M),betam),
#                            AvgSCAD = evallong(rep(fit3_avg$beta,M),betam),
#                            PMMCP = evallong(as.vector(fit2_fix$omega),betam),
#                            PMSCAD = evallong(as.vector(fit3_fix$omega),betam),
#                            BICMCP = evallong(as.vector(beta.PMMCP),betam),
#                            BICSCAD = evallong(as.vector(beta.PMSCAD),betam)),
#               par = c(lambda1_opt = lambdaSL1[i], lambda2_opt = lambdaSL2[j])))
# }








# #基于 evallong() 评估函数（比如 MSE）的方法来选取最优的 lambda1 和 lambda2,结果不如原本的Ufit$beta[,2]
# simu6.1 <- function(np, seed) {
#   set.seed(seed)
#   ##### data generation #####
#   data <- list()
#   omega0 <- numeric(0)
#   M <- ncol(betam)
#   
#   for (m in 1:M) {
#     X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
#     lin_pred <- X %*% betam[,m]
#     T <- rexp(n, rate = exp(lin_pred))
#     C <- rexp(n, rate = 1/1.8)
#     observed_time <- pmin(T, C)
#     status <- as.integer(T <= C)
#     data[[m]] <- list(X = X, time = observed_time, status = status)
#   }
#   
#   ##### Fitting by each unit #####
#   Ufit <- UnitfitCox(data)
#   # o <- matrix(Ufit$beta[,2], nrow = np[2], ncol = M)
#   # print(o)
#   
#   ##### FedAvg #####
#   fit2_avg <- fedavgcox(data, regularizer = "MCP", omega0 = Ufit$beta[,2], lambda = 0.01, proportion=1, itermax = 200)
#   fit3_avg <- fedavgcox(data, regularizer = "SCAD", omega0 = Ufit$beta[,2], lambda = 0.01, proportion=1, itermax = 200)
#   
#   ##### Proposed method with fixed lambdas #####
#   fit2_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
#   fit3_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
#   
#   ##### Grid search with evaluation (replacing BIC) #####
#   lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]
#   lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]
#   
#   fit_MCP <- fit_SCAD <- list()
#   eval_MCP <- eval_SCAD <- list()
#   
#   for (i in 1:length(lambdaSL1)) {
#     for (j in 1:length(lambdaSL2)) {
#       lambda1 <- lambdaSL1[i]
#       lambda2 <- lambdaSL2[j]
#       
#       fit2 <- PMfitCox(data, regularizer = "MCP", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
#       fit3 <- PMfitCox(data, regularizer = "SCAD", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
#       
#       omega2 <- as.vector(fit2$omega)
#       omega3 <- as.vector(fit3$omega)
#       
#       eval_MCP[[(i - 1) * length(lambdaSL2) + j]] <- evallong(omega2, betam)
#       eval_SCAD[[(i - 1) * length(lambdaSL2) + j]] <- evallong(omega3, betam)
#       
#       fit_MCP[[(i - 1) * length(lambdaSL2) + j]] <- omega2
#       fit_SCAD[[(i - 1) * length(lambdaSL2) + j]] <- omega3
#     }
#   }
#   
#   all_MSE_MCP <- sapply(eval_MCP, function(x) x["MSE"])
#   all_MSE_SCAD <- sapply(eval_SCAD, function(x) x["MSE"])
#   idx_min_MCP <- which.min(all_MSE_MCP)
#   idx_min_SCAD <- which.min(all_MSE_SCAD)
#   beta.PMMCP <- fit_MCP[[idx_min_MCP]]
#   beta.PMSCAD <- fit_SCAD[[idx_min_SCAD]]
#   
#   i_mcp <- (idx_min_MCP - 1) %/% length(lambdaSL2) + 1
#   j_mcp <- (idx_min_MCP - 1) %% length(lambdaSL2) + 1
#   i_scad <- (idx_min_SCAD - 1) %/% length(lambdaSL2) + 1
#   j_scad <- (idx_min_SCAD - 1) %% length(lambdaSL2) + 1
#   
#   lambda1_opt_MCP <- lambdaSL1[i_mcp]
#   lambda2_opt_MCP <- lambdaSL2[j_mcp]
#   lambda1_opt_SCAD <- lambdaSL1[i_scad]
#   lambda2_opt_SCAD <- lambdaSL2[j_scad]
#   
#   return(list(
#     eval = rbind(
#       Ufit$eval,
#       AvgMCP = evallong(rep(fit2_avg$beta, M), betam),
#       AvgSCAD = evallong(rep(fit3_avg$beta, M), betam),
#       PMMCP = evallong(as.vector(fit2_fix$omega), betam),
#       PMSCAD = evallong(as.vector(fit3_fix$omega), betam),
#       MSEMCP = eval_MCP[[idx_min_MCP]],
#       MSESCAD = eval_SCAD[[idx_min_SCAD]]
#     ),
#     par = list(
#       lambda1_opt_MCP = lambda1_opt_MCP,
#       lambda2_opt_MCP = lambda2_opt_MCP,
#       lambda1_opt_SCAD = lambda1_opt_SCAD,
#       lambda2_opt_SCAD = lambda2_opt_SCAD
#     )
#   ))
# }
# 
# 
# ##### setting 1 #####
# M = 10
# np = c(50, 15)
# 
# beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
# beta2 <- c(0,5,10,rep(0,np[2]-2-1))
# betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)
# 
# i <- rep(1:(M-1),(M-1):1)
# j <- numeric()
# for (m in 2:M) j <- c(j,m:M)
# nM <- M*(M-1)/2
# E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
#                   x=c(rep(1,nM),rep(-1,nM)))
# OMEGA <- kronecker(E,diag(1,np[2]))
# ATA <- t(OMEGA) %*% OMEGA
# 
# rho <- 1     # rho <- 2
# tau <- 0.1     # tau <- 1
# iota <- 3.7 
# r = (1+norm(ATA,"2"))*rho*tau + 1
# 
# H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA
# 
# # 设置协方差矩阵（例如单位对角+0.3相关性）
# Sigma <- matrix(0.3, nrow = p, ncol = p)
# diag(Sigma) <- 1
# 
# m <- 10
# 
# cl <- makeCluster(8)
# registerDoParallel(cores=8)
# 
# results <- foreach(i = 1:m, .errorhandling = 'pass', 
#                    .packages = c("ncvreg", "survival", "Matrix","MASS")) %dopar% simu6.1(np, seed = 2023+i)
# 
# stopCluster(cl)
# 
# save.image('Cox-simulation6.1-results/MSE_M10_n50.Rdata')
# 
# ############################test
# seed=2028
# f5 <- PMfitCox(data, regularizer = "MCP", lambda1 = 0.2782559, lambda2 = 0.007742637, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# f5o <- matrix(f5$omega, nrow = p, ncol = M)
# print(f5o)
# seed=2029
# f6 <- PMfitCox(data, regularizer = "MCP", lambda1 = 10, lambda2 = 1.668101, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# f6o <- matrix(f6$omega, nrow = p, ncol = M)
# print(f6o)
# seed=2031
# f8 <- PMfitCox(data, regularizer = "MCP", lambda1 = 0.2782559, lambda2 = 0.007742637, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# f8o <- matrix(f8$omega, nrow = p, ncol = M)
# print(f8o)
# seed=2033
# f10 <- PMfitCox(data, regularizer = "MCP", lambda1 = 0.2782559, lambda2 = 0.007742637, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# f10o <- matrix(f10$omega, nrow = p, ncol = M)
# print(f8o)
# 
# seed=2024
# t1 <- PMfitCox(data, regularizer = "MCP", lambda1 = 1.29155, lambda2 = 0.02154435, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# t1o <- matrix(t1$omega, nrow = p, ncol = M)
# print(t1o)
# 
# seed=2028
# t5 <- PMfitCox(data, regularizer = "MCP", lambda1 = 1.29155, lambda2 = 0.007742637, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
# t5o <- matrix(t5$omega, nrow = p, ncol = M)
# print(t5o)








##########################？？？？？？？？？？？？？？
########################################################################
# simu <- function(lambda2, seed) {
#   
#   M <- 10
#   p <- 15
#   n <- 50
#   set.seed(seed)
#   data_list <- list()
#   # 设置协方差矩阵（例如单位对角+0.5相关性）
#   Sigma <- matrix(0.5, nrow = p, ncol = p)
#   diag(Sigma) <- 1
#   
#   for (m in 1:M) {
#     X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)  # 使用 mvrnorm 生成特征
#     X <- scale(X)
#     if(i <= 5) {
#       lin_pred <- X %*% beta1
#     } else {
#       lin_pred <- X %*% beta2
#     }
#     T <- rexp(n, rate = exp(lin_pred))  
#     C <- rexp(n, rate = 1/1.8)
#     observed_time <- pmin(T, C)  
#     status <- as.integer(T <= C)  
#     
#     data_list[[m]] <- list(X = X, time = observed_time, status = status)
#   }
#   
#   # M <- length(data_list)
#   # p <- ncol(data_list[[1]]$X)
#   omega0 <- numeric(0)  # 初始化为空向量
#   ##### data generation #####
#   for (u in 1:M) {
#           time <- data_list[[u]]$time
#           status <- data_list[[u]]$status
#           X <- data_list[[u]]$X
#           # 构建Survival响应对象
#           y_surv <- Surv(time, status)
#           n <- nrow(X)
#           p <- ncol(X)
#    
#           # lambda_max <- max(abs(t(X) %*% status)) / n
#           # lambda_seq <- lambda_max * exp(seq(log(10^1), log(10^-6), length.out = 20))
#           
#           ## Fitting by each unit with square loss ###
#           ## LASSO
#           # fit_lasso <- ncvsurv(X, y_surv, lambda = lambda_seq,penalty = "lasso")
#           fit_lasso <- ncvsurv(X, y_surv,penalty = "lasso")
#           
#           # plot(fit_lasso)  # 路径图
#           # cvfit <- cv.ncvsurv(X, y_surv)   # 使用交叉验证拟合
#           # plot(cvfit)  # CV误差图  # 画出交叉验证误差图
#           # cvfit$lambda.min                # 输出误差最小对应的lambda值
#           lambda_seq <- fit_lasso$lambda
#           beta_lasso <- fit_lasso$beta[, which.min(fit_lasso$loss)]
#           beta_lasso[abs(beta_lasso) < 1e-4] <- 0
#    
#           omega0 <- c(omega0, beta_lasso)  # 拼接结果
#   }
# 
#   
#   fit1 <- PMfit00(data, regularizer = "lasso",
#                 lambda1=0.00774, lambda2=lambda2, 
#                 proportion = 1,
#                 omega0 = omega0, itermax = 200)
#   
#   fit2 <- PMfit00(data, regularizer = "MCP",
#                 lambda1=1.668, lambda2=lambda2, 
#                 proportion = 1,
#                 omega0 = omega0, itermax = 200)
#   
#   fit3 <- PMfit00(data, regularizer = "SCAD",
#                 lambda1=1.668, lambda2=lambda2, 
#                 proportion = 1,
#                 omega0 = omega0, itermax = 200)
#   
#   return(rbind(PMLasso = evallong(as.vector(fit1$omega),betam),
#                PMMCP = evallong(as.vector(fit2$omega),betam),
#                PMSCAD = evallong(as.vector(fit3$omega),betam)))
# }
# 
# lambdaSL = exp(seq(log(10 ^ 1), log(10 ^ -6), length = 10))
# 
# m=5
# 
# cl <- makeCluster(8)
# registerDoParallel(cores=8)
# 
# for (t in 1:length(lambdaSL)) {
#   results <- foreach(i = 1:m, .errorhandling = 'pass',
#                      .packages = c('MASS','ncvreg','survival')) %dopar% simu(lambda2 = lambdaSL[t], seed = 2023+i)
# 
#   save.image(paste0('Cox-simulation-results/lambda2_',t,'.Rdata'))
# }
# # for (t in 1:length(lambdaSL)) {
# #   results <- for(i in 1:m){
# #     simu(lambda2 = lambdaSL[t], seed = 2023+i,data_list = data)
# #     save.image(paste0('Cox-simulation-results/lambda2_',t,'.Rdata'))
# #   } 
# #   
# # }
# 
# stopCluster(cl)





library(MASS)       # for mvrnorm
library(dplyr)      # for bind_rows
library(parallel)   # for detectCores
library(doParallel) # for foreach
library(foreach)

# 单次仿真函数
simu6.4 <- function(seed) {
  set.seed(seed)
  
  data <- list()
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[,m]
    T <- rexp(n, rate = exp(lin_pred))
    C <- rexp(n, rate = 1/1.8)
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)
    data[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  Ufit <- UnitfitCox(data)
  
  mse_list <- list()
  for (prop_idx in seq_along(props)) {
    prop <- props[prop_idx]
    
    fit2 <- PMfitCox_simu(
      data, 
      regularizer = "MCP", 
      lambda1 = 1.29155, 
      lambda2 = 0.4641589, 
      omega0 = Ufit$beta[, 2], 
      proportion = prop, 
      OMEGA = OMEGA,
      itermax = 200
    )
    
    mse_list[[prop_idx]] <- fit2$mse
  }
  
  names(mse_list) <- props
  return(mse_list)
}

# 设置参数
m <- 10  
# 其他参数 n, p, M, Sigma, betam, props, OMEGA 要在外面准备好！


cl <- makeCluster(8)
registerDoParallel(cl)

# 并行执行
results <- foreach(i = 1:m, .errorhandling = 'pass',
                   .packages = c("MASS", "dplyr","ncvreg", "survival", "Matrix")) %dopar% simu6.4(seed=2023+i)


# 关闭并行
stopCluster(cl)

save.image('COX-simulation6.4-results/proportion.Rdata')

load("E:/R/R语言代码文件存放/COX-simulation6.4-results/proportion.Rdata")



for (simu in 1:simu_num) {
  cat("Simulation:", simu, "\n")
  
  set.seed(seed+simu)
  
  # 生成数据
  data <- list()
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[,m]
    T <- rexp(n, rate = exp(lin_pred))
    C <- rexp(n, rate = 1/1.8)
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)
    data[[m]] <- list(X = X, time = observed_time, status = status)
  }
  # 初始Ufit和OMEGA
  Ufit <- UnitfitCox(data)
  
  
  # 初始化空列表，分别存每个 prop 的 PMfitCox 结果和 mse结果
  fit2_list <- list()
  mse_list <- list()
  
  for (prop_idx in seq_along(props)) {
    prop <- props[prop_idx]
    cat("  Proportion:", prop, "\n")
    
    # 拟合 PMfitCox
    fit2 <- PMfitCox_simu(
      data, 
      regularizer = "MCP", 
      lambda1 = 1.29155, 
      lambda2 = 0.4641589, 
      omega0 = Ufit$beta[, 2], 
      proportion = prop, 
      OMEGA = OMEGA,
      itermax = 200
    )
    
    # 保存每个 prop 的拟合结果
    fit2_list[[prop_idx]] <- fit2
    
    # 保存每个 prop 的 MSE 序列
    mse_list[[prop_idx]] <- fit2$mse
  }
  
  # 给列表加上名字（prop的值，方便后续提取）
  names(fit2_list) <- props
  names(mse_list) <- props
  
  results[[simu]] <- mse_list
}


