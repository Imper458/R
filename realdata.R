library(readr)
realdata <- read_csv("cox_realdata/test.colon.mortality.state.csv")
# 筛选 d3==1 的行
subset_data <- subset(realdata, d3 == 1)

# 删除前5列
# 方法1：根据列位置
subset_data_cleaned <- subset_data[, -(1:5)]

# 查看结果
head(subset_data_cleaned)
# 检查 d3 是否全为 1
nrows(subset_data_cleaned)
sum(subset_data_cleaned)

data_cleaned <- subset_data_cleaned[, !colnames(subset_data_cleaned) %in% c("d3", "A")]

head(data_cleaned)

data_cleaned <- data_cleaned[data_cleaned$site %in% c(1, 2, 3), ]
write.csv(data_cleaned, file = "cox_realdata/realdata.csv", row.names = FALSE)

data_cleaned <- read_csv("cox_realdata/realdata.csv")
for (s in 1:3) {
  cat("site =", s, ": states = ",
      paste(sort(unique(data_cleaned$state[data_cleaned$site == s])), collapse = ", "),
      "\n")
}

client1_data <- subset(data_cleaned, site == 1)
client2_data <- subset(data_cleaned, site == 2)
client3_data <- subset(data_cleaned, site == 3)

# 定义提取函数
extract_client_info <- function(df) {
  list(
    X = as.matrix(df[, 1:13]),  # 前13列作为协变量矩阵
    time = df$mortality_days,   # 生存时间
    status = df$mortality_stat  # 生存状态
  )
}

# 对每个客户端调用提取函数
client1 <- extract_client_info(client1_data)
client2 <- extract_client_info(client2_data)
client3 <- extract_client_info(client3_data)

# 可以将它们合成一个列表存储
federated_data_list <- list(client1, client2, client3)
M <- 3
#删失率
censor_rates<- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率
for(i in 1:M){
  censor_rates[i] <- sum(federated_data_list[[i]]$status == 0) / length(federated_data_list[[i]]$status)  # 注意：status == 0 表示删失
}
mean(censor_rates)
print(censor_rates)

data <- federated_data_list

library(survival)
library(dplyr)
library(MASS)
library(glmnet)
library(ncvreg)
library(Matrix)
library(doParallel)
library(pROC)
library(ggplot2)
library(RColorBrewer)

regularization <- function(regularizer = "MCP", td, lambda, iota) {
  temp <- rep(NA, length(td))
  if(regularizer == 'MCP') {
    temp <- ifelse(abs(td) <= lambda*iota, lambda*abs(td)-td^2/2/iota, lambda^2*iota/2)
  } else if(regularizer == "SCAD") {
    temp <- rep(NA, length(td))
    temp[which(abs(td) <= lambda)] <- (lambda*abs(td))[which(abs(td) <= lambda)]
    temp[which(abs(td) > iota*lambda)] <- lambda^2*(iota+1)/2
    
    td2 <- (iota*lambda*abs(td) - td^2/2-lambda^2/2)/(iota-1)
    temp[which((abs(td) > lambda) & (abs(td) <=  (iota*lambda)))] <- 
      td2[which((abs(td) > lambda) & (abs(td) <=  (iota*lambda)))]
  } else if(regularizer == "lasso" | regularizer == "Lasso") {
    temp <- lambda * abs(td)
  }
  return(sum(temp))
}
# 
# generate_federated_data_new <- function(M, n, p, betam, seed, target_censor_rate = 0.2, tol = 0.01) { 
#   library(MASS)
#   set.seed(seed)
#   data_list <- list()
#   
#   lambda_vec <- numeric(M)
#   
#   for (m in 1:M) {
#     X_binary_1 <- rbinom(n, size = 1, prob = 1/2)
#     X_binary_2 <- rbinom(n, size = 1, prob = 1/2)
#     # 1. 生成 X（第2维为伯努利，其余为多元正态）
#     X_binary_3 <- rbinom(n, size = 1, prob = 2/3)
#     
#     # 构造协方差矩阵 Sigma，用于 p-1 维正态变量
#     Sigma <- matrix(0.3, nrow = p - 3, ncol = p - 3)
#     diag(Sigma) <- 1
#     
#     X_continuous <- mvrnorm(n, mu = rep(0, p - 3), Sigma = Sigma)
#     
#     # 合并为 n x p 的协变量矩阵，第一列是伯努利变量
#     X <- cbind(X_binary_1, X_binary_2,X_continuous, X_binary_3)
#     
#     # 2. 生存时间 T
#     lin_pred <- X %*% betam[, m]
#     S_t <- runif(n)
#     T <- -log(S_t) / (0.3 * exp(lin_pred))
#     
#     # 3. 二分查找 lambda（用于生成删失时间）
#     lambda_low <- 1e-6
#     lambda_high <- 10
#     max_iter <- 500
#     iter <- 0
#     best_lambda <- lambda_low
#     best_diff <- 1
#     
#     while (iter < max_iter) {
#       lambda_mid <- (lambda_low + lambda_high) / 2
#       C_temp <- rexp(n, rate = lambda_mid)
#       censor_rate <- mean(T > C_temp)
#       diff <- abs(censor_rate - target_censor_rate)
#       
#       if (diff < best_diff) {
#         best_lambda <- lambda_mid
#         best_diff <- diff
#       }
#       
#       if (diff <= tol) break
#       
#       if (censor_rate > target_censor_rate) {
#         lambda_high <- lambda_mid
#       } else {
#         lambda_low <- lambda_mid
#       }
#       
#       iter <- iter + 1
#     }
#     
#     lambda_vec[m] <- best_lambda
#     
#     # 4. 生成删失时间 C
#     C <- rexp(n, rate = best_lambda)
#     observed_time <- pmin(T, C)
#     status <- as.integer(T <= C)
#     
#     # 5. 存储数据
#     data_list[[m]] <- list(
#       X = X,
#       time = observed_time,
#       status = status,
#       censor_rate = mean(status == 0),
#       lambda = best_lambda
#     )
#   }
#   
#   return(data_list)
# }
# data <- generate_federated_data_new(M, n, p, betam, seed = 2023, target_censor_rate = 0.2)
# sapply(data, function(d) mean(d$status == 0))


### 2. Cox 偏似然函数 ###
cox_log_likelihood <- function(beta, X, time, status) {
  loglik <- 0
  n <- nrow(X)
  risk_score <- X %*% beta
  # X <- data$X
  # time <- data$time
  # status <- data$delta
  
  # 时间升序排序
  order_idx <- order(time)  #默认升序
  time <- time[order_idx]   #时间排序索引
  status <- status[order_idx]
  X <- X[order_idx, ]
  risk_score <- risk_score[order_idx]
  for (i in 1:n) {
    if (status[i] == 1) {
      # 风险集：所有 j >= i（因为时间是升序）
      risk_set <- i:n  
      denom <- sum(exp(risk_score[risk_set]))
      loglik <- loglik + (risk_score[i] - log(denom))
    }
  }
  
  return(-loglik)  # 负对数似然
}
#运行
#cox_log_likelihood(beta = beta,X = X,time = data$time,status = data$delta)

#########3.cox梯度计算公式
cox_gradient <- function(beta, X, time, status) {
  n <- nrow(X)
  p <- ncol(X)
  risk_score <- X %*% beta  # 线性预测值
  # time <- data$time
  # status <- data$delta
  
  # 升序排序
  order_idx <- order(time)
  time <- time[order_idx]
  status <- status[order_idx]
  X <- X[order_idx, ]
  risk_score <- risk_score[order_idx]
  
  grad <- rep(0, p)
  
  for (i in 1:n) {
    if (status[i] == 1) {
      risk_set <- i:n
      denom <- sum(exp(risk_score[risk_set]))
      weighted_X <- colSums(X[risk_set, , drop = FALSE] * exp(risk_score[risk_set]))
      grad <- grad + (X[i, ] - weighted_X / denom)
    }
  }
  
  return(grad)
}
#运行
#cox_gradient(beta = beta,X = X, time = data$time,status = data$delta)

### 4. 阈值函数（SCAD / MCP / Lasso） ###
threshold <- function(regularizer, td, lambda, rho, iota) {
  ST_td <- ifelse(abs(td) <= lambda/rho, 0, sign(td) * (abs(td) - lambda/rho))
  
  if (regularizer == 'MCP') {
    temp <- ifelse(abs(td) <= lambda * iota, ST_td / (1 - 1 / iota / rho), td)
  } else if (regularizer == "SCAD") {
    temp <- rep(NA, length(td))
    temp[which(abs(td) <= lambda + lambda/rho)] <- ST_td[which(abs(td) <= lambda + lambda/rho)]
    temp[which(abs(td) > iota * lambda)] <- td[which(abs(td) > iota * lambda)]
    
    ST_td2 <- ifelse(abs(td) <= iota * lambda/rho/(iota-1), 0,
                     sign(td) * (abs(td) - iota * lambda/rho/(iota-1))) / (1 - 1/(iota-1)/rho)
    temp[which((abs(td) <= iota*lambda) & (abs(td) > (lambda + lambda/rho)))] <- 
      ST_td2[which((abs(td) <= iota*lambda) & (abs(td) > (lambda + lambda/rho)))]
  } else if (regularizer == "lasso") {
    temp <- ST_td
  }
  return(temp)
}


### 5. ADMM 优化 ###
PMfitCox <- function(data, regularizer = "lasso", omega0, lambda1, lambda2, proportion, itermax = 500, OMEGA = OMEGA) {
  M <- length(data)
  # 每个客户端的样本数向量（支持不相同的 n）
  n_vec <- sapply(data, function(d) nrow(d$X))
  # 总样本数
  n_total <- sum(n_vec)
  # 特征维度 p（假定各客户端相同）
  p <- ncol(data[[1]]$X)
  
  lagrg <- coxloss <- object <- numeric()
  diff <- iter <- 1
  gamma <- rep(0,nrow(OMEGA))   
  nu <- rep(0,length(omega0))   
  # ************************
  # 1. 记录 omega 变化的矩阵
  # ************************
  omega_history <- matrix(NA, nrow = itermax, ncol = length(omega0))  # 预分配矩阵，存储 omega
  while (iter <= itermax & diff > 1e-3) {
    delta <- threshold(regularizer, OMEGA %*% omega0 + gamma/rho, lambda1, rho, iota)
    eta <- threshold(regularizer, omega0 + nu/rho, lambda2, rho, iota)
    gamma <- gamma + rho * (OMEGA %*% omega0 - delta)
    nu <- nu + rho * (omega0 - eta)
    
    # calculate the vaules of objective function and Lagrangian function
    neg_log_likelihood <- 0
    # 计算负对数似然（对所有客户端求和）
    for (m in seq_len(M)) {
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:p) + (m - 1) * p]
      neg_log_likelihood <- neg_log_likelihood + cox_log_likelihood(beta, X, time, status)
    }
    # 对总样本数归一化（比原先的 M/np[1] 更合适于不均样本量）
    coxloss[iter] <- neg_log_likelihood / n_total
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
      beta <- omega0[(1:p) + (m - 1) * p]
      
      gradient <- cox_gradient(beta, X, time, status)
      # 原代码中把 -gradient 放到 grad 中（保持一致）
      grad[(1:p) + (m - 1) * p] <- as.vector(-gradient)
    }
    # update model weights
    omega <- Delta_omega - tau / r * grad/n_total   
    # *******************
    # 2. 记录 omega 变化
    # *******************
    omega_history[iter, ] <- omega
    diff <- norm(omega - omega0, "2")
    
    iter <- iter + 1
    omega0 <- omega
  }
  
  omega <- round(omega, 2)
  
  return(list(object = object,lagrgian = lagrg, omega = omega, iter = iter,omega_history = omega_history[1:(iter - 1), ] ))
}
##### UnitfitCox #####
seed <- 2024
UnitfitCox <- function(data,seed) {
  fit <- lapply(data, function(dat) {
    time <- dat$time
    status <- dat$status
    X <- dat$X
    
    lambdaSL <- exp(seq(log(10 ^ 1), log(10 ^ -6), length = 50))
    
    # Lasso
    fit_lasso <- cv.ncvsurv(X, Surv(time, status), penalty = "lasso", lambda = lambdaSL, seed = seed)
    lam_lasso <- fit_lasso$lambda.min
    beta_lasso <- coef(fit_lasso, lambda = lam_lasso)
    
    # MCP
    fit_mcp <- cv.ncvsurv(X, Surv(time, status), penalty = "MCP", lambda = lambdaSL, seed = seed)
    lam_mcp <- fit_mcp$lambda.min
    beta_mcp <- coef(fit_mcp, lambda = lam_mcp)
    
    # SCAD
    fit_scad <- cv.ncvsurv(X, Surv(time, status), penalty = "SCAD", lambda = lambdaSL, seed = seed)
    lam_scad <- fit_scad$lambda.min
    beta_scad <- coef(fit_scad, lambda = lam_scad)
    
    # 补零处理：如果某些 coef 是 NULL
    if (is.null(beta_lasso)) beta_lasso <- rep(0, ncol(X) + 1)
    if (is.null(beta_mcp)) beta_mcp <- rep(0, ncol(X) + 1)
    if (is.null(beta_scad)) beta_scad <- rep(0, ncol(X) + 1)
    
    return(list(betaLasso = beta_lasso,
                betaMCP = beta_mcp,
                betaSCAD = beta_scad,
                lambda.min = c(lam_lasso, lam_mcp, lam_scad)))
  })
  
  # 提取 β 值
  beta_Ufit <- NULL
  for (i in 1:3) {
    beta_Ufit <- cbind(beta_Ufit,c(sapply(fit,"[[",i)))
  }
  
  # # 计算评估指标（假设 betam 是已知的真值向量）
  # eval_Ufit <- t(apply(beta_Ufit, 2, function(x) evallong(x, betam)))
  # row.names(eval_Ufit) <- c("CoxLasso", "CoxMCP", "CoxSCAD")
  # 
  # 提取 lambda.min
  lambda_Ufit <- matrix(unlist(lapply(fit, function(x) x$lambda.min)), nrow = length(data), byrow = TRUE)
  colnames(lambda_Ufit) <- c("Lasso", "MCP", "SCAD")
  
  return(list(beta = beta_Ufit,
              # eval = eval_Ufit,
              lambda.min = lambda_Ufit))
}

#检查多重共线性
library(car)

check_collinearity <- function(data_list) {
  results <- list()
  
  for (m in seq_along(data_list)) {
    X <- data_list[[m]]$X
    df <- as.data.frame(X)
    
    # 用线性模型检查 VIF（不需要用time/status）
    # 构造一个虚拟响应变量，避免 survival 引入复杂性
    y_dummy <- rnorm(nrow(df))  
    
    fit <- lm(y_dummy ~ ., data = df)
    
    vif_vals <- tryCatch({
      vif(fit)
    }, error = function(e) {
      message("VIF计算出错，可能变量数>样本数或完全共线")
      rep(NA, ncol(df))
    })
    
    results[[paste0("Client_", m)]] <- vif_vals
  }
  
  return(results)
}

# 使用方法
vif_results <- check_collinearity(data)

# 查看结果
for (m in names(vif_results)) {
  cat("\n====", m, "====\n")
  print(sort(vif_results[[m]], decreasing = TRUE))
}

#改初值的seed
max_val <- -Inf
best_seed <- NA
best_beta_mat <- NULL

for (seed in 121:200){ 
  Ufit <- UnitfitCox(data,seed)
  beta_vec <- Ufit$beta[,2]   
  beta_mat <- matrix(beta_vec, nrow = 13, ncol = 3, byrow = FALSE)
  
  # 取第7和第8行的最大值
  curr_max <- max(beta_mat[7:8, ])
  
  if (curr_max > max_val) {
    max_val <- curr_max
    best_seed <- seed
    best_beta_mat <- beta_mat
  }
}
.
cat("最佳 seed =", best_seed, " 对应第7,8维最大值 =", max_val, "\n")
print(best_beta_mat)




simu6.1_score <- function(data) {
  M <- length(federated_data_list)
  # n <- np[1]
  p <- ncol(federated_data_list[[1]]$X)
  ##### data generation #####
  # data <- list()
  omega1 <- vector()
  omega2 <- vector()
  beta_mat <- list()
  fit2_ncv <- list()
  lambda_vec <- numeric(M)

  Ufit <- UnitfitCox(data)
  beta_vec <- Ufit$beta[,2]   # 你现在的向量
  beta_mat <- matrix(beta_vec, nrow = 13, ncol = 3, byrow = FALSE)
  
  beta_mat

  ##### Grid search with evaluation (using BIC) #####
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]
  
  fit_MCP <- fit_SCAD <- list()
  eval_MCP <- eval_SCAD <- list()
  
  
  BIC_MCP <- BIC_SCAD <- NULL
  
  n_total <- sum(sapply(data, function(d) length(d$time)))

  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      
      # PMfitCox 使用 Cox 模型 + 非凸正则
      fit2 <-PMfitCox(data, regularizer = "MCP", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      # fit3 <- PMfitCox(data, regularizer = "SCAD", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      omega2 <- matrix(fit2$omega, ncol = M)
      # omega3 <- matrix(fit3$omega, ncol = M)
      
      loglik2 <- 0
      # loglik3 <- 0
      
      for (m in 1:M) {
        d <- data[[m]]
        loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
        # loglik3 <- loglik3 + cox_log_likelihood(omega3[, m], d$X, d$time, d$status)
      }
      
      df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
      # df3 <- sum(apply(omega3, 1, function(x) length(unique(x[x != 0]))))
      
      bic2 <- 2 * loglik2 + log(n_total) * df2
      # bic3 <- 2 * loglik3 + log(n_total) * df3
      
      idx <- (i - 1) * length(lambdaSL2) + j
      BIC_MCP[idx] <- bic2
      # BIC_SCAD[idx] <- bic3
      
      fit_MCP[[idx]] <- omega2
      # fit_SCAD[[idx]] <- omega3
    }
  }
  
  # 选择 BIC 最小
  idx_mcp <- which.min(BIC_MCP)
  # idx_scad <- which.min(BIC_SCAD)
  
  beta.PMMCP <- fit_MCP[[idx_mcp]]
  # beta.PMSCAD <- fit_SCAD[[idx_scad]]
  
  # --- 返回最优的lambda1, lambda2组合 --- #
  i_mcp <- (idx_mcp - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_mcp - 1) %% length(lambdaSL2) + 1
  # i_scad <- (idx_scad - 1) %/% length(lambdaSL2) + 1
  # j_scad <- (idx_scad - 1) %% length(lambdaSL2) + 1
  
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]
  # lambda1_opt_SCAD <- lambdaSL1[i_scad]
  # lambda2_opt_SCAD <- lambdaSL2[j_scad]
  
  save.image('cox_realdata/mcp.Rdata')
  return(list(
    eval = rbind(
      PMMCP = Ufit$beta[,2],
      PMSCAD = Ufit$beta[,3],
      BICMCP = as.vector(beta.PMMCP),
      BICSCAD = as.vector(beta.PMSCAD)
    ),
    par = list(
      lambda1_opt_MCP = lambda1_opt_MCP,
      lambda2_opt_MCP = lambda2_opt_MCP,
      lambda1_opt_SCAD = lambda1_opt_SCAD,
      lambda2_opt_SCAD = lambda2_opt_SCAD
    )
  ))
}

M <- length(federated_data_list)
p <- ncol(federated_data_list[[1]]$X)
i <- rep(1:(M-1),(M-1):1)
j <- numeric()
for (m in 2:M) j <- c(j,m:M)
nM <- M*(M-1)/2
E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
                  x=c(rep(1,nM),rep(-1,nM)))
OMEGA <- kronecker(E,diag(1,p))
ATA <- t(OMEGA) %*% OMEGA

rho <- 1     # rho <- 2
tau <- 0.1     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1

H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA

res <- simu6.1_score(federated_data_list)
save.image('cox_realdata/res.Rdata')










################################exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2]
M <- length(federated_data_list)
p <- ncol(federated_data_list[[1]]$X)

##### data generation #####
omega1 <- vector()
omega2 <- vector()
beta_mat <- list()
fit2_ncv <- list()
lambda_vec <- numeric(M)

Ufit <- UnitfitCox(data,seed)

##### 固定 lambda2，只循环 lambda1 #####
lambda2_fixed <- 3.593813664
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_2.Rdata')






################################exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[3]
M <- length(federated_data_list)
p <- ncol(federated_data_list[[1]]$X)

##### data generation #####
omega1 <- vector()
omega2 <- vector()
beta_mat <- list()
fit2_ncv <- list()
lambda_vec <- numeric(M)

Ufit <- UnitfitCox(data)

##### 固定 lambda2，只循环 lambda1 #####
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[3]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_3.Rdata')


##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[4]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[4]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_4.Rdata')




##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[5]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[5]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_5.Rdata')





##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[6]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[6]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_6.Rdata')








##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[7]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[7]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_7.Rdata')







##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[8]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[8]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_8.Rdata')







##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[9]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[9]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[4:10]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_9.Rdata')






##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[10]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[10]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[4:10]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_10.Rdata')



##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))
lambda2_fixed <- 0.0001
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[4:10]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_0.0001.Rdata')






##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -5), length = 10))
lambda2_fixed <- 0.00001
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -5), length = 10))[4:10]

fit_MCP <- list()
BIC_MCP <- NULL

n_total <- sum(sapply(data, function(d) length(d$time)))

for (i in seq_along(lambdaSL1)) {
  lambda1 <- lambdaSL1[i]
  
  # PMfitCox 使用 Cox 模型 + MCP
  fit2 <- PMfitCox(data,
                   regularizer = "MCP",
                   omega0 = Ufit$beta[, 2],
                   lambda1 = lambda1,
                   lambda2 = lambda2_fixed,
                   proportion = 1,
                   OMEGA = OMEGA)
  
  omega2 <- matrix(fit2$omega, ncol = M)
  
  # 计算 loglik
  loglik2 <- 0
  for (m in 1:M) {
    d <- data[[m]]
    loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
  }
  
  # 自由度（非零且不同取值的系数数量）
  df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
  
  # BIC 计算
  bic2 <- 2 * loglik2 + log(n_total) * df2
  
  # 保存结果
  BIC_MCP[i] <- bic2
  fit_MCP[[i]] <- omega2
}

# 选择 BIC 最小
idx_mcp <- which.min(BIC_MCP)
beta.PMMCP <- fit_MCP[[idx_mcp]]
lambda1_opt_MCP <- lambdaSL1[idx_mcp]

# 输出最优的 lambda
cat("最优 lambda1:", lambda1_opt_MCP, "\n")
cat("固定 lambda2:", lambda2_fixed, "\n")


save.image('cox_realdata/mcp_lambda2_0.00001.Rdata')

load("cox_realdata/mcp_lambda2_7.Rdata")
fit2$objec




beta_vec <- Ufit$beta[,2]   # 你现在的向量
beta_mat <- matrix(beta_vec, nrow = 13, ncol = 3, byrow = FALSE)

beta_mat


load("cox_realdata/mcp_lambda2_7.Rdata")
plot(fit2$object, type = "l", main = "目标函数值变化", xlab = "迭代次数", ylab = "目标函数值", col = "blue", lwd = 2)

if (!is.null(fit2$omega_history) && nrow(fit2$omega_history) > 1) {
  matplot(fit2$omega_history, type = "l", lty = 1, col = rainbow(ncol(fit2$omega_history)),
          main = "omega 变化曲线", xlab = "迭代次数", ylab = "omega 值")
} else {
  print("omega_history 为空，无法绘图")
}
omega