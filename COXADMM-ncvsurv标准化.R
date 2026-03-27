#对数据标准化
path = setwd("E:/R/R-4.4.1") 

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
### 1. 生成模拟数据 ###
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


data <- generate_federated_data(M, n, p, betam, seed = 2023, target_censor_rate = 0.2)
sapply(data, function(d) mean(d$status == 0))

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
  np <- c(nrow(data[[1]]$X), ncol(data[[1]]$X))
  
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
  
  return(list(object = object,lagrgian = lagrg, omega = omega, iter = iter,omega_history = omega_history[1:(iter - 1), ] ))
}

### 6. 运行模拟 ###
M <- 10    # 5 个站点
n <- 50  # 每个站点 100 个样本
p <- 15    # 每个样本 5 个特征
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1
seed = 2023
np <- c(n,p)
library(ncvreg)
library(Matrix)
library(doParallel)

###beta真实值生成跟原文不一样
beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)

data <- generate_federated_data(M, n, p, betam = betam,seed = seed, target_censor_rate = 0.2,)  # 生成数据in
#############################################删失率
censor_rates <- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率

for(i in 1:M){
  censor_rates[i] <- sum(data[[i]]$status == 0) / length(data[[i]]$status)  # 注意：status == 0 表示删失
}
print(censor_rates)
#############################################
# lambda_seq <- c(10,1,0.27825,0.04641,0.00774)
# library(glmnet)
# lambda_global <- exp(-2)  # 全局统一 lambda
# omega0 <- numeric(0)
# omega0_matrix <- numeric(0)
# selected_lambda <- numeric(M)  # 用于记录每个客户端最终用的 lambda（应该接近 lambda_global）
# 
# for (m in 1:M) {
#   X <- data[[m]]$X
#   time <- data[[m]]$time
#   status <- data[[m]]$status
#   y_surv <- Surv(time, status)
#   
#   # 拟合完整路径
#   fit <- ncvsurv(X, y_surv, penalty = "MCP")
#   
#   # 找到最接近 lambda_global 的位置
#   lambda_diff <- abs(fit$lambda - lambda_global)
#   best_index <- which.min(lambda_diff)
#   
#   beta_global <- fit$beta[, best_index]
#   selected_lambda[m] <- fit$lambda[best_index]
#   omega0 <- c(omega0, beta_global)
#   
#   print(sprintf("Client %d 用的 lambda：%f（差值 %f）", m, selected_lambda[m], lambda_diff[best_index]))
# }
# 
# # 拼接成矩阵：p 行 M 列
# omega0_matrix <- matrix(omega0, nrow = p, ncol = M)
# print(omega0_matrix)

i <- rep(1:(M-1),(M-1):1)
j <- numeric()
for (m in 2:M) j <- c(j,m:M)
nM <- M*(M-1)/2
E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
                  x=c(rep(1,nM),rep(-1,nM)))
OMEGA <- kronecker(E,diag(1,np[2]))
OMEGA <- as.matrix(OMEGA)
ATA <- t(OMEGA) %*% OMEGA

rho <- 1     # rho <- 2
tau <- 0.1     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1

H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA
result <- PMfitCox(data, regularizer = "MCP", omega0, lambda1 =1.2916, lambda2 = 1.2916, proportion = 1, OMEGA = OMEGA)


omega_matrix <- matrix(result$omega, nrow = p, ncol = M)
print(omega_matrix)

# 绘制目标函数值变化
plot(result$object, type = "l", main = "目标函数值变化", xlab = "迭代次数", ylab = "目标函数值", col = "blue", lwd = 2)

if (!is.null(result$omega_history) && nrow(result$omega_history) > 1) {
  matplot(result$omega_history, type = "l", lty = 1, col = rainbow(ncol(result$omega_history)),
          main = "omega 变化曲线", xlab = "迭代次数", ylab = "omega 值")
} else {
  print("omega_history 为空，无法绘图")
}
omega_matrix <- matrix(result$omega, nrow = p, ncol = M)
print(omega_matrix)

beta_original <- matrix( nrow = p, ncol = M)
for (m in 1:M) {
  X <- data[[m]]$X
  X_sd <- apply(X, 2, sd)
  beta_original[,m] <- omega_matrix[,m] / X_sd
}
beta_original





##################################画出10个客户端中ncvsurv得到的beta随lambda变化图
library(ncvreg)
library(survival)
library(RColorBrewer)

M <- length(data)
p <- ncol(data[[1]]$X)

# 使用高对比颜色 Set1，如果 p > 15，可考虑组合多个调色板
colors <- brewer.pal(min(15, p), "Set1")

# 保存为PNG图片（推荐300dpi高清）
png(filename = "My_simulation/beta初值图.png", width = 12, height = 8, units = "in", res = 300)

# 每行5个图，共2行
par(mfrow = c(2, 5), mar = c(4, 4, 2, 1))

for (m in 1:M) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  y_surv <- Surv(time, status)
  
  fit <- ncvsurv(X, y_surv, penalty = "MCP")
  beta_mat <- fit$beta
  log_lambda <- log(fit$lambda)
  
  # 使用 matplot 画 beta 路径图
  matplot(
    x = log_lambda,
    y = t(beta_mat),
    type = "l",
    lty = 1,
    lwd = 3,
    col = colors,
    xlab = "log(lambda)",
    ylab = "Beta",
    main = paste("Client", m)
  )
  
  if (m == 1) {
    legend("topright",
           legend = paste0("V", 1:min(15, p)),
           col = colors,
           lty = 1,
           lwd = 3,
           cex = 0.8,
           bty = "n")
  }
}

par(mfrow = c(1, 1))  # 恢复默认画板
dev.off()  # 关闭图形设备，保存文件
###############################################################################对比AIC,BIC,CV三种方法哪个好
library(ncvreg)
library(survival)

compare_lambda_selection <- function(X, time, status, penalty = "MCP", seed = 123, nfolds = 10, main_title = NULL) {
  set.seed(seed)
  y_surv <- Surv(time, status)
  n <- nrow(X)
  p <- ncol(X)
  
  # 拟合模型
  fit <- ncvsurv(X, y_surv, penalty = penalty)
  df <- colSums(fit$beta != 0)
  log_lambda <- log(fit$lambda)
  
  # AIC & BIC
  AIC <- 2 * fit$loss + 2 * df
  BIC <- fit$loss + df * log(n) * log(p) / (2 * n)
  
  # CV
  cv_fit <- cv.ncvsurv(X, y_surv, penalty = penalty, seed = seed, nfolds = nfolds)
  cv_error <- cv_fit$cve
  cv_lambda <- log(cv_fit$lambda)
  
  # 加粗绘图
  plot(NULL, xlim = range(log_lambda), ylim = range(c(AIC, BIC, cv_error), na.rm = TRUE),
       xlab = expression(log(lambda)), ylab = "Criterion Value",
       main = ifelse(is.null(main_title), paste0("Model Selection Criteria (", penalty, ")"), main_title))
  lines(log_lambda, AIC, col = "blue", lwd = 3)       # 加粗
  lines(log_lambda, BIC, col = "red", lwd = 3)
  lines(cv_lambda, cv_error, col = "darkgreen", lwd = 3)
  
  legend("topright", legend = c("AIC", "BIC", "CV Error"),
         col = c("blue", "red", "darkgreen"), lwd = 3, cex = 0.9)
  
  points(log_lambda[which.min(AIC)], AIC[which.min(AIC)], pch = 19, col = "blue")
  points(log_lambda[which.min(BIC)], BIC[which.min(BIC)], pch = 19, col = "red")
  points(cv_lambda[which.min(cv_error)], cv_error[which.min(cv_error)], pch = 19, col = "darkgreen")
  
  return(list(
    lambda_path = fit$lambda,
    AIC = AIC,
    BIC = BIC,
    CV = cv_error,
    lambda_AIC = fit$lambda[which.min(AIC)],
    lambda_BIC = fit$lambda[which.min(BIC)],
    lambda_CV = cv_fit$lambda.min
  ))
}



# 保存为 PNG 图
png(filename = "My_simulation/lambda_selection_compare.png", width = 14, height = 8, units = "in", res = 300)

par(mfrow = c(2, 5), mar = c(4, 4, 3, 1))  # 每页 10 张图，适当留边

results_list <- list()

for (m in 1:10) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  
  result <- compare_lambda_selection(X, time, status,
                                     penalty = "MCP",
                                     seed = 2023 + m,
                                     main_title = paste("Client", m))
  results_list[[m]] <- result
}

par(mfrow = c(1, 1))
dev.off()  # 保存图像并关闭设备



#######################################################用CV画出10个客户端的误差和最优点
library(ggplot2)
library(tidyr)
library(dplyr)

# 初始化列表保存结果
cv_df_list <- list()
opt_point_list <- list()

for (m in 1:M) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  y_surv <- Surv(time, status)
  
  cv_fit <- cv.ncvsurv(X, y_surv, penalty = "MCP", seed = 123 + m)
  
  df <- data.frame(
    log_lambda = log(cv_fit$lambda),
    cv_error = cv_fit$cve,
    client = paste0("Client ", m)
  )
  cv_df_list[[m]] <- df
  
  # 提取最优点
  best_row <- df[which.min(df$cv_error), ]
  opt_point_list[[m]] <- best_row
}

# 合并所有客户端数据
cv_df <- bind_rows(cv_df_list)
opt_df <- bind_rows(opt_point_list)

# 绘图
ggplot(cv_df, aes(x = log_lambda, y = cv_error, color = client)) +
  geom_line(size = 1) +
  geom_point(data = opt_df, shape = 17, size = 4) +  # 三角形标记最优点
  geom_text(data = opt_df,
            aes(label = round(log_lambda, 2)),
            hjust = -0.2, vjust = -0.5,
            size = 4, show.legend = FALSE) +  # 标注 log(lambda)
  labs(title = "CV Error vs log(lambda) for Each Client",
       x = expression(log(lambda)),
       y = "CV Error") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")


########################################################################模拟
evalFit <- function(beta, beta0) {
  
  # beta: estimated coefficients
  # beta0: true coefficients
  
  beta = matrix(beta, ncol = 1)
  beta0 = matrix(beta0, ncol = 1)
  s <- sum(beta0 != 0)
  p <- length(beta)
  beta = matrix(beta, ncol = 1)
  beta0 = matrix(beta0, ncol = 1)
  
  TP_RMean = sum(which(beta != 0) %in% which(beta0 != 0))  # 真正例，统计在估计的非零系数中，正确匹配到真实非零系数的数量。
  FN_RMean = sum(which(beta == 0) %in% which(beta0 != 0))  #假负例，统计真实系数中非零但被估计为零的数量。
  FP_RMean = sum(!which(beta != 0) %in% which(beta0 != 0))  #假正例，统计估计的非零系数中，与真实非零系数不匹配的数量。
  recall_RMean = TP_RMean / (TP_RMean + FN_RMean)  #召回率，真正例占所有实际正例的比例。
  precision_RMean = TP_RMean / (TP_RMean + FP_RMean)  #精确率，真正例占所有估计正例的比例。
  if (is.nan(precision_RMean)) precision_RMean <- 0
  F1 <- 2*TP_RMean/(2*TP_RMean + FP_RMean + FN_RMean)  #F1得分，精确率和召回率的调和平均数。
  CP <- all(which(beta0 != 0) %in% which(beta != 0))  #完整性，检查所有真实非零系数是否都包含在估计的非零系数中。
  PCZ <- sum((beta == 0) * (beta0 == 0))/(p-s)   #正确估计为零的比例。
  PICZ <- sum((beta == 0) * (beta0 != 0))/s  #真实非零系数却被错误估计为零的比例。
  res <-
    c(TP = TP_RMean/s,
      FN = FN_RMean/s,
      FP = FP_RMean/(length(beta)-s),
      recall = recall_RMean,
      precision = precision_RMean,
      F1 = F1,
      CP = CP,
      PCZ = PCZ,
      PICZ = PICZ)
  res
}
#创建一个结果向量，包含前面计算的指标，并对某些指标进行了归一化处理，以便输出更具可解释性。

evallong <- function(omega, betam) {
  
  # omega: estimated coefficients估计系数矩阵。
  # betam: true coefficients真实系数矩阵，每列代表一组系数。
  
  M <- ncol(betam)  #betam 的列数，即不同系数集的数量。
  eval <- rep(0,9)  #eval: 初始化一个包含9个元素的结果向量，用于累计各项指标。
  for (m in 1:M) {
    eval <- eval + evalFit(omega[(1:np[2])+(m-1)*np[2]], betam[,m])  #从 omega 中提取对应部分，并使用 evalFit 计算评价指标。将这些指标累加到 eval 中。
  }
  eval  <- c(MSE = norm(omega-c(betam), type = "2"),    #计算 omega 和 betam 的均方误差（MSE）。
             eval/M,                                   #将累计的评价指标对所有系数集取平均值。
             AMS = length(unique(round(omega,3))))     #添加 AMS（近似模型稀疏性），即 omega 中独特估计值的数量，表示估计的多样性
  eval
}


##### FedAvg #####
fedavgcox <- function(data, regularizer = "lasso", omega0, 
                      lambda, proportion, itermax = 200) {
  
  # method: loss function, Huber or l2
  # regularizer: regularization method, lasso, MCP, or SCAD
  # omega0: iniital value of coefficients
  # sig: Huber loss parameter
  # lambda: regularization parameter for sparsity
  # proportion: proportion of clients to be communicated each round
  M <- ncol(betam)
  betaavg0 <- apply(matrix(omega0, ncol=M),1,mean)  #将向量 omega0 转换为一个矩阵，p行M列，每行取平均，最后得到一个p*1的矩阵
  nu <- rep(0,length(betaavg0))  
  lagrg <- huberloss <- object <- numeric()
  diff = iter = 1
  
  while (iter <= itermax & diff > 1e-3) {
    eta <- threshold(regularizer, betaavg0 + nu/rho, lambda, rho, iota)
    nu <- nu + rho * (betaavg0 - eta)
    
    client_sample <- sort(sample(M, M * proportion))
    grad <- rep(0, length(omega0))
    
    for (m in client_sample) {
      X <- data[[m]]$X
      time <- data[[m]]$time
      status <- data[[m]]$status
      y_surv <- Surv(time, status)
      beta <- betaavg0 
      
      gradient <- cox_gradient(beta, X, time, status)
      grad[(1:np[2]) + (m-1) * np[2]] <-  as.vector(-gradient)
      
    }
    
    gradavg <- apply(matrix(grad, ncol=M),1,sum)/proportion  #对所有客户端的梯度进行平均，用于更新全局参数。
    
    betaavg <- tau/(rho*tau+1) * (betaavg0/tau - gradavg/np[1]/M + rho*eta - nu)#更新全局参数
    
    diff <- norm(betaavg - betaavg0, "2")
    iter <- iter + 1
    betaavg0 <- betaavg
  }
  return(list(beta = round(betaavg,2), iter = iter))
}



##### UnitfitCox #####
UnitfitCox <- function(data) {
  fit <- lapply(data, function(dat) {
    time <- dat$time
    status <- dat$status
    X <- dat$X
    
    lambdaSL <- exp(seq(log(10 ^ 1), log(10 ^ -6), length = 20))
    
    # Lasso
    fit_lasso <- cv.ncvsurv(X, Surv(time, status), penalty = "lasso", lambda = lambdaSL, seed = 123)
    lam_lasso <- fit_lasso$lambda.min
    beta_lasso <- coef(fit_lasso, lambda = lam_lasso)
    
    # MCP
    fit_mcp <- cv.ncvsurv(X, Surv(time, status), penalty = "MCP", lambda = lambdaSL, seed = 123)
    lam_mcp <- fit_mcp$lambda.min
    beta_mcp <- coef(fit_mcp, lambda = lam_mcp)
    
    # SCAD
    fit_scad <- cv.ncvsurv(X, Surv(time, status), penalty = "SCAD", lambda = lambdaSL, seed = 123)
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
  
  # 计算评估指标（假设 betam 是已知的真值向量）
  eval_Ufit <- t(apply(beta_Ufit, 2, function(x) evallong(x, betam)))
  row.names(eval_Ufit) <- c("CoxLasso", "CoxMCP", "CoxSCAD")
  
  # 提取 lambda.min
  lambda_Ufit <- matrix(unlist(lapply(fit, function(x) x$lambda.min)), nrow = length(data), byrow = TRUE)
  colnames(lambda_Ufit) <- c("Lasso", "MCP", "SCAD")
  
  return(list(beta = beta_Ufit,
              eval = eval_Ufit,
              lambda.min = lambda_Ufit))
}




library(pROC)
library(ggplot2)

# 1. 获取真实标签（是否为非零系数）
true_beta <- as.vector(betam)
true_label <- as.numeric(true_beta != 0)  # 1 表示真正变量

# 2. 预测得分向量（取估计系数的绝对值）
# 假设你已经计算出以下估计向量（长度 = M * p）
omega_avg <- as.vector(rep(fit2_avg$beta, M))     # AvgMCP
omega_PM  <- as.vector(omega1_matrix)     # PMMCP
omega_BIC <- as.vector(beta.PMMCP)        # BICMCP

# 3. 构造 ROC 对象
roc_avg <- roc(true_label, abs(omega_avg))
roc_PM  <- roc(true_label, abs(omega_PM))
roc_BIC <- roc(true_label, abs(omega_BIC))

# 4. 整理绘图数据
df_roc <- rbind(
  data.frame(fpr = 1 - roc_avg$specificities, tpr = roc_avg$sensitivities, Method = "AvgMCP"),
  data.frame(fpr = 1 - roc_PM$specificities, tpr = roc_PM$sensitivities, Method = "PMMCP"),
  data.frame(fpr = 1 - roc_BIC$specificities, tpr = roc_BIC$sensitivities, Method = "BICMCP")
)

# 5. AUC 值
auc_avg <- round(auc(roc_avg), 3)
auc_PM <- round(auc(roc_PM), 3)
auc_BIC <- round(auc(roc_BIC), 3)

# 6. 显示曲线
df_roc$Method <- factor(df_roc$Method,
                        levels = c("AvgMCP", "PMMCP", "BICMCP"),
                        labels = c(
                          paste0("AvgMCP (AUC=", auc_avg, ")"),
                          paste0("PMMCP (AUC=", auc_PM, ")"),
                          paste0("BICMCP (AUC=", auc_BIC, ")")
                        ))

ggplot(df_roc, aes(x = fpr, y = tpr, color = Method)) +
  geom_line(size = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray60") +
  labs(title = "ROC Curve for Variable Selection (Cox + MCP)",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom")














################旧
simu6.1_score <- function(np, seed) {
  set.seed(seed)
  M <- ncol(betam)
  n <- np[1]
  p <- np[2]
  ##### data generation #####
  # data <- list()
  omega1 <- vector()
  omega2 <- vector()
  beta_mat <- list()
  fit2_ncv <- list()
  lambda_vec <- numeric(M)
  data <- generate_federated_data(M, n, p, betam = betam,seed = seed, target_censor_rate = 0.2,) 
  # for (m in 1:M) {
  #   
  #   X <- data[[m]]$X
  #   time <- data[[m]]$time
  #   status <- data[[m]]$status
  #   y_surv <- Surv(time, status)
  #   
  #   # 拟合完整路径
  #   fit2_ncv <- ncvsurv(X, y_surv, penalty = "MCP")
  #   omega1 <- c(omega1, fit2_ncv$beta)
  # 
  #   fit3_ncv <- ncvsurv(X, y_surv, penalty = "SCAD")
  #   omega2 <- c(omega2, fit3_ncv$beta)
  # }
  # omega1_matrix <- matrix(omega1, nrow = p, ncol = M)
  # omega2_matrix <- matrix(omega2, nrow = p, ncol = M)
  ##### Fitting by each unit #####
  Ufit <- UnitfitCox(data)
  
  ##### FedAvg #####
  fit2_avg <- fedavgcox(data, regularizer = "MCP", omega0 = Ufit$beta[,2] , lambda = 1, proportion=1, itermax = 200)
  fit3_avg <- fedavgcox(data, regularizer = "SCAD", omega0 = Ufit$beta[,2] , lambda = 0.1, proportion=1, itermax = 200)
  
  ##### Proposed method with fixed lambdas #####
  # fit2_fix <- PMfitCox(data = data, regularizer = "MCP", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
  # fit3_fix <- PMfitCox(data = data, regularizer = "SCAD", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
 
  
  ##### Grid search with evaluation (using BIC) #####
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
  
  fit_MCP <- fit_SCAD <- list()
  eval_MCP <- eval_SCAD <- list()
  
  
  BIC_MCP <- BIC_SCAD <- NULL
  
  n_total <- sum(sapply(data, function(d) length(d$time)))
  p <- np[2]
  M <- length(data)
  
  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      
      # PMfitCox 使用 Cox 模型 + 非凸正则
      fit2 <-PMfitCox(data, regularizer = "MCP", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      fit3 <- PMfitCox(data, regularizer = "SCAD", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      omega2 <- matrix(fit2$omega, ncol = M)
      omega3 <- matrix(fit3$omega, ncol = M)
      
      loglik2 <- 0
      loglik3 <- 0
      
      for (m in 1:M) {
        d <- data[[m]]
        loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
        loglik3 <- loglik3 + cox_log_likelihood(omega3[, m], d$X, d$time, d$status)
      }
      
      df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
      df3 <- sum(apply(omega3, 1, function(x) length(unique(x[x != 0]))))
      
      bic2 <- 2 * loglik2 + log(n_total) * df2
      bic3 <- 2 * loglik3 + log(n_total) * df3
      
      idx <- (i - 1) * length(lambdaSL2) + j
      BIC_MCP[idx] <- bic2
      BIC_SCAD[idx] <- bic3
      
      fit_MCP[[idx]] <- omega2
      fit_SCAD[[idx]] <- omega3
    }
  }
  
  # 选择 BIC 最小
  idx_mcp <- which.min(BIC_MCP)
  idx_scad <- which.min(BIC_SCAD)
  
  beta.PMMCP <- fit_MCP[[idx_mcp]]
  beta.PMSCAD <- fit_SCAD[[idx_scad]]
  
  # --- 返回最优的lambda1, lambda2组合 --- #
  i_mcp <- (idx_mcp - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_mcp - 1) %% length(lambdaSL2) + 1
  i_scad <- (idx_scad - 1) %/% length(lambdaSL2) + 1
  j_scad <- (idx_scad - 1) %% length(lambdaSL2) + 1
  
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]
  lambda1_opt_SCAD <- lambdaSL1[i_scad]
  lambda2_opt_SCAD <- lambdaSL2[j_scad]
  
  return(list(
    eval = rbind(
      Ufit$eval,
      AvgMCP = evallong(rep(fit2_avg$beta, M), betam),
      AvgSCAD = evallong(rep(fit3_avg$beta, M), betam),
      PMMCP = evallong(Ufit$beta[,2], betam),
      PMSCAD = evallong(Ufit$beta[,3], betam),
      BICMCP = evallong(as.vector(beta.PMMCP),betam),
      BICSCAD = evallong(as.vector(beta.PMSCAD),betam)
    ),
    par = list(
      lambda1_opt_MCP = lambda1_opt_MCP,
      lambda2_opt_MCP = lambda2_opt_MCP,
      lambda1_opt_SCAD = lambda1_opt_SCAD,
      lambda2_opt_SCAD = lambda2_opt_SCAD
    )
  ))
}
##### setting 1 #####
M = 10
np = c(50, 15)

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)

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

# 设置协方差矩阵（例如单位对角+0.3相关性）
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1

m <- 50

cl <- makeCluster(8)
registerDoParallel(cores=8)

results <- foreach(i = 1:m, .errorhandling = 'pass', 
                   .packages = c("ncvreg", "survival", "Matrix","MASS")) %dopar% simu6.1_score(np, seed = 2023+i)

stopCluster(cl)

save.image('Cox-simulation6.1-results/Score_M10_n50.Rdata')

##### setting 2 #####
M = 10
np = c(100, 15)

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)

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

# 设置协方差矩阵（例如单位对角+0.3相关性）
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1

m <- 50

cl <- makeCluster(8)
registerDoParallel(cores=8)

results <- foreach(i = 1:m, .errorhandling = 'pass', 
                   .packages = c("ncvreg", "survival", "Matrix","MASS")) %dopar% simu6.1_score(np, seed = 2023+i)

stopCluster(cl)

save.image('Cox-simulation6.1-results/Score_M10_n100.Rdata')
library(xtable)

##### setting 3 #####
M = 50
np = c(100, 15)

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)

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

# 设置协方差矩阵（例如单位对角+0.3相关性）
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1

m <- 50

cl <- makeCluster(8)
registerDoParallel(cores=8)

results <- foreach(i = 1:m, .errorhandling = 'pass', 
                   .packages = c("ncvreg", "survival", "Matrix","MASS")) %dopar% simu6.1_score(np, seed = 2023+i)

stopCluster(cl)

save.image('Cox-simulation6.1-results/Score_M50_n100.Rdata')
library(xtable)



##### Table 1 part 1 #####

load("E:/R/R-4.4.1/Cox-simulation6.1-results/Score_M10_n50.Rdata")

eval <- list()
for(mm in 1:5) {
  eval[[mm]] <- results[[mm]]$eval
}

rows <- c(4:9)
cols <- c(1,5,6,7,11)

means <- apply(simplify2array(eval), 1:2, mean, na.rm=TRUE)[rows,cols]
sds <- apply(simplify2array(eval), 1:2, sd, na.rm=TRUE)[rows,cols]
means <- round(means,2)
sds <- round(sds/sqrt(50),2)
means
sds
xtable(cbind(paste0(means[,1],'(',sds[,1],')'),means[,2:4],
             paste0(means[,5],'(',sds[,5],')')))
##### Table 1 part 2 #####

load("E:/R/R-4.4.1/Cox-simulation6.1-results/Score_M10_n100.Rdata")

eval <- list()
for(mm in 1:5) {
  eval[[mm]] <- results[[mm]]$eval
}

# rows <- c(2:5,8:9)
rows <- c(4:9)
cols <- c(1,5,6,7,11)

means <- apply(simplify2array(eval), 1:2, mean, na.rm=TRUE)[rows,cols]
sds <- apply(simplify2array(eval), 1:2, sd, na.rm=TRUE)[rows,cols]
means <- round(means,2)
sds <- round(sds/sqrt(50),2)
means
sds
xtable(cbind(paste0(means[,1],'(',sds[,1],')'),means[,2:4],
             paste0(means[,5],'(',sds[,5],')')))

##### Table 1 part 3 #####

load("E:/R/R-4.4.1/Cox-simulation6.1-results/Score_M50_n100.Rdata")

eval <- list()
for(mm in 1:5) {
  eval[[mm]] <- results[[mm]]$eval
}

# rows <- c(2:5,8:9)
rows <- c(4:9)
cols <- c(1,5,6,7,11)

means <- apply(simplify2array(eval), 1:2, mean, na.rm=TRUE)[rows,cols]
sds <- apply(simplify2array(eval), 1:2, sd, na.rm=TRUE)[rows,cols]
means <- round(means,2)
sds <- round(sds/sqrt(50),2)
means
sds
xtable(cbind(paste0(means[,1],'(',sds[,1],')'),means[,2:4],
             paste0(means[,5],'(',sds[,5],')')))




