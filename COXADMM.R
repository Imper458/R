############################################
path = setwd("E:/R/R-4.4.1") 

library(survival)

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
generate_federated_data <- function(M, n, p, betam, seed) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  # 设置协方差矩阵（例如单位对角+0.3相关性）
  Sigma <- matrix(0.3, nrow = p, ncol = p)
  diag(Sigma) <- 1
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)  # 使用 mvrnorm 生成特征
    lin_pred <- X %*% betam[,m]
    T <- rexp(n, rate = exp(lin_pred))  # 生存时间，rexp（）生成指数分布随机数，参数为rate（就是指数分布中的λ）
    # 生成右删失时间 C，从指数分布中抽取，参数为 1.8
    C <- rexp(n, rate = 1/1.8)
    # 计算实际观察到的生存时间和事件指示变量（delta）
    observed_time <- pmin(T, C)  # 观察到的生存时间是生存时间与删失时间的最小值
    status <- as.integer(T <= C)  # as.integer（）TRUE返回1,。事件发生指示：T <= C 表示事件发生，1 表示发生事件，0 表示删失
    
    
    data_list[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  return(data_list)
}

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
    # for (m in client_sample) {
    #   time <- data[[m]]$time
    #   status <- data[[m]]$status
    #   X <- data[[m]]$X
    #   beta <- omega0[(1:np[2])+(m-1)*np[2]]   
    #   
    #   risk_score <- X %*% beta
    #   exp_risk <- exp(risk_score)
    #   risk_set <- rev(cumsum(rev(exp_risk)))  #风险集
    #   
    #   gradient <- t(X) %*% (status - exp_risk / risk_set)
    #   grad[(1:np[2])+(m-1)*np[2]] <- grad[(1:np[2])+(m-1)*np[2]] - gradient   #负梯度？
    # }
    
    for (m in client_sample) {
      # 获取当前样本的数据
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:np[2]) + (m-1) * np[2]]   
      
      gradient <- cox_gradient(beta, X, time, status)
        
      # 更新梯度数组
      grad[(1:np[2]) + (m-1) * np[2]] <-  as.vector(-gradient)      #原本是 - gradient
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
seed = 2023
np <- c(n,p)
library(ncvreg)
library(ILAMM)
library(Matrix)
library(doParallel)

###beta真实值生成跟原文不一样
beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)

data <- generate_federated_data(M, n, p, betam = betam,seed = seed)  # 生成数据

omega0 <- numeric(0)
for (m in 1:M) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  y_surv <- Surv(time, status)
  n_m <- nrow(X)
  fit_lasso <- ncvsurv(X, y_surv, penalty = "MCP")
  BIC <- fit_lasso$loss + colSums(fit_lasso$beta != 0) * log(n_m) * log(p) / (2 * n_m)
  beta_lasso <- fit_lasso$beta[, which.min(BIC)]
  omega0 <- c(omega0, beta_lasso)  # 初始化系数 omega0 <- rep(0, M*p)
}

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
tau <- 1     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1

H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA




result <- PMfitCox(data, regularizer = "SCAD", omega0, lambda1 = 3, lambda2 = 1, proportion = 1, OMEGA = OMEGA)

### 7. 输出结果 ###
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







########################################################################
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




simu <- function(lambda1, lambda2, seed, M, n, p, betam, OMEGA) {
  set.seed(seed)
  data_list <- generate_federated_data(M, n, p, betam, seed)
  omega0 <- numeric(0)

  for (m in 1:M) {
    X <- data_list[[m]]$X
    time <- data_list[[m]]$time
    status <- data_list[[m]]$status
    y_surv <- Surv(time, status)
    n_m <- nrow(X)
    
    lambda_max <- max(abs(t(X) %*% status)) / n_m
    lambda_seq <- lambda_max * exp(seq(log(10), log(1e-6), length.out = 20))
    
    fit_lasso <- ncvsurv(X, y_surv, lambda = lambda_seq, penalty = "MCP")
    BIC <- fit_lasso$loss + colSums(fit_lasso$beta != 0) * log(n_m) * log(p) / (2 * n_m)
    beta_lasso <- fit_lasso$beta[, which.min(BIC)]
    beta_lasso[abs(beta_lasso) < 1e-4] <- 0
    omega0 <- c(omega0, beta_lasso)
  }
  
  fit_lasso <- PMfitCox(data = data_list, regularizer = "lasso", omega0 = omega0,
                        lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
  fit_MCP <- PMfitCox(data = data_list, regularizer = "MCP", omega0 = omega0,
                      lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
  fit_SCAD <- PMfitCox(data = data_list, regularizer = "SCAD", omega0 = omega0,
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
  
  return(rbind(
    Lasso = evallong(as.vector(fit_lasso$omega), betam),
    MCP = evallong(as.vector(fit_MCP$omega), betam),
    SCAD = evallong(as.vector(fit_SCAD$omega), betam)
  ))
}

build_OMEGA <- function(M, p) {
  i <- rep(1:(M-1), (M-1):1)
  j <- unlist(lapply(2:M, function(m) m:M))
  nM <- M * (M - 1) / 2
  E <- sparseMatrix(i = c(1:nM, 1:nM), j = c(i, j), x = c(rep(1, nM), rep(-1, nM)))
  OMEGA <- kronecker(E, diag(1, p))
  return(OMEGA)
}

library(doParallel)
lambda_grid <- c(10,1,0.27825,0.04641,0.00774)
m <- 10
M <- length(data)  # data 是联邦站点数据
p <- ncol(data[[1]]$X)
OMEGA <- build_OMEGA(M, p)

cl <- makeCluster(8)
registerDoParallel(cl)

for (i in 1:length(lambda_grid)) {
  for (j in 1:length(lambda_grid)) {
    results <- foreach(seed_i = 1:m, .combine = rbind,
                       .packages = c("ncvreg", "survival", "Matrix")) %dopar% {
                         simu(lambda1 = lambda_grid[i], lambda2 = lambda_grid[j],M=10,n=50,p=15, 
                              seed = 2023 + seed_i, betam = betam, OMEGA = OMEGA)
                       }
    save(results, file = paste0("Cox-simulation-results/l1_", i, "_l2_", j, ".Rdata"))
  }
}

stopCluster(cl)

###可视化
# library(ggplot2)
# library(reshape2)


# lambda_grid <- c(1,0.27825,0.04641,0.00774,0.00129)
# res_list <- list()
# 
# for (i in 1:length(lambda_grid)) {
#   for (j in 1:length(lambda_grid)) {
#     file_path <- paste0("Cox-simulation-results/l1_", i, "_l2_", j, ".Rdata")
#     if (file.exists(file_path)) {
#       load(file_path)  # 加载 results 对象
#       mean_res <- colMeans(do.call(rbind, simplify2array(results)), na.rm = TRUE)  # 平均指标
#       res_list[[paste(i, j, sep = "_")]] <- cbind(
#         lambda1 = lambda_grid[i],
#         lambda2 = lambda_grid[j],
#         model = rep(c("Lasso", "MCP", "SCAD"), each = length(mean_res) / 3),
#         metric = rep(names(mean_res)[1:(length(mean_res)/3)], times = 3),
#         value = mean_res
#       )
#     }
#   }
# }
# 
# res_df <- do.call(rbind, res_list)
# res_df <- as.data.frame(res_df)
# res_df$lambda1 <- as.numeric(res_df$lambda1)
# res_df$lambda2 <- as.numeric(res_df$lambda2)
# res_df$value <- as.numeric(res_df$value)
# 
# 
# # 示例：画出MSE指标热图
# plot_metric_heatmap <- function(metric_name) {
#   df <- subset(res_df, metric == metric_name)
#   
#   ggplot(df, aes(x = log10(lambda1), y = log10(lambda2), fill = value)) +
#     geom_tile() +
#     facet_wrap(~model) +
#     scale_fill_viridis_c(option = "plasma") +
#     labs(title = paste("Heatmap of", metric_name),
#          x = expression(log[10](lambda[1])),
#          y = expression(log[10](lambda[2])),
#          fill = metric_name) +
#     theme_minimal()
# }
# 
# # 举例：画出 MSE、FNR 和 FPR 的热图
# plot_metric_heatmap("MSE")
# plot_metric_heatmap("FNR")
# plot_metric_heatmap("FPR")
# 
# # 对 MCP 模型画折线图（lambda1 vs MSE）
# ggplot(subset(res_df, model == "MCP" & metric == "MSE"), 
#        aes(x = log10(lambda1), y = value, color = as.factor(round(log10(lambda2), 2)))) +
#   geom_line() + geom_point() +
#   labs(title = "MCP - MSE vs lambda1 for different lambda2",
#        x = expression(log[10](lambda[1])), y = "MSE", color = expression(log[10](lambda[2]))) +
#   theme_bw()
# 

# 加载所需的包
library(ggplot2)
library(reshape2)

# 读取 .Rdata 文件，计算均值并汇总
file_pattern <- "Cox-simulation-results/l1_.*_l2_.*\\.Rdata"  # 文件路径的正则匹配
files <- list.files("Cox-simulation-results", pattern = "^l1_\\d+_l2_\\d+\\.Rdata$", full.names = TRUE)


# 初始化一个列表来存储每个文件的结果
result_list <- list()

# 循环遍历每个文件
for (file in files) {
  load(file)  # 加载每个 Rdata 文件
  results_file <- results  # 假设 Rdata 文件中保存的对象名为 results
  
  # 对于每个模型，按行名 (Lasso, SCAD, MCP) 计算列均值
  results_avg <- aggregate(results_file,
                           by = list(Method = rownames(results_file)),
                           FUN = mean)
  
  # 将结果添加到列表中
  result_list[[file]] <- results_avg
}

# 将所有文件的结果合并
combined_results <- do.call(rbind, result_list)


# 假设 combined_results 是 data.frame，并且包含 Method 列
# 将 MSE 及之后的所有数值列取出来按 Method 分组求均值
library(dplyr)

summary_table <- combined_results %>%
  group_by(Method) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE)) %>%
  as.data.frame()

# 查看结果
print(summary_table)
#选最佳方法
best_method <- summary_table %>%
  slice_min(MSE) %>%
  pull(Method)
# 用最佳方法筛选 combined_results
best_results <- combined_results %>%
  filter(Method == best_method)
# 查看最佳方法和结果
cat("MSE 最小的模型方法是：", best_method, "\n")
print(best_results)

library(stringr)
lambda_grid_info <- str_match(rownames(best_results), "l1_(\\d+)_l2_(\\d+)\\.Rdata")
# 合并 lambda 索引到数据框中
best_results$lambda1_idx <- as.numeric(lambda_grid_info[, 2])
best_results$lambda2_idx <- as.numeric(lambda_grid_info[, 3])
library(viridis)
ggplot(best_results, aes(x = factor(lambda1_idx), y = factor(lambda2_idx), fill = F1)) +
  geom_tile(color = "white") +
  scale_fill_viridis(option = "D", direction = -1) +  # 更明显的颜色区分
  labs(
    title = "Lasso 模型 F1 值热力图",
    x = expression(lambda[1]~"索引"),
    y = expression(lambda[2]~"索引"),
    fill = "F1 分数"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14)
  )

rho <- 1     # rho <- 2
tau <- 10     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1
H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA
fit_lasso <- PMfitCox(data = data, regularizer = "lasso", omega0 = omega0,
                      lambda1 = 0.0074, lambda2 = 0.27825, proportion = 1, OMEGA = OMEGA)
omega_matrix <- matrix(result$omega, nrow = p, ncol = M)
print(omega_matrix)
matplot(fit_lasso$omega_history, type = "l", lty = 1, col = rainbow(ncol(fit_lasso$omega_history)),
        main = "omega 变化曲线", xlab = "迭代次数", ylab = "omega 值")















library(dplyr)

tab_lb <- NULL
for (i in 1:length(lambda_grid)) {
  for (j in 1:length(lambda_grid)) {
    file_path <- paste0("Cox-simulation-results/l1_", i, "_l2_", j, ".Rdata")
    load(file_path)
    df <- as.data.frame(simplify2array(results))
    # 添加方法标签（Lasso、MCP、SCAD）——重复 N 次，每 3 行一种方法
    df$Method <- rep(c("Lasso", "MCP", "SCAD"), times = nrow(df) / 3)
    var_by_method <- df %>%
      group_by(Method) %>%
      summarise(across(where(is.numeric), ~ var(., na.rm = TRUE)))
    
    tab_lb <- rbind(tab_lb, cbind(apply(simplify2array(results), 1:2, mean),
                                  SD = sqrt(apply(simplify2array(results), 1:2, var, na.rm = TRUE)[,1]),
                                  lower = apply(simplify2array(results), 1:2, quantile,0.25, na.rm = TRUE)[,1],
                                  upper = apply(simplify2array(results), 1:2, quantile,0.75, na.rm = TRUE)[,1])[,c(1,7,11:14)])
  }
}
lambda1_vec <- rep(rep(lambda_grid, each = length(lambda_grid) *15), times = 1)
lambda2_vec <- rep(rep(lambda_grid, each = 15, times = length(lambda_grid)))
tab_lb <- as.data.frame(cbind(lambda1 = lambda1_vec, lambda2 = lambda2_vec, tab_lb))
library(dplyr)

tab_lb_avg <- tab_lb %>%
  group_by(lambda1, lambda2) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = 'drop')


tab_lb$Method <- rep(c('PerFL-RSR-Lasso','PerFL-RSR-MCP','PerFL-RSR-SCAD'), length(lambda_grid))
ggplot(data = tab_lb, 
       aes(x=log(lambda), y=F1, colour=Method, linetype=Method)) + 
  geom_line(linewidth=1.5)+geom_point(size=3) +
  geom_ribbon(aes(ymin=lower, ymax=upper, fill = Method), 
              linetype=2, alpha=0.1) +
  xlab(expression('Regularization parameter log(' ~ lambda[2] ~')')) +
  ylab(expression( ~F[1]~ 'Score')) +
  theme_bw() + 
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        panel.border = element_rect(fill=NA,color="black", size=3, linetype="solid"),
        axis.ticks.y=element_line(color="black",linewidth=2,lineend = 10),
        axis.ticks.x=element_line(color="black",linewidth=2,lineend = 10),
        axis.title.x = element_text(vjust=0.1)) +
  theme(text = element_text(size=30)) +
  theme(legend.position=c(0.52,1), legend.justification=c(1,1),
        legend.text=element_text(size=25),
        legend.title=element_text(size=25)) +
  theme(legend.background = element_rect(fill=rgb(1,1,1,alpha = 0.001), colour = NA)) +
  theme(plot.margin = margin(1,1,1,1, "cm"))

dev.off()






















Unitfit2_Cox <- function(data_list) {
  library(ncvreg)

  M <- length(data_list)
  fit <- lapply(data_list, function(data_unit) {
    for (m in 1:M) {
      time <- data_list[[m]]$time
      status <- data_list[[m]]$status
      X <- data_list[[m]]$X
      # 构建Survival响应对象
      y_surv <- Surv(time, status)
      n <- nrow(X)
      p <- ncol(X)
      # 构造lambda路径
      lambda_max <- max(abs(t(X) %*% status)) / n
      lambda_seq <- lambda_max * exp(seq(log(10^1), log(10^-6), length.out = 20))

    # n <- nrow(X)
    # p <- ncol(X)

    # 构建Survival响应对象
    # y_surv <- Surv(time, status)

    # 构造lambda路径
    # lambda_max <- max(abs(t(X) %*% status)) / n
    # lambda_seq <- lambda_max * exp(seq(log(10^1), log(10^-6), length.out = 20))

    #### Lasso
    fit_lasso <- ncvsurv(X, y_surv, lambda = lambda_seq,penalty = "lasso")
    # plot(fit_lasso)
    # cvfit <- cv.ncvsurv(X, y_surv)
    # plot(cvfit)  #画出不同lumbda下的误差图
    # cvfit$lambda.min   #选出误差最小的lumbda

     which.min(fit_lasso$loss)
     beta_lasso <- fit_lasso$beta[, which.min(fit_lasso$loss)]

    # BIC_lasso <- apply(fit_lasso$beta, 2, function(b) {
    #   risk_score <- X %*% b
    #   loglik_lasso <- sum((risk_score[status == 1]) -
    #                   log(sapply(1:n, function(i) {
    #                     if (status[i] == 1) sum(exp(risk_score[i:n])) else 1
    #                   })))
    #   -2 * loglik_lasso + sum(b != 0) * log(n)
    # })
    # beta_lasso <- fit_lasso$beta[, which.min(BIC_lasso)]

    beta_lasso[abs(beta_lasso) < 1e-4] <- 0

    #### MCP
    fit_mcp <- ncvsurv(X, y_surv, lambda = lambda_seq, penalty = "MCP")
    which.min(fit_mcp$loss)
    beta_mcp <- fit_mcp$beta[, which.min(fit_mcp$loss)]

    # BIC_mcp <- apply(fit_mcp$beta, 2, function(b) {
    #   risk_score <- X %*% b
    #   loglik_mcp <- sum((risk_score[status == 1]) -
    #                   log(sapply(1:n, function(i) {
    #                     if (status[i] == 1) sum(exp(risk_score[i:n])) else 1
    #                   })))
    #   -2 * loglik_mcp + sum(b != 0) * log(n)
    # })
    # beta_mcp <- fit_mcp$beta[, which.min(BIC_mcp)]
    beta_mcp[abs(beta_mcp) < 1e-4] <- 0

    #### SCAD
    fit_scad <- ncvsurv(X, y_surv, lambda = lambda_seq, penalty = "SCAD")
    which.min(fit_scad$loss)
    beta_scad <- fit_scad$beta[, which.min(fit_scad$loss)]


    # BIC_scad <- apply(fit_scad$beta, 2, function(b) {
    #   risk_score <- X %*% b
    #   loglik_scad <- sum((risk_score[status == 1]) -
    #                   log(sapply(1:n, function(i) {
    #                     if (status[i] == 1) sum(exp(risk_score[i:n])) else 1
    #                   })))
    #   -2 * loglik_scad + sum(b != 0) * log(n)
    # })
    # beta_scad <- fit_scad$beta[, which.min(BIC_scad)]
    beta_scad[abs(beta_scad) < 1e-4] <- 0
    }
    return(list(
      Lasso = round(beta_lasso, 3),
      MCP = round(beta_mcp, 3),
      SCAD = round(beta_scad, 3)
    ))
  })

  # 合并估计系数
  beta_mat <- NULL
  for (i in 1:3) {
    beta_mat <- cbind(beta_mat, sapply(fit, `[[`, i))
  }

  eval.Ufit <- t(apply(beta_mat, 2, function(x) evallong(x, betam)))
  # row.names(eval.Ufit) <- c("Lasso", "MCP", "SCAD")

  return(list(beta = beta_mat,eval = eval.Ufit))
}
ud <- Unitfit2_Cox(data)




