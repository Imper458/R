#对数据标准化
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
### 1. 生成模拟数据 ###（标准化）
generate_federated_data <- function(M, n, p, betam, seed) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  
  Sigma <- matrix(0.5, nrow = p, ncol = p)
  diag(Sigma) <- 1
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    T <- rexp(n, rate = exp(lin_pred))
    C <- rexp(n, rate = 1 / 1.8)
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)
    
    # ✳️ 标准化 X
    X_scaled <- scale(X)
    
    data_list[[m]] <- list(X = X_scaled, time = observed_time, status = status)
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
  gamma <- rep(1,nrow(OMEGA))   
  nu <- rep(1,length(omega0))   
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
library(glmnet)
omega0 <- numeric(0)
lambda_seq <- c(10,1,0.27825,0.04641,0.00774)
for (m in 1:M) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  y_surv <- Surv(time, status)
  n_m <- nrow(X)
  fit <- glmnet(X, y_surv, family = "cox", alpha = 1)
  cv_fit <- cv.glmnet(X, y_surv, family = "cox", alpha = 1, lambda = lambda_seq)
  lambda_min <- cv_fit$lambda.min
  beta_init <- as.numeric(coef(fit, s = lambda_min))
  omega0 <- c(omega0,beta_init)
}
omega0_matrix <- matrix(omega0, nrow = p, ncol = M)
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
result <- PMfitCox(data, regularizer = "SCAD", omega0, lambda1 = 0.3, lambda2 = 0.1, proportion = 1, OMEGA = OMEGA)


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




library(ncvreg)
library(survival)
library(RColorBrewer)

M <- length(data)
p <- ncol(data[[1]]$X)
colors <- brewer.pal(min(15, p), "Set1")  # 最多支持 15 个颜色（Set1）

par(mfrow = c(2, 5), mar = c(4, 4, 2, 1))

for (m in 1:M) {
  X <- data[[m]]$X
  time <- data[[m]]$time
  status <- data[[m]]$status
  y_surv <- Surv(time, status)
  
  fit <- ncvsurv(X, y_surv, penalty = "MCP")
  beta_mat <- fit$beta
  log_lambda <- log(fit$lambda)
  
  matplot(
    x = log_lambda,
    y = t(beta_mat),
    type = "l",
    lty = 1,
    col = colors,
    xlab = "log(lambda)",
    ylab = "Beta",
    main = paste("Client", m)
  )
  
  # 只在第一个子图添加图例
  if (m == 1) {
    legend("topright", legend = paste0("V", 1:min(15, p)),
           col = colors, lty = 1, cex = 0.7, bty = "n")
  }
}
par(mfrow = c(1, 1))  # 重置画板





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
    
    cv_fit <- cv.glmnet(X, y_surv, family = "cox", alpha = 1, lambda = lambda_seq)
    lambda_min <- cv_fit$lambda.min
    beta_init <- as.numeric(coef(fit, s = lambda_min))
    omega0 <- c(omega0,beta_init)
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
                       .packages = c("glmnet", "survival", "Matrix")) %dopar% {
                         simu(lambda1 = lambda_grid[i], lambda2 = lambda_grid[j],M=10,n=50,p=15, 
                              seed = 2023 + seed_i, betam = betam, OMEGA = OMEGA)
                       }
    save(results, file = paste0("Cox-simulation-glmnet-results/l1_", i, "_l2_", j, ".Rdata"))
  }
}

stopCluster(cl)




############################################################################梯度下降

cox_init_federated <- function(data_list, lambda_star = 0.1, 
                               lr = 1e-3, max_iter = 500, tol = 1e-5) {
  library(survival)
  
  M <- length(data_list)
  p <- ncol(data_list[[1]]$X)
  beta_list <- lapply(1:M, function(i) rep(0, p))  # 初始化 beta_m
  beta_history <- list()  # 🆕 用于记录每次迭代的 beta_list
  
  for (iter in 1:max_iter) {
    beta_old <- beta_list
    beta_history[[iter]] <- beta_list  # 📝 记录当前迭代的 beta
    for (m in 1:M) {
      time <- data_list[[m]]$time
      status <- data_list[[m]]$status
      X <- data_list[[m]]$X
      beta_m <- beta_list[[m]]
      
      gradient <- cox_gradient(beta_m, X, time, status)
      
      # 计算惩罚项梯度
      grad_penalty <- rep(0, p)
      for (m2 in 1:M) {
        if (m2 != m) {
          grad_penalty <- grad_penalty + 2 * (beta_m - beta_list[[m2]])
        }
      }
      grad_total <- -gradient + lambda_star * grad_penalty
      
      # 更新
      beta_list[[m]] <- beta_m - lr * grad_total
    }
    
    # 判断收敛
    diff <- sum(sapply(1:M, function(m) sum((beta_list[[m]] - beta_old[[m]])^2)))
    if (diff < tol) {
      message("Converged at iteration: ", iter)
      beta_history[[iter + 1]] <- beta_list  # 记录最终一轮
      break
    }
  }
  
  return(list(beta_list = beta_list, iter = iter, beta_history = beta_history))
}


res <- cox_init_federated(data_list = data, lambda_star = 0.001, 
                   lr = 5e-2, max_iter = 200, tol = 1e-3)
res$beta_list
omega_matrix <- matrix(res$beta_list, nrow = p, ncol = M)
#可视化
visualize_beta_trajectory <- function(beta_history, var_index = 2) {
  library(ggplot2)
  library(reshape2)
  
  M <- length(beta_history[[1]])
  iters <- length(beta_history)
  
  df <- data.frame(iter = rep(1:iters, each = M),
                   client = rep(paste0("Client_", 1:M), times = iters),
                   beta_value = unlist(lapply(beta_history, function(betas) 
                     sapply(betas, function(beta) beta[var_index]))))
  
  ggplot(df, aes(x = iter, y = beta_value, color = client)) +
    geom_line(size = 1) +
    labs(title = paste("Trajectory of Beta[", var_index, "] over Iterations"),
         x = "Iteration", y = paste("Beta[", var_index, "]")) +
    theme_minimal()
}
visualize_beta_trajectory(res$beta_history, var_index = 2)



##########################异质性检测
library(survival)
set.seed(42)

# 1. 模拟两个客户端的数据（M = 2）
n <- 100  # 每个客户端样本数
p <- 2    # 协变量维度

# 客户端 1：beta = (-5, 0)
X1 <- matrix(rnorm(n * p), n, p)
beta1 <- c(-5, 0)
linpred1 <- X1 %*% beta1
T1 <- rexp(n, rate = exp(linpred1))  # 生存时间
C1 <- rexp(n, rate = 0.1)            # 随机删失
time1 <- pmin(T1, C1)
status1 <- as.numeric(T1 <= C1)

# 客户端 2：beta = (5, 0)
X2 <- matrix(rnorm(n * p), n, p)
beta2 <- c(5, 0)
linpred2 <- X2 %*% beta2
T2 <- rexp(n, rate = exp(linpred2))
C2 <- rexp(n, rate = 0.1)
time2 <- pmin(T2, C2)
status2 <- as.numeric(T2 <= C2)

# 2. 拟合每个客户端的 Cox 模型
fit1 <- coxph(Surv(time1, status1) ~ X1)
fit2 <- coxph(Surv(time2, status2) ~ X2)

# 3. 提取系数
coef1 <- coef(fit1)
coef2 <- coef(fit2)

cat("客户端 1 拟合系数:\n"); print(coef1)
cat("客户端 2 拟合系数:\n"); print(coef2)

# 4. 可视化比较 beta 差异
barplot(rbind(coef1, coef2), beside = TRUE, col = c("skyblue", "salmon"),
        legend.text = c("Client 1", "Client 2"),
        names.arg = c("X1", "X2"), main = "各客户端 Cox 模型系数")

# 5. 简单检验（例如第一维的差异）
diff <- abs(coef1[1] - coef2[1])
cat("\n第一维系数差异（|coef1 - coef2|）: ", round(diff, 3), "\n")






