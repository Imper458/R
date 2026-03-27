library(MASS)
library(ggplot2)
library(dplyr)
# 固定参数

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

# ############################################################探究rate对删失率的影响
# # 设定 rate 序列（指数分布的参数）
# rate_seq <- exp(seq(log(1e-6), log(100), length.out = 200))
# # censor_rate_vec_20 <- numeric(length(rate_seq))
# # censor_rate_vec_40 <- numeric(length(rate_seq))
# # censor_rate_vec_60 <- numeric(length(rate_seq))
# 
# 初始化 plot_df
# plot_df <- data.frame()

plot_df <- data.frame(rate = numeric(0),
                      client = factor(),
                      censor_rate = numeric(0),
                      seed = factor())

for (seed in 1:4) {
  set.seed(seed)
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    S_t <- runif(n)
    T <- -log(S_t) / (0.03 * exp(lin_pred))   # 生存时间
    for (r in rate_seq) {
      C <- rexp(n, rate = r)                    # 截尾时间
      status <- as.integer(T <= C)
      censor_rate <- mean(status == 0)
      plot_df <- rbind(plot_df, data.frame(
        seed = seed,
        rate = r,
        client = as.factor(m),
        censor_rate = censor_rate
      ))
    }
  }
}

# 
# library(scales)
# plots <- list()
# for (i in 1:100) {
#   df_seed <- filter(plot_df, seed == i)
#   pl <- ggplot(df_seed, aes(x = rate, y = censor_rate, color = client, group = client)) +
#     geom_line(size = 1) +
#     geom_point(size = 1) +
#     scale_x_continuous(
#       trans = "log10",
#       labels = scales::label_number(accuracy = 0.000001, trim = TRUE)
#     ) +
#     labs(title = paste("Seed =", i),   # 注意这里用 i 不是 seed
#          x = "Exponential Rate",
#          y = "Censoring Rate",
#          color = "Client") +
#     theme_minimal(base_size = 12) +
#     theme(
#       plot.title = element_text(hjust = 0.5, face = "bold"),
#       legend.position = "right"
#     )
#   plots[[i]] <- pl   # 这句必须加
# }
# library(gridExtra)
# grid.arrange(grobs = plots[1:4], ncol = 2, nrow = 2)
# library(ggplot2)
# # 先创建多图排列对象
# g <- grid.arrange(grobs = plots, ncol = 2, nrow = 2)
# ggsave(filename = "My_simulation/全连续删失率变化.png", plot = g, width = 12, height = 8, dpi = 300)

##########################################################################################
#循环100次
# library(ggplot2)
# ggplot(plot_df, aes(x = rate, y = censor_rate, group = interaction(client, seed), color = factor(seed))) +
#   geom_line(alpha = 0.4, size = 0.6) +
#   scale_x_continuous(
#     trans = "log10",
#     labels = scales::label_number(accuracy = 0.000001, trim = TRUE)
#   ) +
#   labs(
#     title = "Censoring Rate vs Exponential Rate across 100 Seeds",
#     x = "Exponential Rate",
#     y = "Censoring Rate",
#     color = "seed"
#   ) +
#   theme_minimal(base_size = 12) +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold"),
#     legend.position = "right"  
#   )
library(ggplot2)
library(dplyr)

# 计算每个 client 在每个 rate 下的平均删失率 ± 标准差
summary_df <- plot_df %>%
  group_by(client, rate) %>%
  summarise(
    mean_censor = mean(censor_rate),
    sd_censor = sd(censor_rate),
    .groups = "drop"
  )

# 汇总图
gg <- ggplot(summary_df, aes(x = rate, y = mean_censor, color = client, group = client)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = mean_censor - sd_censor, ymax = mean_censor + sd_censor, fill = client),
              alpha = 0.2, color = NA) +
  scale_x_continuous(
    trans = "log10",
    labels = scales::label_number(accuracy = 0.000001, trim = TRUE)
  ) +
  labs(title = "Censoring Rate vs Exponential Rate",
       x = "Exponential Rate",
       y = "Average Censoring Rate",
       color = "Client",
       fill = "Client") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  )

ggsave(filename = "My_simulation/全连续删失率变化(new).pdf", plot = gg, width = 12, height = 8, dpi = 300)







###############################################自适应删失率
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


da <- generate_federated_data(M, n, p, betam, seed = 6, target_censor_rate = 0.2)
sapply(da, function(d) mean(d$status == 0))
# 初始化一个 M × 100 的矩阵，用于存储每次每个客户端的删失率
censor_matrix <- matrix(0, nrow = M, ncol = 100)

for (s in 1:100) {
  da <- generate_federated_data(M, n, p, betam, seed = s, target_censor_rate = 0.2)
  censor_rates <- sapply(da, function(d) mean(d$status == 0))
  censor_matrix[, s] <- censor_rates  # 每一列是一次实验中每个客户端的删失率
}

# 每个客户端的平均删失率（行均值）
avg_censor_rate_per_client <- rowMeans(censor_matrix)

# 输出结果
avg_censor_rate_per_client


#############分别生成删失率为20,40,60的data
data_20 <- generate_federated_data(M, n, p, betam, seed = 1, target_censor_rate = 0.2)
data_40 <- generate_federated_data(M, n, p, betam, seed = 1, target_censor_rate = 0.4)
data_60 <- generate_federated_data(M, n, p, betam, seed = 1, target_censor_rate = 0.6)

##########################################################################删失率20%
seed=1
generate_federated_data20 <- function(M, n, p, betam, seed) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    S_t <-  runif(n, min = 0, max = 1)      #生成0-1的均匀分布随机数
    T <- -log(S_t)/(0.3*exp(lin_pred))#生存时间
    # ✳️ 不同客户端设置不同的截尾时间生成方式
    if (m <= M/2) {
      C <- rexp(n, rate = 0.0001)        # 截尾机制 1
    } else {
      C <- rexp(n, rate = 1e-6)          # 截尾机制 2
    }
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)#如果生存时间更小（T <= C），那就是事件先发生，返回1，表示发生时间/死亡；如果T > C,那就是删失先发生，返回0，表示删失
    #0：删失  ；1：死亡
    
    data_list[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  return(data_list)
}
data_list_20 <- generate_federated_data20(M, n, p, betam = betam,seed = seed)  # 生成数据
censor_rates_20 <- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率
for(i in 1:M){
  censor_rates_20[i] <- sum(data_list_20[[i]]$status == 0) / length(data_list_20[[i]]$status)  # 注意：status == 0 表示删失
}
print(censor_rates_20)
mean(censor_rates_20)


##########################################################################删失率40%
seed=1
generate_federated_data40 <- function(M, n, p, betam, seed) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    S_t <-  runif(n, min = 0, max = 1)      #生成0-1的均匀分布随机数
    T <- -log(S_t)/(0.3*exp(lin_pred))#生存时间
    # ✳️ 不同客户端设置不同的截尾时间生成方式
    if (m <= M/2) {
      C <- rexp(n, rate = 0.01)        # 截尾机制 1
    } else {
      C <- rexp(n, rate = 0.01)          # 截尾机制 2
    }
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)#如果生存时间更小（T <= C），那就是事件先发生，返回1，表示发生时间/死亡；如果T > C,那就是删失先发生，返回0，表示删失
    #0：删失  ；1：死亡
    
    data_list[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  return(data_list)
}
data_list_40 <- generate_federated_data40(M, n, p, betam = betam,seed = seed)  # 生成数据
censor_rates_40 <- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率
for(i in 1:M){
  censor_rates_40[i] <- sum(data_list_40[[i]]$status == 0) / length(data_list_40[[i]]$status)  # 注意：status == 0 表示删失
}
print(censor_rates_40)
mean(censor_rates_40)


##########################################################################删失率60%
seed=1
generate_federated_data60 <- function(M, n, p, betam, seed) {
  library(MASS)
  set.seed(seed)
  data_list <- list()
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[, m]
    S_t <-  runif(n, min = 0, max = 1)      #生成0-1的均匀分布随机数
    T <- -log(S_t)/(0.3*exp(lin_pred))#生存时间
    # ✳️ 不同客户端设置不同的截尾时间生成方式
    if (m <= M/2) {
      C <- rexp(n, rate = 4.8)        # 截尾机制 1
    } else {
      C <- rexp(n, rate = 5.8)          # 截尾机制 2
    }
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)#如果生存时间更小（T <= C），那就是事件先发生，返回1，表示发生时间/死亡；如果T > C,那就是删失先发生，返回0，表示删失
    #0：删失  ；1：死亡
    
    data_list[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  return(data_list)
}
data_list_60 <- generate_federated_data60(M, n, p, betam = betam,seed = seed)  # 生成数据
censor_rates_60 <- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率
for(i in 1:M){
  censor_rates_60[i] <- sum(data_list_60[[i]]$status == 0) / length(data_list_60[[i]]$status)  # 注意：status == 0 表示删失
}
print(censor_rates_60)
mean(censor_rates_60)



##############################################################################跑模型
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
#ncvsurv选择beta初值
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


#######################################################################删失率20
Ufit <- UnitfitCox(data_20)
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
fit_MCP <- fit_SCAD <- list()
eval_MCP <- eval_SCAD <- list()
BIC_MCP <- BIC_SCAD <- NULL
n_total <- sum(sapply(data_20, function(d) length(d$time)))

total_iter <- length(lambdaSL1) * length(lambdaSL2)
pb <- txtProgressBar(min = 0, max = total_iter, style = 3)  # 创建进度条
counter <- 0

for (i in 1:length(lambdaSL1)) {
  for (j in 1:length(lambdaSL2)) {
    lambda1 <- lambdaSL1[i]
    lambda2 <- lambdaSL2[j]
    
    counter <- counter + 1
    setTxtProgressBar(pb, counter)  # 更新进度条
    
    # PMfitCox 使用 Cox 模型 + 非凸正则
    fit2 <-PMfitCox(data_20, regularizer = "MCP", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
    fit3 <- PMfitCox(data_20, regularizer = "SCAD", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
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
close(pb)  # 关闭进度条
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




#######################################################################删失率40
Ufit <- UnitfitCox(data_40)
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))
lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))
fit_MCP <- fit_SCAD <- list()
eval_MCP <- eval_SCAD <- list()
BIC_MCP <- BIC_SCAD <- NULL
n_total <- sum(sapply(data_40, function(d) length(d$time)))

total_iter <- length(lambdaSL1) * length(lambdaSL2)
pb <- txtProgressBar(min = 0, max = total_iter, style = 3)  # 创建进度条
counter <- 0

for (i in 1:length(lambdaSL1)) {
  for (j in 1:length(lambdaSL2)) {
    counter <- counter + 1
    setTxtProgressBar(pb, counter)  # 更新进度条
    
    lambda1 <- lambdaSL1[i]
    lambda2 <- lambdaSL2[j]
    
    
    # PMfitCox 使用 Cox 模型 + 非凸正则
    fit2 <-PMfitCox(data_40, regularizer = "MCP", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
    fit3 <- PMfitCox(data_40, regularizer = "SCAD", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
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
close(pb)  # 关闭进度条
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

#######################################################################删失率60
Ufit <- UnitfitCox(data_60)
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))
lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))
fit_MCP <- fit_SCAD <- list()
eval_MCP <- eval_SCAD <- list()
BIC_MCP <- BIC_SCAD <- NULL
n_total <- sum(sapply(data_60, function(d) length(d$time)))

total_iter <- length(lambdaSL1) * length(lambdaSL2)
pb <- txtProgressBar(min = 0, max = total_iter, style = 3)  # 创建进度条
counter <- 0

for (i in 1:length(lambdaSL1)) {
  for (j in 1:length(lambdaSL2)) {
    counter <- counter + 1
    setTxtProgressBar(pb, counter)  # 更新进度条
    
    lambda1 <- lambdaSL1[i]
    lambda2 <- lambdaSL2[j]
    
    
    # PMfitCox 使用 Cox 模型 + 非凸正则
    fit2 <-PMfitCox(data_60, regularizer = "MCP", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
    fit3 <- PMfitCox(data_60, regularizer = "SCAD", omega0=Ufit$beta[, 2], lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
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
close(pb)  # 关闭进度条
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





###########################################################################################封装函数进行多次模拟
simu_cencor <- function(data, OMEGA, M) {
  Ufit <- UnitfitCox(data)
  
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
  fit_MCP <- fit_SCAD <- list()
  BIC_MCP <- BIC_SCAD <- NULL
  n_total <- sum(sapply(data, function(d) length(d$time)))
  
  total_iter <- length(lambdaSL1) * length(lambdaSL2)
  pb <- txtProgressBar(min = 0, max = total_iter, style = 3)
  counter <- 0
  
  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      counter <- counter + 1
      setTxtProgressBar(pb, counter)
      
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      fit2 <- PMfitCox(data, regularizer = "MCP", omega0 = Ufit$beta[, 2],
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      fit3 <- PMfitCox(data, regularizer = "SCAD", omega0 = Ufit$beta[, 2],
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      omega2 <- matrix(fit2$omega, ncol = M)
      omega3 <- matrix(fit3$omega, ncol = M)
      
      loglik2 <- loglik3 <- 0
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
  close(pb)
  
  # MCP 最优
  idx_mcp <- which.min(BIC_MCP)
  beta.PMMCP <- fit_MCP[[idx_mcp]]
  i_mcp <- (idx_mcp - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_mcp - 1) %% length(lambdaSL2) + 1
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]
  
  # SCAD 最优
  idx_scad <- which.min(BIC_SCAD)
  beta.PMSCAD <- fit_SCAD[[idx_scad]]
  i_scad <- (idx_scad - 1) %/% length(lambdaSL2) + 1
  j_scad <- (idx_scad - 1) %% length(lambdaSL2) + 1
  lambda1_opt_SCAD <- lambdaSL1[i_scad]
  lambda2_opt_SCAD <- lambdaSL2[j_scad]
  
  return(list(
    BIC_MCP = BIC_MCP,
    BIC_SCAD = BIC_SCAD,
    fit_MCP = fit_MCP,
    fit_SCAD = fit_SCAD,
    beta.PMMCP = beta.PMMCP,
    beta.PMSCAD = beta.PMSCAD,
    lambda1_opt_MCP = lambda1_opt_MCP,
    lambda2_opt_MCP = lambda2_opt_MCP,
    lambda1_opt_SCAD = lambda1_opt_SCAD,
    lambda2_opt_SCAD = lambda2_opt_SCAD,
    MCP_eval = evallong(as.vector(beta.PMMCP),betam),
    SCAD_eval = evallong(as.vector(beta.PMSCAD),betam)
  ))
}
############################### setting 1 ############################
library(foreach)
library(doParallel)
library(progressr)
library(Matrix)
library(MASS)
library(ggplot2)

# ------------------ 参数准备 ------------------
M <- 10
p <- 15
m <- 50  # 每个 n 重复次数
n_seq <- seq(50, 100, by = 10)

beta1 <- c(0, -5, 10, rep(0, p - 3))
beta2 <- c(0, 5, 10, rep(0, p - 3))
betam <- matrix(c(rep(beta1, M/2), rep(beta2, M/2)), ncol = M, byrow = FALSE)

# 构造 OMEGA 矩阵
i <- rep(1:(M - 1), (M - 1):1)
j <- unlist(lapply(2:M, function(m) m:M))
nM <- M * (M - 1) / 2
E <- sparseMatrix(i = c(1:nM, 1:nM), j = c(i, j), x = c(rep(1, nM), rep(-1, nM)))
OMEGA <- kronecker(E, diag(1, p))

# ------------------ 主程序执行 ------------------
all_results <- data.frame()
handlers(global = TRUE) 

for (n in n_seq) {
  cat("开始处理样本数 n =", n, "\n")
  
  # 并行执行
  cl <- makeCluster(8)
  registerDoParallel(cl)

  # handlers("progress")  # 适用于 RStudio 的进度条
  results_n <- list()
  
  with_progress({
    progress_fun <- progressor(steps = m)
    
    results_n <- foreach(i = 1:m, .packages = c("ncvreg", "survival", "Matrix", "MASS","progressr")) %dopar% {
      progress_fun(sprintf("n = %d, replicate = %d", n, i))  # 进度条提示
      data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = 1 + n + i,target_censor_rate = 0.2)
      result <- simu_cencor(data, OMEGA = OMEGA, M = M)
    }
  })
  
  stopCluster(cl)
  
  # 提取 MCP_eval 和 SCAD_eval
  for (i in 1:m) {
    all_results <- rbind(all_results, data.frame(
      n = n,
      replicate = i,
      MCP_eval = results_n[[i]]$MCP_eval,
      SCAD_eval = results_n[[i]]$SCAD_eval
    ))
  }
}

# ------------------ 保存结果 ------------------
save(all_results, file = "My_simulation/censor20_results.Rdata")

# ------------------ 画图 ------------------
load("E:/R/R-4.4.1/My_simulation/censor20_results.Rdata")
library(ggplot2)
library(dplyr)

# Step 1: 筛选出所有以 MSE 开头的行，并提取 n 和 MCP_eval
mse_rows <- grepl("^MSE", rownames(all_results))
mse_df1.1 <- all_results[mse_rows, c("n", "MCP_eval")]
mse_df1.2 <- all_results[mse_rows, c("n", "SCAD_eval")]

# Step 2: 计算每个 n 下的均值和标准差（用于“置信区间”区域）
summary_df1.1 <- mse_df1.1 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(MCP_eval),
    sd_mse = sd(MCP_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )
summary_df1.2 <- mse_df1.2 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(SCAD_eval),
    sd_mse = sd(SCAD_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )

# Step 3: 绘图
p1.1 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df1.1, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df1.1, aes(x = n, y = MCP_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df1.1, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df1.1, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.2的MCP_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5) 
  )

print(p1.1)
ggsave(filename = "My_simulation/删失率为20时的MSE曲线.png", plot = p1.1, width = 12, height = 8, dpi = 300)

# SCAD_eval 平滑图
p1.2 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df1.2, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df1.2, aes(x = n, y = SCAD_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df1.2, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df1.2, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.2的SCAD_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5)   # 添加坐标轴刻度线
  )

print(p1.2)
ggsave(filename = "My_simulation/删失率为20时SCAD的MSE曲线.png", plot = p1.2, width = 12, height = 8, dpi = 300)



############################### setting 2 ############################
library(foreach)
library(doParallel)
library(progressr)
library(Matrix)
library(MASS)
library(ggplot2)

# ------------------ 参数准备 ------------------
M <- 10
p <- 15
m <- 50  # 每个 n 重复次数
n_seq <- seq(50, 100, by = 10)

beta1 <- c(0, -5, 10, rep(0, p - 3))
beta2 <- c(0, 5, 10, rep(0, p - 3))
betam <- matrix(c(rep(beta1, M/2), rep(beta2, M/2)), ncol = M, byrow = FALSE)

# 构造 OMEGA 矩阵
i <- rep(1:(M - 1), (M - 1):1)
j <- unlist(lapply(2:M, function(m) m:M))
nM <- M * (M - 1) / 2
E <- sparseMatrix(i = c(1:nM, 1:nM), j = c(i, j), x = c(rep(1, nM), rep(-1, nM)))
OMEGA <- kronecker(E, diag(1, p))

# ------------------ 主程序执行 ------------------
all_results <- data.frame()
handlers(global = TRUE) 

for (n in n_seq) {
  cat("开始处理样本数 n =", n, "\n")
  
  # 并行执行
  cl <- makeCluster(8)
  registerDoParallel(cl)
  
  # handlers("progress")  # 适用于 RStudio 的进度条
  results_n <- list()
  
  with_progress({
    progress_fun <- progressor(steps = m)
    
    results_n <- foreach(i = 1:m, .packages = c("ncvreg", "survival", "Matrix", "MASS","progressr")) %dopar% {
      progress_fun(sprintf("n = %d, replicate = %d", n, i))  # 进度条提示
      data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = 1 + n + i,target_censor_rate = 0.4)
      result <- simu_cencor(data, OMEGA = OMEGA, M = M)
    }
  })
  
  stopCluster(cl)
  
  # 提取 MCP_eval 和 SCAD_eval
  for (i in 1:m) {
    all_results <- rbind(all_results, data.frame(
      n = n,
      replicate = i,
      MCP_eval = results_n[[i]]$MCP_eval,
      SCAD_eval = results_n[[i]]$SCAD_eval
    ))
  }
}

# ------------------ 保存结果 ------------------
save(all_results, file = "My_simulation/censor40_results.Rdata")

# ------------------ 画图 ------------------
load("E:/R/R-4.4.1/My_simulation/censor40_results.Rdata")
library(ggplot2)
library(dplyr)

# Step 1: 筛选出所有以 MSE 开头的行，并提取 n 和 MCP_eval
mse_rows <- grepl("^MSE", rownames(all_results))
mse_df2.1 <- all_results[mse_rows, c("n", "MCP_eval")]
mse_df2.2 <- all_results[mse_rows, c("n", "SCAD_eval")]

# Step 2: 计算每个 n 下的均值和标准差（用于“置信区间”区域）
summary_df2.1 <- mse_df2.1 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(MCP_eval),
    sd_mse = sd(MCP_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )
summary_df2.2 <- mse_df2.2 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(SCAD_eval),
    sd_mse = sd(SCAD_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )

# Step 3: 绘图
p2.1 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df2.1, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df2.1, aes(x = n, y = MCP_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df2.1, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df2.1, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.4的MCP_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5) 
  )
print(p2.1)
ggsave(filename = "My_simulation/删失率为40时的MSE曲线.png", plot = p2.1, width = 12, height = 8, dpi = 300)

# SCAD_eval 平滑图
p2.2 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df2.2, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df2.2, aes(x = n, y = SCAD_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df2.2, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df2.2, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.4的SCAD_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5)   # 添加坐标轴刻度线
  )

print(p2.2)
ggsave(filename = "My_simulation/删失率为40时SCAD的MSE曲线.png", plot = p2.2, width = 12, height = 8, dpi = 300)

############################### setting 3 ############################
library(foreach)
library(doParallel)
library(progressr)
library(Matrix)
library(MASS)
library(ggplot2)

# ------------------ 参数准备 ------------------
M <- 10
p <- 15
m <- 50  # 每个 n 重复次数
n_seq <- seq(50, 100, by = 10)

beta1 <- c(0, -5, 10, rep(0, p - 3))
beta2 <- c(0, 5, 10, rep(0, p - 3))
betam <- matrix(c(rep(beta1, M/2), rep(beta2, M/2)), ncol = M, byrow = FALSE)

# 构造 OMEGA 矩阵
i <- rep(1:(M - 1), (M - 1):1)
j <- unlist(lapply(2:M, function(m) m:M))
nM <- M * (M - 1) / 2
E <- sparseMatrix(i = c(1:nM, 1:nM), j = c(i, j), x = c(rep(1, nM), rep(-1, nM)))
OMEGA <- kronecker(E, diag(1, p))

# ------------------ 主程序执行 ------------------
all_results <- data.frame()
handlers("txtprogressbar") 

for (n in n_seq) {
  message(sprintf("开始处理样本数 n = %d", n))
  
  # 并行执行
  cl <- makeCluster(8)
  registerDoParallel(cl)
  
  # handlers("progress")  # 适用于 RStudio 的进度条
  results_n <- list()
  
  with_progress({
    progress_fun <- progressor(steps = m)
    
    results_n <- foreach(i = 1:m, .packages = c("ncvreg", "survival", "Matrix", "MASS","progressr")) %dopar% {
      progress_fun(sprintf("n = %d, replicate = %d", n, i))  # 进度条提示
      data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = 1 + n + i,target_censor_rate = 0.6)
      result <- simu_cencor(data, OMEGA = OMEGA, M = M)
    }
  })
  
  stopCluster(cl)
  
  # 提取 MCP_eval 和 SCAD_eval
  for (i in 1:m) {
    all_results <- rbind(all_results, data.frame(
      n = n,
      replicate = i,
      MCP_eval = results_n[[i]]$MCP_eval,
      SCAD_eval = results_n[[i]]$SCAD_eval
    ))
  }
}

# ------------------ 保存结果 ------------------
save(all_results, file = "My_simulation/censor60_results.Rdata")

# ------------------ 画图 ------------------
load("E:/R/R-4.4.1/My_simulation/censor60_results.Rdata")
library(ggplot2)
library(dplyr)

# Step 1: 筛选出所有以 MSE 开头的行，并提取 n 和 MCP_eval
mse_rows <- grepl("^MSE", rownames(all_results))
mse_df3.1 <- all_results[mse_rows, c("n", "MCP_eval")]
mse_df3.2 <- all_results[mse_rows, c("n", "SCAD_eval")]

# Step 2: 计算每个 n 下的均值和标准差（用于“置信区间”区域）
summary_df3.1 <- mse_df3.1 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(MCP_eval),
    sd_mse = sd(MCP_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )
summary_df3.2 <- mse_df3.2 %>%
  group_by(n) %>%
  summarise(
    mean_mse = mean(SCAD_eval),
    sd_mse = sd(SCAD_eval),
    lower = mean_mse - sd_mse,
    upper = mean_mse + sd_mse
  )

# Step 3: 绘图
p3.1 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df3.1, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df3.1, aes(x = n, y = MCP_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df3.1, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df3.1, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.6的MCP_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme_minimal(base_size = 14)+
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5) 
  )
print(p3.1)
ggsave(filename = "My_simulation/删失率为60时的MSE曲线.png", plot = p3.1, width = 12, height = 8, dpi = 300)

# SCAD_eval 平滑图
p3.2 <- ggplot() +
  # 区域填充：表示均值 ± 标准差作为置信带（类似置信区间）
  geom_ribbon(data = summary_df3.2, aes(x = n, ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  
  # 所有点：原始 MCP_eval 数据点
  geom_jitter(data = mse_df3.2, aes(x = n, y = SCAD_eval),
              width = 2, height = 0, alpha = 0.4, color = "gray50") +
  
  # 平均值点和曲线
  geom_point(data = summary_df3.2, aes(x = n, y = mean_mse), color = "red", size = 3) +
  geom_line(data = summary_df3.2, aes(x = n, y = mean_mse), color = "blue", size = 1.2) +
  
  labs(title = "删失率为0.6的SCAD_MSE均值与波动区间随样本数变化",
       x = "每个客户端样本数 n",
       y = "MCP_eval") +
  theme(
    panel.grid = element_blank(),        # 去除所有网格线
    panel.background = element_blank(),  # 去除面板背景
    plot.background = element_blank(),   # 去除整张图背景
    axis.line = element_line(color = "black"),  # 添加坐标轴线
    axis.ticks = element_line(color = "black"),  # 添加坐标轴刻度线
    plot.title = element_text(hjust = 0.5)   # 添加坐标轴刻度线
  )

print(p3.2)
ggsave(filename = "My_simulation/删失率为60时SCAD的MSE曲线.png", plot = p3.2, width = 12, height = 8, dpi = 300)


#####################################################合并
# 给每个 summary 数据框加一列标识删失率
library("showtext")
summary_df1.1$censor_rate <- "0.2"
summary_df2.1$censor_rate <- "0.4"
summary_df3.1$censor_rate <- "0.6"

# 合并
summary_all_1 <- bind_rows(summary_df1.1, summary_df2.1, summary_df3.1)

# 原始点数据也加标签
mse_df1.1$censor_rate <- "0.2"
mse_df2.1$censor_rate <- "0.4"
mse_df3.1$censor_rate <- "0.6"
mse_all_1 <- bind_rows(mse_df1.1, mse_df2.1, mse_df3.1)

# 颜色映射
# colors <- c("0.2" = "red", "0.4" = "green", "0.6" = "blue")
colors <- brewer.pal(3, "Set1")
# 绘图
ggplot2::theme_set(ggplot2::theme_classic(base_size = 14))
font_add(family = "SimHei", regular = "SimHei.ttf") 
p1_all <- ggplot() +
  # 置信区间
  geom_ribbon(data = summary_all_1, aes(x = n, ymin = lower, ymax = upper, fill = censor_rate), alpha = 0.3) +
  
  # 原始点
  geom_jitter(data = mse_all_1, aes(x = n, y = MCP_eval, color = censor_rate),
              width = 2, height = 0, alpha = 0.4, size = 1) +
  
  # 平均值线和点
  geom_line(data = summary_all_1, aes(x = n, y = mean_mse, color = censor_rate), size = 1.2) +
  geom_point(data = summary_all_1, aes(x = n, y = mean_mse, color = censor_rate), size = 3) +
  
  scale_color_manual(name = "censor rate", values = colors) +
  scale_fill_manual(name = "censor rate", values = colors) +
  
  labs(title = "MSE and fluctuation range of MCP",
       x = "Number of samples per client n",
       y = "MSE") +
  
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    # axis.line = element_line(color = "black"),
    # axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", size = 0.8),  # 显示轴线
    axis.ticks = element_line(color = "black", size = 0.6), # 显示刻度
    axis.title = element_text(color = "black", size = 14),  # 轴标题字体
    axis.text = element_text(color = "black", size = 12)    # 刻度标签字体
  )

print(p1_all)
ggsave(filename = "My_simulation/MCP删失率对比图.pdf", plot = p1_all, width = 12, height = 8, dpi = 300)
#################SCAD
# 给每个 summary 数据框加一列标识删失率
summary_df1.2$censor_rate <- "0.2"
summary_df2.2$censor_rate <- "0.4"
summary_df3.2$censor_rate <- "0.6"

# 合并
summary_all_2 <- bind_rows(summary_df1.2, summary_df2.2, summary_df3.2)

# 原始点数据也加标签
mse_df1.2$censor_rate <- "0.2"
mse_df2.2$censor_rate <- "0.4"
mse_df3.2$censor_rate <- "0.6"
mse_all_2 <- bind_rows(mse_df1.2, mse_df2.2, mse_df3.2)

# 颜色映射
# colors <- c("0.2" = "red", "0.4" = "green", "0.6" = "blue")
colors <- brewer.pal(3, "Set1")
ggplot2::theme_set(ggplot2::theme_classic(base_size = 14))
# 绘图
p2_all <- ggplot() +
  # 置信区间
  geom_ribbon(data = summary_all_2, aes(x = n, ymin = lower, ymax = upper, fill = censor_rate), alpha = 0.3) +
  
  # 原始点
  geom_jitter(data = mse_all_2, aes(x = n, y = SCAD_eval, color = censor_rate),
              width = 2, height = 0, alpha = 0.4, size = 1) +
  
  # 平均值线和点
  geom_line(data = summary_all_2, aes(x = n, y = mean_mse, color = censor_rate), size = 1.2) +
  geom_point(data = summary_all_2, aes(x = n, y = mean_mse, color = censor_rate), size = 3) +
  
  scale_color_manual(name = "censor rate", values = colors) +
  scale_fill_manual(name = "censor rate", values = colors) +
  
  labs(title = "MSE and fluctuation range of SCAD",
       x = "Number of samples per client n",
       y = "MSE") +
  
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5)
  )

print(p2_all)
ggsave(filename = "My_simulation/SCAD删失率对比图.pdf", plot = p2_all, width = 12, height = 8, dpi = 300)
