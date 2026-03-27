library(ncvreg)
library(survival)
library(RColorBrewer)

M <- 10    # 5 个站点
n <- 50  # 每个站点 100 个样本
p <- 15    # 每个样本 5 个特征
i <- rep(1:(M-1),(M-1):1)
j <- numeric()
np <- c(n,p)
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1
for (m in 2:M) j <- c(j,m:M)
nM <- M*(M-1)/2
E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
                  x=c(rep(1,nM),rep(-1,nM)))
OMEGA <- kronecker(E,diag(1,np[2]))
seed = 1
K <- 50  

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(0,np[2]-2-1))
betam <- matrix(c(rep(beta1,M/2),rep(beta2,M/2)), byrow = FALSE, ncol = M)
# 获取前15个颜色
colors <- brewer.pal(min(15, p), "Set1")

# 保存 beta 结果：beta_list[[client]][[seed]] = p × L 矩阵
beta_list <- vector("list", M)
for (m in 1:M) beta_list[[m]] <- vector("list", K)

# 插值统一 log(lambda) 网格
lambda_grid <- NULL

# 插值函数：统一 beta 到 lambda_grid 上
interpolate_beta <- function(beta_mat, lambda_orig, lambda_target) {
  p <- nrow(beta_mat)
  beta_interp <- matrix(NA, nrow = p, ncol = length(lambda_target))
  for (j in 1:p) {
    beta_interp[j, ] <- approx(x = log(lambda_orig), y = beta_mat[j, ],
                               xout = lambda_target, rule = 2)$y
  }
  return(beta_interp)
}

# 主循环：K 个种子
for (seed in 1:K) {
  set.seed(seed)
  data <- generate_federated_data(M, n, p, betam = betam, seed = seed, target_censor_rate = 0.2)
  
  for (m in 1:M) {
    X <- data[[m]]$X
    time <- data[[m]]$time
    status <- data[[m]]$status
    y_surv <- Surv(time, status)
    
    fit <- ncvsurv(X, y_surv, penalty = "MCP")
    
    if (is.null(lambda_grid)) {
      lambda_grid <- seq(log(max(fit$lambda)), log(min(fit$lambda)), length.out = 100)
    }
    
    beta_interp <- interpolate_beta(fit$beta, fit$lambda, lambda_grid)
    beta_list[[m]][[seed]] <- beta_interp
  }
}

# 开始绘图
png("My_simulation/联邦beta均值±标准差路径图2.png", width = 12, height = 8, units = "in", res = 300)
par(mfrow = c(ceiling(M / 5), min(5, M)), mar = c(4, 4, 2, 1))

for (m in 1:M) {
  # 组织 3D array：p × L × K
  p <- nrow(beta_list[[m]][[1]])
  L <- length(lambda_grid)
  beta_tensor <- array(0, dim = c(p, L, K))
  
  for (k in 1:K) {
    beta_tensor[,,k] <- beta_list[[m]][[k]]
  }
  
  # 计算均值和标准差
  beta_mean <- apply(beta_tensor, c(1, 2), mean)
  beta_sd   <- apply(beta_tensor, c(1, 2), sd)
  
  idx_plot <- 1:min(15, p)
  y_range <- range(beta_mean[idx_plot, ] + beta_sd[idx_plot, ],
                   beta_mean[idx_plot, ] - beta_sd[idx_plot, ])
  
  # 空图（先画误差带再画线）
  plot(NULL, xlim = range(lambda_grid), ylim = y_range,
       xlab = "log(λ0)", ylab = "Beta", main = paste("Client", m))
  
  # 误差带 + 平均线
  for (j in idx_plot) {
    upper <- beta_mean[j, ] + beta_sd[j, ]
    lower <- beta_mean[j, ] - beta_sd[j, ]
    
    polygon(c(lambda_grid, rev(lambda_grid)),
            c(upper, rev(lower)),
            col = adjustcolor(colors[j], alpha.f = 0.3),
            border = NA)
    
    lines(lambda_grid, beta_mean[j, ], col = colors[j], lwd = 2)
  }
  
  # 图例只画一次
  if (m == 1) {
    legend("topright",
           legend = paste0("V", idx_plot),
           col = colors[idx_plot],
           lty = 2,
           lwd = 2,
           cex = 0.8,
           bty = "n")
  }
}

par(mfrow = c(1, 1))
dev.off()







# ------------------------------------------
# 脚本目标：
# 循环 50 个种子，比较 AIC、BIC、CV 选出的 lambda 对模型质量的影响
# 对比指标：MSE（均方误差）、F1、非零系数个数（NNZ）
# 最终：绘制每个 client 下三种方法的均值和标准差图
# ------------------------------------------

library(ncvreg)
library(survival)
library(RColorBrewer)

# 参数设定
M <- 10
n <- 50
p <- 15
K <- 50
np <- c(n, p)

# 构造真实 beta
beta1 <- c(0, -5, 10, rep(0, np[2] - 3))
beta2 <- c(0,  5, 10, rep(0, np[2] - 3))
betam <- matrix(c(rep(beta1, M / 2), rep(beta2, M / 2)), byrow = FALSE, ncol = M)

# 保存每个 client、每个 seed、每种方法的评估结果
# eval_array[client, method, metric, seed]
# 方法顺序：1=AIC, 2=BIC, 3=CV
# 指标顺序：1=MSE, 2=F1, 3=NNZ

eval_array <- array(NA, dim = c(M, 3, 3, K))

# 指标计算函数
calc_eval <- function(beta_hat, beta_true) {
  mse <- mean((beta_hat - beta_true)^2)
  support_hat <- which(beta_hat != 0)
  support_true <- which(beta_true != 0)
  tp <- length(intersect(support_hat, support_true))
  fp <- length(setdiff(support_hat, support_true))
  fn <- length(setdiff(support_true, support_hat))
  precision <- if ((tp + fp) > 0) tp / (tp + fp) else 0
  recall <- if ((tp + fn) > 0) tp / (tp + fn) else 0
  f1 <- if ((precision + recall) > 0) 2 * precision * recall / (precision + recall) else 0
  return(c(mse = mse, f1 = f1, nnz = length(support_hat)))
}

# 主循环
for (seed in 1:K) {
  set.seed(seed)
  data <- generate_federated_data(M, n, p, betam = betam, seed = seed, target_censor_rate = 0.2)
  
  for (m in 1:M) {
    X <- data[[m]]$X
    time <- data[[m]]$time
    status <- data[[m]]$status
    y_surv <- Surv(time, status)
    beta_true <- betam[, m]
    
    fit <- ncvsurv(X, y_surv, penalty = "MCP")
    df <- colSums(fit$beta != 0)
    AIC <- 2 * fit$loss + 2 * df
    BIC <- fit$loss + df * log(n) * log(p) / (2 * n)
    
    # CV
    cv_fit <- cv.ncvsurv(X, y_surv, penalty = "MCP", seed = seed, nfolds = 10)
    lambda_CV <- cv_fit$lambda.min
    idx_AIC <- which.min(AIC)
    idx_BIC <- which.min(BIC)
    idx_CV  <- match(lambda_CV, fit$lambda)
    
    beta_AIC <- fit$beta[, idx_AIC]
    beta_BIC <- fit$beta[, idx_BIC]
    beta_CV  <- fit$beta[, idx_CV]
    
    eval_array[m, 1, , seed] <- calc_eval(beta_AIC, beta_true)
    eval_array[m, 2, , seed] <- calc_eval(beta_BIC, beta_true)
    eval_array[m, 3, , seed] <- calc_eval(beta_CV,  beta_true)
  }
}

# ---- 可视化：绘制每个 client 的 MSE/F1/NNZ 三种指标的均值 ± SD ----
colors <- brewer.pal(3, "Set1")
methods <- c("AIC", "BIC", "CV")
metrics <- c("MSE", "F1", "NNZ")

png("My_simulation/lambda_eval_mean_sd.png", width = 12, height = 8, units = "in", res = 300)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))

for (metric_idx in 1:3) {
  plot(NULL, xlim = c(1, M), ylim = range(eval_array[, , metric_idx, ], na.rm = TRUE),
       xlab = "Client", ylab = metrics[metric_idx],
       main = paste0(metrics[metric_idx], " by Method"))
  
  for (method_idx in 1:3) {
    values <- eval_array[, method_idx, metric_idx, ]  # M x K
    mean_val <- apply(values, 1, mean)
    sd_val   <- apply(values, 1, sd)
    
    arrows(1:M, mean_val - sd_val, 1:M, mean_val + sd_val,
           angle = 90, code = 3, length = 0.05, col = colors[method_idx])
    lines(1:M, mean_val, type = "b", pch = 19, col = colors[method_idx], lwd = 2)
  }
  legend("topright", legend = methods, col = colors, lty = 1, lwd = 2, pch = 19)
}

par(mfrow = c(1, 1))
dev.off()




#########################################################################logmse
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
  while (iter <= itermax & diff > 1e-3&& is.finite(diff)) {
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





library(RColorBrewer)

library(RColorBrewer)

# ==== 参数设置 ====
M <- 10
n <- 50
p <- 15
K <- 50    # 随机种子个数
np <- c(n, p)

# lambda1 网格（循环）
lambda_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))
log_lambda_seq <- log(lambda_seq)

# 正则方式
regularizers <- c("lasso", "MCP", "SCAD")
colors <- brewer.pal(3, "Set2")

# 固定 lambda2
lambda2_fixed <-  1.2915

# 初始化 log(MSE) 数组：[lambda × seed × regularizer]
log_mse_array <- array(NA, dim = c(length(lambda_seq), K, length(regularizers)))

# 网格搜索开始
total_steps <- length(lambda1_seq) * length(lambda2_seq)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # 创建进度条
step <- 0  # 当前步骤计数

# ==== 开始模拟 ====
for (k in 1:K) {
  set.seed(k)
  data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
  Ufit <- UnitfitCox(data)
  for (l in 1:length(lambda_seq)) {
    lambda1 <- lambda_seq[l]
    lambda2 <- lambda2_fixed
    
    for (j in 1:length(regularizers)) {
      reg <- regularizers[j]
      fit <- PMfitCox(
        data = data,
        regularizer = reg,
        omega0 = Ufit$beta[,2],
        lambda1 = lambda1, lambda2 = lambda2,
        proportion = 1,
        itermax = 100,
        OMEGA = OMEGA
      )
      omega_hat <- fit$omega
      
      # 每个客户端的 MSE
      mse_vec <- numeric(M)
      for (m in 1:M) {
        beta_hat <- omega_hat[(1:p) + (m-1)*p]
        beta_true <- betam[, m]
        mse_vec[m] <- mean((beta_hat - beta_true)^2)
      }
      
      log_avg_mse <- mean(log(mse_vec + 1e-8))  # 加 1e-8 避免 log(0)
      log_mse_array[l, k, j] <- log_avg_mse
      
      step <- step + 1
      setTxtProgressBar(pb, step)  # 更新进度条
    }
  }
}

# ==== 计算均值和标准差 ====
log_mse_mean <- apply(log_mse_array, c(1, 3), mean)   # [lambda × regularizer]
log_mse_sd   <- apply(log_mse_array, c(1, 3), sd)
save(log_mse_array, log_mse_mean, log_mse_sd,
     lambda_seq, log_lambda_seq,
     regularizers,
     file = "My_simulation/log_mse_fixed_lambda2.RData")
load("My_simulation/log_mse_fixed_lambda2.RData")
# ==== 绘图 ====
png("My_simulation/log_mse_vs_lambda_fixed_lambda2.png", width = 10, height = 6, units = "in", res = 300)

plot(NULL,
     xlim = range(log_lambda_seq),
     ylim = range(log_mse_mean + log_mse_sd, log_mse_mean - log_mse_sd),
     xlab = expression(log(lambda[1])),
     ylab = "log(MSE)",
     main = paste0("log(MSE) ± SD vs log(lambda1) "))

# 添加误差带和均值线
for (j in 1:length(regularizers)) {
  upper <- log_mse_mean[, j] + log_mse_sd[, j]
  lower <- log_mse_mean[, j] - log_mse_sd[, j]
  
  polygon(c(log_lambda_seq, rev(log_lambda_seq)),
          c(upper, rev(lower)),
          col = adjustcolor(colors[j], alpha.f = 0.2),
          border = NA)
  
  lines(log_lambda_seq, log_mse_mean[, j], col = colors[j], lwd = 2)
  points(log_lambda_seq, log_mse_mean[, j], col = colors[j], pch = 19)
  
}

legend("bottomright", legend = regularizers, col = colors, lwd = 2, pch = 19)
dev.off()
###########################################################lambda2
# ==== 参数设置 ====
M <- 10
n <- 50
p <- 15
K <- 50    # 随机种子个数
np <- c(n, p)

# lambda1 网格（循环）
lambda_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))
log_lambda_seq <- log(lambda_seq)

# 正则方式
regularizers <- c("lasso", "MCP", "SCAD")
colors <- brewer.pal(3, "Set2")

# 固定 lambda1
lambda1_fixed <-  1.2915

# 初始化 log(MSE) 数组：[lambda × seed × regularizer]
log_mse_array <- array(NA, dim = c(length(lambda_seq), K, length(regularizers)))

# 网格搜索开始
total_steps <- length(lambda1_seq) * length(lambda2_seq)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # 创建进度条
step <- 0  # 当前步骤计数

# ==== 开始模拟 ====
for (k in 1:K) {
  set.seed(k)
  data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
  Ufit <- UnitfitCox(data)
  for (l in 1:length(lambda_seq)) {
    lambda1 <- lambda1_fixed
    lambda2 <- lambda_seq[l]
    
    for (j in 1:length(regularizers)) {
      reg <- regularizers[j]
      fit <- PMfitCox(
        data = data,
        regularizer = reg,
        omega0 = Ufit$beta[,2],
        lambda1 = lambda1, lambda2 = lambda2,
        proportion = 1,
        itermax = 100,
        OMEGA = OMEGA
      )
      omega_hat <- fit$omega
      
      # 每个客户端的 MSE
      mse_vec <- numeric(M)
      for (m in 1:M) {
        beta_hat <- omega_hat[(1:p) + (m-1)*p]
        beta_true <- betam[, m]
        mse_vec[m] <- mean((beta_hat - beta_true)^2)
      }
      
      log_avg_mse <- mean(log(mse_vec + 1e-8))  # 加 1e-8 避免 log(0)
      log_mse_array[l, k, j] <- log_avg_mse
      
      step <- step + 1
      setTxtProgressBar(pb, step)  # 更新进度条
    }
  }
}
save(log_mse_array, log_mse_mean, log_mse_sd,
     lambda_seq, log_lambda_seq,
     regularizers,
     file = "My_simulation/log_mse_fixed_lambda1.RData")
load("My_simulation/log_mse_fixed_lambda1.RData")
# ==== 计算均值和标准差 ====
log_mse_mean <- apply(log_mse_array, c(1, 3), mean)   # [lambda × regularizer]
log_mse_sd   <- apply(log_mse_array, c(1, 3), sd)

# ==== 绘图 ====
png("My_simulation/log_mse_vs_lambda_fixed_lambda1.png", width = 10, height = 6, units = "in", res = 300)

plot(NULL,
     xlim = range(log_lambda_seq),
     ylim = range(log_mse_mean + log_mse_sd, log_mse_mean - log_mse_sd),
     xlab = expression(log(lambda[1])),
     ylab = "log(MSE)",
     main = paste0("log(MSE) ± SD vs log(lambda2) "))

# 添加误差带和均值线
for (j in 1:length(regularizers)) {
  upper <- log_mse_mean[, j] + log_mse_sd[, j]
  lower <- log_mse_mean[, j] - log_mse_sd[, j]
  
  polygon(c(log_lambda_seq, rev(log_lambda_seq)),
          c(upper, rev(lower)),
          col = adjustcolor(colors[j], alpha.f = 0.2),
          border = NA)
  
  lines(log_lambda_seq, log_mse_mean[, j], col = colors[j], lwd = 2)
  points(log_lambda_seq, log_mse_mean[, j], col = colors[j], pch = 19)
  
}

legend("bottomright", legend = regularizers, col = colors, lwd = 2, pch = 19)
dev.off()





###############################################超参数区间设定热图
library(ggplot2)
library(RColorBrewer)

# 参数设置
M <- 10          # 客户端数
n <- 50          # 每个客户端样本数
p <- 15          # 特征数
K <- 50          # 每组 λ 组合下模拟的随机种子数
np <- c(n, p)

# λ 序列设置（对数等间距）
lambda1_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))[2:6]
lambda2_seq <-  exp(seq(log(10^1), log(10^-3), length.out = 10))[2:6]

# 真值 beta 设置（示例：两组 betam）
beta1 <- c(0, -5, 10, rep(0, p - 3))
beta2 <- c(0, 5, 10, rep(0, p - 3))
betam <- matrix(c(rep(beta1, M / 2), rep(beta2, M / 2)), ncol = M)

# 结果矩阵初始化
mse_mean_mat <- matrix(NA, nrow = length(lambda1_seq), ncol = length(lambda2_seq))
mse_sd_mat   <- matrix(NA, nrow = length(lambda1_seq), ncol = length(lambda2_seq))

# 网格搜索开始
total_steps <- length(lambda1_seq) * length(lambda2_seq)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # 创建进度条
step <- 0  # 当前步骤计数

for (t in seq_along(lambda1_seq)) {
  for (q in seq_along(lambda2_seq)) {
    lambda1 <- lambda1_seq[t]
    lambda2 <- lambda2_seq[q]
    
    mse_vec <- numeric(K)
    for (k in 1:K) {
      set.seed(k)
      data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
      Ufit <- UnitfitCox(data)
      
      res <- PMfitCox(data, regularizer = "MCP",
                      omega0 = Ufit$beta[,2],
                      lambda1 = lambda1,
                      lambda2 = lambda2,
                      proportion = 1,
                      itermax = 200,
                      OMEGA = OMEGA)
      
      mse_vec[k] <- log( evallong(res$omega, betam)["MSE"] + 1e-8 )
    }
    
    mse_mean_mat[t, q] <- mean(mse_vec)
    mse_sd_mat[t, q]   <- sd(mse_vec)
    
    step <- step + 1
    setTxtProgressBar(pb, step)  # 更新进度条
  }
}

close(pb)  # 关闭进度条
save.image('My_simulation/lambda取值热力图数值.Rdata')

load("E:/R/R-4.4.1/My_simulation/lambda取值热力图数值.Rdata")
# 构造 data.frame 用于 ggplot
expand_grid <- expand.grid(
  log_lambda1 = log(lambda1_seq),
  log_lambda2 = log(lambda2_seq)
)
expand_grid$logMSE_mean <- as.vector(mse_mean_mat)
expand_grid$logMSE_sd   <- as.vector(mse_sd_mat)

# 画 log(MSE) 平均值热图
library(viridis)
library(viridis)
library(scales)
library(ggplot2)
library(scales)  # for pretty_breaks()

# 自定义颜色：浅绿色 → 黄色 → 浅橙色
library(ggplot2)
library(scales)

# 深色对比调色方案
my_colors <- c("#fee8c8", "#fdbb84", "#fc8d59", "#e34a33", "#b30000")

heat <- ggplot(expand_grid, aes(x = log_lambda1, y = log_lambda2)) +
  # 背景热图格子
  geom_tile(aes(fill = logMSE_mean), color = "white", linewidth = 0.5) +
  
  # 小圆圈，大小映射 logMSE_mean，透明度 alpha 控制视觉
  geom_point(aes(size = logMSE_mean), shape = 21, color = "black", fill = NA, stroke = 1, alpha = 0.7) +
  
  # 数值标签
  geom_text(aes(label = round(logMSE_mean, 3)), color = "black", size = 3.8) +
  
  # 色条
  scale_fill_gradientn(
    colours = my_colors,
    breaks = pretty_breaks(n = 6),
    name = "Mean log(MSE)"
  ) +
  
  # 圈的大小范围设置
  scale_size_continuous(name = "log(MSE)", range = c(15, 25)) +
  
  labs(
    title = "log(MSE) with Circle Size as Value",
    x = "log(lambda1)",
    y = "log(lambda2)"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_line(),
    plot.title = element_text(hjust = 0.5)
  )
ggsave(filename = "My_simulation/lambda参数范围热图.pdf", plot = heat, width = 12, height = 8, dpi = 300)

##################################################lambda1=lambda2时的logmse
library(RColorBrewer)

# ==== 参数设置 ====
M <- 10
n <- 50
p <- 15
K <- 50    # 随机种子个数
np <- c(n, p)

# lambda1 网格（固定 lambda2=lambda1）
lambda_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))
log_lambda_seq <- log(lambda_seq)

# 正则方式
regularizers <- c("lasso", "MCP", "SCAD")
colors <- brewer.pal(3, "Set1")

# 初始化 log(MSE) 数组：[lambda × seed × regularizer]
log_mse_array <- array(NA, dim = c(length(lambda_seq), K, length(regularizers)))

# 进度条
total_steps <- length(lambda_seq) * K * length(regularizers)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
step <- 0

# ==== 开始模拟 ====
for (k in 1:K) {
  set.seed(k)
  data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
  
  for (l in 1:length(lambda_seq)) {
    lambda1 <- lambda2 <- lambda_seq[l]
    
    for (j in 1:length(regularizers)) {
      reg <- regularizers[j]
      fit <- PMfitCox(
        data = data,
        regularizer = reg,
        omega0 = rep(0, M * p),
        lambda1 = lambda1, lambda2 = lambda2,
        proportion = 1,
        itermax = 100,
        OMEGA = OMEGA
      )
      omega_hat <- fit$omega
      
      # 每个客户端的 MSE
      mse_vec <- numeric(M)
      for (m in 1:M) {
        beta_hat <- omega_hat[(1:p) + (m-1)*p]
        beta_true <- betam[, m]
        mse_vec[m] <- mean((beta_hat - beta_true)^2)
      }
      
      log_avg_mse <- mean(log(mse_vec + 1e-8))  # 加 1e-8 避免 log(0)
      log_mse_array[l, k, j] <- log_avg_mse
      
      step <- step + 1
      setTxtProgressBar(pb, step)
      
    }
  }
}

# ==== 计算均值和标准差 ====
log_mse_mean <- apply(log_mse_array, c(1, 3), mean)   # [lambda × regularizer]
log_mse_sd   <- apply(log_mse_array, c(1, 3), sd)

save(log_mse_array, log_mse_mean, log_mse_sd,
     lambda_seq, log_lambda_seq,
     regularizers,
     file = "My_simulation/logmse_lambda1=lambda.RData")

load("My_simulation/logmse_lambda1=lambda.RData")

# ==== 绘图 ====
png("My_simulation/logmse_lambda1=lambda.png", width = 10, height = 6, units = "in", res = 300)

plot(NULL,
     xlim = range(log_lambda_seq),
     ylim = range(log_mse_mean + log_mse_sd, log_mse_mean - log_mse_sd),
     xlab = expression(log(lambda[1])),
     ylab = "log(MSE)",
     main = "log(MSE)")

# 添加误差带和均值线
for (j in 1:length(regularizers)) {
  upper <- log_mse_mean[, j] + log_mse_sd[, j]
  lower <- log_mse_mean[, j] - log_mse_sd[, j]
  
  polygon(c(log_lambda_seq, rev(log_lambda_seq)),
          c(upper, rev(lower)),
          col = adjustcolor(colors[j], alpha.f = 0.2),
          border = NA)
  
  lines(log_lambda_seq, log_mse_mean[, j], col = colors[j], lwd = 2)
  points(log_lambda_seq, log_mse_mean[, j], col = colors[j], pch = 19)
}

legend("topright", legend = regularizers, col = colors, lwd = 2, pch = 19)
dev.off()

