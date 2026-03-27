library(RColorBrewer)

M <- 10
n <- 50
p <- 15
K <- 50
np <- c(n, p)

# lambda1 网格
lambda_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))
log_lambda_seq <- log(lambda_seq)

# 正则项
regularizers <- c("lasso", "MCP", "SCAD")
colors <- brewer.pal(3, "Set1")

# 固定 lambda2
lambda2_fixed <- 0.46415

# 初始化 AMS 数组
ams_array <- array(NA, dim = c(length(lambda_seq), K, length(regularizers)))

# 进度条
total_steps <- length(lambda_seq) * K * length(regularizers)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
step <- 0

for (k in 1:K) {
  set.seed(k)
  data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
  Ufit <- UnitfitCox(data)
  
  for (l in 1:length(lambda_seq)) {
    # lambda1 <- lambda_seq[l]
    # lambda2 <- lambda2_fixed
    
    
    for (j in 1:length(regularizers)) {
      reg <- regularizers[j]
      
       if (reg == "lasso") {
      lambda1 <- lambda_seq[l]
      lambda2 <- 0.0001
    } else {
      lambda1 <- lambda_seq[l]
      lambda2 <- lambda2_fixed
    }
      
      if (reg == "lasso") {
        fit <- PMfitCox(
          data = data,
          regularizer = reg,
          omega0 = Ufit$beta[,1],
          lambda1 = lambda1,
          lambda2 = lambda2,
          proportion = 1,
          itermax = 500,
          OMEGA = OMEGA
        )
      } else {
        fit <- PMfitCox(
          data = data,
          regularizer = reg,
          omega0 = Ufit$beta[,2],
          lambda1 = lambda1,
          lambda2 = lambda2,
          proportion = 1,
          itermax = 500,
          OMEGA = OMEGA
        )
      }
        
      
      
      
      # fit <- PMfitCox(
      #   data = data,
      #   regularizer = reg,
      #   omega0 = Ufit$beta[,2],
      #   lambda1 = lambda1,
      #   lambda2 = lambda2,
      #   proportion = 1,
      #   itermax = 500,
      #   OMEGA = OMEGA
      # )
      
      # 提取 AMS 值
      ams_val <- evallong(fit$omega, betam)["AMS"]
      ams_array[l, k, j] <- ams_val
      
      step <- step + 1
      setTxtProgressBar(pb, step)
    }
  }
}

# ==== 汇总 ====
ams_mean <- apply(ams_array, c(1, 3), mean)
ams_sd   <- apply(ams_array, c(1, 3), sd)

save(ams_array, ams_mean, ams_sd,
     lambda_seq, log_lambda_seq,
     regularizers,
     file = "My_simulation/ams_fixed_lambda2.RData")


load("My_simulation/ams_fixed_lambda2.RData")

png("My_simulation/ams_vs_lambda_fixed_lambda2.png", width = 10, height = 6, units = "in", res = 300)

plot(NULL,
     xlim = range(log_lambda_seq),
     ylim = range(ams_mean + ams_sd, ams_mean - ams_sd),
     xlab = expression(log(lambda[1])),
     ylab = "AMS",
     main = "AMS")

for (j in 1:length(regularizers)) {
  upper <- ams_mean[, j] + ams_sd[, j]
  lower <- ams_mean[, j] - ams_sd[, j]
  
  polygon(c(log_lambda_seq, rev(log_lambda_seq)),
          c(upper, rev(lower)),
          col = adjustcolor(colors[j], alpha.f = 0.2),
          border = NA)
  
  lines(log_lambda_seq, ams_mean[, j], col = colors[j], lwd = 2)
  points(log_lambda_seq, ams_mean[, j], col = colors[j], pch = 19)
}

legend("topright", legend = regularizers, col = colors, lwd = 2, pch = 19)
dev.off()

#################################################固定lambda1时的F1值
library(RColorBrewer)

M <- 10
n <- 50
p <- 15
K <- 50
np <- c(n, p)

# lambda1 网格
lambda_seq <- exp(seq(log(10^1), log(10^-3), length.out = 10))
log_lambda_seq <- log(lambda_seq)

# 正则项
regularizers <- c("lasso", "MCP", "SCAD")
colors <- brewer.pal(3, "Set1")

# 固定 lambda1
lambda1_fixed <- 1.2915##0.13#0.16681  #1.2915     #0.46415

# 初始化 F1 数组
f1_array <- array(NA, dim = c(length(lambda_seq), K, length(regularizers)))

# 进度条
total_steps <- length(lambda_seq) * K * length(regularizers)
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
step <- 0

for (k in 1:K) {
  set.seed(k)
  data <- generate_federated_data(M, n, p, betam = betam, seed = k, target_censor_rate = 0.2)
  Ufit <- UnitfitCox(data)
  
  for (l in 1:length(lambda_seq)) {
    lambda1 <- lambda1_fixed
    lambda2 <- lambda_seq[l]
    # ==== 根据惩罚项设定 lambda1, lambda2 ====
    if (reg == "lasso") {
      lambda1 <- 3
      lambda2 <- lambda_seq[l]
    } else {
      lambda1 <- lambda1_fixed
      lambda2 <- lambda2
    }
    for (j in 1:length(regularizers)) {
      reg <- regularizers[j]
      
      fit <- PMfitCox(
        data = data,
        regularizer = reg,
        omega0 = Ufit$beta[,1],
        lambda1 = lambda1,
        lambda2 = lambda2,
        proportion = 1,
        itermax = 500,
        OMEGA = OMEGA
      )
      
      # 提取 F1 值
      f1_val <- evallong(fit$omega, betam)["F1"]
      f1_array[l, k, j] <- f1_val
      
      step <- step + 1
      setTxtProgressBar(pb, step)
    }
  }
}

# ==== 汇总 ====
f1_mean <- apply(f1_array, c(1, 3), mean)
f1_sd   <- apply(f1_array, c(1, 3), sd)

save(f1_array, f1_mean, f1_sd,
     lambda_seq, log_lambda_seq,
     regularizers,
     file = "My_simulation/f1_fixed_lambda1.RData")
load("My_simulation/f1_fixed_lambda1.RData")

png("My_simulation/f1_vs_lambda_fixed_lambda1.png", width = 10, height = 6, units = "in", res = 300)

plot(NULL,
     xlim = range(log_lambda_seq),
     ylim = range(f1_mean + f1_sd, f1_mean - f1_sd),
     xlab = expression(log(lambda[1])),
     ylab = "F1 Score",
     main = "F1")

for (j in 1:length(regularizers)) {
  upper <- f1_mean[, j] + f1_sd[, j]
  lower <- f1_mean[, j] - f1_sd[, j]
  
  polygon(c(log_lambda_seq, rev(log_lambda_seq)),
          c(upper, rev(lower)),
          col = adjustcolor(colors[j], alpha.f = 0.2),
          border = NA)
  
  lines(log_lambda_seq, f1_mean[, j], col = colors[j], lwd = 4)
  points(log_lambda_seq, f1_mean[, j], col = colors[j], pch = 19)
  # === 添加上下边界虚线 ===
  lines(log_lambda_seq, upper, col = colors[j], lty = 2, lwd = 1.2)
  lines(log_lambda_seq, lower, col = colors[j], lty = 2, lwd = 1.2)
}

legend("topright", legend = regularizers, col = colors, lwd = 2, pch = 19)
dev.off()

