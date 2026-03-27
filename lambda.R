



#########################探究分别固定λ1与λ2时MSE与F1的变化
# --- 参数设置 ---固定λ1时，λ2与MSE、F1值变化关系图
lambda1 <- 1.29155
lambda2_seq <- exp(seq(log(1e-2), log(1), length.out = 10))  # λ2从0.01到1，log尺度均匀分布

# --- 存储结果 ---
mse_vec <- numeric(length(lambda2_seq))
f1_vec <- numeric(length(lambda2_seq))

# --- 真值beta，用于计算MSE与F1 ---
beta_true <- betam  # 请提前设置好你的真实beta

# --- 调参循环 ---
for (i in seq_along(lambda2_seq)) {
  lambda2 <- lambda2_seq[i]
  
  # PMfitCox 调用（你需要替换为你自己的函数接口）
  fit <- PMfitCox(
    data, regularizer = "MCP", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA
  )
  
  # 获取估计值
  beta_hat <- fit$omega
  
  
  # 计算指标
  mse_vec[i] <- sum((beta_hat - beta_true)^2)
  tp <- sum(beta_hat != 0 & beta_true != 0)
  fp <- sum(beta_hat != 0 & beta_true == 0)
  fn <- sum(beta_hat == 0 & beta_true != 0)
  precision <- ifelse((tp + fp) == 0, 0, tp / (tp + fp))
  recall <- ifelse((tp + fn) == 0, 0, tp / (tp + fn))
  f1_vec[i] <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
}

# --- 找到最优点 ---
best_mse_idx <- which.min(mse_vec)
best_f1_idx <- which.max(f1_vec)
best_mse_lambda2 <- log(lambda2_seq[best_mse_idx])
best_f1_lambda2 <- log(lambda2_seq[best_f1_idx])

# --- 画 MSE 曲线 ---
plot(log(lambda2_seq), mse_vec, type = "b", col = "blue", pch = 16,
     ylab = "MSE", xlab = "log(lambda2)", ylim = range(mse_vec),
     main = "λ2与MSE、F1值变化关系图")
points(best_mse_lambda2, mse_vec[best_mse_idx], col = "blue", pch = 8, cex = 1.2)
text(best_mse_lambda2, mse_vec[best_mse_idx], 
     labels = paste0("min MSE @ ", round(best_mse_lambda2, 2)), 
     pos = 3, col = "blue", cex = 0.8)

# --- 添加 F1 曲线 ---
par(new = TRUE)
plot(log(lambda2_seq), f1_vec, type = "b", col = "red", pch = 17,
     axes = FALSE, xlab = "", ylab = "", ylim = c(0, 1))
axis(side = 4)
mtext("F1", side = 4, line = 3)

# 添加 F1 最大点
points(best_f1_lambda2, f1_vec[best_f1_idx], col = "red", pch = 8, cex = 1.2)
text(best_f1_lambda2, f1_vec[best_f1_idx],
     labels = paste0("max F1 @ ", round(best_f1_lambda2, 2)),
     pos = 3, col = "red", cex = 0.8)

# --- 图例 ---
legend("topright", legend = c("MSE", "F1"), col = c("blue", "red"), pch = c(16, 17))




#########################
# --- 参数设置 ---固定λ2时，λ1与MSE、F1值变化关系图
lambda2 <-  0.059948425 # 固定λ2
lambda1_seq <- exp(seq(log(1e-2), log(10), length.out = 10))  # λ1从0.01到1

# --- 存储结果 ---
mse_vec <- numeric(length(lambda1_seq))
f1_vec <- numeric(length(lambda1_seq))

# --- 真值beta，用于计算MSE与F1 ---
beta_true <- betam  # 请提前设置好真实beta

# --- 调参循环 ---
for (i in seq_along(lambda1_seq)) {
  lambda1 <- lambda1_seq[i]
  
  # PMfitCox 拟合（替换为你的函数接口）
  fit <- PMfitCox(
    data, regularizer = "MCP", lambda1 = lambda1, lambda2 = lambda2, 
    omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA
  )
  
  # 获取估计值
  beta_hat <- fit$omega
  
  # 计算 MSE
  mse_vec[i] <- sum((beta_hat - beta_true)^2)
  
  # 计算 F1 指标
  tp <- sum(beta_hat != 0 & beta_true != 0)
  fp <- sum(beta_hat != 0 & beta_true == 0)
  fn <- sum(beta_hat == 0 & beta_true != 0)
  precision <- ifelse((tp + fp) == 0, 0, tp / (tp + fp))
  recall <- ifelse((tp + fn) == 0, 0, tp / (tp + fn))
  f1_vec[i] <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
}
# --- 找到最优点 ---
best_mse_idx <- which.min(mse_vec)
best_f1_idx <- which.max(f1_vec)
best_mse_lambda1 <- log(lambda1_seq[best_mse_idx])
best_f1_lambda1 <- log(lambda1_seq[best_f1_idx])

# --- 画 MSE 曲线 ---
plot(log(lambda1_seq), mse_vec, type = "b", col = "blue", pch = 16,
     ylab = "MSE", xlab = "log(lambda1)", ylim = range(mse_vec),
     main = "λ1与MSE、F1值变化关系图")
points(best_mse_lambda1, mse_vec[best_mse_idx], col = "blue", pch = 8, cex = 1.2)
text(best_mse_lambda1, mse_vec[best_mse_idx], 
     labels = paste0("min MSE @ ", round(best_mse_lambda1, 2)), 
     pos = 3, col = "blue", cex = 0.8)

# --- 添加 F1 曲线 ---
par(new = TRUE)
plot(log(lambda1_seq), f1_vec, type = "b", col = "red", pch = 17,
     axes = FALSE, xlab = "", ylab = "", ylim = c(0, 1))
axis(side = 4)
mtext("F1", side = 4, line = 3)

# 添加 F1 最大点
points(best_f1_lambda1, f1_vec[best_f1_idx], col = "red", pch = 8, cex = 1.2)
text(best_f1_lambda1, f1_vec[best_f1_idx],
     labels = paste0("max F1 @ ", round(best_f1_lambda1, 2)),
     pos = 3, col = "red", cex = 0.8)

# --- 图例 ---
legend("topright", legend = c("MSE", "F1"), col = c("blue", "red"), pch = c(16, 17))


################基于Score方法选择lambda1，lambda2
simu6.1_score <- function(np, seed) {
  set.seed(seed)
  M <- ncol(betam)
  n <- np[1]
  p <- np[2]
  ##### data generation #####
  data <- list()
  omega0 <- numeric(0)
  
  for (m in 1:M) {
    X <- mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    lin_pred <- X %*% betam[,m]
    T <- rexp(n, rate = exp(lin_pred))
    C <- rexp(n, rate = 1/1.8)
    observed_time <- pmin(T, C)
    status <- as.integer(T <= C)
    data[[m]] <- list(X = X, time = observed_time, status = status)
  }
  
  ##### Fitting by each unit #####
  Ufit <- UnitfitCox(data)
  
  ##### FedAvg #####
  fit2_avg <- fedavgcox(data, regularizer = "MCP", omega0 = Ufit$beta[,2], lambda = 0.01, proportion=1, itermax = 200)
  fit3_avg <- fedavgcox(data, regularizer = "SCAD", omega0 = Ufit$beta[,2], lambda = 0.01, proportion=1, itermax = 200)
  
  ##### Proposed method with fixed lambdas #####
  fit2_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
  fit3_fix <- PMfitCox(data = data, regularizer = "lasso", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
  
  ##### Grid search with evaluation (using Score) #####
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]
  
  fit_MCP <- fit_SCAD <- list()
  eval_MCP <- eval_SCAD <- list()
  score_MCP <- score_SCAD <- numeric(length(lambdaSL1) * length(lambdaSL2))
  
  # --- 计算综合目标函数 Score = αMSE - 100(1-α)F1 --- #
  alpha <- 0.8
  
  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      # 训练 MCP 和 SCAD
      fit2 <- PMfitCox(data, regularizer = "MCP", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
      fit3 <- PMfitCox(data, regularizer = "SCAD", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
      
      omega2 <- as.vector(fit2$omega)
      omega3 <- as.vector(fit3$omega)
      
      eval_MCP[[(i - 1) * length(lambdaSL2) + j]] <- evallong(omega2, betam)
      eval_SCAD[[(i - 1) * length(lambdaSL2) + j]] <- evallong(omega3, betam)
      
      fit_MCP[[(i - 1) * length(lambdaSL2) + j]] <- omega2
      fit_SCAD[[(i - 1) * length(lambdaSL2) + j]] <- omega3
      
      # --- 计算MSE和F1 --- #
      mse2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["MSE"]
      mse3 <- eval_SCAD[[(i - 1) * length(lambdaSL2) + j]]["MSE"]
      tp2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["TP"]
      fp2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["FP"]
      fn2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["FN"]
      tp3 <- eval_SCAD[[(i - 1) * length(lambdaSL2) + j]]["TP"]
      fp3 <- eval_SCAD[[(i - 1) * length(lambdaSL2) + j]]["FP"]
      fn3 <- eval_SCAD[[(i - 1) * length(lambdaSL2) + j]]["FN"]
      
      precision2 <- ifelse((tp2 + fp2) == 0, 0, tp2 / (tp2 + fp2))
      recall2 <- ifelse((tp2 + fn2) == 0, 0, tp2 / (tp2 + fn2))
      f1_2 <- ifelse((precision2 + recall2) == 0, 0, 2 * precision2 * recall2 / (precision2 + recall2))
      
      precision3 <- ifelse((tp3 + fp3) == 0, 0, tp3 / (tp3 + fp3))
      recall3 <- ifelse((tp3 + fn3) == 0, 0, tp3 / (tp3 + fn3))
      f1_3 <- ifelse((precision3 + recall3) == 0, 0, 2 * precision3 * recall3 / (precision3 + recall3))
      
      # --- 计算综合目标函数Score --- #
      score_MCP[(i - 1) * length(lambdaSL2) + j] <- alpha * mse2 - 100 * (1 - alpha) * f1_2
      score_SCAD[(i - 1) * length(lambdaSL2) + j] <- alpha * mse3 - 100 * (1 - alpha) * f1_3
    }
  }
  
  # --- 寻找最小的Score --- #
  idx_min_MCP <- which.min(score_MCP)
  idx_min_SCAD <- which.min(score_SCAD)
  
  beta.PMMCP <- fit_MCP[[idx_min_MCP]]
  beta.PMSCAD <- fit_SCAD[[idx_min_SCAD]]
  
  # --- 返回最优的lambda1, lambda2组合 --- #
  i_mcp <- (idx_min_MCP - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_min_MCP - 1) %% length(lambdaSL2) + 1
  i_scad <- (idx_min_SCAD - 1) %/% length(lambdaSL2) + 1
  j_scad <- (idx_min_SCAD - 1) %% length(lambdaSL2) + 1
  
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]
  lambda1_opt_SCAD <- lambdaSL1[i_scad]
  lambda2_opt_SCAD <- lambdaSL2[j_scad]
  
  return(list(
    eval = rbind(
      Ufit$eval,
      AvgMCP = evallong(rep(fit2_avg$beta, M), betam),
      AvgSCAD = evallong(rep(fit3_avg$beta, M), betam),
      PMMCP = evallong(as.vector(fit2_fix$omega), betam),
      PMSCAD = evallong(as.vector(fit3_fix$omega), betam),
      ScoreMCP = eval_MCP[[idx_min_MCP]],
      ScoreSCAD = eval_SCAD[[idx_min_SCAD]]
    ),
    par = list(
      lambda1_opt_MCP = lambda1_opt_MCP,
      lambda2_opt_MCP = lambda2_opt_MCP,
      lambda1_opt_SCAD = lambda1_opt_SCAD,
      lambda2_opt_SCAD = lambda2_opt_SCAD
    )
  ))
}