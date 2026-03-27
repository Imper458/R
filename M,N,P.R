
simu6.1_score <- function(data,np, seed) {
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
  #   omega2 <- c(omega1, fit3_ncv$beta)
  # }
  # omega1_matrix <- matrix(omega1, nrow = p, ncol = M)
  # omega2_matrix <- matrix(omega2, nrow = p, ncol = M)
  ##### Fitting by each unit #####
  Ufit <- UnitfitCox(data)
  
  omega1 <- c(omega1, Ufit$beta[,2])
  omega2 <- c(omega2, Ufit$beta[,3])
  omega1_matrix <- matrix(omega1, nrow = p, ncol = M)
  omega2_matrix <- matrix(omega2, nrow = p, ncol = M)
  
  ##### FedAvg #####
  fit2_avg <- fedavgcox(data, regularizer = "MCP", omega0 = omega1_matrix, lambda = 0.0001, proportion=1, itermax = 200)
  fit3_avg <- fedavgcox(data, regularizer = "SCAD", omega0 = omega2_matrix , lambda = 0.01, proportion=1, itermax = 200)
  
  ##### Proposed method with fixed lambdas #####
  # fit2_fix <- PMfitCox(data = data, regularizer = "MCP", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
  # fit3_fix <- PMfitCox(data = data, regularizer = "SCAD", omega0 = Ufit$beta[,2], lambda1 = 0.01, lambda2 = 0.01, proportion = 1, OMEGA = OMEGA)
  
  
  ##### Grid search with evaluation (using BIC) #####
  lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]
  lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:8]
  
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
      FedAvg_MCP = evallong(rep(fit2_avg$beta, M), betam),
      FedAvg_SCAD = evallong(rep(fit3_avg$beta, M), betam),
      CD_MCP = evallong(as.vector(omega1_matrix), betam),
      CD_SCAD = evallong(as.vector(omega2_matrix), betam),
      PerFL_Cox_MCP = evallong(as.vector(beta.PMMCP),betam),
      PerFL_Cox_SCAD = evallong(as.vector(beta.PMSCAD),betam)
    ),
    par = list(
      lambda1_opt_MCP = lambda1_opt_MCP,
      lambda2_opt_MCP = lambda2_opt_MCP,
      lambda1_opt_SCAD = lambda1_opt_SCAD,
      lambda2_opt_SCAD = lambda2_opt_SCAD
    )
  ))
}
############################### setting 1_n ############################
library(foreach)
library(doParallel)
library(ggplot2)
library(dplyr)
library(MASS)
library(survival)
library(RColorBrewer)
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

# 并行设置
numCores <- parallel::detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)

# 参数设置
n_seq <- seq(100, 300, by = 50)
p <- 15
M <- 10
seeds <- 1:50  # 可以改大
method_names <- c("FedAvg_MCP", "FedAvg_SCAD", "CD_MCP", "CD_SCAD", "PerFL_Cox_MCP", "PerFL_Cox_SCAD")

# 并行模拟
results <- foreach(n = n_seq, .combine = rbind, .packages = c("survival", "dplyr","ncvreg","Matrix")) %:%
  foreach(seed = seeds, .combine = rbind) %dopar% {
    set.seed(seed)
    
    data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = seed)
    res <- simu6.1_score(data, np = c(n, p), seed = seed)
    
    eval_res <- res$eval
    logmse <- log(eval_res[method_names, "MSE"])
    
    data.frame(
      n = n,
      method = method_names,
      logmse = as.numeric(logmse),
      seed = seed
    )
  }

# 停止并行
stopCluster(cl)

# 保存数据
save(results, file = "My_simulation/n_results.Rdata")
load("My_simulation/n_results.Rdata")
# ---- 可视化 ----
summary_df <- results %>%
  group_by(n, method) %>%
  summarise(
    mean_logmse = mean(logmse),
    sd_logmse = sd(logmse),
    .groups = "drop"
  )

# 添加线宽列：默认 1.2，第 3（CD_MCP）和第 6（PerFL-Cox_MCP）方法设置为 3
summary_df <- summary_df %>%
  mutate(linewidth =ifelse(method %in% c("CD_MCP", "PerFL_Cox_MCP"), 1.3, 0.5),
         linetype =  "dashed")

# 绘图
method_colors6 <- brewer.pal(6, "Set1")

n_results <- ggplot(summary_df, aes(x = n, y = mean_logmse, color = method, fill = method, group = method)) +
  geom_line(aes(linewidth = linewidth), linetype = "dashed") +
  geom_ribbon(aes(ymin = mean_logmse - sd_logmse,
                  ymax = mean_logmse + sd_logmse),
              alpha = 0.2, linetype = 0) +
  scale_linewidth_identity() +  # 使用指定的 linewidth 数值
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black")
  )+
  labs(
    x = "n",
    y = "log(MSE)",
    title = " n vs log(MSE) ",
    color = "methods", fill = "methods"
  ) +
  scale_color_manual(values = method_colors6) +
  scale_fill_manual(values = method_colors6)
ggsave("My_simulation/n_results.pdf", plot = n_results, width = 8, height = 6, dpi = 300)



############################### setting 2_M ############################
M_seq <- c(20,30,50,100)
n <- 100
p <- 15
np=c(100,15)
seeds <- 1:30
rho <- 1
tau <- 0.1
iota <- 3.7 

# 设置协方差矩阵（例如单位对角+0.3相关性）
Sigma <- matrix(0.3, nrow = p, ncol = p)
diag(Sigma) <- 1

method_names <- c("FedAvg_MCP", "FedAvg_SCAD", "CD_MCP", "CD_SCAD", "PerFL_Cox_MCP", "PerFL_Cox_SCAD")

numCores <- parallel::detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)

# 所有组合展开
combos <- expand.grid(M = M_seq, seed = seeds)

results <- foreach(i = 1:nrow(combos), .combine = rbind,
                   .packages = c("survival", "dplyr", "ncvreg", "Matrix")) %dopar% {
                     M <- combos$M[i]
                     seed <- combos$seed[i]
                     set.seed(seed)
                     
                     # 准备结构
                     setting <- prepare_setting2M(M, p)
                     betam <- setting$betam
                     OMEGA <- setting$OMEGA
                     ATA <- setting$ATA
                     H <- setting$H
                     r <- setting$r
                     
                     # 生成数据并运行模型
                     data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = seed)
                     res <- simu6.1_score(data, np = c(n, p), seed = seed)
                     
                     eval_res <- res$eval
                     logmse <- log(eval_res[method_names, "MSE"])
                     
                     data.frame(
                       M = M,
                       method = method_names,
                       logmse = as.numeric(logmse),
                       seed = seed
                     )
                   }

stopCluster(cl)

# 保存数据
save(results, file = "My_simulation/structure_M.Rdata")

load("My_simulation/structure_M.Rdata")
# 统计均值和标准差
summary_df <- results %>%
  group_by(M, method) %>%
  summarise(
    mean_logmse = mean(logmse),
    sd_logmse = sd(logmse),
    .groups = "drop"
  )

# 自定义颜色
method_colors6 <- brewer.pal(6, "Set1")

# 自定义线型交错
linetype_vec <- rep(c("dashed", "dotdash"), length.out = length(unique(summary_df$method)))

# 添加线型列和线宽列
summary_df <- summary_df %>%
  mutate(
    linetype = linetype_vec[match(method, unique(method))],
    linewidth = ifelse(method %in% c("CD_MCP", "PerFL_Cox_MCP"), 1.5, 1)
  )

# 绘图
p <- ggplot(summary_df, aes(x = M, y = mean_logmse, color = method, fill = method, group = method)) +
  geom_line(aes(linetype = linetype, linewidth = linewidth)) +
  geom_ribbon(aes(ymin = mean_logmse - sd_logmse,
                  ymax = mean_logmse + sd_logmse),
              alpha = 0.2, linetype = 0) +
  scale_linetype_identity() +
  scale_linewidth_identity() +
  scale_color_manual(values = method_colors6) +
  scale_fill_manual(values = method_colors6) +
  scale_x_continuous(breaks = unique(summary_df$M)) +  # 显示所有 M
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black")
  )+
  labs(
    x = "M",
    y = "log(MSE)",
    title = " M vs log(MSE) ",
    color = "methods", fill = "methods"
  )

# 保存图像
ggsave("My_simulation/structure_M_plot.pdf", plot = p, width = 8, height = 6)

############################### setting 3_p ############################
library(doParallel)
library(foreach)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

# 设置参数
p_seq <- c(15, 50, 100, 200)
M <- 10  # 固定M
n <- 50
seeds <- 1:50
rho <- 1
tau <- 0.1
iota <- 3.7

method_names <- c("FedAvg_MCP", "FedAvg_SCAD", "CD_MCP", "CD_SCAD", "PerFL_Cox_MCP", "PerFL_Cox_SCAD")

# 并行设置
numCores <- parallel::detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)

# 所有组合：p 和 seed
combos <- expand.grid(p = p_seq, seed = seeds)

# 并行执行
results <- foreach(i = 1:nrow(combos), .combine = rbind,
                   .packages = c("survival", "dplyr", "ncvreg", "Matrix")) %dopar% {
                     p <- combos$p[i]
                     seed <- combos$seed[i]
                     set.seed(seed)
                     
                     np <- c(n, p)
                     Sigma <- matrix(0.3, nrow = p, ncol = p)
                     diag(Sigma) <- 1
                     
                     # 结构设定
                     setting <- prepare_setting2M(M, p)
                     betam <- setting$betam
                     OMEGA <- setting$OMEGA
                     ATA <- setting$ATA
                     H <- setting$H
                     r <- setting$r
                     
                     # 数据模拟
                     data <- generate_federated_data(M = M, n = n, p = p, betam = betam, seed = seed)
                     res <- simu6.1_score(data, np = np, seed = seed)
                     
                     eval_res <- res$eval
                     logmse <- log(eval_res[method_names, "MSE"])
                     
                     data.frame(
                       p = p,
                       method = method_names,
                       logmse = as.numeric(logmse),
                       seed = seed
                     )
                   }

stopCluster(cl)

# 保存
save(results, file = "My_simulation/structure_p.Rdata")

# 加载并绘图
load("My_simulation/structure_p.Rdata")

# 均值 + 标准差
summary_df <- results %>%
  group_by(p, method) %>%
  summarise(
    mean_logmse = mean(logmse),
    sd_logmse = sd(logmse),
    .groups = "drop"
  )

# 颜色 + 线型
method_colors6 <- brewer.pal(6, "Set1")
linetype_vec <- rep(c("dashed", "dotdash"), length.out = length(unique(summary_df$method)))

summary_df <- summary_df %>%
  mutate(
    linetype = linetype_vec[match(method, unique(method))],
    linewidth = ifelse(method %in% c("CD_MCP", "PerFL_Cox_MCP"), 1.5, 1)
  )

# 画图
turn_p <- ggplot(summary_df, aes(x = p, y = mean_logmse, color = method, fill = method, group = method)) +
  geom_line(aes(linetype = linetype, linewidth = linewidth)) +
  geom_ribbon(aes(ymin = mean_logmse - sd_logmse, ymax = mean_logmse + sd_logmse),
              alpha = 0.2, linetype = 0) +
  scale_linetype_identity() +
  scale_linewidth_identity() +
  scale_color_manual(values = method_colors6) +
  scale_fill_manual(values = method_colors6) +
  scale_x_continuous(breaks = p_seq) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black")
  )+
  labs(
    x = "Feature Dimension p",
    y = "log(MSE)",
    title = "p vs log(MSE) ",
    color = "methods", fill = "methods"
  )

ggsave("My_simulation/structure_p_plot.pdf", plot = turn_p, width = 8, height = 6)
