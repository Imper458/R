############################################
## 0. 准备环境
############################################
library(survival)
library(writexl)

# 加载数据
data(cancer, package = "survival")

############################################
## 1. 统一协变量（两个客户端必须一致）
############################################
common_covariates <- c(
  "pid",
  "age",
  "meno",
  "size",
  "grade",
  "nodes",
  "pgr",
  "er",
  "hormon"
)

############################################
## 2. Rotterdam 客户端：构造 RFS (time, event)
############################################

# 识别“复发随访结束后死亡”的问题样本
ignore <- with(
  rotterdam,
  recur == 0 & death == 1 & rtime < dtime
)

# 统一 event（RFS 事件）
rotterdam_event <- with(
  rotterdam,
  ifelse(
    recur == 1, 1,
    ifelse(ignore, 0, death)
  )
)

# 统一 time（RFS 时间）
rotterdam_time <- with(
  rotterdam,
  ifelse(
    recur == 1, rtime,
    ifelse(ignore, rtime, dtime)
  )
)

# 提取并整理 Rotterdam 数据
rotterdam_fl <- rotterdam[, common_covariates]
rotterdam_fl$time  <- rotterdam_time
rotterdam_fl$event <- rotterdam_event

############################################
## 3. GBSG 客户端：直接使用 RFS
############################################

gbsg_fl <- gbsg[, common_covariates]
gbsg_fl$time  <- gbsg$rfstime
gbsg_fl$event <- gbsg$status

############################################
## 4. 变量对齐与类型统一
############################################

## 4.1 size 变量统一
# Rotterdam 的 size 本身是分组因子 (<=20, 20-50, >50)
rotterdam_fl$size <- factor(
  rotterdam_fl$size,
  levels = c("<=20", "20-50", ">50")
)

# GBSG 的 size 是连续变量（mm），需离散化
gbsg_fl$size <- cut(
  gbsg_fl$size,
  breaks = c(-Inf, 20, 50, Inf),
  labels = c("<=20", "20-50", ">50")
)

## 4.2 其他分类变量显式转为 factor（强烈建议）
factor_vars <- c("meno", "grade", "hormon")

rotterdam_fl[factor_vars] <- lapply(
  rotterdam_fl[factor_vars],
  factor
)

gbsg_fl[factor_vars] <- lapply(
  gbsg_fl[factor_vars],
  factor
)

############################################
## 5. 列顺序统一（联邦学习非常重要）
############################################

final_order <- c(
  "pid",
  "time",
  "event",
  "age",
  "meno",
  "size",
  "grade",
  "nodes",
  "pgr",
  "er",
  "hormon"
)

rotterdam_fl <- rotterdam_fl[, final_order]
gbsg_fl      <- gbsg_fl[, final_order]

############################################
## 6. 保存到 Excel（两个 sheet）
############################################

write_xlsx(
  list(
    Rotterdam_client = rotterdam_fl,
    GBSG_client      = gbsg_fl
  ),
  path = "federated_survival_clients.xlsx"
)

############################################
## 7. 简单检查（可选）
############################################
# 变量维度是否一致
stopifnot(identical(colnames(rotterdam_fl), colnames(gbsg_fl)))

# event 是否为 0/1
table(rotterdam_fl$event)
table(gbsg_fl$event)

####################################################################
library(readxl)
data_cleaned <- read_xlsx("federated_survival_clients.xlsx",sheet = "四个客户端")
for (s in 1:3) {
  cat("site =", s, ": states = ",
      paste(sort(unique(data_cleaned$class[data_cleaned$class == s])), collapse = ", "),
      "\n")
}

client1_data <- subset(data_cleaned, class == 1)
client2_data <- subset(data_cleaned, class == 2)
client3_data <- subset(data_cleaned, class == 3)
# client4_data <- subset(data_cleaned, class == 4)

# 定义提取函数
extract_client_info <- function(df) {
  list(
    X = as.matrix(df[, 4:13]),  # 前13列作为协变量矩阵
    time = df$time,   # 生存时间
    status = df$event  # 生存状态
  )
}

# 对每个客户端调用提取函数
client1 <- extract_client_info(client1_data)
client2 <- extract_client_info(client2_data)
client3 <- extract_client_info(client3_data)
# client4 <- extract_client_info(client4_data)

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
### ✅ 稳定版 Cox 梯度（替换原 cox_gradient） ###
cox_gradient <- function(beta, X, time, status) {
  n <- nrow(X)
  p <- ncol(X)
  risk_score <- as.vector(X %*% beta)
  
  order_idx <- order(time)
  time <- time[order_idx]
  status <- status[order_idx]
  X <- X[order_idx, , drop = FALSE]
  risk_score <- risk_score[order_idx]
  
  grad <- rep(0, p)
  
  for (i in 1:n) {
    if (status[i] == 1) {
      risk_set <- i:n
      rs <- risk_score[risk_set]
      
      ### ✅ MODIFIED: 减去最大值，避免 exp 溢出
      mmax <- max(rs)
      w <- exp(rs - mmax)         # 稳定权重
      denom <- sum(w)
      
      weighted_X <- colSums(X[risk_set, , drop = FALSE] * w)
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
PMfitCox <- function(
    data,
    regularizer = "lasso",
    omega0,
    lambda1,
    lambda2,
    proportion,
    itermax = 500,
    OMEGA = OMEGA
) {
  M <- length(data)
  
  # 每个客户端样本数
  n_vec <- sapply(data, function(d) nrow(d$X))
  n_total <- sum(n_vec)
  p <- ncol(data[[1]]$X)
  
  ### ✅ NEW: 维度/数值硬检查（防止 omega0 长度不对或含 NA/Inf）
  stopifnot(length(omega0) == M * p)
  stopifnot(!anyNA(omega0))
  stopifnot(all(is.finite(omega0)))
  
  ### ✅ NEW: 依赖的全局变量存在性检查（你函数内部用到了 rho/tau/iota/H/r）
  stopifnot(exists("rho"), exists("tau"), exists("iota"), exists("H"), exists("r"))
  stopifnot(is.finite(rho), is.finite(tau), is.finite(iota), is.finite(r))
  stopifnot(all(is.finite(H)))
  
  lagrg <- coxloss <- object <- numeric()
  diff <- 1
  iter <- 1
  
  gamma <- rep(0, nrow(OMEGA))
  nu <- rep(0, length(omega0))
  
  omega_history <- matrix(NA_real_, nrow = itermax, ncol = length(omega0))
  
  ### ✅ MODIFIED: while 条件改用 &&（标量逻辑），避免 NA 扩散导致怪行为
  while (iter <= itermax && diff > 1e-3) {
    
    ### ✅ NEW: 每轮开始先检查 omega0 是否还健康
    if (anyNA(omega0) || any(!is.finite(omega0))) {
      stop(paste0("omega0 has NA/Inf at iter=", iter))
    }
    
    delta <- threshold(
      regularizer,
      OMEGA %*% omega0 + gamma / rho,
      lambda1, rho, iota
    )
    eta <- threshold(
      regularizer,
      omega0 + nu / rho,
      lambda2, rho, iota
    )
    
    ### ✅ NEW: 检查 delta/eta 是否产生 NA/Inf（阈值函数也可能炸）
    if (anyNA(delta) || any(!is.finite(delta))) {
      stop(paste0("delta has NA/Inf at iter=", iter))
    }
    if (anyNA(eta) || any(!is.finite(eta))) {
      stop(paste0("eta has NA/Inf at iter=", iter))
    }
    
    gamma <- gamma + rho * (OMEGA %*% omega0 - delta)
    nu <- nu + rho * (omega0 - eta)
    
    # 计算目标函数（可选：这里即使出现 NaN 也会影响后续）
    neg_log_likelihood <- 0
    for (m in seq_len(M)) {
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:p) + (m - 1) * p]
      
      ### ✅ NEW: 检查每个 client 的 beta 是否健康
      if (anyNA(beta) || any(!is.finite(beta))) {
        stop(paste0("beta has NA/Inf at client=", m, " iter=", iter))
      }
      
      neg_log_likelihood <- neg_log_likelihood + cox_log_likelihood(beta, X, time, status)
    }
    
    coxloss[iter] <- neg_log_likelihood / n_total
    object[iter] <- coxloss[iter] +
      regularization(regularizer, delta, lambda1, iota) +
      regularization(regularizer, eta, lambda2, iota)
    
    lagrg[iter] <- object[iter] +
      sum(gamma * (OMEGA %*% omega0 - delta)) + rho / 2 * sum((OMEGA %*% omega0 - delta)^2) +
      sum(nu * (omega0 - eta)) + rho / 2 * sum((omega0 - eta)^2)
    
    # server -> clients
    Delta_omega <- as.vector(H %*% omega0 / r) -
      as.vector(tau / r * ( -rho * t(OMEGA) %*% (delta - gamma / rho) - rho * eta + nu))
    
    ### ✅ NEW: 检查 Delta_omega
    if (anyNA(Delta_omega) || any(!is.finite(Delta_omega))) {
      stop(paste0("Delta_omega has NA/Inf at iter=", iter))
    }
    
    ### ✅ MODIFIED: 抽样 k 做 round，且至少抽 1 个客户端
    k <- max(1, round(M * proportion))
    client_sample <- sort(sample(M, k))
    
    grad <- rep(0, length(omega0))
    
    for (m in client_sample) {
      time <- data[[m]]$time
      status <- data[[m]]$status
      X <- data[[m]]$X
      beta <- omega0[(1:p) + (m - 1) * p]
      
      gradient <- cox_gradient(beta, X, time, status)
      
      ### ✅ NEW: 检查梯度是否健康，并在报错信息里带 client/iter
      if (anyNA(gradient) || any(!is.finite(gradient))) {
        stop(paste0(
          "gradient has NA/Inf at client=", m, " iter=", iter,
          " | range(beta)=[", paste(range(beta), collapse=","), "]",
          " | range(X)=[", paste(range(X), collapse=","), "]"
        ))
      }
      
      grad[(1:p) + (m - 1) * p] <- as.vector(-gradient)
    }
    
    omega <- Delta_omega - tau / r * (grad / n_total)
    
    ### ✅ NEW: 更新后立刻检查 omega（你的 NaN 就是在这里出现的）
    if (anyNA(omega) || any(!is.finite(omega))) {
      stop(paste0(
        "omega has NA/Inf at iter=", iter,
        " | range(Delta_omega)=[", paste(range(Delta_omega), collapse=","), "]",
        " | range(grad)=[", paste(range(grad), collapse=","), "]"
      ))
    }
    
    omega_history[iter, ] <- omega
    
    ### ✅ MODIFIED: diff 用更直观稳定的 L2 范数写法，并检查是否有限
    diff <- sqrt(sum((omega - omega0)^2))
    if (!is.finite(diff)) {
      stop(paste0("diff is NA/Inf at iter=", iter))
    }
    
    iter <- iter + 1
    omega0 <- omega
  }
  
  omega <- round(omega0, 2)
  
  return(list(
    object = object,
    lagrgian = lagrg,
    omega = omega,
    iter = iter,
    omega_history = omega_history[1:(iter - 1), , drop = FALSE]
  ))
}

##### UnitfitCox #####
seed <- 2024
UnitfitCox <- function(data,seed) {
  fit <- lapply(data, function(dat) {
    time <- dat$time
    status <- dat$status
    X <- dat$X
    
    lambdaSL <- exp(seq(log(10 ^ -3), log(10 ^ -6), length = 50))
    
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
  
  
  # 提取 lambda.min
  lambda_Ufit <- matrix(unlist(lapply(fit, function(x) x$lambda.min)), nrow = length(data), byrow = TRUE)
  colnames(lambda_Ufit) <- c("Lasso", "MCP", "SCAD")
  
  return(list(beta = beta_Ufit,
              # eval = eval_Ufit,
              lambda.min = lambda_Ufit))
}

beta_vec <- Ufit$beta[, 2]

beta_mat <- matrix(beta_vec, nrow = 10, ncol = 3)

beta_mat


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




##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[9]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[9]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[3:10]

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

save.image('cox_realdata/0107mcp_lambda2_9.Rdata')
load("cox_realdata/0107mcp_lambda2_9.Rdata")

##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[8]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[8]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[3:10]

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

save.image('cox_realdata/0107mcp_lambda2_8.Rdata')
load("cox_realdata/0107mcp_lambda2_8.Rdata")


##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[7]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[7]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[3:10]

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

save.image('cox_realdata/0107mcp_lambda2_7.Rdata')
load("cox_realdata/0107mcp_lambda2_7.Rdata")



##### 固定 lambda2，只循环 lambda1 ######exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[6]
lambda2_fixed <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[6]
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -4), length = 10))[3:10]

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
save.image('cox_realdata/0107mcp_lambda2_6.Rdata')
load("cox_realdata/0107mcp_lambda2_6.Rdata")





# ================================
# Bootstrap for PMfitCox per client
# ================================

# 参数设置
data_list <- data          # 三个客户端的数据列表
B <- 200                    # Bootstrap 重采样次数（建议 >= 100）
M <- length(data_list)     # 客户端数量
p <- ncol(data_list[[1]]$X)  # 每个客户端的特征数（假设相同）

# 初始化存储矩阵
beta_boot_list <- lapply(1:M, function(m) matrix(NA, nrow = p, ncol = B))

# ================================
# Bootstrap 主循环
# ================================
set.seed(123)  # 固定外层随机种子，保证可重复但各客户端不同
for (b in 1:B) {
  cat("\nBootstrap iteration:", b, "/", B, "\n")
  
  # ---- Step 1: 各客户端独立抽样 ----
  data_star <- lapply(1:M, function(mm) {
    n_m <- nrow(data_list[[mm]]$X)
    idx <- sample(1:n_m, size = n_m, replace = TRUE)
    list(
      X = data_list[[mm]]$X[idx, , drop = FALSE],
      time = data_list[[mm]]$time[idx],
      status = data_list[[mm]]$status[idx]
    )
  })
  
  # ---- Step 2: 各客户端本地初始估计 ----
  Ufit <- UnitfitCox(data_star, seed = 123 + b)
  
  # ---- Step 3: 在重采样数据上拟合 PMfitCox ----
  fit_boot <- PMfitCox(
    data = data_star,
    regularizer = "MCP",
    omega0 = Ufit$beta[, 2],
    lambda1 = 0.00129155,
    lambda2 = 0.0003593814,
    proportion = 1,
    OMEGA = OMEGA
  )
  
  # ---- Step 4: 拆分 omega 并保存结果 ----
  p <- length(fit_boot$omega) / M  # 每个客户端的特征数
  for (m in 1:M) {
    start_idx <- (m - 1) * p + 1
    end_idx <- m * p
    beta_boot_list[[m]][, b] <- fit_boot$omega[start_idx:end_idx]
  }
}

beta_vec <- as.vector(beta.PMMCP)
# ================================
# Step 5: 各客户端计算 Bootstrap 均值、标准误和 P 值
# ================================
for (t in 1:M) {
  bootstrap_result_list <- lapply(1:M, function(m) {
    #beta_mean <- rowMeans(beta_boot_list[[m]], na.rm = TRUE)
    se_boot <- apply(beta_boot_list[[m]], 1, sd, na.rm = TRUE)
    z_score <- beta.PMMCP[1:10+(m-1)*10] / se_boot
    p_value <- 2 * (1 - pnorm(abs(z_score)))
    # ---- 修正：若p值为NaN（通常因为se=0），替换为1 ----
    p_value[is.nan(p_value)] <- 1
    
    start_idx <- (m - 1) * p + 1
    end_idx <- m * p
    
    data.frame(
      variable = paste0("X", 1:p),
      beta = beta_vec[start_idx:end_idx],
      SE = se_boot,
      z = z_score,
      p = p_value
    )
  })
}
# ================================
# Step 6: 输出结果
# ================================
for (m in 1:M) {
  cat("\n========================\n")
  cat("客户端", m, "Bootstrap结果\n")
  print(bootstrap_result_list[[m]])
}

save.image('cox_realdata/p_value_0107.Rdata')
load("cox_realdata/p_value_0107.Rdata")

# 若需保存结果到文件：
write.csv(bootstrap_result_list[[1]], "cox_realdata/0107bootstrap_client1.csv", row.names = FALSE)
write.csv(bootstrap_result_list[[2]], "cox_realdata/0107bootstrap_client2.csv", row.names = FALSE)
write.csv(bootstrap_result_list[[3]], "cox_realdata/0107bootstrap_client3.csv", row.names = FALSE)
