# 加载必要的包
library(survival)
library(Matrix)

# 生成模拟数据
set.seed(123)
n <- 100   # 样本量
p <- 20    # 特征个数
X <- matrix(rnorm(n * p), nrow = n, ncol = p)  # 生成随机基因表达数据
time <- rexp(n, rate = 0.1)  # 生存时间
status <- rbinom(n, 1, 0.7)  # 事件状态（1=事件发生，0=删失）删失比例0.7

# Cox 偏似然函数
cox_log_likelihood <- function(beta, X, time, status) {
  risk_score <- X %*% beta
  exp_risk <- exp(risk_score)
  
  # 计算风险集
  risk_set <- outer(time, time, `>=`) %*% exp_risk  
  log_risk <- log(pmax(risk_set, 1e-10))  # 避免 log(0)
  
  sum(status * (risk_score - log_risk))
}

# SCAD 罚函数
scad_penalty <- function(beta, lambda, a = 3.7) {
  abs_beta <- abs(beta)
  penalty <- ifelse(abs_beta <= lambda,
                    lambda * abs_beta,
                    ifelse(abs_beta <= a * lambda,
                           (-beta^2 + 2 * a * lambda * abs_beta - lambda^2) / (2 * (a - 1)),
                           (a + 1) * lambda^2 / 2))
  sum(penalty)
}

# ADMM 迭代优化
admm_cox <- function(X, time, status, lambda, rho = 1, max_iter = 1000, tol = 1e-6) {
  n <- nrow(X)
  p <- ncol(X)
  beta <- rep(0, p)  # 初始化 beta
  z <- beta
  u <- rep(0, p)
  
  
  for (i in 1:max_iter) {
    # 计算风险评分
    risk_score <- X %*% beta
    exp_risk <- exp(risk_score)
    
    # 计算风险集
    risk_set <- outer(time, time, `>=`) %*% exp_risk
    log_risk <- log(pmax(risk_set, 1e-10))  # 避免 log(0)
    
    # 计算梯度
    gradient <- t(X) %*% (status - exp_risk / risk_set) - rho * (beta - z + u)
    
    # 计算近似海森矩阵（加扰动避免奇异）
    W <- diag(as.vector(exp_risk / pmax(risk_set, 1e-10)))
    hessian <- -t(X) %*% W %*% X - rho * diag(p) - diag(1e-4, p)
    
    # 更新 beta
    beta <- beta - solve(hessian) %*% gradient
    
    # 计算 SCAD 阈值化更新 z
    z_prev <- z
    z <- sign(beta + u) * pmax(0, abs(beta + u) - lambda / rho)
    
    # 更新拉格朗日乘子
    u <- u + beta - z
    
    # 计算收敛性
    primal_residual <- norm(beta - z, "2")
    dual_residual <- norm(rho * (z - z_prev), "2")
    
    # 终止条件
    if (primal_residual < tol && dual_residual < tol) break
    
    # 检查 NaN
    if (any(is.na(beta)) || any(is.na(z))) {
      stop("NA values detected in beta or z")
    }
  }
  
  return(beta)
}

# 运行 ADMM 进行优化
lambda <- max(0.01, lambda)  # 罚参数
beta_hat <- admm_cox(X, time, status, lambda)

# 输出结果
print(beta_hat)
