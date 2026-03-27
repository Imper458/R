# 加载必要的包
library(survival)

# 设置随机种子
set.seed(2023)

# 生成模拟数据
n <- 100  # 样本量
p <- 2    # 两个协变量

# 生成两个协变量（标准正态分布）
X1 <- c(1,0.5)
X2 <- c(0.5,1.5)
X3 <- c(1.2,0.8)

# 设定真实的beta参数
beta <- c(0.4, -0.6)

# 计算线性预测
lin_pred <- X1 * beta[1] + X2 * beta[2] +X3*beta[3]

# # 生成生存时间（指数分布，风险率为exp(线性预测)）
# T <- rexp(n, rate = exp(lin_pred))
# 
# # 生成删失时间（指数分布，固定率）
# C <- rexp(n, rate = 1/2)
# 
# # 观察时间（随访时间取最早的事件或删失时间）
# time <- pmin(T, C)

# 事件状态：1表示事件发生（死亡），0表示删失
# status <- as.integer(T <= C)
status <- c(1,0,1)
time <- c(5,6,7)

# 将数据放入数据框
data <- data.frame(time = time, status = status, X1 = X1, X2 = X2, X3 = X3)

# 拟合Cox模型
fit <- coxph(Surv(time, status) ~ X1 + X2, data = data ,init = c(0.4, 0.6), iter = 0)

# 查看模型
summary(fit)

# 提取偏似然值（对数似然）
fit$loglik
cat("偏似然值（对数似然）为：", as.numeric(fit$loglik), "\n")


cox_log_likelihood(beta, cbind(data$X1, data$X2), time, status)





# 构造验证数据
X <- matrix(c(
  1.0, 0.5,  # 样本 1: x1, x2
  0.5, 1.5,  # 样本 2
  1.2, 0.8   # 样本 3
), nrow = 3, byrow = TRUE)

colnames(X) <- c("X1", "X2")

# 生存时间和事件状态
time <- c(5, 6, 7)
status <- c(1, 0, 1)

# 参数 beta
beta <- c(0.4, 0.6)

# 整理为数据框，便于查看
data <- data.frame(
  id = 1:3,
  time = time,
  status = status,
  X1 = X[, 1],
  X2 = X[, 2]
)

print(data)

