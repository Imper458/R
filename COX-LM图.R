library(ncvreg)
library(Matrix)
library(doParallel)
library(survival)
library(MASS)
library(ncvreg)

path = setwd("E:/R/R语言代码文件存放") 

source('COX_Functions/COXFunctions_evaluation.R')
source('COX_Functions/COXFunctions_regularizer.R')
source('COX_Functions/COXFunctions_other_models.R')
source('COX_Functions/COXFunctions_PerFL-COX.R')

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
  beta <- matrix(beta, ncol = 1)
  beta0 <- matrix(beta0, ncol = 1)
  s <- sum(beta0 != 0)
  p <- length(beta)
  
  TP_RMean <- sum(which(beta != 0) %in% which(beta0 != 0))
  FN_RMean <- sum(which(beta == 0) %in% which(beta0 != 0))
  FP_RMean <- sum(!which(beta != 0) %in% which(beta0 != 0))
  
  recall_RMean <- TP_RMean / (TP_RMean + FN_RMean)
  precision_RMean <- TP_RMean / (TP_RMean + FP_RMean)
  if (is.nan(precision_RMean)) precision_RMean <- 0
  F1 <- 2 * TP_RMean / (2 * TP_RMean + FP_RMean + FN_RMean)
  
  CP <- all(which(beta0 != 0) %in% which(beta != 0))
  
  denom_PCZ <- p - s
  PCZ <- if (denom_PCZ == 0) 0 else sum((beta == 0) * (beta0 == 0)) / denom_PCZ
  
  PICZ <- if (s == 0) 0 else sum((beta == 0) * (beta0 != 0)) / s
  
  FP_Rate <- if ((p - s) == 0) 0 else FP_RMean / (p - s)
  
  res <- c(
    TP = TP_RMean / s,
    FN = FN_RMean / s,
    FP = FP_Rate,
    recall = recall_RMean,
    precision = precision_RMean,
    F1 = F1,
    CP = as.numeric(CP),
    PCZ = PCZ,
    PICZ = PICZ
  )
  return(res)
}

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
##### UnitfitCox #####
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


M=10
n=100
p=15
seed = 2023
np = c(100, 15)

beta1 <- c(0,-5,10,rep(0,np[2]-2-1))
beta2 <- c(0,5,10,rep(1,np[2]-2-1))
beta3 <- c(10,0,5,rep(2,np[2]-2-1))
beta4 <- c(10,0,-5,rep(3,np[2]-2-1))
beta5 <- c(10,5,-5,rep(4,np[2]-2-1))

betam <- matrix(c(rep(beta1,M/5),rep(beta2,M/5),rep(beta3,M/5),rep(beta4,M/5),rep(beta5,M/5)), byrow = FALSE, ncol = M)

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


data = generate_federated_data(M, n, p, betam, seed)

Ufit <- UnitfitCox(data)

mse_list <- list()
fit2_list <- list()
score_list <- list()
fit_MCP <- list()

# Grid search for lambda1 and lambda2 using score method
lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]
lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[c(3:8)]

# Store the best lambda combinations for MCP and SCAD
score_MCP <- numeric(length(lambdaSL1) * length(lambdaSL2))
eval_MCP <- list()

alpha <- 0.8
for (i in 1:length(lambdaSL1)) {
  for (j in 1:length(lambdaSL2)) {
    lambda1 <- lambdaSL1[i]
    lambda2 <- lambdaSL2[j]
    
    # Fit MCP and SCAD models
    fit2 <- PMfitCox(data, regularizer = "MCP", lambda1 = lambda1, lambda2 = lambda2, omega0 = Ufit$beta[, 2], proportion = 1, OMEGA = OMEGA)
    
    omega2 <- as.vector(fit2$omega)
    
    eval_MCP[[(i - 1) * length(lambdaSL2) + j]] <- evallong(omega2, betam)
    
    fit_MCP[[(i - 1) * length(lambdaSL2) + j]] <- omega2
    # --- 计算MSE和F1 --- #
    mse2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["MSE"]
    tp2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["TP"]
    fp2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["FP"]
    fn2 <- eval_MCP[[(i - 1) * length(lambdaSL2) + j]]["FN"]
    
    # Precision, recall, and F1 calculation
    precision2 <- ifelse((tp2 + fp2) == 0, 0, tp2 / (tp2 + fp2))
    recall2 <- ifelse((tp2 + fn2) == 0, 0, tp2 / (tp2 + fn2))
    f1_2 <- ifelse((precision2 + recall2) == 0, 0, 2 * precision2 * recall2 / (precision2 + recall2))
    
    
    # Compute the composite score
    score_MCP[(i - 1) * length(lambdaSL2) + j] <- alpha * mse2 - 100 * (1 - alpha) * f1_2
  }
}

# Find the minimum score for MCP and SCAD
idx_min_MCP <- which.min(score_MCP)

# Get the optimal lambda values for MCP and SCAD
i_mcp <- (idx_min_MCP - 1) %/% length(lambdaSL2) + 1
j_mcp <- (idx_min_MCP - 1) %% length(lambdaSL2) + 1


lambda1_opt_MCP <- lambdaSL1[i_mcp]
lambda2_opt_MCP <- lambdaSL2[j_mcp]



# Fit the PMfitCox model with the optimal lambda values found by score minimization
fit2 <- PMfitCox(
    data, 
    regularizer = "MCP", 
    lambda1 = lambda1_opt_MCP, 
    lambda2 = lambda2_opt_MCP, 
    omega0 = Ufit$beta[, 2], 
    proportion = 1, 
    OMEGA = OMEGA,
    itermax = 200
)
  
library(survival)
library(survminer)
library(gridExtra)

plot_list <- list()

for (i in seq_along(data)) {
  site_data <- data[[i]]
  X <- as.matrix(site_data$X)
  time <- site_data$time
  status <- site_data$status
  
  # 使用对应站点的 PMCox beta 值
  risk_score <- X %*% fit2$omega[(1:np[2]) + (i - 1) * np[2]]
  group <- ifelse(risk_score >= median(risk_score), "High risk", "Low risk")
  group <- factor(group, levels = c("Low risk", "High risk"))
  
  surv_obj <- Surv(time, status)
  fit <- survfit(surv_obj ~ group)
  
  # 提取 ggplot 对象（注意是 $plot）
  plot_list[[i]] <- ggsurvplot(fit,
                               data = data.frame(time = time, status = status, group = group),
                               pval = TRUE,
                               title = paste("Site", i),
                               legend = "none")$plot
}

# 合并 10 张图为一张大图（2 行 5 列）
grid.arrange(grobs = plot_list, nrow = 2, ncol = 5)
