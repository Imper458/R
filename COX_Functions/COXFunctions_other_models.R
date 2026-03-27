##### FedAvg #####
fedavgcox <- function(data, regularizer = "lasso", omega0, 
                      lambda, proportion, itermax = 200) {
  
  # method: loss function, Huber or l2
  # regularizer: regularization method, lasso, MCP, or SCAD
  # omega0: iniital value of coefficients
  # sig: Huber loss parameter
  # lambda: regularization parameter for sparsity
  # proportion: proportion of clients to be communicated each round
  M <- ncol(betam)
  betaavg0 <- apply(matrix(omega0, ncol=M),1,mean)  #将向量 omega0 转换为一个矩阵，p行M列，每行取平均，最后得到一个p*1的矩阵
  nu <- rep(0,length(betaavg0))  
  lagrg <- huberloss <- object <- numeric()
  diff = iter = 1
  
  while (iter <= itermax & diff > 1e-3) {
    eta <- threshold(regularizer, betaavg0 + nu/rho, lambda, rho, iota)
    nu <- nu + rho * (betaavg0 - eta)
    
    client_sample <- sort(sample(M, M * proportion))
    grad <- rep(0, length(omega0))
    
    for (m in client_sample) {
      X <- data[[m]]$X
      time <- data[[m]]$time
      status <- data[[m]]$status
      y_surv <- Surv(time, status)
      beta <- betaavg0 
      
      gradient <- cox_gradient(beta, X, time, status)
      grad[(1:np[2]) + (m-1) * np[2]] <-  as.vector(-gradient)
      
    }
    
    gradavg <- apply(matrix(grad, ncol=M),1,sum)/proportion  #对所有客户端的梯度进行平均，用于更新全局参数。
    
    betaavg <- tau/(rho*tau+1) * (betaavg0/tau - gradavg/np[1]/M + rho*eta - nu)#更新全局参数
    
    diff <- norm(betaavg - betaavg0, "2")
    iter <- iter + 1
    betaavg0 <- betaavg
  }
  return(list(beta = round(betaavg,2), iter = iter))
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
