library(readxl)
library(dplyr)
library(ncvreg)
library(Matrix)
data_all <- read_excel("关键基因.xlsx", sheet = 1)

data_all <- read_excel(" AKT_AASDH_ABCC1.xlsx", sheet = 1)
# data_all$time <- data_all

data_all <- read_csv("datExpr.csv")
data_all <- read_csv("merge_num.csv")
# 样本前缀列表
prefix_list <- c("TCGA-DD-", "TCGA-G3-", "TCGA-CC-", "TCGA-BC-",
                 "TCGA-2Y-", "TCGA-EP-", "TCGA-FV-", "TCGA-ED-",
                 "TCGA-UB-", "TCGA-ZP-", "TCGA-XR-", "TCGA-BD-")

# 创建一个列表，依次筛选每个前缀的数据
data <- lapply(prefix_list, function(prefix) {
  data_all %>% filter(grepl(paste0("^", prefix), .[[1]]))
})

# 给列表命名为 g1 到 g12
names(data) <- paste0("g", 1:12)

# 检查每个子集行数
sapply(data, nrow)
M <- length(data)

#删失率
censor_rates<- numeric(M)  # 创建一个长度为 m 的数值向量，存放每个客户端的删失率
for(i in 1:M){
  censor_rates[i] <- sum(data[[i]]$status == 0) / length(data[[i]]$status)  # 注意：status == 0 表示删失
}
mean(censor_rates)
print(censor_rates)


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

data4 <- data_list[1:4]

f1 <- coxph(formula = Surv(data[[1]]$time,data[[1]]$status)~data[[1]]$CDK1+data[[1]]$CDC20+data[[1]]$CCNB1+data[[1]]$CCNA2,data = data[[1]])
summary(f1)
f2 <- coxph(formula = Surv(data[[2]]$time,data[[2]]$status)~data[[2]]$CDK1+data[[2]]$CDC20+data[[2]]$CCNB1+data[[2]]$CCNA2,data = data[[2]])
summary(f2)
f3 <- coxph(formula = Surv(data[[3]]$time,data[[3]]$status)~data[[3]]$CDK1+data[[3]]$CDC20+data[[3]]$CCNB1+data[[3]]$CCNA2,data = data[[3]])
summary(f3)
f4 <- coxph(formula = Surv(data[[4]]$time,data[[4]]$status)~data[[4]]$CDK1+data[[4]]$CDC20+data[[4]]$CCNB1+data[[4]]$CCNA2,data = data[[4]])
summary(f4)
##### UnitfitCox #####
UnitfitCox <- function(data, betam = NULL) {
  fit <- lapply(data, function(dat) {
    time <- dat$time
    status <- dat$status
    X <- dat$X
    
    lambdaSL <- exp(seq(log(10 ^ -2), log(10 ^ -6), length = 20))
    
    # MCP
    fit_mcp <- cv.ncvsurv(X, Surv(time, status), penalty = "MCP", lambda = lambdaSL, seed = 123,nfolds = min(10, nrow(X)))
    lam_mcp <- fit_mcp$lambda.min
    beta_mcp <- coef(fit_mcp, lambda = lam_mcp)
    
    # 补零处理：如果 coef 是 NULL
    if (is.null(beta_mcp)) beta_mcp <- rep(0, ncol(X) + 1)
    
    return(list(betaMCP = beta_mcp, lambda.min = lam_mcp))
  })
  
  # 提取 β：拼接为一个长列向量（不保留截距项）
  beta_vector <- unlist(lapply(fit, function(x) {
    beta <- x$betaMCP
    if (!is.null(names(beta)) && "(Intercept)" %in% names(beta)) {
      beta <- beta[-1]  # 去掉截距项
    }
    return(beta)
  }), use.names = FALSE)
  
  # 转为列向量
  beta_vector <- matrix(beta_vector, ncol = 1)
  colnames(beta_vector) <- "beta"
  
  # 提取 lambda.min
  lambda_Ufit <- matrix(unlist(lapply(fit, function(x) x$lambda.min)), ncol = 1)
  colnames(lambda_Ufit) <- "MCP"
  
  return(list(beta = beta_vector,
              lambda.min = lambda_Ufit))
}


# 构建新的 data_list 格式
data_list <- lapply(data, function(df) {
  n <- nrow(df)
  p <- 5  # 假设有 5 个协变量
  
  # 提取 X：保留样本名作为行名
  X_raw <- df[, 4:ncol(df)]
  rownames(X_raw) <- df[[1]]  # 第1列为样本名
  
  X <- apply(X_raw, 2, as.numeric)
  X <- scale(X)
  rownames(X) <- rownames(X_raw)  # 恢复行名
  
  # 提取 time 和 status
  time <- df[[3]]
  status <- df[[2]]
  
  list(X = X, time = time, status = status)
})








##### Fitting by each unit #####
Ufit <- UnitfitCox(data4)


##### Grid search with evaluation (using BIC) #####
lambdaSL1 <- exp(seq(log(10 ^ -2), log(10 ^ -6), length = 10))
lambdaSL2 <- exp(seq(log(10 ^ -2), log(10 ^ -6), length = 10))

fit_MCP <- fit_SCAD <- list()
eval_MCP <- eval_SCAD <- list()


BIC_MCP <- BIC_SCAD <- NULL


np <- lapply(1:4, function(i) {
  n <- nrow(data[[i]])
  p <- ncol(data4[[i]]$X)
  c(n, p)
})
names(np) <- names(data4)[1:4]


np[2] <- ncol(data4$g1$X) 
np <- c()
p <- np[2]
M <- length(data)


M=4
i <- rep(1:(M-1),(M-1):1)
j <- numeric()
for (m in 2:M) j <- c(j,m:M)
nM <- M*(M-1)/2
E <- sparseMatrix(i=c(1:nM,1:nM),j=c(i,j),
                  x=c(rep(1,nM),rep(-1,nM)))
OMEGA <- kronecker(E,diag(1,np[2]))
OMEGA <- as.matrix(OMEGA)
ATA <- t(OMEGA) %*% OMEGA

rho <- 1     # rho <- 2
tau <- 0.1     # tau <- 1
iota <- 3.7 
r = (1+norm(ATA,"2"))*rho*tau + 1

H <- (r-rho*tau)*diag(1, nrow = nrow(ATA)) - rho*tau*ATA



for (i in 1:length(lambdaSL1)) {
  for (j in 1:length(lambdaSL2)) {
    lambda1 <- lambdaSL1[i]
    lambda2 <- lambdaSL2[j]
    
    
    # PMfitCox 使用 Cox 模型 + 非凸正则
    fit2 <-PMfitCox(data4, regularizer = "MCP", omega0=Ufit$beta, lambda1 =lambda1, lambda2 = lambda1, proportion = 1, OMEGA = OMEGA)
    
    fit3 <- PMfitCox(data4, regularizer = "SCAD", omega0=Ufit$beta, lambda1 =lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
    
    omega2 <- matrix(fit2$omega, ncol = M)
    omega3 <- matrix(fit3$omega, ncol = M)
    
    loglik2 <- 0
    loglik3 <- 0
    
    for (m in 1:M) {
      d <- data4[[m]]
      loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
      loglik3 <- loglik3 + cox_log_likelihood(omega3[, m], d$X, d$time, d$status)
    }
    
    df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
    df3 <- sum(apply(omega3, 1, function(x) length(unique(x[x != 0]))))
    
    bic2 <- -2 * loglik2 + log(n_total) * df2
    bic3 <- -2 * loglik3 + log(n_total) * df3
    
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


data4 <- lapply(seq_along(data4), function(i) {
  df <- data4[[i]]
  beta <- beta.PMMCP[, i]
  df$risk_score <- as.vector(df$X %*% beta)
  df
})
# 初始化空数据框
merged_data <- data.frame()

# 遍历每个客户端
for (i in seq_along(data4)) {
  n <- nrow(data4[[i]]$X)  # 当前客户端的样本数
  client_name <- paste0("g", i)  # 如 g1, g2
  
  # 构造当前客户端的 data.frame
  df <- data.frame(
    status = data4[[i]]$status,
    time = data4[[i]]$time,
    data4[[i]]$X,
    risk_score = data4[[i]]$risk_score,
    client = rep(client_name, n)
  )
  
  # 合并到总表中
  merged_data <- rbind(merged_data, df)
}
# 将行名提取为新列
merged_data$sample <- rownames(merged_data)
merged_data$risk <- as.vector(ifelse(merged_data$risk_score>median(merged_data$risk_score),"high","low"))
# 将 sample 列移动到最前面
merged_data <- merged_data[, c("sample", setdiff(colnames(merged_data), "sample"))]

write_xlsx(merged_data, "data4_risk_score.xlsx")
# risk_score1 <-data4[[1]]$X %*% beta.PMMCP[,1]
# data4[[1]]$risk_score <- as.vector(risk_score1)
# risk_score2 <-data4[[2]]$X %*% beta.PMMCP[,2]
# data4[[2]]$risk_score <- as.vector(risk_score2)

library(pROC)
library(timeROC)
library(survminer)
bicol <- c("darkorchid", "orange2", "mediumseagreen", "navyblue", "plum4", "tomato", "seagreen", "rosybrown")

roc1 <- roc(merged_data$status ~ merged_data$risk_score)
roc2 <- roc(merged_data$status ~ merged_data$ABCC1)
# ROC曲线
pdf(file="ROC_riskscore.pdf", width=5, height=3)
plot(roc1, print.auc=TRUE, col=bicol, legacy.axes=T)
dev.off()

# 绘制1,3,5年的ROC曲线
ROC_rt=timeROC(T=merged_data$time/365,delta=merged_data$status,
               marker=merged_data$risk_score,cause=1,
               weighting="aalen",
               times=c(1,3,5),ROC=TRUE)

pdf(file="ROC.all.pdf", width=5, height=5)
plot(ROC_rt,time=1,col=bicol[1],title=FALSE,lwd=4)
plot(ROC_rt,time=3,col=bicol[2],add=TRUE,title=FALSE,lwd=4)
plot(ROC_rt,time=5,col=bicol[3],add=TRUE,title=FALSE,lwd=4)
legend("bottomright",
       c(paste0('AUC at 1 years: ',sprintf("%.03f",ROC_rt$AUC[1])),
         paste0('AUC at 3 years: ',sprintf("%.03f",ROC_rt$AUC[2])),
         paste0('AUC at 5 years: ',sprintf("%.03f",ROC_rt$AUC[3]))),
       # 设置分组信息，也可删除
       col=bicol[1:3], lwd=4, bty = 'n',title = "All set")
dev.off()

# 绘制临床的ROC曲线
predictTime=5  # 定义预测界限
aucText=c()
pdf(file="CliROC.all.pdf", width=5.5, height=5.5)
# 绘制风险得分的ROC曲线