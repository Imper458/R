library(survival)
library(pROC)


lambdaSL1 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
lambdaSL2 <- exp(seq(log(10 ^ 1), log(10 ^ -3), length = 10))[2:6]
fit_lasso<- fit_MCP <- fit_SCAD <- list()
BIC_lasso <- BIC_MCP <- BIC_SCAD <- NULL
n_total <- sum(sapply(data, function(d) length(d$time)))

total_iter <- length(lambdaSL1) * length(lambdaSL2)
pb <- txtProgressBar(min = 0, max = total_iter, style = 3)
counter <- 0

get_roc_info <- function(beta_hat, X, time, status) {
  # 计算线性预测值
  lp <- as.vector(X %*% beta_hat)
  # 使用 pROC 计算 ROC
  roc_obj <- roc(status, lp, quiet = TRUE)
  return(roc_obj)
}

# 多个 ROC 平均
average_roc <- function(roc_list) {
  all_auc <- sapply(roc_list, function(x) x$auc)
  grid_fpr <- seq(0, 1, length.out = 200)
  
  grid_tpr <- sapply(roc_list, function(x) {
    fpr_raw <- 1 - x$specificities
    tpr_raw <- x$sensitivities
    
    fpr <- c(0, fpr_raw, 1)
    tpr <- c(0, tpr_raw, 1)
    
    ord <- order(fpr)
    fpr <- fpr[ord]
    tpr <- tpr[ord]
    
    # 改用 splinefun 构造插值函数
    spline_func <- splinefun(fpr, tpr, method = "monoH.FC")
    spline_func(grid_fpr)
  })
  
  mean_tpr <- rowMeans(grid_tpr, na.rm = TRUE)
  return(list(fpr = grid_fpr, tpr = mean_tpr, auc = mean(all_auc)))
}





set.seed(1)
seeds <- 1:50
roc_list <- list(Lasso = list(), MCP = list(), SCAD = list())
roc_lasso_all <- list()
roc_mcp_all <- list()
roc_scad_all <- list()

for (seed in seeds) {
  data <- generate_federated_data(M, n, p, betam = betam, seed = seed, target_censor_rate = 0.2)  # 或你的实际生成函数
  Ufit <- UnitfitCox(data)  # 或 PMfitCox
  
  for (i in 1:length(lambdaSL1)) {
    for (j in 1:length(lambdaSL2)) {
      counter <- counter + 1
      setTxtProgressBar(pb, counter)
      
      lambda1 <- lambdaSL1[i]
      lambda2 <- lambdaSL2[j]
      
      fit1 <- PMfitCox(data, regularizer = "lasso", omega0 = Ufit$beta[, 2],
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      fit2 <- PMfitCox(data, regularizer = "MCP", omega0 = Ufit$beta[, 2],
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      fit3 <- PMfitCox(data, regularizer = "SCAD", omega0 = Ufit$beta[, 2],
                       lambda1 = lambda1, lambda2 = lambda2, proportion = 1, OMEGA = OMEGA)
      
      omega1<- matrix(fit1$omega, ncol = M)
      omega2 <- matrix(fit2$omega, ncol = M)
      omega3 <- matrix(fit3$omega, ncol = M)
      
      loglik1<- loglik2 <- loglik3 <- 0
      for (m in 1:M) {
        d <- data[[m]]
        loglik1 <- loglik1 + cox_log_likelihood(omega1[, m], d$X, d$time, d$status)
        loglik2 <- loglik2 + cox_log_likelihood(omega2[, m], d$X, d$time, d$status)
        loglik3 <- loglik3 + cox_log_likelihood(omega3[, m], d$X, d$time, d$status)
      }
      
      df1 <- sum(apply(omega1, 1, function(x) length(unique(x[x != 0]))))
      df2 <- sum(apply(omega2, 1, function(x) length(unique(x[x != 0]))))
      df3 <- sum(apply(omega3, 1, function(x) length(unique(x[x != 0]))))
      
      bic1 <- 2 * loglik1 + log(n_total) * df1
      bic2 <- 2 * loglik2 + log(n_total) * df2
      bic3 <- 2 * loglik3 + log(n_total) * df3
      
      idx <- (i - 1) * length(lambdaSL2) + j
      BIC_lasso[idx] <- bic1
      BIC_MCP[idx] <- bic2
      BIC_SCAD[idx] <- bic3
      
      fit_lasso[[idx]] <- omega1
      fit_MCP[[idx]] <- omega2
      fit_SCAD[[idx]] <- omega3
    }
  }
  close(pb)
  
  # lasso 最优
  idx_lasso <- which.min(BIC_lasso)
  beta.PMlasso <- fit_lasso[[idx_lasso]]
  i_lasso <- (idx_lasso - 1) %/% length(lambdaSL2) + 1
  j_lasso <- (idx_lasso - 1) %% length(lambdaSL2) + 1
  lambda1_opt_lasso <- lambdaSL1[i_lasso]
  lambda2_opt_lasso <- lambdaSL2[j_lasso]
  
  # MCP 最优
  idx_mcp <- which.min(BIC_MCP)
  beta.PMMCP <- fit_MCP[[idx_mcp]]
  i_mcp <- (idx_mcp - 1) %/% length(lambdaSL2) + 1
  j_mcp <- (idx_mcp - 1) %% length(lambdaSL2) + 1
  lambda1_opt_MCP <- lambdaSL1[i_mcp]
  lambda2_opt_MCP <- lambdaSL2[j_mcp]
  
  # SCAD 最优
  idx_scad <- which.min(BIC_SCAD)
  beta.PMSCAD <- fit_SCAD[[idx_scad]]
  i_scad <- (idx_scad - 1) %/% length(lambdaSL2) + 1
  j_scad <- (idx_scad - 1) %% length(lambdaSL2) + 1
  lambda1_opt_SCAD <- lambdaSL1[i_scad]
  lambda2_opt_SCAD <- lambdaSL2[j_scad]
  
  
  # 获取 beta 估计（去掉截距项）
  beta_lasso <-beta.PMlasso
  beta_mcp   <- beta.PMMCP
  beta_scad  <-  beta.PMSCAD
  
  # 每个客户端算一遍 ROC（共 10 个）
  for (m in 1:10) {
    X <- data[[m]]$X
    time <- data[[m]]$time
    status <- data[[m]]$status
    
    roc_lasso_all[[length(roc_lasso_all)+1]] <- get_roc_info(beta_lasso[(1:ncol(X)) + (m-1)*ncol(X)], X, time, status)
    roc_mcp_all[[length(roc_mcp_all)+1]]     <- get_roc_info(beta_mcp[(1:ncol(X)) + (m-1)*ncol(X)], X, time, status)
    roc_scad_all[[length(roc_scad_all)+1]]   <- get_roc_info(beta_scad[(1:ncol(X)) + (m-1)*ncol(X)], X, time, status)
  }

  
}
save(roc_lasso_all, roc_mcp_all, roc_scad_all,fit_lasso,fit_MCP,fit_SCAD,
     beta_lasso, beta_mcp,beta_scad,
     #regularizers,
     file = "My_simulation/AUC_ROC.RData")
load("My_simulation/AUC_ROC.RData")
avg_lasso <- average_roc(roc_lasso_all)
avg_mcp   <- average_roc(roc_mcp_all)
avg_scad  <- average_roc(roc_scad_all)

png("My_simulation/AUC_ROC.png", width = 10, height = 6, units = "in", res = 300)
plot(c(0,avg_lasso$fpr), c(0,avg_lasso$tpr), type = "l", col = "red", lwd = 3,
     xlab = "False Positive Rate", ylab = "True Positive Rate",
     main = "ROC", ylim = c(0, 1))
lines(c(0,avg_mcp$fpr), c(0,avg_mcp$tpr), col = "blue", lwd = 4)
lines(c(0,avg_scad$fpr), c(0,avg_scad$tpr), col = "green", lwd = 3)
abline(a = 0, b = 1, lty = 2)

legend("bottomright",
       legend = c(
         paste0("Lasso AUC = ", round(avg_lasso$auc, 3)),
         paste0("MCP AUC = ", round(avg_mcp$auc, 3)),
         paste0("SCAD AUC = ", round(avg_scad$auc, 3))
       ),
       col = c("red", "blue", "green"), lwd = 3)
dev.off()
