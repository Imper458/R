########################################################################模拟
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