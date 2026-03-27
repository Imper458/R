
##### Proposed Method #####

PMfit <- function(data, method = "Huber", regularizer = "lasso", omega0, sig, 
                  lambda1, lambda2, proportion, itermax = 200) {
  
  # method: loss function, Huber or l2
  # regularizer: regularization method, lasso, MCP, or SCAD
  # omega0: iniital value of coefficients初始的系数向量。
  # sig: Huber loss parameter         Huber 损失函数的参数。
  # lambda1: regularization parameter for similarity
  # lambda2: regularization parameter for sparsity
  # proportion: proportion of clients to be communicated each round  每轮通信中选择的客户端比例。
  
  # initialization
  lagrg <- huberloss <- object <- numeric()
  diff = iter = 1   #初始化 diff 和 iter 变量。diff 用于控制收敛条件，iter 表示当前迭代次数，初始设为 1
  gamma <- rep(0,nrow(OMEGA))   #创建一个与 OMEGA 行数相同的零向量 gamma，用于拉格朗日乘数的更新。
  nu <- rep(0,length(omega0))   #创建一个与 omega0 长度相同的零向量 nu，同样用于拉格朗日乘数的更新。
  
  while (iter <= itermax & diff > 1e-3) {
    
    # update parameters other than model weights
    delta <- threshold(regularizer, OMEGA %*% omega0 + gamma/rho, lambda1, rho, iota)   #使用 threshold 函数更新参数 delta，该参数与 omega0 和 gamma 的线性组合相关，应用了正则化。
    eta <- threshold(regularizer, omega0 + nu/rho, lambda2, rho, iota)
    gamma <- gamma + rho * (OMEGA %*% omega0- delta)
    nu <- nu + rho * (omega0 - eta)
    
    # calculate the vaules of objective function and Lagrangian function
    huloss <- 0
    for (m in 1:M) {
      yy <- data[[m]][,1]   #提取第 m 个数据集的响应变量（目标变量）。
      XX <- data[[m]][,-1]   #提取第 m 个数据集的自变量（特征变量），去掉第一列。
      beta <- omega0[(1:np[2])+(m-1)*np[2]]   #具体来说，假设有 3 个特征（np[2] = 3）和 5 个客户端（M = 5），当 m = 1 时，提取的索引为 1:3，当 m = 2 时，提取的索引为 4:6，依此类推。
                              #np向量的元素通常代表：np（样本数量，特征数量，客户端数量），因此np[2]表示每个客户端的数量
                              #omega0的长度代表所有客户端的所有特征数量，比如3个客户端，每个特征数量为5，omaga0的长度就是15
      resid <- yy - XX %*% beta  #计算残差，即实际值 yy 减去预测值 XX %*% beta。
      huloss <- huloss+sum(ifelse(abs(resid) <= sig[m], resid^2/2, sig[m]*abs(resid)-sig[m]^2/2))
    }    #文章第3页huber损失的函数定义，把x换成残差，然后累加所有的huloss
    huberloss[iter] <- huloss/M/np[1]   #存储了当前迭代中所有客户端的平均 Huber 损失，首先计算所有数据集的总损失，再除以数据集数量M得到平均损失，最后除以每个数据集的数量np[1]
    object[iter] <- huberloss[iter] + regularization(regularizer, delta, lambda1, iota) +
      regularization(regularizer, eta, lambda2, iota)   #（第四页的目标函数f+h）
    lagrg[iter] <- object[iter] + 
      sum(gamma*(OMEGA %*% omega0 - delta)) + rho/2*sum((OMEGA %*% omega0 - delta)^2) +
      sum(nu*(omega0 - eta)) + rho/2*sum((omega0 - eta)^2)   #文章（2）式。
    
    # calcultate the transfer information from server to clients
    Delta_omega <- H %*% omega0 / r -
      tau / r * ( - rho*t(OMEGA) %*% (delta - gamma/rho) - rho*eta + nu)    
    
    # sample clients
    client_sample <- sort(sample(M, M * proportion))    #随机抽取 proportion 比例的客户端进行计算，并按顺序排序
    
    # calculate gradient on each client
    grad <- rep(0, length(omega0))
    for (m in client_sample) {
      yy <- data[[m]][,1]
      XX <- data[[m]][,-1]
      beta <- omega0[(1:np[2])+(m-1)*np[2]]   
      resid <- yy - XX %*% beta
      
      if(method == 'Huber') {
        grad[(1:np[2])+(m-1)*np[2]] <- -t(ifelse(abs(resid) <= sig[m], 
                                                 resid, sign(resid)*sig[m])) %*% XX
      }
      if(method == 'l2') {
        grad[(1:np[2])+(m-1)*np[2]] <- -t(resid) %*% XX
      }
      
    }
    
    # update model weights
    omega <- Delta_omega - tau / r * grad/M/np[1]    #
   
    diff <- norm(omega - omega0, "2")  #计算更新后的权重 omega 与前一轮 omega0 之间的差异 diff，用于判断是否满足收敛条件。
    iter <- iter + 1
    omega0 <- omega
  }
  omega <- round(omega,2)  #round()函数就是四舍五入保留小数点后2位
  return(list(object = object, lagrgian = lagrg, omega = omega, iter = iter,omega_history = omega_history[1:(iter - 1), ]))
}



PMfit_simu <- function(data, method = "Huber", regularizer = "lasso", omega0, sig, 
                       lambda1, lambda2, proportion, itermax = 200) {
  
  # method: loss function, Huber or l2
  # regularizer: regularization method, lasso, MCP, or SCAD
  # omega0: iniital value of coefficients
  # sig: Huber loss parameter
  # lambda1: regularization parameter for similarity
  # lambda2: regularization parameter for sparsity
  # proportion: proportion of clients to be communicated each round
  
  mse <- lagrg <- huberloss <- object <- numeric()
  diff = iter = 1
  
  gamma <- rep(0,nrow(OMEGA))
  nu <- rep(0,length(omega0))
  
  while (iter <= itermax & diff > 1e-3) {
    
    mse[iter] <- norm(omega0-c(betam), type = "2")
    
    delta <- threshold(regularizer, OMEGA %*% omega0 + gamma/rho, lambda1, rho, iota)
    eta <- threshold(regularizer, omega0 + nu/rho, lambda2, rho, iota)
    gamma <- gamma + rho * (OMEGA %*% omega0- delta)
    nu <- nu + rho * (omega0 - eta)
    
    huloss <- 0
    for (m in 1:M) {
      yy <- data[[m]][,1]
      XX <- data[[m]][,-1]
      beta <- omega0[(1:np[2])+(m-1)*np[2]]
      resid <- yy - XX %*% beta
      huloss <- huloss+sum(ifelse(abs(resid) <= sig[m], resid^2/2, sig[m]*abs(resid)-sig[m]^2/2))
    }
    huberloss[iter] <- huloss/M/np[1]
    object[iter] <- huberloss[iter] + regularization(regularizer, delta, lambda1, iota) +
      regularization(regularizer, eta, lambda2, iota)
    lagrg[iter] <- object[iter] + 
      sum(gamma*(OMEGA %*% omega0 - delta)) + rho/2*sum((OMEGA %*% omega0 - delta)^2) +
      sum(nu*(omega0 - eta)) + rho/2*sum((omega0 - eta)^2) 
    
    Delta_omega <- H %*% omega0 / r -
      tau / r * ( - rho*t(OMEGA) %*% (delta - gamma/rho) - rho*eta + nu)
    
    ### sample clients
    client_sample <- sort(sample(M, M * proportion))
    grad <- rep(0, length(omega0))
    for (m in client_sample) {
      yy <- data[[m]][,1]
      XX <- data[[m]][,-1]
      beta <- omega0[(1:np[2])+(m-1)*np[2]]
      resid <- yy - XX %*% beta
      
      if(method == 'Huber') {
        grad[(1:np[2])+(m-1)*np[2]] <- -t(ifelse(abs(resid) <= sig[m], 
                                                 resid, sign(resid)*sig[m])) %*% XX
      }
      if(method == 'l2') {
        grad[(1:np[2])+(m-1)*np[2]] <- -t(resid) %*% XX
      }
      
    }
    
    omega <- Delta_omega - tau / r * grad/M/np[1] 
    
    diff <- norm(omega - omega0, "2")
    iter <- iter + 1
    omega0 <- omega
  }
  omega <- round(omega,2)
  return(list(mse = mse, object = object, lagrgian = lagrg, omega = omega, iter = iter))
}




###原文版的看omega0
PMfit <- function(data, method = "Huber", regularizer = "lasso", omega0, sig, 
                  lambda1, lambda2, proportion, itermax = 200) {
  
  # method: loss function, Huber or l2
  # regularizer: regularization method, lasso, MCP, or SCAD
  # omega0: iniital value of coefficients
  # sig: Huber loss parameter
  # lambda1: regularization parameter for similarity
  # lambda2: regularization parameter for sparsity
  # proportion: proportion of clients to be communicated each round
  
  # 显式获取omega0的长度并初始化omega_history
  p <- length(omega0)
  omega_history <- matrix(NA, nrow = itermax, ncol = p)
  
  # initialization
  lagrg <- huberloss <- object <- numeric()
  diff = iter = 1
  gamma <- rep(0,nrow(OMEGA))
  nu <- rep(0,length(omega0))
  
  while (iter <= itermax & diff > 1e-3) {
    
    # update parameters other than model weights
    delta <- threshold(regularizer, OMEGA %*% omega0 + gamma/rho, lambda1, rho, iota)
    eta <- threshold(regularizer, omega0 + nu/rho, lambda2, rho, iota)
    gamma <- gamma + rho * (OMEGA %*% omega0- delta)
    nu <- nu + rho * (omega0 - eta)
    
    # calculate the vaules of objective function and Lagrangian function
    huloss <- 0
    for (m in 1:M) {
      yy <- data[[m]][,1]
      XX <- data[[m]][,-1]
      beta <- omega0[(1:np[2])+(m-1)*np[2]]
      resid <- yy - XX %*% beta
      huloss <- huloss+sum(ifelse(abs(resid) <= sig[m], resid^2/2, sig[m]*abs(resid)-sig[m]^2/2))
    }
    huberloss[iter] <- huloss/M/np[1]
    object[iter] <- huberloss[iter] + regularization(regularizer, delta, lambda1, iota) +
      regularization(regularizer, eta, lambda2, iota)
    lagrg[iter] <- object[iter] + 
      sum(gamma*(OMEGA %*% omega0 - delta)) + rho/2*sum((OMEGA %*% omega0 - delta)^2) +
      sum(nu*(omega0 - eta)) + rho/2*sum((omega0 - eta)^2) 
    
    # Calculate Delta_omega
    Delta_omega <- as.vector(H %*% omega0 / r) - 
      as.vector(tau / r * (-rho * t(OMEGA) %*% (delta - gamma/rho) - rho * eta + nu))
    
    # sample clients
    client_sample <- sort(sample(M, M * proportion))
    
    # calculate gradient on each client
    grad <- rep(0, p)
    for (m in client_sample) {
      yy <- data[[m]][,1]
      XX <- data[[m]][,-1]
      beta <- omega0[(1:np[2])+(m-1)*np[2]]
      resid <- yy - XX %*% beta
      
      if(method == 'Huber') {
        grad[(1:np[2])+(m-1)*np[2]] <- as.vector(-t(ifelse(abs(resid) <= sig[m], 
                                                           resid, sign(resid)*sig[m])) %*% XX)
      }
      if(method == 'l2') {
        grad[(1:np[2])+(m-1)*np[2]] <- as.vector(-t(resid) %*% XX)
      }
      
    }
    
    # update model weights
    omega <- Delta_omega - tau / r * grad/M/np[1] 
    
    # 检查omega长度是否一致
    if (length(omega) != p) {
      stop(paste("Iteration", iter, ": omega长度从", p, "变为", length(omega)))
    }
    omega_history[iter, ] <- omega
    
    diff <- norm(omega - omega0, "2")
    iter <- iter + 1
    omega0 <- omega
    
  }
  # 移除多余的NA行
  valid_entries <- 1:(iter-1)
  return(list(
    object = object[valid_entries],
    lagrgian = lagrg[valid_entries],
    omega = round(omega, 2),
    iter = iter,
    omega_history = omega_history[valid_entries, , drop = FALSE]
  ))
}
