##### Threshold Function #####
# thresholding operator for SCAD, MCP and LASSO regularizers
# td is the input vector，td 是输入向量（待稀疏化的变量）。
# lambda and iota are tuning parameters of the regularizer，iota 是SCAD和MCP中的调节参数，用于控制惩罚项的非线性。
# rho is the penalty parameter in the augmented Lagrangian
#文章第四页右边一栏的SCAD和MCP的T

threshold <- function(regularizer = "MCP", td, lambda, rho, iota) {
  temp <- rep(NA, length(td))
  
  ### Soft threshold
  ST_td <- ifelse(abs(td) <= lambda/rho, 0, sign(td)*(abs(td)-lambda/rho))  
  #ST_td 表示“软门限”结果。通过条件判断，将小于lambda/rho的元素直接设置为0，否则对超过该值的元素应用软门限（将绝对值减去lambda/rho)
  
  if(regularizer == 'MCP') {
    temp <- ifelse(abs(td) <= lambda*iota, ST_td/(1-1/iota/rho), td)  #ST_td/(1-1/iota/rho) 
    #temp 的值根据 td 的绝对值是否小于或等于 lambda * iota 来确定。如果满足条件，则将 ST_td 的结果进一步缩小到 (1-1/iota/rho) 倍，否则将保持原始值 td。
  } else if(regularizer == "SCAD") {
    temp[which(abs(td) <= lambda + lambda/rho)] <- ST_td[which(abs(td) <= lambda + lambda/rho)]
    #对于满足abs(td) <= lambda + lambda/rho的元素，temp 直接取ST_td的结果。
    temp[which(abs(td) > iota*lambda)] <- td[which(abs(td) > iota*lambda)]
    #对于满足which(abs(td) > iota*lambda)的元素，temp 直接取 td 的原始值。
    ST_td2 <- ifelse(abs(td) <= iota*lambda/rho/(iota-1), 0, 
                     sign(td)*(abs(td)-iota*lambda/rho/(iota-1))) / (1-1/(iota-1)/rho)
    temp[which((abs(td) <= iota*lambda) & (abs(td) > (lambda + lambda/rho)))] <- 
      ST_td2[which((abs(td) <= iota*lambda) & (abs(td) > (lambda + lambda/rho)))]
  } else if(regularizer == "lasso" | regularizer == "Lasso") {
    temp <- ST_td
  }
  return(temp)
}

###### Regularizers #####
# regularizers for SCAD, MCP and LASSO regularizers
# td is the input vector
# lambda and iota are tuning parameters of the regularizer
#regularization 函数计算 SCAD、MCP 和 LASSO 正则化器的惩罚值。该函数用于累加所有变量的正则化值。regularization 函数计算 SCAD、MCP 和 LASSO 正则化器的惩罚值。该函数用于累加所有变量的正则化值。
#文章第4页左边一栏的SCAD和MCP的p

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
