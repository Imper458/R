data1<- read_excel("E:/桌面/回归上机作业数据.xls")
data1
lm1 <- lm(y~x1+x2+x3,data=data1)#建立回归方程
summary(lm1)
#线性回归方程为y=-4936+0.043x1+0.633x2+42.57x3, F值=5692，对应的P值<2.2e-16,由此可知回归方程整体上高度显著
#install.packages("car")  
library(car)
Anova(lm1,type="III")#输出方差分析表
#只有x1,x2对y产生显著影响，这与回归系数的显著性检验结果一致
cor1 <- cor(data1)#计算相关阵
cor1
#y与x1,x2相关系数都在0.99以上，与x3的相关系数-0.198偏小，说明x3对y无显著影响
lm1_step <-step(lm1,direction="both") #逐步回归法
summary(lm1_step)#R2=0.9982
summary(lm(y~x1+x2,data=data1))#删去x3的回归结果
#y=-405.123+0.040x1+0.645x2,高度显著，但此时R2=0.9981<0.9982,故不删除x3拟合效果更好
vif(lm1)#计算方差扩大因子
# x1       x2       x3 
#61.34558 60.73144  1.08190   x1,x2的方差扩大因子超过10，说明回归方程存在多重共线性
summary(lm1_drop1 <- lm(y~x2+x3,data=data1))
vif(lm1_drop1)
#此时方差扩大因子都小于10，回归模型不存在多重共线性，y=-1991+0.825x2+20.52x3,此时R2=0.9973，拟合优度仍然很高


data1
#data11  <- read_excel("E:/桌面/回归上机作业数据11.xlsx")
#data11
datas <- data.frame(scale(data1))
library(MASS)
ridge1 <- lm.ridge(y~.-1,data=datas,lambda=seq(0,3,0.1))
beta <- coef(ridge1)
beta
k <- ridge1$lambda
plot(k,k,type="n",xlab="岭参数k",ylab="岭回归系数",ylim=c(-1,1))
linetype <- c(1:3)
char <- c(18:20)
for(i in 1:3)
  lines(k,beta[,i],type="o",lty=linetype[i],pch=char[i],cex=0.75)
legend(locator(1),inset=0.5,legend=c("x1","x2","x3"),cex=0.8,pch=char,lty=linetype)
#岭回归系数都相对稳定

