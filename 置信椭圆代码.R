
library(plotrix)
library(MASS) 
Sigma<-matrix(c(4,4,4,9),ncol=2)#总体协方差阵
a<-0.05#显著性水平a
miu<-c(1,1)
set.seed(01)
x<-mvrnorm(n=100,miu,Sigma)#生成样本容量为100的二维正态随机样本
u1 <- mean(x[,1])
u2 <- mean(x[,2])
plot(x)#画出二维随机样本点
win.graph(20,20,20)
X2<-qchisq(1-a,2)#自由度为2的卡方分布的上a分位数
eigenS<-eigen(Sigma)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(X2*eigenS$values[1])#长轴半径
b1<-sqrt(X2*eigenS$values[2])#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(min(x[,1]-3),max(x[,1]+3)), ylim = c (min(x[,2]-3),max(x[,2]+3)))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆

#miu的置信区域
win.graph(20,20,20)
u1 <- mean(x[,1])
u2 <- mean(x[,2])
cigama <- cov(x)
T2 <- (2*(n-1)/98)*qf(1-a,2,98)
eigenS<-eigen(cigama)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(min(x[,1]-3),max(x[,1]+3)), ylim = c (min(x[,2]-3),max(x[,2]+3)))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆

#T平方联合置信区间
win.graph(20,20,20)
#p<- matrix(u1-1,u2-1,nrow = 2)
cigama <- cov(x)
T <- qf(1-a,2,n-2)
#T2 <- n*t(p)%*%solve(cigama)%*%p
T2 <- (2*(n-1)/(n-2))*qf(1-a,2,98)

a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(0,2), ylim = c (0,2))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆
X_left1 <- u1-sqrt(T2)*sqrt(cigama[1,1]/n)
X_right1 <- u1+sqrt(T2)*sqrt(cigama[1,1]/n)
y_bottom1<- u2-sqrt(T2)*sqrt(cigama[2,2]/n)
y_top1 <- u2+sqrt(T2)*sqrt(cigama[2,2]/n)
rect(xleft =X_left1, ybottom =y_bottom1 , xright =X_right1, ytop =y_top1 , border ="blue")
#邦弗伦尼联合置信区间
X_left2 <- u1-qt(1-a,99)*sqrt(cigama[1,1]/n)
X_right2 <- u1+qt(1-a,99)*sqrt(cigama[1,1]/n)
y_bottom2 <- u2-qt(1-a,99)*sqrt(cigama[2,2]/n) 
y_top2 <- u2+qt(1-a,99)*sqrt(cigama[2,2]/n)
rect(xleft =X_left2, ybottom =y_bottom2 , xright =X_right2, ytop =y_top2 , border ="red")




#4.1000

library(plotrix)
library(MASS) 
Sigma<-matrix(c(4,4,4,9),ncol=2)#总体协方差阵
a<-0.05#显著性水平a
miu<-c(1,1)
set.seed(01)
x<-mvrnorm(n=1000,miu,Sigma)#生成样本容量为100的二维正态随机样本
u1 <- mean(x[,1])
u2 <- mean(x[,2])
win.graph(20,20,20)
X2<-qchisq(1-a,2)#自由度为2的卡方分布的上a分位数
eigenS<-eigen(Sigma)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(X2*eigenS$values[1])#长轴半径
b1<-sqrt(X2*eigenS$values[2])#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(min(x[,1]-3),max(x[,1]+3)), ylim = c (min(x[,2]-3),max(x[,2]+3)))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆

#miu的置信区域
win.graph(20,20,20)
u1 <- mean(x[,1])
u2 <- mean(x[,2])
cigama <- cov(x)
T2 <- (2*(n-1)/98)*qf(1-a,2,98)
eigenS<-eigen(cigama)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(0,2), ylim = c (0,2))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆

#T平方联合置信区间
win.graph(20,20,20)
cigama <- cov(x)

T2 <- qchisq(1-a,2)
a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(0,2), ylim = c (0,2))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆
X_left1 <- u1-sqrt(T2)*sqrt(cigama[1,1]/n)
X_right1 <- u1+sqrt(T2)*sqrt(cigama[1,1]/n)
y_bottom1<- u2-sqrt(T2)*sqrt(cigama[2,2]/n)
y_top1 <- u2+sqrt(T2)*sqrt(cigama[2,2]/n)
rect(xleft =X_left1, ybottom =y_bottom1 , xright =X_right1, ytop =y_top1 , border ="blue")
#邦弗伦尼联合置信区间
X_left2 <- u1-qnorm(1-a)*sqrt(cigama[1,1]/n)
X_right2 <- u1+qnorm(1-a)*sqrt(cigama[1,1]/n)
y_bottom2 <- u2-qnorm(1-a)*sqrt(cigama[2,2]/n) 
y_top2 <- u2+qnorm(1-a)*sqrt(cigama[2,2]/n)
rect(xleft =X_left2, ybottom =y_bottom2 , xright =X_right2, ytop =y_top2 , border ="red")




#4.2 10000
library(plotrix)
library(MASS) 
Sigma<-matrix(c(4,4,4,9),ncol=2)#总体协方差阵
a<-0.05#显著性水平a
miu<-c(1,1)
set.seed(01)
x<-mvrnorm(n=10000,miu,Sigma)#生成样本容量为100的二维正态随机样本
u1 <- mean(x[,1])
u2 <- mean(x[,2])
win.graph(20,20,20)
X2<-qchisq(1-a,2)#自由度为2的卡方分布的上a分位数
eigenS<-eigen(Sigma)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(X2*eigenS$values[1])#长轴半径
b1<-sqrt(X2*eigenS$values[2])#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(min(x[,1]-3),max(x[,1]+3)), ylim = c (min(x[,2]-3),max(x[,2]+3)))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆

#miu的置信区域
win.graph(20,20,20)
u1 <- mean(x[,1])
u2 <- mean(x[,2])
cigama <- cov(x)
T2 <- (2*(n-1)/98)*qf(1-a,2,98)
eigenS<-eigen(cigama)#计算样本协差阵的特征值与单位特征向量
a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(0,2), ylim = c (0,2))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆


#T平方联合置信区间
win.graph(20,20,20)
cigama <- cov(x)

T2 <- qchisq(1-a,2)
a1<-sqrt(T2*eigenS$values[1]/n)#长轴半径
b1<-sqrt(T2*eigenS$values[2]/n)#短轴半径
angle=atan2(eigenS$vectors[2,1],eigenS$vectors[1,1])#通过反正切函数计算夹角
plot(x,pch=19,cex=0.6,xlim = c(0,2), ylim = c (0,2))#画二维散点图
draw.ellipse(u1, u2, a1,b1,angle,deg=FALSE)#画出置信椭圆
X_left1 <- u1-sqrt(T2)*sqrt(cigama[1,1]/n)
X_right1 <- u1+sqrt(T2)*sqrt(cigama[1,1]/n)
y_bottom1<- u2-sqrt(T2)*sqrt(cigama[2,2]/n)
y_top1 <- u2+sqrt(T2)*sqrt(cigama[2,2]/n)
rect(xleft =X_left1, ybottom =y_bottom1 , xright =X_right1, ytop =y_top1 , border ="blue")
#邦弗伦尼联合置信区间
X_left2 <- u1-qnorm(1-a)*sqrt(cigama[1,1]/n)
X_right2 <- u1+qnorm(1-a)*sqrt(cigama[1,1]/n)
y_bottom2 <- u2-qnorm(1-a)*sqrt(cigama[2,2]/n) 
y_top2 <- u2+qnorm(1-a)*sqrt(cigama[2,2]/n)
rect(xleft =X_left2, ybottom =y_bottom2 , xright =X_right2, ytop =y_top2 , border ="red")
