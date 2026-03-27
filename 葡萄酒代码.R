install.packages("ICSNP")
install.packages("ICS")
install.packages("mvtnorm")
library(ICS)
library(mvtnorm)
library(ICSNP)

#双正态总体均值检验（独立样本）
data=read.table("E:/ex4.4.2.txt",header=T) 
data1 <- data[1:30,-1]
data2 <- data[31:60,-1]
data1 <- as.matrix(data1)
data2 <- as.matrix(data2)
meandata1 <- colMeans(data1)
meandata2 <- colMeans(data2)
C1=matrix(c(-1,0,0,1,-1,0,0,1,-1,0,0,1),nrow=3,ncol=4)
x1=t(C1%*%t((data1)))
x2=t(C1%*%t((data2)))
HotellingsT2(x1,x2)
p1 <- 1-pf(2.5799,3,56)
p1

#检验轮廓的重合性
C2=c(1,1,1,1)
x2=t(t(C2)%*%t(data1))
y2=t(t(C2)%*%t(data2))
HotellingsT2(x2,y2)
p2 <- 1-pf(1.5328,1,58)
p2

#检验水平性
C3=-diag(3)
C4=c(1,1,1)
C5=cbind(C4,C3)
data0=data[,-1]
data5=C5%*%t(as.matrix(data0))
HotellingsT2(t(data5),mu=c(0,0,0))
p3 <- 1-pf(7.9931,3,57)
p3






data_hong<- read_excel("葡萄酒评分表(1).xlsx")
data_bai <-  read_excel("葡萄酒评分表（2）.xls")
hong1 <- data_hong[,3:12]
bai1 <- data_bai[,3:12]
hong2 <- data_hong[,16:25]
bai2 <- data_bai[,16:25]

hong1 <- as.matrix(hong1)
hong2 <- as.matrix(hong2)
c1 <- -diag(9)
c2 <- rep(c(1),9)
C <- cbind(c2,c1) 
x1=t(C%*%t((hong1)))
x2=t(C%*%t((hong2)))
HotellingsT2(x1,x2)
p1 <- 1-pf(12.673,9,44)
p1


bai1 <- as.matrix(bai1)
bai2 <- as.matrix(bai2)
c3 <- -diag(9)
c4 <- rep(c(1),9)
C <- cbind(c4,c3) 
x3=t(C%*%t((bai1)))
x4=t(C%*%t((bai2)))
HotellingsT2(x3,x4)
p2 <- 1-pf(23.417,9,46)
p2
