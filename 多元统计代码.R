a=NULL

for(i in 0:4){
x=c(1:5)+i
   
a <-paste(a,x,sep ="")
}
a
b=NULL
for(i in 1:5){
  x=c(1:5)+i
  b <-paste(b,a[i],sep ="")
}
b


data1_1<- read.csv("E://data1.1.csv")
data1_1
data <- data1_1[,-1]
data
cov(data)
cor(data)


A<-as.matrix(data)     #将数据框转换为矩阵
#colnames(A)<-NULL                                 #将数据框的第一行标题去掉
Z<-as.vector(scale(A))                            #转换标准分数，以向量形式输出
Z    


normalize <- function(x){
  return ((x-min(x))/(max(x)-min(x)))
}
apply(data,2,normalize) #normalize是归一化函数


x <- c(-0.45,-0.41,1.09,0.45)
y <- c(0.58,0.04,5.06,0.13)
A=matrix(x-y,nrow=1)
D <- t(A)
B=cov(data)
C <- solve(B)#求协方差矩阵的逆矩阵
d2=A%*%C%*%D

eigen(B)



#实验二
x=c(0.5,-0.5,-1,0,0.5,-0.5)
A=matrix(x,nrow=2)
miu=c(1,2,-1)
MIU=matrix(miu,nrow=3)
sigama=c(2,1,1,1,2,-1,1,-1,4)
SIGAMA=matrix(sigama,nrow=3)
#A可逆，多元正态的线性变换仍为多元正态
Ey=A%*%MIU
Vy=A%*%SIGAMA%*%t(A)
#y~N(Ey,Vy)

#(1)
miu2=c(3,1,4)
MIU2=matrix(miu2,nrow=3)
sigama2=c(6,1,-2,1,13,4,-2,4,4)
SIGAMA2=matrix(sigama2,nrow=3)
#(y1,y2)'=A(x1,x2,x3)'A是x1,x2的系数矩阵
A=matrix(c(1,3,1,-1,-2,2),nrow=2)
Ey1y2=A%*%MIU2
Vy1y2=A%*%SIGAMA2%*%t(A)
#Y~N(Ey1y2,Vy1y2)

#(2)
#x1x3~N(Ex1x3,Vx1x3)
x=c(1,0,0,0,0,0,0,0,1)
A=matrix(x,nrow=3)
Ex1x3=A%*%MIU2
Vx1x3=A%*%SIGAMA2%*%t(A)

#(3)
miu2=c(3,1,4)
MIU2=matrix(miu2,nrow=3)
Ey3y4=A.3%*%MIU2
Vy3y4=A.3%*%SIGAMA2%*%t(A.3)
#Y~N(Ey3y4,Vy3y4)

#3.12
miu=c(10,4,7)
MIU=matrix(miu,nrow=3)
sigama2=c(9,-3,-3,-3,5,1,-3,1,5)
SIGAMA2=matrix(sigama2,nrow=3)
x=c(1,0,0,0,1,0,0,0,0)
A=matrix(x,nrow=3)
Ex1x2=A%*%MIU
Vx1x2=A%*%SIGAMA%*%t(A)
#(x1,x2)的边缘分布~N(Ex1x2,Vx1x2)

#(2)
miu=matrix(c(10,4,7),nrow=3)
B <- matrix(c(9,-3,-3,-3,5,1,-3,1,5),nrow=3)#x的协方差矩阵
miu1 <- miu[1,]#x1的均值
miu23 <- miu[-1,]#(x2,x3)的均值
miu12 <- miu[-3,]#(x1,x2)的均值
miu3 <- miu[3,]#x3的均值
B1 <- B[1,1]#x1的方差
B1.23 <- B[1,c(2:3)]#x1与x2，x3协方差
B2.3 <- B[2,3]#x2与x3协方差
B1.2 <- B[1,2]#x1与x2协方差
B12.3 <- B[c(1:2),3]#x1,x2与x3协方差
B3 <- B[3,3]#x3的方差
A1 <- B1.23%*%solve(B2.3)
#E(x1|(x2,x3))<- miu1+A1*((x2,x3)-miu23)
V1.23<- B1-A1%*%B1.23
#V(x1|(x2,x3))<- B1-A1%*%B1.23
A2 <- B12.3%*%solve(B3)
#E((x1,x2)|x3)<- miu12+A2*(x3-miu3)
V12.3 <- B1.2-A2%*%B12.3



