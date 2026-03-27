examp5.2.3=read.table("E:/examp5.2.3.csv",header=TRUE,sep=',') 
head(examp5.2.3)
library(MASS)
#（一）进行基于两组协差阵相等的贝叶斯判别#
ld1=lda(g~x1+x2+x3+x4, prior=c(0.5, 0.5), examp5.2.3)  #先验概率相等的线性判别，先验概率缺省时按与各组样本容量大小成比例的概率
ld1
Z=predict(ld1)  #根据线性判别函数预测所属类别
round(Z$posterior, 3)  #后验概率结果
newg=Z$class  #预测的所属类别结果
cbind(g=examp5.2.3$g, round(Z$posterior, 3), newg)  #按列合并的结果
table1=table(g=examp5.2.3$g, newg)  #判别情况表
table1
round(prop.table(table1, 1), 3)  #正确和错误判别率
ld2=lda(g~x1+x2+x3+x4, prior=c(0.5, 0.5), CV=TRUE, examp5.2.3)  #选项“CV=TRUE”表示采用交叉验证法
newg=ld2$class  #预测的所属类别结果
cbind(g=examp5.2.3$g, round(ld2$posterior, 3), newg)
table2=table(g=examp5.2.3$g, newg); table2
round(prop.table(table2, 1), 3)   #交叉验证法正确和错误判别率
#（二）进行基于两组协差阵不等的贝叶斯判别#
qd1=qda(g~x1+x2+x3+x4, prior=c(0.5, 0.5), examp5.2.3)  #二次判别
Z=predict(qd1)  #根据二次判别函数预测所属类别
newg=Z$class
cbind(g=examp5.2.3$g, round(Z$posterior, 3), newg)
table3=table(g=examp5.2.3$g, newg); table3
round(prop.table(table3, 1), 3)
qd2=qda(g~x1+x2+x3+x4, prior=c(0.5, 0.5), CV=TRUE, examp5.2.3)  #使用交叉验证法
newg=qd2$class
cbind(g=examp5.2.3$g, round(qd2$posterior, 3), newg)
table4=table(g=examp5.2.3$g, newg); table4
round(prop.table(table4, 1), 3)

##二、对例5.3.2作判别分析##
examp5.2.3=read.table("E:/examp5.2.3.csv", header=TRUE, sep=",")
library(MASS)
ld=lda(g~x1+x2+x3+x4, prior=c(0.1, 0.9), examp5.2.3)  #先验概率不相等的线性判别
examp5.3.2=read.table("E:/examp5.3.2.csv", header=TRUE, sep=",")  #读取新样品的文本文件
examp5.3.2
newZ=predict(ld, examp5.3.2)  #预测新样品所属类别
newZ

##三、对例5.4.1作判别分析##
examp5.4.1=read.table("E:/examp5.4.1.csv", header=TRUE, sep=",")
head(examp5.4.1)
n=dim(examp5.4.1)[1]; k=3
library(MASS)
ld=lda(g~x1+x2+x3+x4, examp5.4.1)
ev=ld$svd^2*(k-1)/(n-k)  #特征值
round(ev, 3)
prop=ev/sum(ev)  #判别函数的贡献率
round(prop, 4)
round(cumsum(prop), 4)  #累计贡献率
round(ld$scaling, 3)  #原始判别系数
Z=predict(ld)
round(Z$x, 3)  #费希尔判别得分
plot(Z$x, cex=0)  #作散点图
text(Z$x[, 1], Z$x[, 2], cex=0.7, examp5.4.1$g)  #为散点标号


####例题####

##例5.2.3##
#见附录5-1一

##例5.3.1##
p1=0.05; p2=0.65; p3=0.30
f1=0.10; f2=0.63; f3=2.4
g=p1*f1+p2*f2+p3*f3
P1=p1*f1/g; P2=p2*f2/g; P3=p3*f3/g
round(c(P1, P2, P3), 3)

##例5.3.2##
#见附录5-1二

##例5.3.5##
p1=0.05; p2=0.65; p3=0.30
f1=0.10; f2=0.63; f3=2.4
c11=0; c12=20; c13=60; c21=10; c22=0; c23=50; c31=200; c32=100; c33=0
h1=p2*c12*f2+p3*c13*f3
h2=p1*c21*f1+p3*c23*f3
h3=p1*c31*f1+p2*c32*f2
c(h1, h2, h3)






discrim.distance=function(trnX,trnG,tstX=NULL,var.equal=FALSE)
{if(is.null(tstX)==TRUE) tstX<-trnX         #无待判数据时，把训练数据作为待判数据
if(is.vector(tstX)==TRUE) tstX<-t(as.matrix(tstX))   #保证待判数据的形式是以行表示样本，列表示指标
else if(is.matrix(tstX)!=TRUE) tstX<-as.matrix(tstX)   #保证矩阵
if(is.matrix(trnX)!=TRUE) trnX<-as.matrix(trnX)     #保证矩阵
nx<-nrow(tstX)
blong<-matrix(rep(0,nx),nrow=1,dimnames=list("blong",1:nx))
g<-length(levels(trnG))    #读取分组数目
mu<-matrix(0,nrow=g,ncol=ncol(trnX))
for(i in 1:g)
  mu[i,]<-colMeans(trnX[trnG==i,])   #计算各组的均值向量
D<-matrix(0,nrow=g,ncol=nx)          #用于存储每个样本到各类的平方马氏距离
if(var.equal==TRUE)             #同方差假设
{Sp<-matrix(0,ncol(trnX),ncol(trnX))
for(i in 1:g)
  Sp<-Sp+(nrow(trnX[trnG==i,])-1)*var(trnX[trnG==i,])
Sp<-Sp/(nrow(trnX)-g)          #计算协方差阵的联合无偏估计
for(i in 1:g)
  D[i,]<-mahalanobis(tstX,mu[i,],Sp)   #把待判样本到第i组的平方马氏距离放到D的第i行
}
else                           #异方差假设
{for(i in 1:g)
  D[i,]<-mahalanobis(tstX,mu[i,],var(trnX[trnG==i,]))
}
for(j in 1:nx)   #逐个样本判断位置
{dmin<-Inf       #dmin初值为无穷大
for(i in 1:g)
  if(D[i,j]<dmin)
  {dmin<-D[i,j];blong[j]<-i
  }
}
blong
}
X<-examp5.2.3[,c(1:4)]
G<-as.factor(examp5.2.3[,5])
discrim.distance(X,G)



#createFolds用于分类
#install.packages("caret")
library(caret)
da1<-read.table("E:/data3.txt",header=T)
da1$g<-as.factor(da1$g)
set.seed(1)
folds<-createFolds(da1$g,k=10)
folds
X1<-da1[-folds$Fold1,-1]  #训练集（不包含分类）
G1<-da1[-folds$Fold1,1]   #训练集的分类
X2<-da1[folds$Fold1,-1]   #测试集
G2<-da1[folds$Fold1,1]    #测试集的分类
d1<-discrim.distance(X1,G1,X2,var.equal=T)   #在同协方差假设下，以X1为训练集得到的X2的判别结果 
tab<-table(G2,d1)       #X2的混淆矩阵
tab1<-prop.table(tab,1)      #混淆矩阵的概率显示
tab1[1,2]   #第一类错判为第二类的概率
tab1[2,1]   #第二类错判为第一类的概率
sum(diag(prop.table(tab)))   #模型总的准确率

cv_results<-lapply(folds,function(x){
  X1<-da1[-x,-1]
  G1<-da1[-x,1]
  X2<-da1[x,-1]
  G2<-da1[x,1]
  d1<-discrim.distance(X1,G1,X2,var.equal=F) 
  tab<-table(G2,d1)
  sum(diag(prop.table(tab)))   #模型总的准确率
})
cv_results   #cv_results为预测准确率的估计值的列表
mean(unlist(cv_results))









library(readxl)
library(MASS)
#数据1
data1=read_excel("E:/数据1.xlsx")
data1_1=read_excel("E:/实验5测试数据.xlsx")
#（一）进行基于两组协差阵相等的贝叶斯别#
ld1.1=lda(y~x1+x2,data1_1) 
Z1.1=predict(ld1.1)  #根据线性判别函数预测所属类别
round(Z1.1$posterior, 4)  #后验概率结果
newg1.1=Z1.1$class  #预测的所属类别结果
cbind(y=data1$y, round(Z1.1$posterior, 4), newg1.1)  #按列合并的结果
table1.1=table(y=data1_1$y, newg1.1)  #判别情况表
round(prop.table(table1.1, 1), 4)  #正确和错误判别率
ld1.2=lda(y~x1+x2,CV=TRUE,data1) #选项“CV=TRUE”表示采用交叉验证法
newg1.2=ld1.2$class  #预测的所属类别结果
cbind(y=data1_1$y, round(ld1.2$posterior, 4), newg1.2)  #按列合并的结果
table1.2=table(y=data1_1$y, newg1.2)  #判别情况表
round(prop.table(table1.2, 1), 4)  #正确和错误判别率







#（二）进行基于两组协差阵不等的贝叶斯判别#
qd1.3=qda(y~x1+x2,data1) 
Z1.3=predict(qd1.3)  #根据线性判别函数预测所属类别
round(Z1.3$posterior, 4)  #后验概率结果
newg1.3=Z1.3$class  #预测的所属类别结果
cbind(y=data1$y, round(Z1.3$posterior, 4), newg1.3)  #按列合并的结果
table1.3=table(y=data1$y, newg1.3)  #判别情况表
round(prop.table(table1.3, 1), 4)  #正确和错误判别率
qd1.4=qda(y~x1+x2,CV=TRUE,data1) #选项“CV=TRUE”表示采用交叉验证法
newg1.4=qd1.4$class  #预测的所属类别结果
cbind(y=data1$y, round(qd1.4$posterior, 4), newg1.4)  #按列合并的结果
table1.4=table(y=data1$y, newg1.4)  #判别情况表
round(prop.table(table1.4, 1), 4)  #正确和错误判别率



#数据2
data2=read_excel("E:/数据2.xlsx")
#（一）进行基于两组协差阵相等的贝叶斯判别#
ld1.1=lda(y~x1+x2,data1) 
Z1.1=predict(ld1.1)  #根据线性判别函数预测所属类别
round(Z1.1$posterior, 4)  #后验概率结果
newg1.1=Z1.1$class  #预测的所属类别结果
cbind(y=data1$y, round(Z1.1$posterior, 4), newg1.1)  #按列合并的结果
table1.1=table(y=data1$y, newg1.1)  #判别情况表
round(prop.table(table1.1, 1), 4)  #正确和错误判别率
ld1.2=lda(y~x1+x2,CV=TRUE,data1) #选项“CV=TRUE”表示采用交叉验证法
newg1.2=ld1.2$class  #预测的所属类别结果
cbind(y=data1$y, round(ld1.2$posterior, 4), newg1.2)  #按列合并的结果
table1.2=table(y=data1$y, newg1.2)  #判别情况表
round(prop.table(table1.2, 1), 4)  #正确和错误判别率
#（二）进行基于两组协差阵不等的贝叶斯判别#
qd1.3=qda(y~x1+x2,data2) 
data2_2=read_excel("E:/实验5测试数据.xlsx", sheet = "数据2")
Z1.3=predict(qd1.3)  #根据线性判别函数预测所属类别
round(Z1.3$posterior, 4)  #后验概率结果
newg1.3=Z1.3$class  #预测的所属类别结果
cbind(y=data1$y, round(Z1.3$posterior, 4), newg1.3)  #按列合并的结果
table1.3=table(y=data1$y, newg1.3)  #判别情况表
round(prop.table(table1.3, 1), 4)  #正确和错误判别率
qd1.4=qda(y~x1+x2,CV=TRUE,data1) #选项“CV=TRUE”表示采用交叉验证法
newg1.4=qd1.4$class  #预测的所属类别结果
cbind(y=data2_2$y, round(qd1.4$posterior, 4), newg1.4)  #按列合并的结果
table1.4=table(y=data1$y, newg1.4)  #判别情况表
round(prop.table(table1.4, 1), 4)  #正确和错误判别率


#数据3
data3=read_excel("E:/数据3.xlsx")

#1、进行基于两组协差阵相等的贝叶斯判别
ld3.1=lda(y~x1+x2,data3) 
Z3.1=predict(ld3.1)  #根据线性判别函数预测所属类别
round(Z3.1$posterior, 4)  #后验概率结果
newg3.1=Z3.1$class  #预测的所属类别结果
cbind(y=data3$y, round(Z3.1$posterior, 4), newg3.1)  #按列合并的结果
table3.1=table(y=data3$y, newg3.1)  #判别情况表
round(prop.table(table3.1, 1), 4)  #正确和错误判别率
ld3.2=lda(y~x1+x2,CV=TRUE,data3) #选项“CV=TRUE”表示采用交叉验证法
newg3.2=ld3.2$class  #预测的所属类别结果
cbind(y=data3$y, round(ld3.2$posterior, 4), newg3.2)  #按列合并的结果
table3.2=table(y=data3$y, newg3.2)  #判别情况表
round(prop.table(table3.2, 1), 4)  #正确和错误判别率
#2、进行基于两组协差阵不等的贝叶斯判别
data3_3 <- read_excel("E:/实验5测试数据.xlsx",   sheet = "数据3")
qd3.3=qda(y~x1+x2,data3_3) 
Z3.3=predict(qd3.3)  #根据线性判别函数预测所属类别
round(Z3.3$posterior, 4)  #后验概率结果
newg3.3=Z3.3$class  #预测的所属类别结果
cbind(y=data3_3$y, round(Z3.3$posterior, 4), newg3.3)  #按列合并的结果
table3.3=table(y=data3_3$y, newg3.3)  #判别情况表
round(prop.table(table3.3, 1), 4)  #正确和错误判别率

qd3.4=qda(y~x1+x2,CV=TRUE,data3) #选项“CV=TRUE”表示采用交叉验证法
newg3.4=qd3.4$class  #预测的所属类别结果
cbind(y=data3$y, round(qd3.4$posterior, 4), newg3.4)  #按列合并的结果
table3.4=table(y=data3$y, newg3.4)  #判别情况表
round(prop.table(table3.4, 1), 4)  #正确和错误判别率