### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米
library(tidyverse)
library(data.table)
### 1.读入数据
rt <- fread('exp.txt') %>% aggregate(.~id,.,mean) %>% column_to_rownames('id') ### 要用“id”来命名第1列
### 2.创建分组
group <- fread('group.txt')
rt <- rt[,group$id]
group <- group$group
group
### levels里面，把对照组放在前面
group <- factor(group,levels = c("normal","disease"))
group
### 主成分分析PCA：提前预测结果
### 行是样本列是基因
exprSet = as.matrix(rt)
res.pca <- prcomp(t(exprSet))
library(factoextra)
fviz_pca_ind(res.pca,col.ind = group,geom = "point",palette = "Dark2")
### 构建比较矩阵
design <- model.matrix(~group)
### 比较矩阵命名
colnames(design) <- levels(group)
design
library(limma)
### 2.线性模型拟合
fit <- lmFit(exprSet,design)
### 3.贝叶斯检验
fit2 <- eBayes(fit)
### 4.输出差异分析结果,其中coef的数目不能操过design的列数
### 此处的2代表的是design中第二列和第一列的比较
allDiff=topTable(fit2,adjust='fdr',coef=2,number=Inf)
### 这个数据很重要需要保存一下
save(allDiff,file = "allDiff.Rdata")
write.csv(allDiff,'alldiff.csv')
###################################################################################
### 定义差异基因：差异倍数2倍，矫正后的p值小于0.05
library(dplyr)
diffgene <- subset(allDiff,abs(logFC) >= 0 & adj.P.Val < 0.05)  #abs(logFC) >= 0这个数字可以自己改，自己设定
write.csv(diffgene,'diffgene.csv')
### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米