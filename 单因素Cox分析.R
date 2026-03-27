### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米
#install.packages('survival')
###表达数据与生存数据合并
library(tidyverse)
library(data.table)
library(survival)  
rt <- fread('merge_num.csv')
rt <- rt %>% column_to_rownames(var= 'id')     
sigGenes=c("OS","OS.time")
outTab=data.frame()
for(gene in colnames(rt[,3:ncol(rt)])){
  print(gene)
  # 计算中位数并生成分组变量
  median_val <- median(rt[, gene])
  a <- rt[, gene] <= median_val
  # 检查是否有多个分组
  if (length(unique(a)) < 2) {
    warning(paste("Gene:", gene, "has only 1 group. Skipping.", sep = " "))
    next
  }
  diff=survdiff(Surv(OS, OS.time) ~a,data = rt)
  pValue=1-pchisq(diff$chisq,df=1)
  fit=survfit(Surv(OS, OS.time) ~a, data = rt)
  outTab=rbind(outTab,cbind(gene=gene,pval=pValue))
  
}
siggene <- outTab %>% filter(pval<0.05)
sigGenes <- siggene$gene
outTab <- outTab %>% filter(pval<0.05)
write.csv(outTab,file="uniCox_result.csv")
uniSigExp=rt[,sigGenes]
sur <- rt %>% select(OS, OS.time)
uniSigExp=cbind(sur,uniSigExp)
write.table(uniSigExp,file="uniSigExp.txt",sep="\t",row.names=T,quote=F)
### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米