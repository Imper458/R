### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米
###############KEGG分析#################################
rm(list=ls())   #清空环境变量
options(stringsAsFactors = F)
# BiocManager::install("clusterProfiler")
# install.packages('R.utils')
options(clusterProfiler.download.method = "winnet")
#1. 添加ENTREZID列
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
DEG = data.table::fread('diffgene.txt')
#DEG <- DEG[,-1]
colnames(DEG)[1] <- 'gene'
genelist <- bitr(DEG$gene, fromType="SYMBOL",
                 toType="ENTREZID", OrgDb='org.Hs.eg.db')
DEG <- inner_join(DEG,genelist,by=c("gene"="SYMBOL"))
gene_diff = DEG$ENTREZID

library(DO.db)
#2. KEGG分析
kk <- enrichKEGG(gene         =  gene_diff,
                 organism     = 'hsa',
                 keyType = "kegg",
                 pvalueCutoff = 1,
                 qvalueCutoff =1)
write.table(kk,file="KEGG.txt",sep="\t",quote=F,row.names = F)
#3. 可视化
##3.1 柱状图
pdf("KEGG.pdf",width = 9,height = 10)
barplot(kk, showCategory = 20,color = "pvalue")
dev.off()
##3.2 气泡图
dotplot(kk, showCategory = 20)
### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米