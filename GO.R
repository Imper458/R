### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米
###############GO分析#################################
rm(list=ls())   #清空环境变量
options(stringsAsFactors = F)
library(tidyverse)
library(data.table)
DEG <- fread('diffgene.txt')
colnames(DEG)[1] <- 'gene'
#1. 添加ENTREZID列
library(clusterProfiler)
library(org.Hs.eg.db)
genelist <- bitr(DEG$gene, fromType="SYMBOL",
                 toType="ENTREZID", OrgDb='org.Hs.eg.db')
DEG <- inner_join(DEG,genelist,by=c("gene"="SYMBOL"))
#2. GO分析
#2.1 GO分析 
ego <- enrichGO(gene = DEG$ENTREZID,
                OrgDb = org.Hs.eg.db, 
                ont = "all",
                pAdjustMethod = "BH",
                minGSSize = 1,
                pvalueCutoff =0.05, 
                qvalueCutoff =0.05,
                readable = TRUE)
write.table(ego,file="GO.txt",sep="\t",quote=F,row.names = F)
##2.2 细胞组分
ego_CC <- enrichGO(gene = DEG$ENTREZID,
                   OrgDb= org.Hs.eg.db,
                   ont = "CC",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable = TRUE)
write.table(ego_CC,file="GO_CC.txt",sep="\t",quote=F,row.names = F)
##2.3 生物过程
ego_BP <- enrichGO(gene = DEG$ENTREZID,
                   OrgDb= org.Hs.eg.db,
                   ont = "BP",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable = TRUE)
write.table(ego_BP,file="GO_BP.txt",sep="\t",quote=F,row.names = F)
##2.4 分子功能
ego_MF <- enrichGO(gene = DEG$ENTREZID,
                   OrgDb= org.Hs.eg.db,
                   ont = "MF",
                   pAdjustMethod = "BH",
                   minGSSize = 1,
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.05,
                   readable = TRUE)
write.table(ego_MF,file="GO_MF.txt",sep="\t",quote=F,row.names = F)
#3. 可视化
##3.1 柱状图
pdf("GEO.pdf",width = 9,height = 10)
barplot(ego, showCategory = 20,color = "pvalue")
dev.off()
##3.2 气泡图
dotplot(ego, showCategory = 20)
##3.3 分类展示
barplot(ego, drop = TRUE, showCategory =10,split="ONTOLOGY") + 
  facet_grid(ONTOLOGY~., scale='free')
dotplot(ego,showCategory = 10,split="ONTOLOGY") + 
  facet_grid(ONTOLOGY~., scale='free')
## upset图
library(enrichplot)
upsetplot(ego)
### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米