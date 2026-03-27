### SCI学习组出品
### vx公众号：SCI学习组
### B站视频关注：Dr小虾米
rm(list = ls())
library(tidyverse)
library(data.table)
library(org.Hs.eg.db)
library(clusterProfiler)
library(biomaRt)
library(enrichplot)
###输入文件###
genelist_input <- fread(file="./diffgene.txt") %>% as.data.frame()
genelist_input <- genelist_input %>% dplyr::select(1,3)
colnames(genelist_input) = c("Gene","logFC")
genename <- as.character(genelist_input$Gene) #提取第一列基因名

gene_map <- select(org.Hs.eg.db, keys=genename, keytype="SYMBOL", columns=c("ENTREZID"))
colnames(gene_map)[1]<-"Gene"
# write.csv(as.data.frame(gene_map),"gene_transfer.csv",row.names =F)#导出结果至默认路径下

aaa<-inner_join(gene_map,genelist_input,by = "Gene")
aaa<-aaa[,-1]
aaa<-na.omit(aaa)
aaa$logFC<-sort(aaa$logFC,decreasing = T)

geneList = aaa[,2]
names(geneList) = as.character(aaa[,1])
geneList

# HALLMARK_gmt <- read.gmt("h.all.v7.5.1.entrez.gmt")
# dim(HALLMARK_gmt)
# res  <- GSEA(geneList,TERM2GENE = HALLMARK_gmt,nPerm = 1000, minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)
# hm = as.data.frame(res)
#GSEA分析——GO
Go_gseresult <- gseGO(geneList, 'org.Hs.eg.db', keyType = "ENTREZID", ont="all", nPerm = 1000, minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)
#GSEA分析——KEGG
KEGG_gseresult <- gseKEGG(geneList, nPerm = 1000, minGSSize = 10, maxGSSize = 1000, pvalueCutoff=1)

GO = as.data.frame(Go_gseresult)
KEGG = as.data.frame(KEGG_gseresult)

write.csv(GO,"TCGA_GO.csv")
write.csv(KEGG,"TCGA_KEGG.csv")

gseaplot2(KEGG_gseresult,1) ### 展示你要展示的通路
gseaplot2(KEGG_gseresult,1:2) ### 展示你要展示的通路

gseaplot2(Go_gseresult,1:50) ### 展示你要展示的通路
