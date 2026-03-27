library(data.table)
library(DESeq2)
library(tidyverse)
exp_nc <- fread('Count_matrix.csv')
exp_nc <- exp_nc[!duplicated(exp_nc$id),]
exp_nc <- exp_nc %>% column_to_rownames(var ='id')

colData <- fread('group.txt')
exp_nc <- exp_nc[,colData$id]
#DESeq2包进行差异分析
#定义表达矩阵的信息
identical(colnames(exp_nc),colData$id)
colnames(colData)[2] <- 'Type'
table(colData$Type)
#生成样本信息的factor
colData$Type <- factor(colData$Type,levels = c('normal','tumor'))
#生成DESeq2差异分析输入文件
exp_nc <- round(exp_nc,0)
dds <- DESeqDataSetFromMatrix(countData = exp_nc, colData = colData, design = ~Type)
#过滤低表达的gene
dds <- dds[rowSums(counts(dds)) > 1,]
### vst标准化处理
vsd <- vst(dds, blind = FALSE)
### 内置函数plotPCA进行主成分分析画图
plotPCA(vsd, "Type")
#进行差异分析
dds <- DESeq(dds)
#获取DESeq2差异分析结果
res <- results(dds)
### contrast参数设置
### 依次是，1.分组信息(metadata中的列) 2.处理组，3.对照组
contrast=c("Type", "tumor", "normal")
### results函数获取差异分析的结果
dd1 <- results(dds, contrast=contrast, alpha = 0.05)
#########################################################
### 导出差异分析的结果
res <- dd1 %>%
  as.data.frame() 

diff_res=subset(res,abs(log2FoldChange)>4 & res$padj<0.05)
write.table(diff_res, file='diffgene.txt',sep = "\t",row.names = T,col.names = NA,quote = F)
