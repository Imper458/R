# 公众号：SCI学习组
################################################################
# 先加载R包
library(tidyverse)
library(data.table)
################################################################
#获取TPM数据
setwd("E:\\D\\LIHC RNAseq")
#install.packages("rjson")
library("rjson")
json <- jsonlite::fromJSON("metadata.cart.2025-03-17.json")
View(json)
#id <- json$associated_entities[[1]][,1]
sample_id <- sapply(json$associated_entities,function(x){x[,1]})
file_sample <- data.frame(sample_id,file_name=json$file_name)  

#count_file <- list.files('gdc_download_20250317_031314.960843',pattern = '*.tsv',recursive = TRUE)
count_file <- list.files('gdc_download_20250317_031314.960843',pattern = '*gene_counts.tsv', recursive = TRUE)
count_file_name <- strsplit(count_file,split='/')
count_file_name <- sapply(count_file_name,function(x){x[2]})

matrix = data.frame(matrix(nrow=60660,ncol=0))
for (i in 1:length(count_file_name)){
  path = paste0('gdc_download_20250317_031314.960843//',count_file[i])
  data<- read.delim(path,fill = TRUE,header = FALSE,row.names = 1)
  colnames(data)<-data[2,]
  data <-data[-c(1:6),]
  data <- data[6] #取出unstranded列（得到COUNT矩阵），TPM选6，若想提取fpkm-unstranded则改为data[7]，fpkm-up-unstranded改为data[8]
  colnames(data) <- file_sample$sample_id[which(file_sample$file_name==count_file_name[i])]
  matrix <- cbind(matrix,data)
}

write.csv(matrix,'E:/R/R-4.4.1/TPM_matrix.csv',row.names = TRUE)

#------------------------------增加部分：设置Gene Symbol为列名的矩阵（前面得到的是Ensembl ID）------------------------------------------
matrix <- read.csv("E:/R/R-4.4.1/TPM_matrix.csv", row.names = 1, check.names = FALSE)
path = paste0('gdc_download_20250317_031314.960843//',count_file[1])
data<- as.matrix(read.delim(path,fill = TRUE,header = FALSE,row.names = 1))
gene_name <-data[-c(1:6),1]
matrix0 <- cbind(gene_name,matrix)
#将gene_name列去除重复的基因，保留每个基因最大表达量结果
matrix0 <- aggregate( . ~ gene_name,data=matrix0, max)    
#将gene_name列设为行名
rownames(matrix0) <- matrix0[,1]
matrix0 <- matrix0[,-1]
write.csv(matrix0,'TPM Gene Symbol_matrix.csv',row.names = TRUE)



setwd("E:/R/R-4.4.1")
# 读取文件，两个文件，一个表达矩阵文件TPM，一个生存信息clinical
# 先读取表达矩阵文件
rt <- fread('TPM Gene Symbol_matrix.csv')
# # 读取基因集 （如果不需要取子集，直接跳过10-15行代码）
# gene_set <- fread('gene.txt')
# # 提取具体基因，转化为向量
# gene_sub <- gene_set$id
# # 将表达矩阵和具体的基因取子集
# rt <- rt[rt$gene %in% gene_sub,]
# # 再读取clinical文件
library(readxl)
surv <- readxl::read_excel("LIHC_surv.xlsx")
################################################################
# 注意看表达矩阵文件的格式
view(rt)
# 先处理表达矩阵文件
# 对现在的第一列gene去除重复值
rt <- rt[!duplicated(rt$gene),]
# 把去除重复值的第一列gene变成行名rownames
rt <- rt %>% column_to_rownames('gene')
# 对表达矩阵数据进行转置
rt <- rt %>% t() %>% as.data.frame()
# 使用substr提取字符子集，改变TCGA原有的id
rt$id <- substr(rownames(rt),1,12)
# 对rt的id列进行去重
rt <- rt[!duplicated(rt$id),]
# 至此，表达矩阵数据处理完成
################################################################
# 再处理clinical文件，对照着示例数据看看你的数据是不是一样的？
view(surv)
# 3列数据，第一列是id，第二列是生存时间，第三列是生存状态
# 重新修改列名colnames
colnames(surv) <- c('id','OS.time','OS')
# 对surv的id列去重
surv <- surv[!duplicated(surv$id),]
# 至此，生存数据处理完成
################################################################
# 开始合并
merge <- inner_join(surv,rt,by = 'id')
write.csv(merge,'merge.csv',row.names = TRUE)
# 合并完成！
# 但是注意！！！！这个文件生成excel打不开，示例数据包含59430列，excel无法打开。主要参考以上代码，其他文件也是这么处理。