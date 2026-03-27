library(tidyverse)
library(survival)
library(rms)
library(survminer)
TPM_Gene_Symbol_matrix <- read_csv("TPM Gene Symbol_matrix.csv")
col_names <- colnames(TPM_Gene_Symbol_matrix)

# 提取第 3 个 "-" 后面的部分（如 01A），并取前两位数字
extract_part3_num <- function(name) {
  parts <- unlist(strsplit(name, "-"))
  if (length(parts) >= 4) {
    part3 <- parts[4]         # 例如 "01A"
    num <- as.numeric(substr(part3, 1, 2))  # 提取前两位
    return(num)
  } else {
    return(NA)
  }
}

# 提取每个列名的目标数字
numbers <- sapply(col_names, extract_part3_num)

# # 排序索引（先大于10，再小于等于10）
# order_index <- order(numbers <= 10, decreasing = FALSE)
# 
# # 重新排序列
# sorted_data <- TPM_Gene_Symbol_matrix[, order_index]
# 找出小于 10 的列的索引
select_index <- which(numbers < 10)

# 筛选对应列
filtered_data <- TPM_Gene_Symbol_matrix[, select_index]

filtered_data$Gene <- TPM_Gene_Symbol_matrix[,1]
# 把 Gene 列移到最前面
filtered_data <- cbind(filtered_data$Gene,filtered_data)

# 可选：保存结果
library(writexl)
write_xlsx(filtered_data, "filtered_lt10.xlsx")
library(readxl)
filtered_data <-  read_excel("filtered_lt10.xlsx")
DEG <- read_csv("diffgene_noFC.csv")
gene_list <- DEG[[2]]  # 取第二列基因名
# 3. 从 filtered_data 中筛选对应行（行名为基因名）
match_idx <- which(filtered_data$gene %in% gene_list)
matched_data <- filtered_data[match_idx, ]
matched_data <- matched_data[, -1]
write_xlsx(matched_data, "filtered_diffgene_subset.xlsx")

matched_data <-  read_excel("filtered_diffgene_subset.xlsx",sheet = 1)
survival_data <-  read_excel("LIHC_surv.xlsx")
datExpr <- t(matched_data)
rownames(survival_data) <- survival_data$id
survival_data <- survival_data[,-1]
dim(datExpr)
survival_data_use = survival_data[rownames(datExpr),]
survival_data_use <- na.omit(survival_data_use)
# identical(rownames(datExpr),survival_data_use[,1])

sample_names <- as.character(survival_data_use[[1]])
colnames(datExpr) <- datExpr[1,]
# 在 datExpr 中选择这些列
matched_expr <- datExpr[sample_names,, drop = FALSE]
datExpr <-cbind(survival_data_use,matched_expr) 
# 替换列名
colnames(datExpr)[colnames(datExpr) == "OS"] <- "status"
colnames(datExpr)[colnames(datExpr) == "OS.time"] <- "time"

save(datExpr,file = "datExpr.Rdata")
write.csv(datExpr, "datExpr.csv", row.names = FALSE)



load("datExpr.Rdata")
summary(datExpr$time)
table(datExpr$status)
datExpr$status <- ifelse(datExpr$status == "Dead",1,0)
#数据打包
dd <- datadist(datExpr)
options(datadist = "dd")
summary(datExpr)

multi_cox_genes <- colnames(datExpr)[4:ncol(datExpr)]
safe_genes <- paste0("`", multi_cox_genes, "`")
formula <- as.formula(paste("Surv(time,status) ~",paste(safe_genes,collapse = " + ")))
formula <- reformulate(safe_genes, response = "Surv(time, status)")


datExpr$AKT1 <- as.numeric(datExpr$AKT1)
datExpr$AASDH <- as.numeric(datExpr$AASDH)
datExpr$ACSL3 <- as.numeric(datExpr$ACSL3)#不是差异基因
datExpr$ABCC1 <- as.numeric(datExpr$ABCC1)
datExpr$ACSL6 <- as.numeric(datExpr$ACSL6)
datExpr$AGT <- as.numeric(datExpr$AGT)


surv_object <- with(datExpr,Surv(time,status))
model_1 <-coxph(surv_object ~ AKT1,data = datExpr)
summary(model_1)

surv_object <- with(datExpr,Surv(time,status))
model_2 <-coxph(surv_object ~ AASDH,data = datExpr)
summary(model_2)

surv_object <- with(datExpr,Surv(time,status))
model_3 <-coxph(surv_object ~ ACSL3,data = datExpr)
summary(model_3)

surv_object <- with(datExpr,Surv(time,status))
model_4 <-coxph(surv_object ~ ABCC1,data = datExpr)
summary(model_4)


surv_object <- with(datExpr,Surv(time,status))
model_all <-coxph(surv_object ~ AKT1+AASDH+ABCC1+ACSL6+AGT,data = datExpr)
summary(model_all)



# 指定目标列名
selected_genes <- c("AKT1", "AASDH", "ABCC1","ACSL6","AGT")

# 合并 time、status（假设是第2列、第3列）和目标基因列
new_data <- cbind(datExpr[, 2],datExpr[, 3],datExpr[selected_genes])

colnames(new_data)[colnames(new_data) == "datExpr[, 2]"] <- "status"
colnames(new_data)[colnames(new_data) == "datExpr[, 3]"] <- "time"
new_data <- cbind(rownames(new_data), new_data)

write_xlsx(new_data, " AKT_AASDH_ABCC1.xlsx")


ggsurvplot(survfit(Surv(time,status) ~ ABCC1,data=datExpr))





result <- data.frame("Gene"=character(),
                     "Hazard Ratio" = numeric(),
                     "95%CI" = character(),
                     "P value" = numeric())
for (i in 4:length(colnames(datExpr))) {
  gene_name <- colnames(datExpr)[i]
  fml <- as.formula(paste("surv_object ~ `", gene_name, "`", sep = ""))
  model <- coxph(fml,data = datExpr)
  data_use <- summary(model)
  HR <- round(data_use$coefficients[,2],2)
  CI <- paste0(round(data_use$conf.int[,3:4],2),collapse = '-')
  P_value <- round(data_use$coefficients[,5],3)
  result[i,] <- data.frame("Gene"=i,
                       "Hazard Ratio" = HR,
                       "95%CI" = CI,
                       "P value" = P_value)
}