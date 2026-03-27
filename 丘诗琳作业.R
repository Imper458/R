library(readr)
library(kableExtra)
dt12<- read_csv("coursework文件/Fama_French_12_Industry_Financial_Ratio.csv")
dt12 <- dt12[dt12$FF12_code == 9, ]
# 1. 把 public_date 转换为日期类型
dt12$public_date <- as.Date(dt12$public_date, format = "%d/%m/%Y")

# 2. 提取年份
dt12$year <- format(dt12$public_date, "%Y")

# 3. 按年份计算 npm_Median 的平均值
npm_result <- aggregate(npm_Median ~ year, data = dt12, FUN = mean, na.rm = TRUE)

# 查看结果
print(npm_result)
plot(npm_result$year, npm_result$npm_Median,
     type = "o",          # o 表示点+线
     xlab = "年份",
     ylab = "净利润率平均值",
     main = "各年份净利润率平均值变化趋势",
     col = "blue",        # 线条颜色
     pch = 16             # 点的形状
)
text(npm_result$year, npm_result$npm_Median,
     labels = sprintf("%.1f%%", npm_result$npm_Median * 100),  # 转成百分比，保留1位小数
     pos = 3,
     cex = 0.8,
     col = "black")

#########毛利率
gpm_result <- aggregate(gpm_Median ~ year, data = dt12, FUN = mean, na.rm = TRUE)



# 查看结果
print(gpm_result)
plot(gpm_result$year, gpm_result$gpm_Median,
     type = "o",          # o 表示点+线
     xlab = "年份",
     ylab = "毛利率平均值",
     main = "各年份毛利率平均值变化趋势",
     col = "blue",        # 线条颜色
     pch = 16             # 点的形状
)
text(gpm_result$year, gpm_result$gpm_Median,
     labels = sprintf("%.1f%%", npm_result$npm_Median * 100),  # 转成百分比，保留1位小数
     pos = 3,    # 文本显示在点的上方
     cex = 0.8,  # 字体大小
     col = "black")





#########速动比率
dt_company<- read_csv("coursework文件/Company_Data.csv")
dt_company <- dt_company[dt_company$gvkey == 64768, ]
dt_company$sudong_rate <- (dt_company$act - dt_company$invt)/dt_company$lct
# 转换日期为 Date 类型
dt_company$datadate <- as.Date(dt_company$datadate, format = "%d/%m/%Y")

# 提取年份
dt_company$year <- format(dt_company$datadate, "%Y")


# 计算同比变化（今年比上一年）
dt_company$yoy <- c(NA, diff(dt_company$sudong_rate) / head(dt_company$sudong_rate, -1) * 100)

# 绘图设置
par(mar = c(5, 4, 4, 4) + 0.1)  # 调整边距以便右轴显示

# 绘制速动比率柱状图
bar_x <- barplot(dt_company$sudong_rate,
                 names.arg = dt_company$year,
                 col = "skyblue",
                 ylim = c(0, max(dt_company$sudong_rate, na.rm = TRUE) * 1.5),
                 space = 0.3,  # 柱子间距加大
                 xlab = "year",
                 ylab = "quick_ratio",
                 main = "quick_ratio")

# 在柱子上方标出速动比率（保留两位小数）
text(x = bar_x,
     y = dt_company$sudong_rate,
     labels = round(dt_company$sudong_rate, 2),
     pos = 3,     # 显示在上方
     cex = 0.8,
     col = "skyblue")

# 添加同比折线图
par(new = TRUE)
plot(bar_x, dt_company$yoy,
     type = "o",
     col = "dark red",
     axes = FALSE,
     xlab = "",
     ylab = "",
     lwd = 2,
     pch = 16)

# 添加右侧 y 轴
axis(side = 4, col.axis = "red")
mtext("Year on year change rate (%)", side = 4, line = 3, col = "red")

# 在折线点上方标出同比变化值（百分号形式）
text(x = bar_x,
     y = dt_company$yoy,
     labels = ifelse(is.na(dt_company$yoy), "", paste0(round(dt_company$yoy, 2), "%")),
     pos = 3,
     cex = 0.8,
     col = "red")

# 添加图例
legend("topright",
       inset = c(0.2, 0),
       legend = c("quick_ratio", "year on year change rate"),
       fill = c("skyblue", NA),
       border = c("skyblue", NA),
       lty = c(NA, 1),
       col = c("black", "red"),
       pch = c(NA, 16),
       bty = "n")












########净利润率
dt_company$profit = dt_company$ni / dt_company$revt 
# 转换日期为 Date 类型
dt_company$datadate <- as.Date(dt_company$datadate, format = "%d/%m/%Y")

# 提取年份
dt_company$year <- as.numeric(format(dt_company$datadate, "%Y"))

# 绘制利润率折线图
plot(dt_company$year, dt_company$profit,
     type = "o",            # o 表示线和点
     pch = 16,             
     col = "blue",         
     lwd = 2,              
     xlab = "year",
     ylab = "profit margin",
     main = "Trend of profit margin changes",
     ylim = range(dt_company$profit, na.rm = TRUE) * c(1.2, 1.2))

# 在每个点上方标出利润率（保留两位小数+百分号）
text(dt_company$year, dt_company$profit,
     labels = paste0(round(dt_company$profit * 100, 2), "%"),
     pos = 3,               # 上方显示
     cex = 0.8,
     col = "black")
##############################两张图合并
library(readr)

# ===================== 1. 行业净利润率 =====================
dt12 <- read_csv("coursework文件/Fama_French_12_Industry_Financial_Ratio.csv")
dt12 <- dt12[dt12$FF12_code == 9, ]

dt12$public_date <- as.Date(dt12$public_date, format = "%d/%m/%Y")
dt12$year <- as.numeric(format(dt12$public_date, "%Y"))

npm_result <- aggregate(npm_Median ~ year, data = dt12, FUN = mean, na.rm = TRUE)

# ===================== 2. 公司净利润率 =====================
dt_company <- read_csv("coursework文件/Company_Data.csv")
dt_company <- dt_company[dt_company$gvkey == 64768, ]
dt_company$profit <- dt_company$ni / dt_company$revt

dt_company$datadate <- as.Date(dt_company$datadate, format = "%d/%m/%Y")
dt_company$year <- as.numeric(format(dt_company$datadate, "%Y"))

# ===================== 3. 绘制对比折线图 =====================
plot(npm_result$year, npm_result$npm_Median,
     type = "o", pch = 16, col = "blue", lwd = 2,
     xlab = "year", ylab = "profit margin",
     ylim = range(c(npm_result$npm_Median, dt_company$profit), na.rm = TRUE) * 1.2,
     main = "Comparison of net profit margin between company and industry")

# 添加行业净利润率的数值标签
text(npm_result$year, npm_result$npm_Median,
     labels = sprintf("%.2f%%", npm_result$npm_Median * 100),
     pos = 3, offset = 1.5, cex = 0.8, col = "blue")

# 叠加公司利润率折线（红色空心圆点）
lines(dt_company$year, dt_company$profit, type = "o", pch = 15, col = "red", lwd = 2)

# 添加公司利润率的数值标签
text(dt_company$year, dt_company$profit,
     labels = sprintf("%.2f%%", dt_company$profit * 100),
     pos = 1, offset = 1.5, cex = 0.8, col = "red")

# 添加图例
legend("bottomright",
       legend = c("Industry", "Amazon"),
       col = c("blue", "red"),
       pch = c(16, 15),
       lty = 1,
       lwd = 2,
       bty = "n",      # 去掉边框
       inset = 0.01)   # 稍微向内收一点，避免被挡



###################库存和库存周转率

# 计算库存周转率
dt_company_rate$inventory_turnover[is.na(dt_company_rate$inventory_turnover)] <- 0
inventory_turnover <- dt_company_rate$inventory_turnover

# 计算缩放系数，使两类柱子高度接近
inventory_scale <- max(dt_company$invt, na.rm = TRUE) /
  max(inventory_turnover, na.rm = TRUE)

# 组合库存与库存周转率数据（库存、周转率）
inventory_plot_mat <- rbind(inventory = dt_company$invt,
                            inventory_turnover_ratio = -inventory_turnover * inventory_scale)

# 计算上下界
inventory_ylim <- max(abs(inventory_plot_mat), na.rm = TRUE) * 1.1

# 绘制双向柱状图（自定义坐标轴）
bar_x_inventory <- barplot(inventory_plot_mat,
                           beside = TRUE,
                           col = c("cornflowerblue", "tomato"),
                           ylim = c(-inventory_ylim, inventory_ylim),
                           xlab = "",
                           ylab = "",
                           main = "inventory and inventory_turnover_ratio",
                           axes = FALSE)

# 自定义横轴和纵轴
axis(1, at = colMeans(bar_x_inventory), labels = dt_company$fyear, las = 2)
axis(2,
     at = pretty(c(0, max(dt_company$invt, na.rm = TRUE))),
     las = 1,
     col.axis = "cornflowerblue")
turnover_ticks <- pretty(c(0, max(inventory_turnover, na.rm = TRUE)))
axis(2,
     at = -turnover_ticks * inventory_scale,
     labels = -turnover_ticks,
     las = 1,
     col.axis = "tomato")
mtext("year", side = 1, line = 4)
mtext("inventory / inventory_turnover_ratio", side = 2, line = 3)
abline(h = 0, col = "grey70", lty = "dashed")

# 添加数值标注（使用绝对值显示）
labels_matrix <- rbind(round(dt_company$invt, 2),
                       round(inventory_turnover, 2))
color_matrix <- rbind(rep("cornflowerblue", ncol(inventory_plot_mat)),
                      rep("tomato", ncol(inventory_plot_mat)))
text(x = bar_x_inventory,
     y = inventory_plot_mat,
     labels = labels_matrix,
     pos = ifelse(inventory_plot_mat >= 0, 3, 1),
     cex = 0.7,
     col = color_matrix)

# 添加图例
legend("topleft",
       legend = c("inventory", sprintf("inventory_turnover_ratio", inventory_scale)),
       fill = c("cornflowerblue", "tomato"),
       bty = "n")



#########ni
ni_values <- dt_company$ni
ni_years <- dt_company$year
ni_yoy <- c(NA, diff(ni_values) / abs(head(ni_values, -1)) * 100)

lower_limit <- ifelse(any(ni_values < 0, na.rm = TRUE),
                      min(ni_values, na.rm = TRUE) * 3,
                      0)

op <- par(mar = c(10, 4, 4, 4) + 0.1, mgp = c(3, 1.6, 0))
bar_x_ni <- barplot(ni_values,
                    names.arg = ni_years,
                    col = "lightsteelblue",
                    xlab = "年份",
                    ylab = "净收入",
                    main = "净收入与同比增长率",
                    ylim = c(lower_limit,
                             max(ni_values, na.rm = TRUE) * 1.2))

text(x = bar_x_ni,
     y = ni_values,
     labels = round(ni_values, 2),
     pos = ifelse(ni_values >= 0, 3, 1),
     offset = 0.5,
     cex = 0.7,
     col = "steelblue4")

par(new = TRUE)
plot(bar_x_ni,
     ni_yoy,
     type = "o",
     pch = 16,
     col = "firebrick",
     axes = FALSE,
     xlab = "",
     ylab = "",
     lwd = 2)
axis(side = 4, col.axis = "firebrick")
mtext("同比增长率 (%)", side = 4, line = 3, col = "firebrick")

text(x = bar_x_ni,
     y = ni_yoy,
     labels = ifelse(is.na(ni_yoy), "", paste0(round(ni_yoy, 2), "%")),
     pos = ifelse(is.na(ni_yoy) | ni_yoy >= 0, 3, 1),
     offset = 0.2,
     cex = 0.7,
     col = "firebrick")

legend("topleft",
       legend = c("净收入", "同比增长率"),
       fill = c("lightsteelblue", NA),
       border = c("lightsteelblue", NA),
       lty = c(NA, 1),
       col = c("steelblue4", "firebrick"),
       pch = c(NA, 16),
       bty = "n")

par(op)

#########成本和费用表格
library("kableExtra")
cost_items <- c("dp", "txt", "xint", "xopr", "xrd", "xsga","cogs")
cost_labels <- c("dp折旧和摊销",
                 "txt所得税-总计",
                 "xint利息及相关费用合计",
                 "xopr营业费用-总计",
                 "xrd研发费用",
                 "xsga销售、总务和管理费用"
                 ,"cogs销货成本")
target_years <- c(2021, 2022, 2023)

cost_subset <- dt_company[dt_company$year %in% target_years, c("year", cost_items)]

cost_values <- sapply(target_years, function(y) {
  vals <- cost_subset[cost_subset$year == y, cost_items, drop = FALSE]
  as.numeric(vals[1, cost_items])
})

cost_table <- data.frame("成本和费用" = cost_labels,
                         round(cost_values, 2),
                         check.names = FALSE,
                         row.names = NULL)
colnames(cost_table)[-1] <- target_years

cost_table_kbl <- kableExtra::kbl(cost_table,
                                  booktabs = TRUE,
                                  linesep = "",
                                  caption = "成本和费用表")
cost_table_kbl <- kableExtra::kable_styling(cost_table_kbl,
                                            full_width = FALSE,
                                            position = "center")
print(cost_table_kbl)










# 
# ############11.29
# Import the dataset
library(dplyr)
dt_company <- read_csv("coursework文件/Company_Data.csv")
# use AVERAGES for balance-sheet denominators
dt_company <- dt_company[dt_company$gvkey == 64768, ]
dt_company <- dt_company %>%
  group_by(gvkey) %>%
  mutate(
    AT_avg = (at + lag(at))/2, # average total assets
    EQ_avg = (seq + lag(seq))/2, # average common equity
    Invt_avg =  (invt + lag(invt))/2,
    ) %>%
ungroup()
head(dt_company, n = 3)

dt_company_rate <- dt_company %>%
  mutate(# PROFITABILITY
    gross_margin = (sale- cogs)/sale,
    net_margin = ni/sale,
    roa = ni/AT_avg,
    roe = ni/EQ_avg,
    sga_sale = xsga/sale,
    # EFFICIENCY
    asset_turnover = sale/AT_avg,
    # LIQUIDITY
    current_ratio = act/lct,
    quick_ratio = (act- invt)/lct,
    # LEVERAGE & COVERAGE
    net_debt_assets = (dltt + dlc- che)/at,
    debt_to_equity = (dltt + dlc)/seq,
    inventory_turnover = sale/Invt_avg,
  )
# Display the first few rows of the data to ensure accuracy
head(dt_company_rate)


library('tidyr')
dt12<- read_csv("coursework文件/Fama_French_12_Industry_Financial_Ratio.csv")
dt12 <- dt12[dt12$FF12_code == 9, ]
dt12_analysis <- dt12 %>%
  mutate(Date_report = public_date) %>%
  separate(Date_report, into = c("day", "month", "fyear"), sep = "/") %>%
  mutate(fyear = as.numeric(fyear), month = as.numeric(month)) %>%
  arrange(fyear, FF12_code) %>%
  filter(month == max(month)) %>%
  select(fyear, FF12_code, npm_Median, gpm_Median,
         roa_Median, roe_Median, debt_at_Median,curr_ratio_Median,de_ratio_Median,quick_ratio_Median,inv_turn_Median) %>%
  ungroup() %>%
  filter(FF12_code == 9)


dt_company_rate <- dt_company_rate %>%
  inner_join(dt12_analysis, by = "fyear")
glimpse(dt_company_rate)


# dt_company_rate%>%
#   group_by(conm)%>%
#   slice_max(fyear,n=5,with_ties=FALSE)%>%
#   summarise(
#     `GM%(avg)`=mean(gross_margin,na.rm=TRUE)*100,
#     `PM%(avg)`=mean(net_margin,na.rm=TRUE)*100,
#     `SG&A/Sales(avg)`=mean(sga_sale,na.rm=TRUE)*100
#   )%>%
#   kable(booktabs=TRUE,digits=3, align="lcccc")%>%
#   kable_styling(full_width=FALSE,latex_options=c("striped"))
# ###########################################################




library(ggplot2)
library(dplyr)
###current ratio
# Convert datadate to Date type (DD/MM/YYYY)
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))

# Plot roa and roa_Median over time
ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = roa, color = "Amazon's ROA"), linewidth = 1) +
  geom_text(
    aes(y = roa, label = round(roa, 3), color = "Amazon's ROA"),
    vjust = -0.5, size = 3
  ) +
  geom_line(aes(y = roa_Median, color = "Industry's ROA"), linewidth = 1) +
  geom_text(
    aes(y = roa_Median, label = round(roa_Median, 3), color = "Industry's ROA"),
    vjust = 1.5, size = 3
  ) +
  labs(
    title = "Amazon's ROA vs  Industry's ROA",
    x = "Date",
    y = "ROA"
  ) +
  scale_color_manual(values = c("Amazon's ROA" = "blue", "Industry's ROA" = "red"),
                     name = "Legend") +
  theme_minimal(base_size = 14)





###gross margin

# Convert datadate to Date type (DD/MM/YYYY)
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = gross_margin, color = "Amazon's GPM"), linewidth = 1) +
  geom_text(
    aes(y = gross_margin, label = round(gross_margin, 3), color = "Amazon's GPM"),
    vjust = -0.5, size = 3
  ) +
  geom_line(aes(y = gpm_Median, color = "Industry's GPM"), linewidth = 1) +
  geom_text(
    aes(y = gpm_Median, label = round(gpm_Median, 3), color = "Industry's GPM"),
    vjust = 1.5, size = 3
  ) +
  labs(
    title = "Amazon's GPM vs  Industry's GPM",
    x = "Date",
    y = "GPM"
  ) +
  scale_color_manual(values = c("Amazon's GPM" = "blue", "Industry's GPM" = "red"),
                     name = "Legend") +
  theme_minimal(base_size = 14)






###current ratio
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = current_ratio, color = "Amazon's Current Ratio"), linewidth = 1) +
  geom_text(
    aes(y = current_ratio, label = round(current_ratio, 3), color = "Amazon's Current Ratio"),
    vjust = -0.5, size = 3
  ) +
  geom_line(aes(y = curr_ratio_Median, color = "Industry's Currrnt Ratio"), linewidth = 1) +
  geom_text(
    aes(y = curr_ratio_Median, label = round(curr_ratio_Median, 3), color = "Industry's Currrnt Ratio"),
    vjust = 1.5, size = 3
  ) +
  labs(
    title = "Amazon's Current Ratio vs  Industry's Currrnt Ratio",
    x = "Date",
    y = "Currrnt Ratio"
  ) +
  scale_color_manual(values = c("Amazon's Current Ratio" = "blue", "Industry's Currrnt Ratio" = "red"),
                     name = "Legend") +
  theme_minimal(base_size = 14)




####debt_ratio_median
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = debt_to_equity, color = "Amazon's Debt To Equity"), linewidth = 1) +
  geom_text(
    aes(y = debt_to_equity, label = round(debt_to_equity, 3), color = "Amazon's Debt To Equity"),
    vjust = -0.5, size = 3
  ) +
  geom_line(aes(y = de_ratio_Median, color = "Industry's Debt To Equity"), linewidth = 1) +
  geom_text(
    aes(y = de_ratio_Median, label = round(de_ratio_Median, 3), color = "Industry's Debt To Equity"),
    vjust = 1.5, size = 3
  ) +
  labs(
    title = "Amazon's Debt To Equity vs  Industry's Debt To Equity",
    x = "Date",
    y = "Debt To Equity"
  ) +
  scale_color_manual(values = c("Amazon's Debt To Equity" = "blue", "Industry's Debt To Equity" = "red"),
                     name = "Legend") +
  theme_minimal(base_size = 14)







####ROE
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = roe, color = "Amazon's ROE"), linewidth = 1) +
  geom_text(
    aes(y = roe, label = round(roe, 3), color = "Amazon's ROE"),
    vjust = -0.5, size = 3
  ) +
  geom_line(aes(y = roe_Median.x, color = "Industry's ROE"), linewidth = 1) +
  geom_text(
    aes(y = roe_Median.x, label = round(roe_Median.x, 3), color = "Industry's ROE"),
    vjust = 1.5, size = 3
  ) +
  labs(
    title = "Amazon's ROE vs  Industry's ROE",
    x = "Date",
    y = "ROE"
  ) +
  scale_color_manual(values = c("Amazon's ROE" = "blue", "Industry's ROE" = "red"),
                     name = "Legend") +
  theme_minimal(base_size = 14)








####quick_ratio
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = quick_ratio_Median, color = "Industry's Quick Ratio"), linewidth = 1) +
  geom_text(
    aes(y = quick_ratio_Median, label = round(quick_ratio_Median, 3), color = "Industry's Quick Ratio"),
    vjust = -0.5, size = 3
  ) +
  labs(
    title = "Industry's Quick Ratio",
    x = "Date",
    y = "Quick Ratio"
  ) +
  scale_color_manual(values = c("Industry's Quick Ratio" = "blue"),
                     name = "Legend") +
  theme_minimal(base_size = 14)


####inv_turn_Median
dt_company_rate <- dt_company_rate %>%
  mutate(datadate = as.Date(datadate, format = "%d/%m/%Y"))


ggplot(dt_company_rate, aes(x = datadate)) +
  geom_line(aes(y = inv_turn_Median, color = "Industry's Inventory Turnover"), linewidth = 1) +
  geom_text(
    aes(y = inv_turn_Median, label = round(inv_turn_Median, 3), color = "Industry's Inventory Turnover"),
    vjust = -0.5, size = 3
  ) +
  labs(
    title = "Industry's Inventory Turnover",
    x = "Date",
    y = "Inventory Turnover"
  ) +
  scale_color_manual(values = c("Industry's Inventory Turnover" = "blue"),
                     name = "Legend") +
  theme_minimal(base_size = 14)



