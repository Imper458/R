library(readxl)
data <- read_excel("E:/D/附件一（训练集）.xlsx")
data

#正弦波
data2 <- data.frame(data[1,c(5:1028)])
data2
data2_diff <- diff(t(data2),lag=1)
plot(data2_diff)

#三角波
data3 <- data.frame(data[1648,c(5:1028)])
data3
data3_diff <- diff(t(data3),lag=1)
plot(data3_diff)

#梯形波
data4 <- data.frame(data[3080,c(5:1028)])
data4
data4_diff <- diff(t(data4),lag=1)
plot(data4_diff)