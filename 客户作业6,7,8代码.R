#作业6
x <- c('一号','二号','三号','四号')
length(x)
typeof(x)

y <- 1
z <- '字符'
h <- c(y,z)
typeof(h)
seq(from=2,by=3,length.out=10)
x <- c('I','LOVE','SIT')
rep(x,each=2)#方法一
print(c('I','I','LOVE','LOVE','SIT','SIT'))#方法二

rep(x,each=2,time=2)#方法一
print(c('I','I','LOVE','LOVE','SIT','SIT','I','I','LOVE','LOVE','SIT','SIT'))#方法二

x <- 2
y <- 12
sqrt(x)
x+y

x <- c(1,2,3,4,10)
names(x) <- c('NO1','NO2','NO3','NO4','NO5')
x[3]
x[-2]
x[c(1,3,5)]
y <- x>9
x[y]
print(x[y])
del_x <- x[-c(3,5)]
del_x
sort(x)


x <- c(40,30,99,98,97,96,95,81)
names(x) <- c('A','B','C','D','E','F','G','H')
y <- x<60
x[y]
z <- x>70
length(x[z])
u <- x>=80&x<=90
x[u]
t <- x>60
sort(x[t])

matrix(c(20,8,14,4,17,51,15,30,42),3,3)
M <- matrix(c(20,8,14,4,17,51,15,30,42),3)
M[2,3]
M[3,]
M[,3]
M[c(1,3),c(2,3)]
as.vector(M)
t(M)
V1 <- matrix(c(1:9),3)
k <- 5
M+V1
M+k

# 计算各列数值的总和与平均值
col_sums <- colSums(M)
col_means <- colMeans(M)
# 打印各列数值的总和与平均值
col_sums 
col_means 

A <- matrix(c(seq(from=1,to=17,by=2)),3)
B <- matrix(c(seq(from=20,to=4,by=-2)),3)
A*B
A%*%B
new <- c(3,8,17)
cbind(A,new)
A[,1] <- c(1,0,1)
B1 <- B[c(1,3),c(1,2)]
logical_vector <- B[2, ] > 10
which(logical_vector)
A+B
A-B
A%*%B
A/B

# 创建预算表矩阵，每行代表一家公司，每列代表一期建设经费
budget_table <- matrix(c(100, 200, 300, 150, 250, 350, 120, 220, 320), nrow = 3, byrow = TRUE)
print(budget_table)
# 计算每家公司每年的投入预算
annual_budget <- rowSums(budget_table)
print(annual_budget)
# 计算每家公司对该项目投入的总预算
total_budget <- sum(annual_budget)
print(total_budget)
# 比较各家公司投入总经费
max_budget <- max(annual_budget)
min_budget <- min(annual_budget)
print(max_budget)
print(min_budget)
# 计算各公司投入成本
project_cost <- total_budget * 0.8
cost_ratio <- annual_budget / total_budget * project_cost
# 打印各公司投入成本
print(cost_ratio)
# 更新预算表，添加丁公司的预算
budget_table <- rbind(budget_table, c(180, 280, 380))
# 打印更新后的预算表
print(budget_table)

C1 <- matrix(c(1:9),3)
C2 <- matrix(seq(from=10,to=18,by=1),3)
print(C1)
print(C2)
C1[2,3]
C1[,2]
C1[3,]

C1[2,3] <- 66
C1
C1[,3] <- c(1,1,1)
C1
C2[,3] <- c(2,2,2)
C2



#作业7
company <- list('员工编号','姓名','部门','每个月的基本工资','养老金','奖金','交通补贴')
length(company)           #求列表的长度
print(unlist(company))           #以一栏的方式显示上述员工所有信息
company[3]                     #检索到该员工的部门（两种方式）
company[c(FALSE,FALSE,TRUE,FALSE,FALSE,FALSE)]

l1 <- list(
  '[1]'=c('Google','Runoob','Taobao'),
  '[2]'=matrix(1:6,2,3),
  '[3][1]'='runoob',
  '[3][2]'=12.3
)
names(l1) <- c('Site','Numbers','Lists')
l1 <- append(l1,'SIT')

df1 <- data.frame(
  Sno=c(200215121,200215122,200215123,200215125),
  Sname=c('李勇','刘晨','王敏','张立'),
  Ssex=c('男','女','女','男')
)
column_names <- names(df1)
colnames(df1) <- c('Sno','Name','Ssex')
df1$Ssex          #通过列名
df1[,3]                       #通过列下标
df1[c(2,4),]

df2 <- data.frame(
  '姓名'=c('王丽','温暖','李豆豆'),
  '工号'=c(001,002,003),
  '月薪'=c(2000,1500,3000)
)
df2[c(2,3),c(1,3)]
df2$'部门' <-c('运营','技术','编辑') 
df2$月薪[2] <- 4500
df2$月薪 <- 5000

df3<- data.frame(
  '姓名'=c('新来一号','新来二号'),
  '工号'=c(004,005),
  '月薪'=c(6000,6000),
  '部门'=c('部门一号','部门二号')
)
rbind(df2,df3)



#作业8
# 安装并加载ggplot2库
install.packages("ggplot2")
library(ggplot2)

# 定义5个女生的身高数据
height <- c(160, 165, 168, 172, 175)

# 计算标准体重
weight <- (height - 105) * 0.92

# 创建数据框
data <- data.frame(height, weight)

# 绘制身高与体重的关系图
ggplot(data, aes(x = height, y = weight)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  labs(x = "身高(cm)", y = "体重(kg)", title = "女生身高与体重的关系") +
  theme_bw()

data <- data.frame(
  x = c(1, 2, 3, 4, 5,6),
  y = c(1, 3, 5, 7, 9,11)
)
p <- ggplot(data, aes(x = x, y = y)) +
  geom_point(color = "blue", size = 3) +
  geom_line(color = "red", size = 1) +
  labs(x = "X轴", y = "Y轴", title = "秒点作图示例") +
  theme_minimal()
p


# 创建数据
courses <- c("Math", "English", "Science", "History", "Art")
averages <- c(80, 75, 85, 90, 70)

data <- data.frame(courses, averages)

# 绘制柱状图
ggplot(data, aes(x = courses, y = averages, fill = courses)) +
  geom_bar(stat = "identity") +
  labs(x = "课程", y = "平均分", title = "班级课程平均分") +
  theme_minimal()

#画y=sinx
x <- c(seq(0,2*pi,by=0.1))
y=sin(x)
data <- data.frame(x = x, y = y)
ggplot(data, aes(x = x, y = y)) +
  geom_line() +
  labs(x = "x", y = "y", title = "y=sin(x)") +
  theme_minimal()


#********dev.off()可以关闭图的修改


# 设置基本图形参数
plot(1, type="n", xlim=c(1,10), ylim=c(1,10))
# 循环画出lty=0:6的线条
for (i in 0:6) {
  lines(x=c(1, 10), y=c(i+1, i+1), lty=i, lwd=2)
}



# 绘制一个框
plot(1, type="n", xlim=c(0,5), ylim=c(0,5))
# 在图形上绘制四种字体的文本
fonts <- c(1, 2, 3, 4)
text(0, 5, "Font 1：正常字体", font=fonts[1])
text(1, 4, "Font 2：粗体字体", font=fonts[1])
text(2, 3, "Font 3：斜体字体", font=fonts[3])
text(4, 1, "Font 4：粗斜体字体", font=fonts[4])




