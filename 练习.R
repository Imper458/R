# 撤回：ctrl+z
# 注释:ctrl+shift+c
# ‌新建脚本文件‌：Ctrl + Shift + N
# ‌打开文件‌：Ctrl + O
# ‌保存文件‌：Ctrl + S
# ‌清除控制台内容‌：Ctrl + L
# ‌关闭当前脚本文件‌：Ctrl + W。
# ‌批量注释所选代码‌：Ctrl + Shift + C
# ‌运行选中的多行代码‌：Ctrl + Enter
# ‌运行该文件所有程序行‌：Ctrl + Shift + Enter
# ‌撤回操作‌：Ctrl + Z
# ‌快速输入变量赋值符号‌：Alt + -
# ‌设置工作目录‌：Ctrl + Shift + H
# ‌多行快速注释‌：Ctrl + Shift + C
# ‌查看历史命令记录‌：Ctrl + R 或 Ctrl + 向上
# ‌重新启动R环境‌：Ctrl + Shift + F10

help("mean")
c <- c(1:3)
mean(c(1:5))
help.serach(mean)
example(plot)
paste("z",1,2)
ls()#显示所有环境变量名
ls.str()#显示变量名的数据结构
rm(list=ls()) #rm函数可以删除环境变量，全称是remove
ls(all.names = true)#输出此时的环境变量看看是否全部删除
mean(c(1,2,3,NA),na.rm=TRUE)#na.rm=TRUE就是去除NA
is.infinite(-2*Inf)
x <- c(1,2,3,4)
typeof(x)
h <- seq(from=1,by=2,length.out=9)
n <- c("A","B","C","D")#赋值
n
names(n) <- c("apple","banana","cat","dog")#对变量命名
n
m <- c(apple=1,banana=2,cat=3,4)#m中已经赋值了而且有名字，前面的是名字，后面的是值
m
names(m)

x <- 1:26
names(x) <- LETTERS
x[1]
x[4:8]
x[c(10:10.1)]
x[c(1.1,1.2)]
x[-c(20:26.1)]
z <- x>20
z
x["F","G"]

m <-"10"
n <- 3
m+n
m <- as.numeric(m)
x <- matrix(1:12,nrow=3)
y <- array(1:24,dim=c(4,3,2))
y
o <- y[c(-1,-3),2,1]
o
x <- matrix(1:12,3,4)
x
x1 <- x[1,,drop=FALSE]
x1
is.matrix(x1)

x <- c(1,2,3,4,4,4,5,8,9,9)
fct <- factor(x)
fct
levels(fct)
gl(n=5,k=2)


choices <- c("非常同意","同意","不确定","不同意","非常不同意")
results <- sample(choices,100,replace = TRUE)
fct4 <- factor(results)
levels(fct4)              #R语言默认因子水平
fct5 <- ordered(results,levels=choices)#生产有序因子
levels(fct5)
fct6 <- fct5[!(fct5%in%"不确定")]            #去掉”不确定“这个水平
fct6
length(fct6)
levels(fct6)
fct7 <- droplevels(fct6)         #删掉没有使用的因子水平，也就是”不确定“
levels(fct7)              #输出删掉后的水平

#列表
list2 <- list("商品名"="电视机",'进口国'='日本')
list2
list3 <- list(
  '分量1'=seq(10,30,by=3),
  '分量2'=month.name,
  '分量3'=matrix(LETTERS[-c(25,26)],4,6),
  '分量4'=list2
)
length(l3)           #计算分量数量
list3
#用[]
list3[1]
list3["分量2"]
list3[c(FALSE,FALSE,TRUE,TRUE)]
is.list(list3[4])
#用[[]]
list3[[1]]
list3[[c(FALSE,FALSE,FALSE,TRUE)]]
is.list(list3[['分量4']])
is.matrix(list3[['分量3']])
is.matrix(list3$分量3)#用$符号提取名字
list3$分量1 <- 1:5
list3$'分量5' <- letters[1:15]
list3[c('分量2','分量3')] <- NULL
list3

#数据框
df1 <- data.frame(
  name=c('张三','李四','王五'),
  gender=c("男",'男','女'),
  age=c(19,18,18),
  major=c("经济学","路桥工程",'心理学')
)
df1
df1$name
m <- list(x=1:5,y=6:10)
m <- as.data.frame(m)
n <- matrix(1:12,3,4)
n<- as.data.frame(n)
dimnames(m) <- list(
  c("row1","row2","row3","row4","row5"),
  c("col1","col2")
)             #对列表命名
m
row.names(n) <- c("a","b","c","d")                  #对矩阵的行命名
colnames(n) <- c("g","h","j","k")            #对矩阵的列命名
n
df1[,"major",drop=FALSE]         #如果没用drop输出的就是向量，drop=FALSE把结果仍然输出为数据框
df1[c(1:2),]
df1$gender

#原子向量和递归向量
x <- rep("R",10)
y <- matrix(1:12,3,4)
z <- list(x=1,y='R')
u <- as.data.frame(y)
typeof(x)
typeof(y)
typeof(z)
typeof(u)
length(x)
length(y)
length(z)
length(u)

x <- c(1:5)
attributes(x)
names(x) <- letters[1:5]
x
attributes(x)
attr(x,'name')

x <- gl(3,2)
x
attributes(x)
names(x) <- letters[1:6]
attributes(x)
x <- 1:27
dim(x) <- c(3,3,3)
x
attributes(x)
x <- list(a=6:9,b=c('o','p','q'),c=c(TRUE,FALSE))
attributes(x)
y <- list(d=matrix(month.name,3,4))
z <- c(x,y)
z

x
unlist(x)

#数学运算
x <- 3
y <- 2
x^y
x^y+x^2/y
exp(x)
log(x)#log函数默认以e为底，可以通过log(,base=n)修改底数
x <- 1:5
y <-6:10
x+y
x+1
x^y
x==y
x <- rnorm(100)#生产100个标准正态分布随机数
plot(x)
mean(x)
sd(x)
sum(x)
min(x)
max(x)
range(x)
quantile(x,probs=c(0.1,0.5,0.75))

choose(6,3)               #C63
factorial(3)                  #3！
x <- c('东','南','西','北','上' ,'下')
y <- c('上','下','左')
intersect(x,y)
setdiff(x,y)
unique(x)
x %in% y     #x中哪些元素在y中
y%in%x              #y中哪些元素在x中

x <- matrix(c(1,0.5,0.33,0.5,0.33,0.25,0.33,0.25,0.2),3,3
)
y <- matrix(1:12,3,4)
x
y
t(x)
x%*%y
solve(x)     #求x的逆矩阵
det(x)          #求x的行列式的值
eigen(x)        #求x的特征值和特征向量

hj <- c('1','2')
as.double(hj)              #把hj的数据类型强制转换
gj <- factor(c('北京','天津','上海'))
gj
levels(gj) <- c('北京','天津','上海')          #通过levels函数改变因子顺序
gj
#测试题P66页
mtcars.new <- mtcars[c('mpg','disp','am')]    #选出mtcars数据中的，mpg，disp，am这三行
mtcars.new
mtcars.new.1 <- mtcars.new[mtcars.new$am== 1,]       #筛选出am为1的行
mean(mtcars.new.1$mpg)              #计算这些行中的mpg的均值
sd(mtcars.new.1$mpg)                   #计算这些行中的mpg标准差
sum(mtcars.new.1$disp)                          #计算这些行中disp的总和

#while循环 
x <- sample(c(1:5),1)                 #给x一个初始值
while(x!=1){
  x <- sample(c(1:5),1)              #如果x不是1，就循环对x重新赋值并输出；如果x重新赋值到1，则输出后就会跳出循环
  message('x=',x,',hello')
}

#for循环
i <- c(1:5)
for (x in c(6:10)) {                              #x表示迭代器,i表示向量参数
  message('x=',x,',hello')
  
}
#向量参数为字符串
name <- c('小明','小张','小李')
for (i in name) {
  message('我是',i)
  
}
#向量参数为列表
x <- list(
  c(4:9),
  c('小王','小德','小李'),
  c(TRUE,FALSE,FALSE)
)
for (i in x) {
  message('这是',i)
  
  
}
#if语句
x <- 5
if(x>1){
  message('x>1')
}else{                    #else与左边的大括号要在同一行
  message('x<1')
}
#嵌套
if(x>2){
  message('x>2')
}else if(x>1){                    #else与左边的大括号要在同一行
  message('x>1')
}else if(x>3){
  message(x>3)
}else{
  message('x<1')
}
#switch
x <- 'a'
switch (x,gama='gama分布',beta='beta分布',f='f分布','其他'
)

#函数
hello <- function(name=NULL,...){
  out <- paste('hello',name,'!')
  return(out)
}
hello(name='f',extra='wo')
hello()
#返回值{
#返回值1.无返回值
hello <- function(name=NULL,...){
  out <- paste('hello',name,'!')                   #由于hello函数最后一行为赋值语句 <- ，因此无返回值
}
hello(name='R')
#返回值2.有返回值（不赋值）
hello <- function(name=NULL,...){
  paste('hello',name,'!')                   #由于hello函数最后一行为赋值语句 <- ，因此无返回值
}
hello(name='R')
#返回值3.用return返回,不再赘述}

#函数调用
do.call(hello,list(name='HH'))

#R语言常用函数
list.files()
file.size(list.files())
system("tree")
x <- 8
y <- 2
x^-y
1/64
x^(-y)
exp(1)
x <- c(1,0,1)
y <- c(4:6)
x+y
x*y
x&y
x <- c(1:10)
sum(x)
rank(x)
order(x,decreasing = TRUE)        #从大到小
x <- rnorm(n=20,mean = 0,sd=1)     #x服从均值为0，标准差为1的正态分布
x
dnorm(x,mean=0,sd=1)
pnorm(x)
x <- runif(n=20,min=0,max=1)      #x服从U（0，1）
x
dunif(x,min=0,max=10)             #求在这个点处的密度函数的值
punif(x)                         #求在这个点处的左侧分布函数的面积

#定义一个累加函数，可以实现累加向量里的数
CumSum <- function(x){
  out <- NULL
  for(i in 1:length(x)){
    out <- c(out,sum(c(x[1:i])))
    print(out)
  }
  return(out)
}
CumSum(x=c(1,3,4,6))

#爬虫
#install.packages('rvest')
library('rvest')
url <- 'https://cran.r-project.org/web/packages/available_packages_by_name.html'
x <- read_html(x=url)
html_name(x)
html_children(x)
html_attrs(x)

write.csv(x=iris,file="iris.csv",row.names = FALSE,fileEncoding = "GBK")


x <- data.frame(a=1:10,b=11:20)
x

#在数据名称很长时，容易导致数据与列名错位，为了避免这种情况一般采用View函数
# install.packages('reshape2')
library(reshape2)
View(tips)
head(tips,n=10)

#筛选
#方法一：用[]
tips[tips$total_bill>20&
       tips$tip>5&
       tips$sex=='Male'&
       tips$smoker=='No'&
       tips$day=='Sun',
     c('total_bill','tip','sex','smoker','day')]
#方法二：用subset()函数
subset(tips,
       subset=total_bill>20&
       tip>5&
       sex=='Male'&
       smoker=='No'&
       day=='Sun',
      select =  c('total_bill','tip','sex','smoker','day')
       )

#第一种方法的简便形式用with：
with(tips,
     tips[total_bill>20&
            tip>5&
            sex=='Male'&
            smoker=='No'&
            day=='Sun',
          c('total_bill','tip','sex','smoker','day')
     ])
