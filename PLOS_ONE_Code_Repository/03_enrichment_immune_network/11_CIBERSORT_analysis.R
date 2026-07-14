
#安装
#install.packages('e1071')
#install.pacakges('parallel')
#install.packages('preprocessCore')
#install.packages('devtools')
#install.packages("corrplot")
install.packages("vioplot")
devtools::install_github('shenorrlab/bseqsc')
devtools::install_github("Moonerss/CIBERSORT")

#加载
library(devtools)
library(e1071)
library(preprocessCore)
library(parallel)
library(bseqsc)
library(ggplot2)
library(CIBERSORT)
library(corrplot)
library(vioplot)

#目录
setwd("F:/3SP/23CIBERSORT")     

#导入R包内置数据
data(LM22) 

#读入
data=read.table("TCGA_LUSC_TPM.txt", header=T, sep="\t", check.names=F,row.names = 1)

#转化为matrix
dimnames=list(rownames(expr), colnames(expr))
expr=matrix(as.numeric(as.matrix(expr)), nrow=nrow(expr), dimnames=dimnames)

#进行cibersort分析
results <- cibersort(sig_matrix = LM22, mixture_file = expr)

#保存
results=as.matrix(results[,1:(ncol(results)-3)])
results=rbind(id=colnames(results),results)
write.table(results, file="CIBERSORT-Results.txt", sep="\t", quote=F, col.names=F)

#读取
immune=read.table("CIBERSORT-Results.txt",sep="\t",header=T,row.names=1,check.names=F)
immune=as.matrix(immune)
data=expr
data=t(immune)

#柱状图1
col=rainbow(nrow(data),s=0.7,v=0.7)
pdf("CIBERSORT1.pdf",height=10,width=22)
par(las=1,mar=c(8,5,4,16),mgp=c(3,0.1,0),cex.axis=1.5)
a1 = barplot(data,col=col,yaxt="n",ylab="Relative Percent",xaxt="n",cex.lab=1.8)
a2 = axis(2,tick=F,labels=F)
axis(2,a2,paste0(a2*100,"%"))
axis(1,a1,labels=F)
par(srt=60,xpd=T);text(a1,-0.02,colnames(data),adj=1,cex=0.6);par(srt=0)
ytick2 = cumsum(data[,ncol(data)])
ytick1 = c(0,ytick2[-length(ytick2)])
legend(par('usr')[2]*0.98,par('usr')[4],legend=rownames(data),col=col,pch=15,bty="n",cex=1.3)
dev.off()

#柱状图2
cellnum <- read.table("CIBERSORT-Results.txt",sep="\t",header=T,row.names=1,check.names=F)
cell.prop<- apply(cellnum, 1, function(x){x/sum(x)})
my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', 
               '#476D87','#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', 
               '#585658','#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', 
               '#F7F398','#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', 
               '#B53E2B', '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', 
               '#3A6963','#968175')
data4plot <- data.frame()
for (i in 1:ncol(cell.prop)) {
  data4plot <- rbind(
    data4plot,
    cbind(cell.prop[,i],rownames(cell.prop),
          rep(colnames(cell.prop)[i],nrow(cell.prop)
          )
    )
  )
}
colnames(data4plot)<-c('proportion','celltype','sample')
data4plot$proportion <- as.numeric(data4plot$proportion)
pdf(file="CIBERSORT2.pdf",height=10,width=22)
ggplot(data4plot,aes(sample,proportion,fill=celltype))+
  geom_bar(stat="identity",position="fill")+
  scale_fill_manual(values=my36colors)+#自定义fill的颜色
  ggtitle("cell portation")+
  theme_bw()+
  theme(axis.ticks.length=unit(0.5,'cm'),axis.title.x=element_text(size=1))+
  theme(axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5))+
  guides(fill=guide_legend(title=NULL))
dev.off()

#相关性图
pdf("cor.pdf",height=13,width=13)
par(oma=c(0.5,1,1,1.2))
immune=immune[,colMeans(immune)>0]
M=cor(immune)
corrplot(M,
         order="hclust",
         method = "color",
         addCoef.col = "black",
         diag = TRUE,
         tl.col="black",
         col=colorRampPalette(c("blue", "white", "red"))(50))
dev.off()

#读取免疫细胞浸润文件
rt=read.table("CIBERSORT-Results.txt", header=T, sep="\t", check.names=F, row.names=1)

#正常和肿瘤数目
group=sapply(strsplit(rownames(rt),"\\-"), "[", 4)
group=sapply(strsplit(group,""), "[", 1)
#将2变为1
group=gsub("2", "1", group)
#获取正常及肿瘤组样本数目
conNum=length(group[group==1])
treatNum=length(group[group==0])
Type=c(rep(1,conNum), rep(2,treatNum))
#根据正常和肿瘤排序
rt1 = rt[group == 1,]
rt2 = rt[group == 0,]
rt = rbind(rt1,rt2)

#绘制小提琴图
outTab=data.frame()
pdf(file="vioplot.pdf", width=13, height=8)
par(las=1,mar=c(10,6,3,3))
x=c(1:ncol(rt))
y=c(1:ncol(rt))
plot(x, y,
     xlim=c(0,63), ylim=c(min(rt), max(rt)+0.05),
     main="", xlab="", ylab="Fraction",
     pch=21,
     col="white",
     xaxt="n")

#免疫细行循环
for(i in 1:ncol(rt)){
  if(sd(rt[1:conNum,i])==0){
    rt[1,i]=0.00001
  }
  if(sd(rt[(conNum+1):(conNum+treatNum),i])==0){
    rt[(conNum+1),i]=0.00001
  }
  #提取数据
  rt1=rt[1:conNum,i]
  rt2=rt[(conNum+1):(conNum+treatNum),i]
  #绘制小提琴图
  vioplot(rt1,at=3*(i-1),lty=1,add = T,col = 'blue')
  vioplot(rt2,at=3*(i-1)+1,lty=1,add = T,col = 'red')
  #统计检验
  wilcoxTest=wilcox.test(rt1,rt2)
  p=wilcoxTest$p.value
  if(p<0.05){
    cellPvalue=cbind(Cell=colnames(rt)[i],pvalue=p)
    outTab=rbind(outTab,cellPvalue)
  }
  mx=max(c(rt1,rt2))
  lines(c(x=3*(i-1)+0.2,x=3*(i-1)+0.8),c(mx,mx))
  #加上pvalue
  text(x=3*(i-1)+0.5, y=mx+0.02, labels=ifelse(p<0.001, paste0("p<0.001"), paste0("p=",sprintf("%.03f",p))), cex = 0.8)
}
legend("topright", 
       c("Normal", "Tumor"),
       lwd=3,bty="n",cex=1,
       col=c("blue","red"))
text(seq(1,64,3),-0.04,xpd = NA,labels=colnames(rt),cex = 1,srt = 45,pos=2)
dev.off()

#输出免疫细胞和p值
write.table(outTab,file="Diff.xls",sep="\t",row.names=F,quote=F)
