
#加载包
library(limma)
library(reshape2)
library(ggpubr)
library(ggExtra)

#设置路径
setwd("/Users/a123123/Downloads/GSE57218")

#读入表达矩阵
rt1=read.table("TCGA_LUSC_TPM.txt", header=T, sep="\t", check.names=F,row.names = 1)
#正常和肿瘤数目
group=sapply(strsplit(colnames(rt1),"\\-"), "[", 4)
group=sapply(strsplit(group,""), "[", 1)
#将2变为1
group=gsub("2", "1", group)
#提取肿瘤样本
rt1 = rt1[,group == 0]

#获取"A1BG"基因表达量
gene = "SPP1"
data=t(rt1[gene,,drop=F])
data=as.data.frame(data)

#读入得分
immune=read.table("CIBERSORT-Results.txt", header=T, sep="\t", check.names=F, row.names=1)
#正常和肿瘤数目
group=sapply(strsplit(rownames(immune),"\\-"), "[", 4)
group=sapply(strsplit(group,""), "[", 1)
#将2变为1
group=gsub("2", "1", group)
#提取肿瘤样本
immune = immune[group == 0,]

#数据合并
sameSample=intersect(row.names(immune), row.names(data))
rt=cbind(immune[sameSample,,drop=F], data[sameSample,,drop=F])

#相关性散点图
outTab=data.frame()
for(i in colnames(rt)[1:(ncol(rt)-1)]){
  x=as.numeric(rt[,gene])
  y=as.numeric(rt[,i])
  if(sd(y)==0){y[1]=0.00001}
  #pearson 线性相关
  #spearman 非线性相关
  cor=cor.test(x, y, method="spearman")
  outVector=cbind(Gene=gene, Cell=i, cor=cor$estimate, pvalue=cor$p.value)
  outTab=rbind(outTab,outVector)
  #阈值
  if(cor$p.value<0.05){
    outFile=paste0("cor.", i, ".pdf")
    df1=as.data.frame(cbind(x,y))
    p1=ggplot(df1, aes(x, y)) + 
      xlab(paste0(gene, " expression")) + ylab(i)+
      geom_point() + geom_smooth(method="lm",formula = y ~ x) + theme_bw()+
      stat_cor(method = 'spearman', aes(x =x, y =y))
    p2=ggMarginal(p1, type="density", xparams=list(fill = "orange"), yparams=list(fill = "blue"))
    #相关性图形
    pdf(file=outFile, width=5.2, height=5)
    print(p2)
    dev.off()
  }
}

#结果
write.table(outTab,file="cor.result.txt",sep="\t",row.names=F,quote=F)
outTab=cor_results
#画图
outTab$cor = as.numeric(outTab$cor)
outTab$pvalue = as.numeric(outTab$pvalue)
p.col = c('gold','pink','orange','LimeGreen','darkgreen')
fcolor = function(x,p.col){
  color = ifelse(x>0.8,p.col[1],ifelse(x>0.6,p.col[2],ifelse(x>0.4,p.col[3],
                                                             ifelse(x>0.2,p.col[4], p.col[5])
  )))
  return(color)
}
p.cex = seq(2.5, 5.5, length=5)
fcex = function(x){
  x=abs(x)
  cex = ifelse(x<0.1,p.cex[1],ifelse(x<0.2,p.cex[2],ifelse(x<0.3,p.cex[3],
                                                           ifelse(x<0.4,p.cex[4],p.cex[5]))))
  return(cex)
}
#定义圆圈颜色
points.color = fcolor(x=outTab$pvalue,p.col=p.col)
outTab$points.color = points.color
points.cex = fcex(x=outTab$cor)
outTab$points.cex = points.cex
outTab=outTab[order(outTab$cor),]
xlim = ceiling(max(abs(outTab$cor))*10)/10
pdf(file="Lollipop.pdf", width=9, height=7)
layout(mat=matrix(c(1,1,1,1,1,0,2,0,3,0),nc=2),width=c(8,2.2),heights=c(1,2,1,2,1))
par(bg="white",las=1,mar=c(5,18,2,4),cex.axis=1.5,cex.lab=2)
plot(1,type="n",xlim=c(-xlim,xlim),ylim=c(0.5,nrow(outTab)+0.5),xlab="Correlation Coefficient",ylab="",yaxt="n",yaxs="i",axes=F)
rect(par('usr')[1],par('usr')[3],par('usr')[2],par('usr')[4],col="#F5F5F5",border="#F5F5F5")
grid(ny=nrow(outTab),col="white",lty=1,lwd=2)
segments(x0=outTab$cor,y0=1:nrow(outTab),x1=0,y1=1:nrow(outTab),lwd=4)
points(x=outTab$cor,y = 1:nrow(outTab),col = outTab$points.color,pch=16,cex=outTab$points.cex)
text(par('usr')[1],1:nrow(outTab),outTab$Cell,adj=1,xpd=T,cex=1.5)
pvalue.text=ifelse(outTab$pvalue<0.001,'<0.001',sprintf("%.03f",outTab$pvalue))
redcutoff_cor=0
redcutoff_pvalue=0.05
text(par('usr')[2],1:nrow(outTab),pvalue.text,adj=0,xpd=T,col=ifelse(abs(outTab$cor)>redcutoff_cor & outTab$pvalue<redcutoff_pvalue,"red","black"),cex=1.5)
axis(1,tick=F)
par(mar=c(0,4,3,4))
plot(1,type="n",axes=F,xlab="",ylab="")
legend("left",legend=c(0.1,0.2,0.3,0.4,0.5),col="black",pt.cex=p.cex,pch=16,bty="n",cex=2,title="abs(cor)")
par(mar=c(0,6,4,6),cex.axis=1.5,cex.main=2)
barplot(rep(1,5),horiz=T,space=0,border=NA,col=p.col,xaxt="n",yaxt="n",xlab="",ylab="",main="pvalue")
axis(4,at=0:5,c(1,0.8,0.6,0.4,0.2,0),tick=F)
dev.off()
