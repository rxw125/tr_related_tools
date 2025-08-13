#__author__ = 'Hui Quan'
#__mail__ = 'huiquan@genome.cn'
                                 
library(ggplot2)
library(ggpubr)
library(ggsci)
                                 
Args <- commandArgs(T)
input <- Args[1]
output <- Args[2]

dt <- read.table(file=input,sep='\t',header=T)
m <- data.frame(dt)
m$Percent <- m$a_b /(m$a_b+m$na_b)

#m$CPN <- factor(m$CPN)
#m$type <- factor(m$type)
#levels(m$type) <- list(p1="1",s1="0")
#
#ebtop<-function(x){
#	return(mean(x)+sd(x)/sqrt(length(x)))
#}
#
#ebbottom<-function(x){
#	return(mean(x)-sd(x)/sqrt(length(x)))
#}


pdf(output, w=8,h=6)
ggplot(data=m,aes(x=Function,y=Percent,fill=Function))+
geom_col()+
geom_text(aes(label=paste0(sprintf("%0.2f",round(Percent*100,digits=2)),"%")),vjust=-0.5)+
labs(x="Gene Element",y="Percent")+
#stat_summary(geom="bar",fun="mean",position=position_dodge(0.9))+
#stat_summary(geom = "errorbar", fun.min = ebbottom, fun.max = ebtop,position = position_dodge(0.9), width=0.2)+
#theme_classic()+
#geom_point(aes(x = CPN, y = OR),size=5)+
#geom_errorbar(aes(x = CPN,ymin = X2_5, ymax = X97_5),width = 0.3,size = 1)+
#geom_bar(stat = "identity",width=0.6) + 
#geom_text(data=m,aes(x=CPN,y=X97_5+0.2,label=sprintf("%.3f",p_value)),size=3)+ #check_overlap = TRUE
#geom_pointrange(mapping=aes(y=OR,ymin=X2_5,ymax=X97_5))+
#ggtitle(direction)+
theme(panel.grid.minor=element_blank(),panel.grid.major=element_blank(),
        panel.background=element_blank(),panel.border = element_blank(), 
        axis.line = element_line(linewidth=1),
        axis.text.x=element_text(angle=30,vjust=0.5,size = 12,face = "bold"),
        axis.text.y=element_text(size = 15,face = "bold"),
        axis.title.y=element_text(size = 15,face = "bold"),
        axis.title.x=element_text(size = 15,face = "bold"),
        axis.ticks=element_line(size=1.5))+
scale_fill_rickandmorty()

dev.off()
