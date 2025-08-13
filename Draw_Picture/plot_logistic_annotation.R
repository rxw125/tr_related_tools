#__author__ = 'Hui Quan'
#__mail__ = 'huiquan@genome.cn'
                                 
library(ggplot2)
library(ggpubr)
                                 
Args <- commandArgs(T)
input <- Args[1]
output <- Args[2]
title <- Args[3] 

dt <- read.table(file=input,sep='\t',header=T)
m <- data.frame(dt)
m$Type <- factor(m$Type)
#m$ID <- factor(m$ID,levels=c("‘2-6’","‘7-15’","‘16-30’","‘31-113’"),ordered=TRUE)
#levels(m$ID) <- list("2-6"="'2-6'","7-15"="'7-15'")

pdf(output, w=8,h=6)
ggplot(data=m,aes(x=ID,y=OR))+ 
#geom_bar(stat = "identity",width=0.6) + 
geom_point(aes(x=ID, y=OR), size =5)+
geom_text(data=m,aes(x=ID,y=X97_5+0.2,label=sprintf("%.3f",p_value)),size=3)+ #check_overlap = TRUE
geom_pointrange(mapping=aes(y=OR,ymin=X2_5,ymax=X97_5))+
geom_hline(yintercept = 1,linetype="dotted")+
ggtitle(title)+
#ylim(0,10)+
theme(panel.grid.minor=element_blank(),panel.grid.major=element_blank(),
        panel.background=element_blank(),panel.border = element_blank(), 
        axis.line = element_line(linewidth=1),
        axis.text.x=element_text(vjust=0.5,size = 12,face = "bold"),
        axis.text.y=element_text(size = 15,face = "bold"),
        axis.title.y=element_text(size = 15,face = "bold"),
        axis.title.x=element_text(size = 15,face = "bold"),
        axis.ticks=element_line(linewidth=1))

dev.off()
