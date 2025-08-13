Args <- commandArgs(T)
if (length(Args) != 3){
                print("density.r <InFile> <sample> <Title>")
                print("Example : density.r list pdf density ")
                q()
}

input <- Args[1]
output <- Args[2]
cond <- Args[3]

dt <- read.table(input,stringsAsFactors = FALSE,  check.names = FALSE,quote = "",sep="\t",header=TRUE)
p1 <- subset(dt,dt$type==1)
s1 <- subset(dt,dt$type==0)

d <- with(dt, Number[type == "1"] - Number[type == "0"])
if (sum(d==0)<31){
normalcheck <- shapiro.test(d)
if (normalcheck$p.value>=0.05) {
model1 <- t.test(x=p1$Number,y=s1$Number,paired=TRUE,alternative="greater")
model2 <- t.test(x=p1$Number,y=s1$Number,paired=TRUE,alternative="two.sided")
model <-"ttest"
} else{
model1 <- wilcox.test(x=p1$Number,y=s1$Number,paired=TRUE,alternative="greater")
model2 <- wilcox.test(x=p1$Number,y=s1$Number,paired=TRUE,alternative="two.sided")
model <- "wilcoxtest"
}

RR=mean(p1$Number)/mean(s1$Number)
p=sum(p1$Number)/(sum(p1$Number)+sum(s1$Number))
SE=sqrt(p*(1-p)/(sum(p1$Number)+sum(s1$Number)))
p_low=p-(1.96*SE)
p_high=p+(1.96*SE)
CI_low=p_low/(1-p_low)
CI_high=p_high/(1-p_high)

cat("p_value\tmean_diff\tp_value_twoside\tCPN\tRR\tCI_low\tCI_high\tModel\n", file=output)
cat(model1$p.value,"\t",model1$estimate,"\t",model2$p.value,"\t",trimws(cond),"\t",RR,"\t",CI_low,"\t",CI_high,"\t",model,"\n", file=output,append=TRUE,sep="")
}
