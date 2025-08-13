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
model <- glm(type~Number,family=binomial(link='logit'),data=dt)
x <- as.data.frame(exp(cbind(OR=coef(model),confint(model))))
y <- as.data.frame(summary(model)$coefficients)
z <- cbind(x,y)
z$condition <- cond
write.table(data.frame(ID=rownames(z),z),output,row.names=FALSE,quote =FALSE,sep='\t')
