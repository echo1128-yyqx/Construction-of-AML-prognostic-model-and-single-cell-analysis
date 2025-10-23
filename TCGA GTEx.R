###整理TCGA数据
setwd("TCGAdata")
library(tidyverse)
load("laml.gdc_2022.rda")
clinical <- as.data.frame(expquery2@colData) %>%   
  .[!duplicated(.$sample),]
clinical <-clinical[,c("gender","age_at_index","vital_status")]
class(clinical$gender)
class(clinical$age_at_index)
class(clinical$vital_status)

table(clinical$gender)
table(clinical$age_at_index)
table(clinical$vital_status)
colnames(clinical)[2]<-"age"
colnames(clinical)[3]<-"OS"
write.table(clinical,"clinical.txt")
cancer <- read.table("tpms03A_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
###整理GTEx数据
setwd("GTEx")
library(data.table)
library(dplyr)
library(tidyverse)
gtex.exp=fread("gtex_RSEM_Hugo_norm_count.gz",header = T, sep = '\t',data.table = F)
gtex.exp[1:5,1:5]
gtex.phe=fread("GTEX_phenotype.gz",header = T, sep = '\t',data.table = F)
View(gtex.phe)
gtex.pro=fread("probeMap_gencode.v23.annotation.gene.probemap",header = T, sep = '\t',data.table = F)
colnames(gtex.pro)
colnames(gtex.exp)
gtex.pro=gtex.pro[,c(1,2)]

colnames(gtex.phe)
rownames(gtex.phe)=gtex.phe$Sample
table(gtex.phe$`_primary_site`)
colnames(gtex.phe)=c("Sample","body_site_detail (SMTSD)","primary_site","gender","patient","cohort")
colnames(gtex.phe)
table(gtex.phe$primary_site)

gtex.phe.s=filter(gtex.phe,primary_site=="Bone Marrow")
x1=intersect(rownames(gtex.phe.s),colnames(gtex.exp))

colnames(gtex.exp)[1:10]
gtex.s=gtex.exp[,c("sample",x1)]

sum(duplicated(gtex.s$sample))
gtex.s1=distinct(gtex.s,sample,.keep_all = T)
gtex.s2 <- column_to_rownames(gtex.s1,"sample")
gtex.s2 =gtex.s2[,-1]

colnames(gtex.s2)=paste0("Normal",1:69)
write.table(gtex.s2,file = "normal_log2.txt",sep = "\t")

###合并数据去批次
cancer<- log(cancer+1)
cancer <- read.table("counts03A.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
normal <- read.table("normal_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
length(intersect(rownames(cancer),rownames(normal)))

all.data=merge(cancer,normal,by.x = 0,by.y = 0)
dim(all.data)
all.data <- column_to_rownames(all.data,"Row.names")

all.data1<- as.matrix(all.data)
#数据矫正归一化处理，拉平测序深度，去除批次效应
library(limma)
nromalized.data=normalizeBetweenArrays(all.data)
nromalized.data<-as.data.frame(nromalized.data)
write.table(nromalized.data,file = "alldata.txt",sep = "\t")

###差异分析
setwd("差异分析")
library(limma)
library(dplyr)
library(tidyverse)
a<- read.table("alldata.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
PCD<-distinct(PCD,SYMBOL,.keep_all = TRUE)
a <- a[rownames(a) %in% PCD$SYMBOL, ]

gene_avg <- apply(a, 1, mean)
filtered_data <- a[gene_avg >= 5, ]
a<-filtered_data

list <- c(rep("cancer", 137), rep("normal",69)) %>% factor(., levels = c("cancer", "normal"), ordered = F)
list <- model.matrix(~factor(list)+0)  
colnames(list) <- c("cancer", "normal")
df.fit <- lmFit(a, list) 
df.matrix <- makeContrasts(cancer - normal, levels = list)
fit <- contrasts.fit(df.fit, df.matrix)
fit <- eBayes(fit)
tempOutput <- topTable(fit,coef=1,n = Inf, adjust = "BH")
nrDEG = na.omit(tempOutput) 
diffsig <- nrDEG  
write.csv(diffsig, "all.limmaOut.csv")
## 我们使用|logFC| > 1，padj < 0.05（矫正后P值）
foldChange = 1
padj = 0.05
## 筛选出所有差异基因的结果
All_diffSig <- diffsig[(diffsig$adj.P.Val < padj & (diffsig$logFC>foldChange | diffsig$logFC < (-foldChange))),]
write.csv(All_diffSig, "all.diffsig1.csv")  ##输出差异基因数据集

library(ggplot2)
deg_data<-diffsig
deg_data$color <- ifelse(deg_data$logFC > 1 & deg_data$P.Value < 0.05, "#FFB6C1", 
                         ifelse(deg_data$logFC < -1 & deg_data$P.Value < 0.05, "#00B2EE", "grey"))
# 绘制火山图
ggplot(deg_data, aes(x = logFC, y = -log10(P.Value), color = color)) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c("#FFB6C1" = "#FFB6C1", "#00B2EE" = "#00B2EE", "grey" = "grey"),
                     labels = c("#FFB6C1" = "Up", "#00B2EE" = "Down", "grey" = "No")) +  # 修改标签
  geom_vline(antercept = c(-1, 1), lty = 2, color = "black") +
  geom_hline(yintercept = -log10(0.05), lty = 2, color = "black") +
  labs(x = "logFC", y = "-Log10 P.value", color = "Significance") +
  theme_minimal()

###GEOtest数据整理,下载原始数据，下载矩阵
setwd("GEO")
library(affy)
library(GEOquery)
sample_file <- "GSE106291_RAW/GSM2835244_GEO-13_htseq_counts.txt" 
data <- read.delim(sample_file, header = FALSE, sep = "\t", check.names = FALSE)
sample_name <- gsub(".txt", "", basename(sample_file))
files_folder <- "D:/单细胞/bulk/GEO/GSE106291_RAW" 
file_paths <- list.files(files_folder, pattern = "\\.txt$", full.names = TRUE)
# 初始化一个空的数据框用于合并数据
combined_data <- data.frame()
# 循环读取每个文件并合并
for (file_path in file_paths) {
  temp_data <- read.delim(file_path, header = FALSE, sep = "\t", check.names = FALSE)
  temp_sample_name <- gsub(".txt", "", basename(file_path))
  colnames(temp_data) <- c("Gene", temp_sample_name)
  if (nrow(combined_data) == 0) {
    combined_data <- temp_data
  } else {
    combined_data <- merge(combined_data, temp_data, by = "Gene", all = TRUE)
  }
}

rownames(combined_data) <- combined_data$Gene
combined_data <- combined_data[, -1]  
new_colnames <- substr(colnames(combined_data), 1, 10)
colnames(combined_data) <- new_colnames
colnames(combined_data)

###下载的是counts数据，要用tpm数据，所以转化为tpm
# 加载IOBR包
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

depens<-c('tibble', 'survival', 'survminer', 'limma', "DESeq2","devtools", 'limSolve', 'GSVA', 'e1071', 'preprocessCore',
          "devtools", "tidyHeatmap", "caret", "glmnet", "ppcor",  "timeROC", "pracma", "factoextra",
          "FactoMineR", "WGCNA", "patchwork", 'ggplot2', "biomaRt", 'ggpubr', 'ComplexHeatmap')
for(i in 1:length(depens)){
  depen<-depens[i]
  if (!requireNamespace(depen, quietly = TRUE))  BiocManager::install(depen,update = FALSE)
}


library(IOBR)
combined_data_tpm <- count2tpm(combined_data, idType = "symbol")

write.table(combined_data_tpm,"GEO_tpm.txt")
write.table(combined_data,"GEO_count.txt")

##整理生存信息
gset = getGEO(GEO='GSE71014', destdir=".",getGPL = F)
e2=gset[[1]]
phe=e2@phenoData@data
clinical<-phe[,c("characteristics_ch1.2","characteristics_ch1.3")]
write.table(clinical,"OS.txt")

###机器学习
setwd("机器学习")
library(Mime1)
library(limma)
library(tidyverse)
library(data.table)
library(survival)
library(survminer)
TCGA = read.table("tpms03A_log2.txt", header = T, sep = "\t", check.names = F,row.names = 1)
GSE106291 <- read.csv("D:/单细胞/bulk/机器学习/GEO_tpm.txt", row.names=1, sep="")
GSE71014 <- read.csv("D:/单细胞/bulk/机器学习/GSE71014.txt", row.names=1, sep="")
genelist = read.table("Genelist.txt", header = F, sep = "\t", check.names = F)

GSE71014=normalizeBetweenArrays(GSE71014)

TCGA.gene = rownames(TCGA)[rowMeans(TCGA)>6]
GSE71014.gene = rownames(GSE71014)[rowMeans(GSE71014)>6]

samegene <- Reduce(intersect, list(TCGA.gene,GSE71014.gene,genelist[,1]))
length(samegene)

TCGA=t(TCGA)
sameSample=intersect(row.names(TCGA), row.names(TCGA.time))
TCGA=TCGA[sameSample,]
TCGA.time=TCGA.time[sameSample,]
identical(rownames(TCGA),rownames(TCGA.time))
TCGA=cbind(rownames(TCGA),TCGA.time,TCGA)
colnames(TCGA)[1] = "ID"

GSE71014 = t(GSE71014)
#GSE106291 = log2(GSE106291 +1)
sameSample=intersect(row.names(GSE71014), row.names(GSE71014.time))
GSE71014=GSE71014[sameSample,]
GSE71014.time=GSE71014.time[sameSample,]
identical(rownames(GSE71014),rownames(GSE71014.time))
GSE71014=cbind(rownames(GSE71014),GSE71014.time,GSE71014)
colnames(GSE71014)[1] = "ID"

samegene_matrix <- matrix(samegene, ncol = 1)
write.csv(samegene_matrix,"samegene.csv")
#将上面所有表达矩阵合并到一个list，并命名，第一个是训练集
list_train_vali_Data = list(TCGA,GSE71014)
names(list_train_vali_Data) = c("TCGA","GSE71014")

res <- ML.Dev.Prog.Sig(train_data = list_train_vali_Data[[1]],
                       list_train_vali_Data = list_train_vali_Data,
                       unicox.filter.for.candi = T,
                       unicox_p_cutoff = 0.05,
                       candidate_genes = samegene,
                       mode = 'all',nodesize =5,seed = 5201314)

#保存
saveRDS(res,"res.rds")

###单独画KM和ROC
setwd("KM与ROC")
library(tidyverse)
library(survival)
library(survminer)
GEO<-GEO[,-1]
data_frame<-GEO
data_frame$os.time <- data_frame$OS.time / 365
data_frame=data_frame[, c("OS", "os.time", "RS")]
median_risk_score <- median(data_frame$RS, na.rm = TRUE)
data_frame$group <- ifelse(data_frame$RS > median_risk_score, "High", "Low")
write.table(data_frame,"GEOgroup.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
surv_obj <- Surv(time = data_frame$os.time, event = data_frame$OS)
km_fit <- survfit(surv_obj ~ group, data = data_frame)

library(survminer)
library(ggplot2)
p <- ggsurvplot(km_fit, 
                data = data_frame,
                conf.int = TRUE, 
                risk.table = TRUE,
                surv.median.line = "hv",
                pval = TRUE,
                legend.title = "Group",
                title = "TCGA",
                xlab = "Time(years)", 
                ylab = "Survival probability",
                palette = c("#d77071", "#6888f5")  # 指定颜色
)

library(survivalROC)
df<-data_frame
cutoff <- 1
cutoff1 <- 3
cutoff2 <- 5

Mayo4.1= survivalROC(Stime=df$os.time,
                     status=df$OS,
                     marker = df$RS, 
                     predict.time = cutoff,
                     method="KM")
plot(Mayo4.1$FP, Mayo4.1$TP, 
     type="l",col="#F08080",xlim=c(0,1), ylim=c(0,1),lwd=3, 
     xlab="False Positive Rate",
     ylab="True Positive Rate",
     main="TCGA")####加标题 main="Mayoscore 4, Method = KM \n Year = 1"

abline(0,1,col="gray",lty=2)
##lines函数在原有基础上继续绘图
Mayo4.2= survivalROC(Stime=df$os.time,
                     status=df$OS,
                     marker = df$RS, 
                     predict.time = cutoff1,
                     method="KM")
lines(Mayo4.2$FP, Mayo4.2$TP, type="l",col="#00E5EE",xlim=c(0,1), ylim=c(0,1),lwd=3)

Mayo4.3 <- survivalROC(Stime=df$os.time,
                       status=df$OS, 
                       marker = df$RS,  
                       predict.time = cutoff2,
                       method="KM")
lines(Mayo4.3$FP, Mayo4.3$TP, type="l",col="#FFA54F",xlim=c(0,1), ylim=c(0,1),lwd=3)
legend(0.5, 0.3, 
       c(paste("AUC at 1 year", round(Mayo4.1$AUC, 3)),
         paste("AUC at 3 years", round(Mayo4.2$AUC, 3)),
         paste("AUC at 5 years", round(Mayo4.3$AUC, 3))), 
       x.intersp = 1, y.intersp = 0.8,
       lty = 1, 
       lwd = 2, 
       col = c("#F08080", "#00E5EE", "#FFA54F"), 
       bty = "n", 
       seg.len = 1, cex = 1.2)

###画ROC依赖时间的曲线
library(timeROC)
times <- c(1, 2, 3,4,5)  
# 计算AUC
data<-GEO
data$os.time <- data$OS.time / 365
data=data[, c("OS", "os.time", "RS")]
auc_values <- sapply(times, function(t) {
  roc <- timeROC(T = data$os.time,
                 delta = data$OS,
                 marker = data$RS,
                 cause = 1,
                 weighting = "marginal",
                 times = t)
  roc$AUC[2]
})

# 创建数据框用于绘图
auc_data <- data.frame(time = times, AUC = auc_values)
# 绘制时间序列图
ggplot(auc_data, aes(x = time, y = AUC)) +
  geom_line(color = "#8470FF", size = 1.5) + 
  geom_line(aes(y = AUC + 0.02), color = "#8470FF", linetype = "dashed", size = 1.5) +  # 上侧虚线
  geom_line(aes(y = AUC - 0.02), color = "#8470FF", linetype = "dashed", size = 1.5) +  # 下侧虚线
  geom_point(color = "#8470FF", size = 1) +  
  labs(title = "GSE",  
       x = "Time",
       y = "AUC") +
  theme_minimal() +
  scale_y_continuous(limits = c(0.5, 1)) +  
  theme(
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),  
    panel.background = element_blank() 
  ) +
  geom_hline(yintercept = c(0.5, 1), linetype = "dashed", color = "black")  # 添加两条虚线

###验证：比例图，cox等
setwd("验证")
library(ggplot2)
library(dplyr)
library(tidyr)
clinical<-t(clinical)
clinical<-as.data.frame(clinical)
colnames(clinical) <- substring(colnames(clinical),1,16)
order <- match(rownames(group), rownames(clinical))
clinical <- clinical[order, ]
identical(rownames(group),rownames(clinical))
traingroup <- cbind(group,clinical)
###计算死亡生存比例//性别比例的话改性别
df_summary <- traingroup %>%
  group_by(group) %>%
  summarise(female = sum(gender == 2), 
            male = sum(gender == 1)) %>%
  ungroup() %>%  
  mutate(total = female + male, 
         female_percent = female / total * 100, 
         male_percent = male / total * 100) 

# 将数据转换为长格式
df_long <- pivot_longer(df_summary, cols = c(female_percent, male_percent), 
                        names_to = "Gender", values_to = "Percent")

# 修正Status列的名称，使其与scale_fill_manual中的名称匹配
df_long <- df_long %>%
  mutate(Gender = case_when(
    Gender == "female_percent" ~ "female",
    Gender == "male_percent" ~ "male",
    TRUE ~ Gender
  ))
write.table(df_long,"percent_test.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
data <- df_long
# 绘制横向堆积条形图
data <- data %>%
  group_by(group) %>%
  mutate(running_total = cumsum(Percent) - Percent/2[Gender == "female"])

ggplot(data, aes(x = group, y = Percent, fill = Gender)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE)) +
  coord_flip() +  # 使条形图横向显示
  scale_fill_manual(values = c("female" = "#FFC1C1", "male" = "#90EE90")) +  
  geom_text(aes(y = running_total, label = sprintf("%1.0f%%", Percent)), vjust = 0.5, color = "black", size = 3) +
  labs(title = "TCGA", x = " ", y = "Percent") +
  theme_minimal()



###箱线图
###生存死亡——RS箱线图
colnames(df)[1]<-"Status"
df$OS <- factor(df$OS, levels = c(0, 1), labels = c("Alive", "Dead"))
p <- ggplot(df, aes(x = Status, y = RS, fill = Status)) +
  geom_boxplot() +
  scale_fill_manual(values = c("Alive" = "#90ee90", "Dead" = "#FFC1C1"), 
                    labels = c("Alive" = "Alive", "Dead" = "Dead")) +
  labs(x = "Status", y = "Risk Score", 
       title = "Risk Score Distribution by Status") +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 5))  
# 计算组间的p值（使用Wilcoxon秩和检验）
wilcox_test <- wilcox.test(RS ~ OS, data = df)
p_value <- wilcox_test$p.value
# 添加横向括号和p值标注
p <- p + 
  geom_segment(aes(x = 1, xend = 2, y = 5, yend = 5), 
               color = "black", size = 1) +
  geom_text(aes(x = 1.5, y = 5.1, label = ifelse(p_value < 0.001, "***", 
                                                 ifelse(p_value < 0.01, "**", 
                                                        ifelse(p_value < 0.05, "*", "ns")))), 
            color = "black", size = 5)
# 显示图形
print(p)

###男女——RS箱线图
order <- match(rownames(df), rownames(clinical))
clinical <- clinical[order, ]
identical(rownames(df),rownames(clinical))
df <- cbind(df,clinical)

p <- ggplot(df, aes(x = Gender, y = RS, fill = Gender)) +
  geom_boxplot() +
  scale_fill_manual(values = c("Female" = "#FFC1C1","Male" = "#90ee90" ), 
                    labels = c("Female" = "Female","Male" = "Male" )) +
  labs(x = "Gender", y = "Risk Score", 
       title = "Risk Score Distribution by Gender") +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 5))  
# 计算组间的p值（使用Wilcoxon秩和检验）
wilcox_test <- wilcox.test(RS ~ Gender, data = df)
p_value <- wilcox_test$p.value
# 添加横向括号和p值标注
p <- p + 
  geom_segment(aes(x = 1, xend = 2, y = 5, yend = 5), 
               color = "black", size = 1) +
  geom_text(aes(x = 1.5, y = 5.1, label = ifelse(p_value < 0.001, "***", 
                                                 ifelse(p_value < 0.01, "**", 
                                                        ifelse(p_value < 0.05, "*", "ns")))), 
            color = "black", size = 5)
print(p)

###单多COX分析
library(dplyr)
library(survival)
library(forestplot)
clinical<-clinical[,-3]
colnames(group)[4]<-"Risk_group"
write.table(clinical,"clinical.txt")
order <- match(rownames(group), rownames(clinical))
clinical <- clinical[order, ]
identical(rownames(group),rownames(clinical))
traingroup <- cbind(group,clinical)
z<-traingroup

Coxoutput <- NULL 
for(i in 3:ncol(z)){
  g <- colnames(z)[i]
  cox <- coxph(Surv(OS.time,OS) ~ z[,i], data = z) # 单变量cox模型
  coxSummary = summary(cox)
  
  
  Coxoutput <- rbind.data.frame(Coxoutput,
                                data.frame(yinsu = g,
                                           HR = as.numeric(coxSummary$coefficients[,"exp(coef)"])[1],
                                           z = as.numeric(coxSummary$coefficients[,"z"])[1],
                                           pvalue = as.numeric(coxSummary$coefficients[,"Pr(>|z|)"])[1],
                                           lower = as.numeric(coxSummary$conf.int[,3][1]),
                                           upper = as.numeric(coxSummary$conf.int[,4][1]),
                                           stringsAsFactors = F),
                                stringsAsFactors = F)
}

Coxoutput <- arrange(Coxoutput,pvalue)
write.csv(Coxoutput, file = "gene_sig.csv")

topgene <- Coxoutput
tabletext <- cbind(c(" ",topgene$yinsu),
                   c("HR",format(round(as.numeric(topgene$HR),3),nsmall = 3)),
                   c("lower 95%CI",format(round(as.numeric(topgene$lower),3),nsmall = 3)),
                   c("upper 95%CI",format(round(as.numeric(topgene$upper),3),nsmall = 3)),
                   c("pvalue",format(round(as.numeric(topgene$p),3),nsmall = 3)))

forestplot(labeltext=tabletext,
           mean=c(NA,as.numeric(topgene$HR)),
           lower=c(NA,as.numeric(topgene$lower)), 
           upper=c(NA,as.numeric(topgene$upper)),
           graph.pos=5,
           graphwidth = unit(.50,"npc"),
           fn.ci_norm="fpDrawDiamondCI",
           col=fpColors(box="#FF0000", lines="blue", zero = "black"),
           boxsize=0.3,
           lwd.ci=1,
           ci.vertices.height = 0.1,ci.vertices=T,
           zero=1,
           lwd.zero=1.5,
           xticks = c(0.5,1,2),
           lwd.xaxis=2,
           xlab="Hazard ratios",
           txt_gp=fpTxtGp(label=gpar(cex=0.7),
                          ticks=gpar(cex=0.6),
                          xlab=gpar(cex=0.7),
                          title=gpar(cex=0.7)),
           hrzl_lines=list("1" = gpar(lwd=2, col="black"), # 在第一行上面画黑色实线
                           "2" = gpar(lwd=1.5, col="black")), # 在第一行标题行下画黑色实线
           lineheight = unit(1.5,"cm"),# 固定行高
           colgap = unit(0.3,"cm"),
           mar=unit(rep(2, times = 4), "cm"),
           new_page = F
)

dev.off()

###多因素
cox_model <- coxph(Surv(OS.time, OS) ~  RS  + Risk_group + Gender + Age, data = df)
cox_model<-summary(cox_model)
multiTab=data.frame()
multiTab <- cbind(
  HR=cox_model$conf.int[,"exp(coef)"],
  HR.95L=cox_model$conf.int[,"lower .95"],
  HR.95H=cox_model$conf.int[,"upper .95"],
  pvalue=cox_model$coefficients[,"Pr(>|z|)"])
write.csv(multiTab, file = "多因素.csv") ###上网站作图

####做相关性分析然后做KEGG
setwd("KEGG")
library(psych)
gene = read.table("PCD.txt", header = T, sep = "\t", check.names = F)
gene <- gene[!duplicated(gene$SYMBOL), ]

colnames(gene)[1]<-"SYMBOL"
group = read.csv("TCGAgroup.csv", header = T, sep = "\t", check.names = F,row.names = 1)
exp = read.table("tpms03A_log2.txt", header = T, sep = "\t", check.names = F,row.names = 1)
exp<-t(exp)
exp<-as.data.frame(exp)
order <- match(rownames(group), rownames(exp))
exp <- exp[order, ]
identical(rownames(group),rownames(exp))

exp<-exp[,colnames(exp)%in%gene$SYMBOL]

results <- corr.test(exp,group)
results_r <- results$r
results_p <- results$p

results_r<-as.data.frame(results_r)
results_p<-as.data.frame(results_p)
colnames(results_r)[1]<-"cor"
colnames(results_p)[1]<-"P.value"
identical(rownames(results_r),rownames(results_p))
res<-cbind(results_r,results_p)
write.csv(res,"cor_result.csv")

##画图
library(pheatmap)
exp = read.table("tpms03A_log2.txt", header = T, sep = "\t", check.names = F,row.names = 1)
exp<-t(exp)
exp<-as.data.frame(exp)
order <- match(rownames(group), rownames(exp))
exp <- exp[order, ]
identical(rownames(group),rownames(exp))

exp<-exp[,colnames(exp)%in%TOP$X]
# 根据风险评分对样本进行排序,由于只有一列，在csv排列好都进来
# 确保exp的行名与df_sorted的行名相匹配
order <- match(rownames(group), rownames(exp))
exp <- exp[order, ]
identical(rownames(group),rownames(exp))
rownames(exp) <- group$RS
exp_transposed <- t(exp)
annotation_col <- data.frame(Riskscore = group$RS)
rownames(annotation_col) <- colnames(exp_transposed)
# 调整 riskscore 的颜色分布
riskscore_quantiles <- cut(group$RS, 
                           breaks = quantile(group$RS, probs = seq(0, 1, length.out = 100)), 
                           include.lowest = TRUE)
riskscore_colors <- colorRampPalette(c("blue", "white", "red"))(100)
# 绘制热图
pheatmap(exp_transposed,
         cluster_rows = FALSE,  
         cluster_cols = FALSE, 
         show_rownames = TRUE, 
         show_colnames = FALSE, 
         scale = "row",         
         color = colorRampPalette(c("blue", "white", "red"))(100), 
         annotation_col = annotation_col, 
         annotation_colors = list(Riskscore = riskscore_colors), 
         annotation_legend = TRUE, 
         main = "Gene Expression Heatmap by Riskscore") 


###TOP基因GSEA富集
library(tibble)
library(clusterProfiler)
deg<-DEG[rownames(DEG)%in%TOP$X,]
deg<-rownames_to_column(deg,"SYMBOL")
geneList <- deg$logFC
names(geneList) <- toupper(deg$SYMBOL)  
geneList <- sort(geneList, decreasing = TRUE)

geneset <- list()
geneset[["c2_cp"]] <- read.gmt("c2.all.v2024.1.Hs.symbolsGSEA.gmt")

gsea_results <- GSEA(
  geneList = geneList,
  TERM2GENE = geneset[["c2_cp"]],  
  verbose = FALSE,
  pvalueCutoff = 1,
  pAdjustMethod = "none",
  eps = 0
)

gsea_results_arrange <- arrange(gsea_results,desc(abs(NES)))
color <- c( "#43a5bf", "#86c697", "#ef998a")
specified_terms <- c("WONG_ADULT_TISSUE_STEM_MODULE", "BYSTRYKH_HEMATOPOIESIS_STEM_CELL_QTL_TRANS", "IBRAHIM_NRF2_UP")
library(enrichplot)
gseaplot2(gsea_results, 
          geneSetID = specified_terms,  
          color = color,  
          pvalue_table = F,  
          base_size = 14)

gsea_results<-as.data.frame(gsea_results)
write.csv(gsea_results,"GSEA.csv")

###KEGG GO
library(org.Hs.eg.db)
library(clusterProfiler)
genelist <- bitr(deg$SYMBOL, fromType="SYMBOL",
                 toType="ENTREZID", OrgDb='org.Hs.eg.db') #转变基因形式的格式
deg <- inner_join(deg,genelist,by="SYMBOL")
####GO分析####
ego <- enrichGO(gene = deg$ENTREZID,
                OrgDb = org.Hs.eg.db, 
                ont = "all",
                pAdjustMethod = "BH",
                minGSSize = 1,
                pvalueCutoff =0.05, 
                qvalueCutoff =0.05,
                readable = TRUE)

ego_res <- ego@result#提取结果
write.csv(ego_res,"GO.csv")
####KEGG####
kk <- enrichKEGG(gene         = deg$ENTREZID,
                 organism     = 'hsa',
                 pvalueCutoff = 0.05,
                 qvalueCutoff =0.05)
kk_res <- kk@result
write.csv(kk_res,"KEGG.csv")

###免疫浸润
setwd("免疫浸润")###读进来分组文件
infiltration_estimation_for_tcga <- read.csv("infiltration_estimation_for_tcga.csv", check.names = FALSE, header = TRUE, row.names = 1)
head(infiltration_estimation_for_tcga)

rownames(TCGAgroup) <- substr(rownames(TCGAgroup),1,15)#行名保持一致
# 获取共有样本
sameSample = intersect(row.names(TCGAgroup),row.names(infiltration_estimation_for_tcga))
sameSample_imm=infiltration_estimation_for_tcga[sameSample,]
TCGAgroup=TCGAgroup[sameSample,]

selected_columns <- sameSample_imm
write.csv(selected_columns,"LAML_TIMER_CIBERSORT.csv", quote=FALSE)

new_data <- data.frame(type = colnames(selected_columns))
write.csv(new_data ,"Methods_imm.csv")

# 自定义函数
standarize.fun <- function(indata=NULL, halfwidth=NULL, centerFlag=T, scaleFlag=T) {
  # 函数功能：对输入数据进行标准化处理
  outdata = t(scale(t(indata), center = centerFlag, scale = scaleFlag)) # 对indata矩阵的每一列进行标准化
  if (!is.null(halfwidth)) {
    outdata[outdata > halfwidth] = halfwidth # 将超过halfwidth的值设置为halfwidth
    outdata[outdata < (-halfwidth)] = -halfwidth # 将低于-halfwidth的值设置为-halfwidth
  }
  return(outdata) # 返回处理后的数据
}

hmdat <-selected_columns
risk <- TCGAgroup
type <- read.csv("Methods_imm.csv", row.names = 1)

# 取出共有样本更新数据
comsam <- intersect(rownames(risk),rownames(hmdat))
hmdat <- hmdat[comsam,]
risk <- risk[comsam,,drop = F]
dim(hmdat)

immMethod <- type$Methods

# 定义颜色
library(RColorBrewer)
library(gplots)
methods.col <- brewer.pal(n = length(unique(immMethod)),name = "Paired")
#列注释
annCol <- data.frame(score = scale(risk$RS),
                     Group = risk$group,
                     row.names = rownames(risk),
                     stringsAsFactors = F)
# 行注释
annRow <- data.frame(Methods = factor(immMethod,levels = unique(immMethod)),
                     row.names = colnames(hmdat),
                     stringsAsFactors = F)
# 为各注释信息设置颜色
annColors <- list(Methods = c("CIBERSORT" = methods.col[1], 
                              "quantiseq" = methods.col[2],
                              "MCPcounter" = methods.col[3],
                              "xCell" = methods.col[4],
                              "EPIC" = methods.col[5],
                              "estimate" = methods.col[6]),
                              "score" = greenred(64), 
                              "Group" = c("High" = "#ef998a","Low" = "#43a5bf"))
# 数据标准化
indata <- t(hmdat)
indata <- indata[,colSums(indata) > 0] # 确保没有富集全为0的细胞
plotdata <- standarize.fun(indata,halfwidth = 2)

# 样本按risk score排序
samorder <- rownames(risk[order(risk$RS),])

# pheatmap绘图
pheatmap::pheatmap(mat = as.matrix(plotdata[,samorder]),
                   border_color = NA,
                   color = bluered(64), 
                   cluster_rows = F, 
                   cluster_cols = F,
                   show_rownames = T,
                   show_colnames = F, 
                   annotation_col = annCol[samorder,,drop = F], 
                   annotation_row = annRow, 
                   annotation_colors = annColors, 
                   gaps_col = table(annCol$Group)[2], 
                   gaps_row = cumsum(table(annRow$Methods)), 
                   cellwidth = 3, 
                   cellheight = 10,
                   filename = "immune_heatmapGPR871.pdf")
write.csv(selected_columns,"finialimm.csv")

###做一下ESTIMATE
library(utils) 
library(estimate)
library(tidyverse)
exp <- read.table("tpms03A_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
#计算免疫评分
filterCommonGenes(input.f = "tpms03A_log2.txt",  
                  output.f = "tpms03A_log2.gct",  
                  id = "GeneSymbol")   
estimateScore("tpms03A_log2.gct",  
              "tpms03A_log2_estimate_score.txt",   
              platform="affymetrix")  

#提取结果并整理
ESTIMATE_result <- read.table("tpms03A_log2_estimate_score.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
ESTIMATE_result <- ESTIMATE_result[,-1]   
colnames(ESTIMATE_result) <- ESTIMATE_result[1,]  
ESTIMATE_result <- as.data.frame(t(ESTIMATE_result[-1,]))
rownames(ESTIMATE_result) <- colnames(exp) 
#保存结果
write.table(ESTIMATE_result, file = "ESTIMATE_result.txt",sep = "\t",row.names = T,col.names = NA,quote = F) 


###箱线图
library(ggplot2)
library(dplyr)
library(tidyr)
p <- ggplot(df, aes(x = group, y = TumorPurity_estimate, fill = group)) +
  geom_boxplot() +
  scale_fill_manual(values = c("Low" = "#79CDCD", "High" = "#EEB422")) +
  labs(x = "Group", y = "TumorPurity_estimate") +
  theme_minimal() +
  coord_cartesian(ylim = c(0.25, 1))  # 固定纵坐标范围为0到5
# 计算组间的p值（使用Wilcoxon秩和检验）
wilcox_test <- wilcox.test(TumorPurity_estimate ~ group, data = df)
p_value <- wilcox_test$p.value
# 动态计算 y 的位置（箱线图最大值的上方）
y_position <- max(df$TumorPurity_estimate, na.rm = TRUE) * 1.1  # 略高于最大值

# 添加横向括号和 p 值标注
p <- p + 
  geom_segment(aes(x = 1, xend = 2, y = y_position, yend = y_position), 
               color = "black", linewidth = 1) +  # 使用 linewidth 替换 size
  geom_text(aes(x = 1.5, y = y_position * 1.05,  # 稍高于括号的位置
                label = ifelse(p_value < 0.001, "***", 
                               ifelse(p_value < 0.01, "**", 
                                      ifelse(p_value < 0.05, "*", "ns")))), 
            color = "black", size = 5)
print(p)
write.csv(箱线图,"ddd.csv")
####细胞因子相关性
setwd("细胞因子")
library(tidyverse)
library(psych)
gene = read.table("interleukins.txt", header = T, sep = "\t", check.names = F)
group = read.csv("TCGAgroup.csv", header = T, sep = "\t", check.names = F,row.names = 1)
exp = read.table("tpms03A_log2.txt", header = T, sep = "\t", check.names = F,row.names = 1)
exp<-t(exp)
exp<-as.data.frame(exp)
order <- match(rownames(group), rownames(exp))
exp <- exp[order, ]
identical(rownames(group),rownames(exp))

exp<-exp[,colnames(exp)%in%gene$SYMBOL]

results <- corr.test(exp,group)
results_r <- results$r
results_p <- results$p

results_r<-as.data.frame(results_r)
results_p<-as.data.frame(results_p)
colnames(results_r)[1]<-"cor"
colnames(results_p)[1]<-"P.value"
identical(rownames(results_r),rownames(results_p))
res<-cbind(results_r,results_p)
write.csv(res,"other_result.csv")

###画热图
hmdat <-selected_columns
risk <- TCGAgroup
type <- read.csv("Methods_imm.csv", row.names = 1)

standarize.fun <- function(indata=NULL, halfwidth=NULL, centerFlag=T, scaleFlag=T) {
  # 函数功能：对输入数据进行标准化处理
  outdata = t(scale(t(indata), center = centerFlag, scale = scaleFlag)) # 对indata矩阵的每一列进行标准化
  if (!is.null(halfwidth)) {
    outdata[outdata > halfwidth] = halfwidth # 将超过halfwidth的值设置为halfwidth
    outdata[outdata < (-halfwidth)] = -halfwidth # 将低于-halfwidth的值设置为-halfwidth
  }
  return(outdata) # 返回处理后的数据
}

# 取出共有样本更新数据
comsam <- intersect(rownames(risk),rownames(hmdat))
hmdat <- hmdat[comsam,]
risk <- risk[comsam,,drop = F]
dim(hmdat)

immMethod <- type$type

# 定义颜色
library(RColorBrewer)
library(gplots)
methods.col <- brewer.pal(n = length(unique(immMethod)),name = "Paired")
annCol <- data.frame(score = scale(risk$RS),
                     Group = risk$group,
                     row.names = rownames(risk),
                     stringsAsFactors = F)
annRow <- data.frame(Methods = factor(immMethod,levels = unique(immMethod)),
                     row.names = colnames(hmdat),
                     stringsAsFactors = F)
annColors <- list(Methods = c("chemokines" = methods.col[1],
                              "interferons" = methods.col[2],
                              "interleukins" = methods.col[3]),
                  "score" = greenred(64), 
                  "Group" = c("High" = "#ef998a","Low" = "#43a5bf"))
# 数据标准化
indata <- t(hmdat)
indata <- indata[,colSums(indata) > 0] # 确保没有富集全为0的细胞
plotdata <- standarize.fun(indata,halfwidth = 2)

# 样本按risk score排序
samorder <- rownames(risk[order(risk$RS),])

# pheatmap绘图
pheatmap::pheatmap(mat = as.matrix(plotdata[,samorder]), 
                   border_color = NA, 
                   color = bluered(64), 
                   cluster_rows = F,
                   cluster_cols = F,
                   show_rownames = T, 
                   show_colnames = F, 
                   annotation_col = annCol[samorder,,drop = F], 
                   annotation_row = annRow, 
                   annotation_colors = annColors, 
                   gaps_col = table(annCol$Group)[2], 
                   gaps_row = cumsum(table(annRow$Methods)), 
                   cellwidth = 3, 
                   cellheight = 10, 
                   filename = "immune_heatmapGPR871.pdf")
write.csv(selected_columns,"finialimm.csv")

###散点图
library(ggplot2)
library(ggpubr)
ggplot(df, aes(x = RS, y = IL10)) +
  geom_point(color = "#9370DB", size = 2) + 
  geom_smooth(method = "lm", color = "orange", linetype = "solid", size = 1.5) +  
  stat_cor(method = "pearson", label.x = 7, label.y =5) + 
  labs(title = "Relationship between Riskscore and IL10 Expression",
       x = "RiskScore",
       y = "IL10 Expression") +  
  theme_minimal() +  
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),  
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    axis.line = element_line(color = "black", size = 1) 
  ) +
  scale_y_continuous(limits = c(0, 5))  

###TIDE
setwd("TIDE")
library(tidyverse)
library(limma)
exp = read.table("tpms03A.txt", header = T, sep = "\t", check.names = F,row.names = 1)
exp<-t(exp)
exp<-as.data.frame(exp)
order <- match(rownames(group), rownames(exp))
exp <- exp[order, ]
identical(rownames(group),rownames(exp))
Expr<-t(apply(exp,1,function(x)x-(mean(x))))
write.table(data.frame(ID=rownames(Expr),Expr,check.names = F),"TCGA_normalize.txt",sep = "\t",quote = F)
####画小提琴图
library(ggplot2)
library(ggbeeswarm)
library(ggsignif) 
# 计算组间差异的P值
group_diff <- pairwise.t.test(df$TIDE, df$group, p.adjust.method = "none")  # 不调整P值，方便标注
p_values <- group_diff$p.value
# 绘制小提琴图
p <- ggplot(df, aes(x = group, y = TIDE)) +
  geom_violin(trim = FALSE, scale = "area", alpha = 0.7, 
              aes(fill = group)) + 
  geom_boxplot(width = 0.2, position = position_dodge(width = 0.9), 
               outlier.colour = NA, 
               aes(fill = group)) + 
  scale_fill_manual(values = c("High" = "#FF7F00", "Low" = "#79CDCD"), 
                    name = "group") + 
  theme_minimal() +
  theme(
    legend.position = "right", 
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),  # 添加四周边框
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(title = "  ", x = "Group", y = "TIDE", fill = "group")

p <- p + annotate("text", x = 1.5, y = max(df$TIDE) * 0.95, label = ifelse(p_values < 0.001, "***", 
                                                                           ifelse(p_values < 0.01, "**", 
                                                                                  ifelse(p_values < 0.05, "*", ""))), 
                  size = 6, color = "black") +
  annotate("segment", x = 1, xend = 2, y = max(df$TIDE) * 0.9, yend = max(df$TIDE) * 0.9, color = "black", size = 1)  # 添加横线括起两组

###response
df<-cbind(response,group)
write.csv(df,"df.csv")
data <- data %>%
  arrange(group, Response) %>%
  group_by(group) %>%
  mutate(running_total = cumsum(Percent)) %>%
  ungroup()

# 绘图
ggplot(data, aes(x = group, y = Percent, fill = Response)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE)) +
  coord_flip() +  # 使条形图横向显示
  scale_fill_manual(values = c("false" = "#FF7F00", "true" = "#79CDCD")) +  # 设置颜色
  geom_text(aes(y = running_total - Percent / 2, label = sprintf("%1.0f%%", Percent)), 
            vjust = 0.5, color = "black", size = 3) +
  labs(title = " ", x = "Group ", y = "Percent") +
  theme_minimal()



group_diff <- pairwise.t.test(df$RS, df$Response, p.adjust.method = "none")  # 不调整P值，方便标注
p_values <- group_diff$p.value
# 绘制小提琴图
p <- ggplot(df, aes(x = Response, y = RS)) +
  geom_violin(trim = FALSE, scale = "area", alpha = 0.7, 
              aes(fill = Response)) + 
  geom_boxplot(width = 0.2, position = position_dodge(width = 0.9), 
               outlier.colour = NA, 
               aes(fill = Response)) +  
  scale_fill_manual(values = c("FALSE" = "#FF7F00", "TRUE" = "#79CDCD"), 
                    name = "Response") + 
  theme_minimal() +
  theme(
    legend.position = "right", 
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),  # 添加四周边框
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(title = "  ", x = "Response", y = "RS", fill = "Response")

p <- p + annotate("text", x = 1.5, y = max(df$RS) * 0.95, label = ifelse(p_values < 0.001, "***", 
                                                                           ifelse(p_values < 0.01, "**", 
                                                                                  ifelse(p_values < 0.05, "*", "ns"))), 
                  size = 6, color = "black") +
  annotate("segment", x = 1, xend = 2, y = max(df$RS) * 0.9, yend = max(df$RS) * 0.9, color = "black", size = 1)  # 添加横线括起两组


####药物预测
setwd("药物预测")
#install.packages("oncoPredict")
#BiocManager::install("GenomicFeatures")
#BiocManager::install("TxDb.Hsapiens.UCSC.hg19.knownGene")
library(oncoPredict)
# 读取 GDSC 数据
GDSC2_expr <- readRDS("GDSC2_Expr (RMA Normalized and Log Transformed).rds")
GDSC2_drug <- readRDS("GDSC2_Res.rds")
GDSC2_drug <- exp(GDSC2_drug)  # 数据是 log 转换过的，需要逆转
# 读取表达谱
tcga_expr_data <-  read.table("tpms03A.txt", header = T, sep = "\t", check.names = F,row.names = 1)
# 转换数据格式
tcga_expr_data <- as.matrix(tcga_expr_data)
# 使用 calcPhenotype 进行预测
result <- calcPhenotype(trainingExprData = GDSC2_expr,
                        trainingPtype = GDSC2_drug,
                        testExprData = tcga_expr_data,
                        batchCorrect = "eb",# 使用 Combat 进行批次校正
                        powerTransformPhenotype = T,
                        removeLowVaryingGenes = 0.2,
                        minNumSamples = 10,
                        printOutput =T,
                        removeLowVaringGenesFrom = "rawData")
result <- read.csv('./calcPhenotype_Output/DrugPredictions.csv',
                   stringsAsFactors = F,
                   check.names = F,
                   row.names = 1)   
identical(rownames(TCGAgroup),rownames(result))
result<-cbind(TCGAgroup,result)
result<-result[,-1]
###画图
library(ggplot2)
library(dplyr)
library(tidyr)
library(broom)
library(ggpubr)
# 将数据框从宽格式转换为长格式
df_long <- result %>%
  pivot_longer(cols = -group, names_to = "Drug", values_to = "Effect")

# 计算每个指标的组间差异
df_stats <- df_long %>%
  group_by(Drug) %>%
  do({
    data <- .
    model <- aov(Effect ~ group, data = data)
    results <- tidy(model)
    results$Drug <- data$Drug[1] 
    results
  }) %>%
  ungroup()
write.csv(df_stats,"组间差异.csv")

result<-result[,colnames(result)%in%deg$Drug]
# 将数据从宽格式转换为长格式
result_long <- tidyr::pivot_longer(result, cols = -group, names_to = "项目", values_to = "值")

# 查看转换后的数据结构
head(result_long)

# 绘制箱线图并标注p值
p <- ggplot(result_long, aes(x = 项目, y = 值, fill = group)) +
  geom_boxplot() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(title = " ", x = "Drug", y = "IC50")

library(ggplot2)

p <- ggplot(result_long, aes(x = 项目, y = 值, fill = group)) +
  geom_boxplot() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(title = " ", x = "Drug", y = "IC50") +
  scale_fill_manual(values = c("High" = "#ef998a", "Low" = "#43a5bf"))  # 手动指定颜色

# 添加p值标注
# 计算每个项目的p值
p_values <- list()
for (project in unique(result_long$项目)) {
  data <- result_long[result_long$项目 == project, ]
  p_value <- t.test(值 ~ group, data = data)$p.value
  p_values[[project]] <- p_value
}
 p_value<-as.data.frame(p_values)
write.csv(p_value,"p_value.csv")


