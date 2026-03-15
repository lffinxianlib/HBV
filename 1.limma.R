library(ggplot2)
library(limma)
library(pheatmap)
library(ggsci)
library(dplyr)
lapply(c('clusterProfiler','enrichplot','patchwork'), function(x) {library(x, character.only = T)})
library(org.Hs.eg.db)
library(patchwork)
library(WGCNA)
library(GSEABase)
library(tibble)
library(GEOquery)
library(readxl)
rt <- read_excel("GSE230397_Phases_norm_counts_78_files_.xlsx")
rt <- column_to_rownames(rt, var = "GeneID")
exp=rt[,3:ncol(rt)]
dimnamese = list(rownames(exp),colnames(exp))
rt = matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnamese)
rt=avereps(rt)
GSE="GSE230397"
IA="IA"
IC="IC"
IT="IT"
ENEG="ENEG"
HC="HC"
IAcol="#FE0000"
ICcol="yellow"
ITcol="#FEA400"
ENEGcol="#9F1FEF"
HCcol="blue"
rt = as.matrix(rt)
gse<-getGEO('GSE230397',destdir = '.',AnnotGPL = F,getGPL = F)
pdata <- pData(gse[[1]]) 
pdata$title
pdata$sample <- gsub("[0-99]", "", pdata$title)
pdata$sample
sample = data.frame(sample = pdata$sample, row.names = pdata$description)
rt=rt[,rownames(sample)]
max(rt)
if(max(rt)>50) rt=log2(rt+1)   
rt1=normalizeBetweenArrays(as.matrix(rt))
cols=rainbow(ncol(rt)) 
pdf(file = "1.raw.pdf",width=5,height = 4)
par(cex = 0.7,mar=c(8,8,8,8))
if(ncol(rt)>40) par(cex = 0.5,mar=c(8,8,8,8)) 
boxplot(rt,las=2,col =cols ) 
dev.off()
cols=rainbow(ncol(rt1)) 
pdf(file = "1.nor.pdf",width=5,height = 4.5)
par(cex = 0.5,mar=c(8,8,8,8))
if(ncol(rt1)>40) par(cex = 0.5,mar=c(8,8,8,8)) 
boxplot(rt1,las=2,col =cols )
dev.off()
rt2=rbind(ID=colnames(rt1),rt1)
write.table(rt2,file=paste0("1.","norexp_",GSE,".txt"),sep="\t",quote=F,col.names = F)
rt3=rbind(ID=colnames(rt),rt)
write.table(rt3,file=paste0("1.","rawexp_",GSE,".txt"),sep="\t",quote=F,col.names = F)
data=rt1
any(is.na(rownames(data)))
# 计算样本间欧氏距离
sample_dist <- dist(t(rt1))  # 转置使样本为行
hc <- hclust(sample_dist, method = "average")

pdf("Figure_S1C_sample_clustering.pdf", width=12, height=5)
par(mar=c(4,4,4,2))
plot(hc, main="Sample clustering dendrogram", xlab="", sub="", 
     ylab="Height", labels = FALSE)  # 若样本过多可不显示标签
# 可添加阈值线，例如根据树状图手动确定 cut height
# abline(h = 70, col = "red", lty = 2)
dev.off()

# 转置使行为样本，列为基因
pca_data <- t(rt1)
pca <- prcomp(pca_data, scale. = TRUE)
pca_var <- summary(pca)$importance[2, 1:2] * 100  # 前两主成分方差百分比

# 提取分组信息
pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2],
                     Group = group_info$sample)

library(ggplot2)
p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
  geom_point(size=2, alpha=0.8) +
  scale_color_manual(values = group_colors) +
  labs(x = paste0("PC1 (", round(pca_var[1], 1), "%)"),
       y = paste0("PC2 (", round(pca_var[2], 1), "%)"),
       title = "PCA of samples by disease phase") +
  theme_minimal() +
  theme(legend.position = "right")

ggsave("Figure_S1D_PCA.pdf", p, width=6, height=5)



table(sample$sample)
IAsample = subset(sample, sample %in% c("IA"))
ICsample = subset(sample, sample %in% c("IC"))
ITsample = subset(sample, sample %in% c("IT"))
ENEGsample = subset(sample, sample %in% c("ENEG"))
HCsample = subset(sample, sample %in% c("HC"))
IAData=data[,rownames(IAsample)]
dim(IAData)
ICData=data[,rownames(ICsample)]
dim(ICData)
ITData=data[,rownames(ITsample)]
dim(ITData)
ENEGData=data[,rownames(ENEGsample)]
dim(ENEGData)
HCData=data[,rownames(HCsample)]
dim(HCData)
rt=cbind(IAData,HCData)
IANum=ncol(IAData)
HCNum=ncol(HCData)
Type=c(rep("IA",IANum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IA","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IA,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
IAvenDiff = Diff
DIFFOUT=rbind(id=colnames(Diff),Diff)
write.table(DIFFOUT,file=paste0("2.","IAHCDIFF_all2.xls"),sep="\t",quote=F,col.names=F)
diffSig=Diff[with(Diff, (abs(logFC)>0.263 & adj.P.Val < 0.05 )), ]
diffSigOut=rbind(id=colnames(diffSig),diffSig)
write.table(diffSigOut,file=paste0("2.","IAHCDIFF_less2.xls"),sep="\t",quote=F,col.names=F)
IADiff = Diff
rt=cbind(ICData,HCData)
ICNum=ncol(ICData)
HCNum=ncol(HCData)
Type=c(rep("IC",ICNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IC","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IC,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
ICvenDiff = Diff
DIFFOUT=rbind(id=colnames(Diff),Diff)
write.table(DIFFOUT,file=paste0("2.","ICHCDIFF_all2.xls"),sep="\t",quote=F,col.names=F)
diffSig=Diff[with(Diff, (abs(logFC)>0.263 & adj.P.Val < 0.05 )), ]
diffSigOut=rbind(id=colnames(diffSig),diffSig)
write.table(diffSigOut,file=paste0("2.","ICHCDIFF_less2.xls"),sep="\t",quote=F,col.names=F)
ICDiff = Diff
rt=cbind(ITData,HCData)
ITNum=ncol(ITData)
HCNum=ncol(HCData)
Type=c(rep("IT",ITNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IT","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IT,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
ITvenDiff = Diff
DIFFOUT=rbind(id=colnames(Diff),Diff)
write.table(DIFFOUT,file=paste0("2.","ITHCDIFF_all2.xls"),sep="\t",quote=F,col.names=F)
diffSig=Diff[with(Diff, (abs(logFC)>0.263 & adj.P.Val < 0.05 )), ]
diffSigOut=rbind(id=colnames(diffSig),diffSig)
write.table(diffSigOut,file=paste0("2.","ITHCDIFF_less2.xls"),sep="\t",quote=F,col.names=F)
ITDiff = Diff
rt=cbind(ENEGData,HCData)
ENEGNum=ncol(ENEGData)
HCNum=ncol(HCData)
Type=c(rep("ENEG",ENEGNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("ENEG","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-ENEG,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
ENEGvenDiff = Diff
DIFFOUT=rbind(id=colnames(Diff),Diff)
write.table(DIFFOUT,file=paste0("2.","ENEGHCDIFF_all2.xls"),sep="\t",quote=F,col.names=F)
diffSig=Diff[with(Diff, (abs(logFC)>0.263 & adj.P.Val < 0.05 )), ]
diffSigOut=rbind(id=colnames(diffSig),diffSig)
write.table(diffSigOut,file=paste0("2.","ENEGHCDIFF_less2.xls"),sep="\t",quote=F,col.names=F)
ENEGDiff = Diff
IADiff <- setNames(IADiff, paste0("IA_", colnames(IADiff)))
ICDiff <- setNames(ICDiff, paste0("IC_", colnames(ICDiff)))
ITDiff <- setNames(ITDiff, paste0("IT_", colnames(ITDiff)))
ENEGDiff <- setNames(ENEGDiff, paste0("ENEG_", colnames(ENEGDiff)))
combined_diff <- cbind(IADiff, ICDiff, ITDiff, ENEGDiff)
Diff=combined_diff[order(as.numeric(as.vector(IADiff$IA_logFC))),]
diffGene=as.vector(rownames(Diff))
diffGene
diffLength=length(diffGene)
afGene=c()
if(diffLength>(60)){
  afGene=diffGene[c(1:30,(diffLength-30+1):diffLength)]
}else{
  afGene=diffGene
}

rt=cbind(IAData,ICData,ITData,ENEGData,HCData)
afExp=rt[afGene,]
Group=c(rep("IA",IANum),rep("IC",ICNum),rep("IT",ITNum),rep("ENEG",ENEGNum),rep("HC",HCNum))
names(Group)=colnames(rt)
Group=as.data.frame(Group)
anncolor=list(Group=c(IA=IAcol,IC=ICcol,IT=ITcol,ENEG=ENEGcol,HC=HCcol))
names(anncolor[[1]])=c("IA","IC","IT","ENEG","HC")

pdf(file=paste0("3.", "DIFF_heatmap2.pdf"),height=7,width=10)
pheatmap(afExp,                                                                     
         annotation=Group,                                                           
         color = colorRampPalette(c("blue","white","red"))(50),    
         cluster_cols =F,                                                           
         show_colnames = F,                                                        
         scale="row", 
         fontsize = 10,
         fontsize_row=6,
         fontsize_col=8,
         annotation_colors=anncolor
)
dev.off()

original_colnames <- sub("^IA_", "", colnames(IADiff))
IADiff <- setNames(IADiff, original_colnames)
original_colnames <- sub("^IC_", "", colnames(ICDiff))
ICDiff <- setNames(ICDiff, original_colnames)
original_colnames <- sub("^IT_", "", colnames(ITDiff))
ITDiff <- setNames(ITDiff, original_colnames)
original_colnames <- sub("^ENEG_", "", colnames(ENEGDiff))
ENEGDiff <- setNames(ENEGDiff, original_colnames)

IADiff$Gene = row.names(IADiff)
IADiff$Group = "IAvsHC"
ICDiff$Gene = row.names(ICDiff)
ICDiff$Group = "ICvsHC"
ITDiff$Gene = row.names(ITDiff)
ITDiff$Group = "ITvsHC"
ENEGDiff$Gene = row.names(ENEGDiff)
ENEGDiff$Group = "ENEGvsHC"
row.names(IADiff) <- NULL
row.names(ICDiff) <- NULL
row.names(ITDiff) <- NULL
row.names(ENEGDiff) <- NULL
Diff = rbind(IADiff,ICDiff,ITDiff,ENEGDiff)
Diff$label <- ifelse(Diff$adj.P.Val<0.05,"adjust P-val<0.05","adjust P-val>=0.05")
colnames(Diff)
top10_list <- vector("list", length(unique(Diff$Group)))
names(top10_list) <- unique(Diff$Group)  

for (x in unique(Diff$Group)) {
  current_top <- Diff %>%
    filter(Group == x) %>% 
    top_n(10, abs(logFC)) %>%  
    arrange(desc(abs(logFC))) 
  top10_list[[x]] <- current_top
}
top10_all=do.call(rbind,top10_list)
Diff$size <- case_when(!(Diff$Gene %in% top10_all$Gene)~ 1,
                       Diff$Gene %in% top10_all$Gene ~ 2)
dt <- filter(Diff,size==1)
heigh=1
dt <- dt[dt$logFC>(heigh/2)|dt$logFC<(-heigh/2),]
p <- ggplot()+
  geom_jitter(data = dt,
              aes(x = Group, y = logFC, color = label),
              size = 1,
              width =0.4)+
  geom_jitter(data = top10_all,
              aes(x = Group, y = logFC, color = label),
              size = 1,
              width =0.4)
pdf(file=paste0("4.","p.pdf"),width = 8,height = 8)
p
dev.off()
celltype_avg_log2FC_max=c()
for (i in 1:length(unique(Diff$Group))){
  x=unique(Diff$Group)[i]
  current_max = max(Diff$logFC[Diff$Group==x]) 
  celltype_avg_log2FC_max=append(celltype_avg_log2FC_max, current_max)
}
celltype_avg_log2FC_max=as.numeric(celltype_avg_log2FC_max)
#获取最小值
celltype_avg_log2FC_min=c()
for (i in 1:length(unique(Diff$Group))){
  x=unique(Diff$Group)[i]
  current_min = min(Diff$logFC[Diff$Group==x]) 
  celltype_avg_log2FC_min=append(celltype_avg_log2FC_min, current_min)
}
celltype_avg_log2FC_min=as.numeric(celltype_avg_log2FC_min)
#将最大值和最小值构建数据框
dfbar<-data.frame(x=unique(Diff$Group),
                  y=celltype_avg_log2FC_max)
dfbar$x=factor(dfbar$x,levels = unique(Diff$Group))
dfbar1<-data.frame(x=unique(Diff$Group),
                   y=celltype_avg_log2FC_min)
dfbar1$x=factor(dfbar1$x,levels = unique(Diff$Group))
library(ggplot2)
library(ggrepel)
p1 <- ggplot()+
  geom_col(data = dfbar,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  geom_col(data = dfbar1,
           mapping = aes(x = x,y = y),
           fill = "#dcdcdc",alpha = 0.6)+
  #叠加散点
  geom_jitter(data = dt,
              aes(x = Group, y = logFC, color = label),
              size = 1.5,
              width =0.4)+
  geom_jitter(data = top10_all,
              aes(x = Group, y = logFC, color = label),
              size = 3,
              width =0.4)+
  #给每个Cluster差异表达前Top10基因加上标签：
  geom_text_repel(
    data=top10_all,
    aes(x=Group,y=logFC,label=Gene),
    force = 1.2,
    arrow = arrow(length = unit(0.008, "inches"),
                  type = "open", ends = "last")
  )
pdf(file=paste0("4.","p1.pdf"),width = 8,height = 8)
p1
dev.off()

cols <- c("#FAB7B7","#FBFFCA","#FFE3B2","#FFB2FC")
dfcol<-data.frame(x=(unique(Diff$Group)),
                  y=0,
                  label=c(1:length(unique(Diff$Group))))
dfcol$x=factor(dfcol$x,levels = unique(Diff$Group))
p2 <- p1 + geom_tile(data = dfcol,
                     aes(x=x,y=y),
                     height=0.9,
                     color = cols,
                     fill = cols,
                     alpha = 0.6,
                     show.legend = F)
pdf(file=paste0("4.","p2.pdf"),width = 8,height = 8)
p2 
dev.off()
p3 <- p2 +
  scale_color_manual(name=NULL,
                     values = c("#E64A35","#4DBAD4"))
p3
p4 <- p3+
  labs(x="Group",y="average logFC")+
  geom_text(data=dfcol,
            aes(x=x,y=y,label=label),
            size =7,
            color ="white")
pdf(file=paste0("4.","p4.pdf"),width = 8,height = 8)
p4
dev.off()
p5 <- p4+
  theme_minimal()+
  theme(
    axis.title = element_text(size = 20,
                              color = "black",
                              face = "bold"),
    axis.line.y = element_line(color = "black",
                               size = 1.2),
    
    axis.line.x = element_blank(),
    axis.text.x = element_text(size = 15), 
    axis.text.y = element_text(size = 15),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "vertical",
    legend.justification = c(1,0),
    legend.text = element_text(size = 15)
  )
pdf(file=paste0("4.","p5.pdf"),width = 8,height = 8)
p5
dev.off()

rt=cbind(IAData,HCData)
IANum=ncol(IAData)
HCNum=ncol(HCData)
Type=c(rep("IA",IANum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IA","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IA,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
deg=Diff
logFC_t=0
deg$g=ifelse(deg$P.Value>0.05,'stable',
             ifelse( deg$logFC > logFC_t,'UP',
                     ifelse( deg$logFC < -logFC_t,'DOWN','stable') )
)
table(deg$g)

deg$symbol=rownames(deg)
df <- bitr(unique(deg$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)
DEG=deg
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
data_all_sort <- DEG %>% 
  arrange(desc(logFC))
geneList = data_all_sort$logFC
names(geneList) <- data_all_sort$ENTREZID 
head(geneList)
kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 10000,
               minGSSize    = 10,
               maxGSSize    = 200,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none" )
GSEAOUT=as.data.frame(kk2@result)
write.table(GSEAOUT,"4.IA-HCGSEAOUT.xls",sep="\t",quote=F,col.names=T)
num=5
pdf(file=paste0("4.","IA-HCdown_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[head(order(kk2@result$enrichmentScore),num)])
dev.off()
pdf(file=paste0("4.","IA-HCup_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[tail(order(kk2@result$enrichmentScore),num)])
dev.off()
num=5
pdf(file=paste0("4.","IA-HCall_GSEA.pdf"),width = 10,height = 12)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[c(head(order(kk2@result$enrichmentScore),num),tail(order(kk2@result$enrichmentScore),num))])
dev.off()
library(stringr)
pdf(file=paste0("4.","IA-HCall_ridgeplot_GSEA.pdf"),width = 6,height = 20)
ridgeplot(kk2)
dev.off()
# 假设 kk2 是 IA vs HC 的 GSEA 结果
# 提取上调通路（按 NES 降序取前5）
up_idx <- order(kk2@result$enrichmentScore, decreasing = TRUE)[1:5]

pdf("Figure_S2A_up_GSEA.pdf", width=10, height=8)
gseaplot2(kk2, geneSetID = up_idx,
          title = "Top 5 upregulated KEGG pathways in IA vs HC",
          color = "red3",
          pvalue_table = TRUE,  # 添加 p 值和 NES 表
          base_size = 12)
dev.off()

down_idx <- order(kk2@result$enrichmentScore, decreasing = FALSE)[1:5]

pdf("Figure_S2B_down_GSEA.pdf", width=10, height=8)
gseaplot2(kk2, geneSetID = down_idx,
          title = "Top 5 downregulated KEGG pathways in IA vs HC",
          color = "blue3",
          pvalue_table = TRUE,
          base_size = 12)
dev.off()

# 筛选显著通路（可根据需要调整阈值）
sig_pathways <- kk2@result[kk2@result$p.adjust < 0.05, ]
if(nrow(sig_pathways) > 30) {
  # 若过多，取 top30 按 NES 排序
  sig_pathways <- sig_pathways[order(abs(sig_pathways$enrichmentScore), decreasing = TRUE), ][1:30, ]
}

# 重新创建 gseaResult 对象（仅包含显著通路）或直接使用 ridgeplot
# ridgeplot 会自动使用原对象的所有通路，但可以限制显示数量
pdf("Figure_S2C_ridgeplot.pdf", width=8, height=10)
ridgeplot(kk2, showCategory = 30, fill = "p.adjust") + 
  ggtitle("Ridge plot of significant KEGG pathways") +
  theme(axis.text.y = element_text(size = 8))
dev.off()





rt=cbind(ICData,HCData)
ICNum=ncol(ICData)
HCNum=ncol(HCData)
Type=c(rep("IC",ICNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IC","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IC,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
deg=Diff
logFC_t=0
deg$g=ifelse(deg$P.Value>0.05,'stable',
             ifelse( deg$logFC > logFC_t,'UP',
                     ifelse( deg$logFC < -logFC_t,'DOWN','stable') )
)
table(deg$g)

deg$symbol=rownames(deg)
df <- bitr(unique(deg$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)
DEG=deg
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
data_all_sort <- DEG %>% 
  arrange(desc(logFC))
geneList = data_all_sort$logFC
names(geneList) <- data_all_sort$ENTREZID 
head(geneList)
kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 10000,
               minGSSize    = 10,
               maxGSSize    = 200,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none" )
GSEAOUT=as.data.frame(kk2@result)
write.table(GSEAOUT,"4.IC-HCGSEAOUT.xls",sep="\t",quote=F,col.names=T)
num=5
pdf(file=paste0("4.","IC-HCdown_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[head(order(kk2@result$enrichmentScore),num)])
dev.off()
pdf(file=paste0("4.","IC-HCup_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[tail(order(kk2@result$enrichmentScore),num)])
dev.off()
num=5
pdf(file=paste0("4.","IC-HCall_GSEA.pdf"),width = 10,height = 12)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[c(head(order(kk2@result$enrichmentScore),num),tail(order(kk2@result$enrichmentScore),num))])
dev.off()
library(stringr)
pdf(file=paste0("4.","IC-HCall_ridgeplot_GSEA.pdf"),width = 6,height = 20)
ridgeplot(kk2)
dev.off()
rt=cbind(ITData,HCData)
ITNum=ncol(ITData)
HCNum=ncol(HCData)
Type=c(rep("IT",ITNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("IT","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-IT,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
deg=Diff
logFC_t=0
deg$g=ifelse(deg$P.Value>0.05,'stable',
             ifelse( deg$logFC > logFC_t,'UP',
                     ifelse( deg$logFC < -logFC_t,'DOWN','stable') )
)
table(deg$g)

deg$symbol=rownames(deg)
df <- bitr(unique(deg$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)
DEG=deg
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
data_all_sort <- DEG %>% 
  arrange(desc(logFC))
geneList = data_all_sort$logFC
names(geneList) <- data_all_sort$ENTREZID 
head(geneList)
kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 10000,
               minGSSize    = 10,
               maxGSSize    = 200,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none" )
GSEAOUT=as.data.frame(kk2@result)
write.table(GSEAOUT,"4.IT-HCGSEAOUT.xls",sep="\t",quote=F,col.names=T)
num=5
pdf(file=paste0("4.","IT-HCdown_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[head(order(kk2@result$enrichmentScore),num)])
dev.off()
pdf(file=paste0("4.","IT-HCup_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[tail(order(kk2@result$enrichmentScore),num)])
dev.off()
num=5
pdf(file=paste0("4.","IT-HCall_GSEA.pdf"),width = 10,height = 12)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[c(head(order(kk2@result$enrichmentScore),num),tail(order(kk2@result$enrichmentScore),num))])
dev.off()
library(stringr)
pdf(file=paste0("4.","IT-HCall_ridgeplot_GSEA.pdf"),width = 6,height = 20)
ridgeplot(kk2)
dev.off()

rt=cbind(ENEGData,HCData)
ENEGNum=ncol(ENEGData)
HCNum=ncol(HCData)
Type=c(rep("ENEG",ENEGNum),rep("HC",HCNum))
design <- model.matrix(~0+factor(Type))
colnames(design) <- c("ENEG","HC")
fit <- lmFit(rt,design)
cont.matrix<-makeContrasts(HC-ENEG,levels=design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)
Diff=topTable(fit2,adjust='fdr',number=length(rownames(data)))
deg=Diff
logFC_t=0
deg$g=ifelse(deg$P.Value>0.05,'stable',
             ifelse( deg$logFC > logFC_t,'UP',
                     ifelse( deg$logFC < -logFC_t,'DOWN','stable') )
)
table(deg$g)

deg$symbol=rownames(deg)
df <- bitr(unique(deg$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)
DEG=deg
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
data_all_sort <- DEG %>% 
  arrange(desc(logFC))
geneList = data_all_sort$logFC
names(geneList) <- data_all_sort$ENTREZID 
head(geneList)
kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 10000,
               minGSSize    = 10,
               maxGSSize    = 200,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none" )
GSEAOUT=as.data.frame(kk2@result)
write.table(GSEAOUT,"4.ENEG-HCGSEAOUT.xls",sep="\t",quote=F,col.names=T)
num=5
pdf(file=paste0("4.","ENEG-HCdown_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[head(order(kk2@result$enrichmentScore),num)])
dev.off()
pdf(file=paste0("4.","ENEG-HCup_GSEA.pdf"),width = 8,height = 8)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[tail(order(kk2@result$enrichmentScore),num)])
dev.off()
num=5
pdf(file=paste0("4.","ENEG-HCall_GSEA.pdf"),width = 10,height = 12)
gseaplot2(kk2, geneSetID = rownames(kk2@result)[c(head(order(kk2@result$enrichmentScore),num),tail(order(kk2@result$enrichmentScore),num))])
dev.off()
library(stringr)
pdf(file=paste0("4.","ENEG-HCall_ridgeplot_GSEA.pdf"),width = 6,height = 20)
ridgeplot(kk2)
dev.off()
library(VennDiagram)
venecol = c("#FAB7B7","#FBFFCA","#FFE3B2","#FFB2FC")
colnames(IAvenDiff)
IAvenDiff$label = ifelse(IAvenDiff$adj.P.Val>0.05,'stable',
                         ifelse( abs(IAvenDiff$logFC) > 1,'YES',
                                 ifelse( abs(IAvenDiff$logFC)  < 1,'NO','stable') ))
IAvenDiff$geneID <- paste(rownames(IAvenDiff), IAvenDiff$label, sep = "-")
IAven = IAvenDiff[IAvenDiff$label != "stable"& IAvenDiff$label  != "NO", ]

ICvenDiff$label = ifelse(ICvenDiff$adj.P.Val>0.05,'stable',
                         ifelse( abs(ICvenDiff$logFC) > 1,'YES',
                                 ifelse( abs(ICvenDiff$logFC)  < 1,'NO','stable') ))
ICvenDiff$geneID <- paste(rownames(ICvenDiff), ICvenDiff$label, sep = "-")
ICven = ICvenDiff[ICvenDiff$label != "stable"& ICvenDiff$label  != "NO", ]

ITvenDiff$label = ifelse(ITvenDiff$adj.P.Val>0.05,'stable',
                         ifelse( abs(ITvenDiff$logFC) > 1,'YES',
                                 ifelse( abs(ITvenDiff$logFC)  < 1,'NO','stable') ))
ITvenDiff$geneID <- paste(rownames(ITvenDiff), ITvenDiff$label, sep = "-")
ITven = ITvenDiff[ITvenDiff$label != "stable"& ITvenDiff$label  != "NO", ]

ENEGvenDiff$label = ifelse(ENEGvenDiff$adj.P.Val>0.05,'stable',
                         ifelse( abs(ENEGvenDiff$logFC) > 1,'YES',
                                 ifelse( abs(ENEGvenDiff$logFC)  < 1,'NO','stable') ))
ENEGvenDiff$geneID <- paste(rownames(ENEGvenDiff), ENEGvenDiff$label, sep = "-")
ENEGven = ENEGvenDiff[ENEGvenDiff$label != "stable"& ENEGvenDiff$label  != "NO", ]

ven_list <- list(IAvsHC = IAven$geneID,
          ICvsHC = ICven$geneID,
          ITvsHC =  ITven$geneID,
          ENEGvsHC = ENEGven$geneID)

library(ggvenn)
venecol = c("#FAB7B7","#FBFFCA","#FFE3B2","#FFB2FC")
pm <- ggvenn(ven_list, columns = c("IAvsHC", "ICvsHC", "ITvsHC", "ENEGvsHC")) +
  scale_fill_manual(values = venecol) 
pdf(file=paste0("4.","vene.pdf"),width = 12,height = 6)
pm 
dev.off()
save.image(file = "supportmenta_data1.Rdata")
