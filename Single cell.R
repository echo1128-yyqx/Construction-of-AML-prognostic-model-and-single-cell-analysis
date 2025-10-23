setwd("新聚类分析")
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(devtools)
library(harmony)
library(ggplot2)
library(Seurat)
library(dplyr)
library(hdf5r)
dir_name=list.files("GSE154109_RAW/")
scRNAlist <- list()
for(i in 1:length(dir_name)){
  counts <- Read10X(data.dir = paste("D:/单细胞/Single cell/新聚类分析/GSE154109_RAW/", dir_name[i], sep = ""))
  scRNAlist[[i]] <- CreateSeuratObject(counts, project = dir_name[i],min.cells = 3, min.features = 300)
}

load("scRNA_harmony_rseo.Rdata")

##质量控制
for(i in 1:length(scRNAlist)){
  sc <- scRNAlist[[i]]
  sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  HB_genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ") 
  HB_m <- match(HB_genes, rownames(sc@assays$RNA))
  HB_genes <- rownames(sc@assays$RNA)[HB_m] 
  HB_genes <- HB_genes[!is.na(HB_genes)] 
  sc[["HB_percent"]] <- PercentageFeatureSet(sc, features=HB_genes)   
  scRNAlist[[i]] <- sc
  rm(sc)
}

###批量绘制质控前小提琴图
violin_before <- list()
for(i in 1:length(scRNAlist)){
  violin_before[[i]] <- VlnPlot(scRNAlist[[i]],
                                layer = "counts",
                                features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
                                pt.size = 0.01, 
                                ncol = 4) 
}
violin_before
violin_before[[2]]
###批量过滤细胞、MT、HB基因
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, 
              subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & 
                mt_percent < 10 & 
                HB_percent < 3 & 
                nCount_RNA < quantile(nCount_RNA,0.97) & 
                nCount_RNA > 1000)})
View(scRNAlist[[1]]@meta.data)

###merge合并样本
scRNAlist_merge <- merge(x=scRNAlist[[1]],y=scRNAlist[-1],add.cell.ids = dir_name)
VlnPlot(scRNAlist_merge,
        features = c("nFeature_RNA", "nCount_RNA", "mt_percent","HB_percent"), 
        split.by = "orig.ident",
        layer = "counts",
        pt.size = 0.01, 
        ncol = 4)

table(scRNAlist_merge[[]]$orig.ident)
###标准化&高变基因&归一化&PCA
scRNAlist_merge <- NormalizeData(scRNAlist_merge)
scRNAlist_merge <- FindVariableFeatures(scRNAlist_merge)
scRNAlist_merge <- ScaleData(scRNAlist_merge, vars.to.regress = c("mt_percent"))#消除线粒体影响
scRNAlist_merge <- RunPCA(scRNAlist_merge, verbose=F)

scRNA_harmony <- IntegrateLayers(object = scRNAlist_merge, 
                                 method = HarmonyIntegration, 
                                 orig.reduction = "pca", 
                                 new.reduction = "harmony",
                                 verbose = FALSE)

scRNA_harmony[["RNA"]] <- JoinLayers(scRNA_harmony[["RNA"]])

###降维聚类Umap图
ElbowPlot(scRNA_harmony, ndims = 50)
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20)
scRNA_harmony <- FindClusters(scRNA_harmony, resolution = seq(from = 0.1, to = 1.0, by = 0.1))
scRNA_harmony <- RunUMAP(scRNA_harmony, dims = 1:20, reduction = "harmony")
scRNA_harmony <- RunTSNE(scRNA_harmony, dims = 1:20, reduction = "harmony")

save(scRNA_harmony,file = "scRNA_harmony.Rdata")
library(clustree)
clustree(scRNA_harmony)
DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")+
  ggtitle("Harmony")

scRNA_harmony$RNA_snn_res.0.2
Idents(scRNA_harmony) <- "RNA_snn_res.0.4"
DimPlot(scRNA_harmony, reduction = "umap")

umap_integrated1 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident")
umap_integrated2 <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "group")
tsne_integrated3 <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE)
umap_integrated4 <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE)

umap_tsne_integrated <- CombinePlots(list(umap_integrated1,umap_integrated2,tsne_integrated3,umap_integrated4),ncol=2)
umap_tsne_integrated
ggsave("umap_tsne_integrated.pdf",umap_tsne_integrated,wi=25,he=15)

##细胞注释
Idents(scRNA_harmony)
scRNA_harmony$seurat_clusters
scRNA_harmony$seurat_clusters = Idents(scRNA_harmony)

#T cell
genes_to_check = c('PTPRC','CD3D','CD3E','CD4','CD8A', 'CD3G','CD8B','FOXP3',
                   'TRGV9','TRAV1-2','TRAC','CD2')

#NKT      
markers.NK<- list("CD3D","CD3E", "CD3G","CD4","CD8A","CD8B","IFI6","IFI44L",
                  "PPBP","GP1BB","MKI67","STMN1","RRM2")

#B cell
genes_to_check = c("CD19","MS4A1","CD79A","CD79B","BANK1","TCL1A")

#Mast cell  
genes_to_check = c("ENPP3","FCER1A","FCGR1A","FCGR2A","FCGR2B","KIT","TPSAB1",
                   "TPSB2","CD117","CPA3","CST3","MS4A2","CD63")

#Mono/Macro
genes_to_check = c("LYZ",'CD14','CSF3R','S100A8','S100A9','FCGR3A','CDKN1C',
                   'CX3CR1',"CD68","CD163","VCAN","LILRB2","CD300E")

#Mast  
genes_to_check = c("CD34",'CD38','CD123','CD96','CD99','CD33','CD117',
                   'MLLT3',"MYB","MEIS1","HLF","MECOM")

p <- DotPlot(sce, features = genes_to_check,
             assay='RNA' ,group.by = 'seurat_clusters' ) + 
  coord_flip()+ggtitle("")


celltype=data.frame(ClusterID=0:11,
                    celltype='unkown')
celltype[celltype$ClusterID %in% c(0,7),2]='Mono/Macro'
celltype[celltype$ClusterID %in% c(4),2]='T cell'
celltype[celltype$ClusterID %in% c(1,2,3,5,9,11),2]='Malignant cell'
celltype[celltype$ClusterID %in% c(6),2]='B cell'
celltype[celltype$ClusterID %in% c(8),2]='Mast cell'
celltype[celltype$ClusterID %in% c(10),2]='NKT cell'




###画各类细胞的差异基因TOP5火山图
up_genes <- markers %>%
  group_by(cell_type) %>%
  subset(avg_log2FC >= 1 & p_val_adj <= 0.05) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 5) %>%
  ungroup()

down_genes <- markers %>%
  group_by(cell_type) %>%
  subset(avg_log2FC <= -1 & p_val_adj <= 0.05) %>%
  arrange(avg_log2FC) %>%
  slice_head(n = 5) %>%
  ungroup()
up_genes<-up_genes[,-1]
colnames(up_genes)[1] <- "gene"
down_genes<-down_genes[,-1]
colnames(down_genes)[1] <- "gene"

#画图
markers <- markers %>%
  mutate(change = case_when(
    avg_log2FC >= 1 & p_val_adj <= 0.05 ~ "up",
    avg_log2FC <= -1 & p_val_adj <= 0.05 ~ "down",
    TRUE ~ "ns"
  ))
ggplot(markers, aes(x = Difference, y = avg_log2FC, color = change)) + 
  geom_point(size = 2, alpha = 0.7) + 
  scale_color_manual(values = c("up" = "tomato", "down" = "#80b1d3", "ns" = "grey"),
                     labels = c("up" = "Up-regulated", "down" = "Down-regulated", "ns" = "Not Significant")) +
  geom_vline(xintercept = 0, linetype = 2, color = "black") +
  geom_hline(yintercept = 0, linetype = 2, color = "black") +
  geom_label_repel(data = up_genes, aes(label = gene), color = "black", 
                   segment.colour = "black", label.padding = 0.2, 
                   segment.size = 0.3, size = 4, max.overlaps = 20) +
  geom_label_repel(data = down_genes, aes(label = gene), color = "black", 
                   segment.colour = "black", label.padding = 0.2, 
                   segment.size = 0.3, size = 4, max.overlaps = 20) +
  facet_wrap(~ cell_type, scales = "free", ncol = 3) +  # 按细胞类型分组绘制
  labs(x = "△ Percentage difference", y = "Log-Fold change", 
       color = "Gene Status") +
  theme_bw() +
  theme(strip.text = element_text(face = "bold")) 



###分组KEGG分析
# 细胞类型和对应的marker基因
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
###先对每类细胞的TOP100marker进行KEGG然后筛选通路，
#总结到一个表格里，读取进来做以下分析
kegg_data <- kegg_data %>%
  rowwise() %>%
  mutate(score_decimal = as.numeric(strsplit(GeneRatio, "/")[[1]][1]) / 
           as.numeric(strsplit(GeneRatio, "/")[[1]][2])) %>%
  ungroup()

kegg_data <- kegg_data %>%
  group_by(Pathway, cell.type) %>%
  summarise(pvalue = min(pvalue), score_decimal = max(score_decimal), .groups = 'drop')
p<-ggplot(kegg_data, aes(x = cell.type, y = Pathway, size = score_decimal, color = -log10(pvalue))) +
  geom_point(alpha = 0.7) +
  scale_size(range = c(3, 10), name = "Gene Ratio") +
  scale_color_gradient(low = "blue", high = "red", name = "-log10(PValue)") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12)
  ) +
  labs(x = "Cell Type", y = "KEGG Pathway")
ggsave("kegg_bubble_plot.pdf", plot = p, width = 10, height = 15, device = "pdf")


###做完GSEA分析后，画图
color <- c("#f7ca64", "#43a5bf", "#86c697", "#a670d6", "#ef998a","brown")
p<-gseaplot2(cluster3_gsekg_arrange, geneSetID = c(4, 8, 9, 23, 31,33), 
             color = color, pvalue_table = FALSE, base_size = 14)
gsekp2 <- upsetplot(cluster3_gsekg_arrange, n=5)
cowplot::plot_grid(gsekp1, gsekp2, rel_widths=c(1, .6), labels=c("A", "B"))
ggsave("Malignant_GSEA.pdf", plot = p, width = 15, height = 10, device = "pdf")


###自定义基因集给单细胞评分
# 读取基因列表文件
genes <- read.table("DEG.txt", header = FALSE, stringsAsFactors = FALSE)$V1
pathway_name <- "PCD"
description <- "NA"
genes_str <- paste(genes, collapse = "\t")

gmt_content <- paste(pathway_name, description, genes_str, sep = "\t")
write(gmt_content, file = "PCD.gmt")

###自定义基因集评分后分组
library(SingleCellExperiment)
library(ggplot2)
library(patchwork)
library(Seurat)
# 计算PCD的中位数
pcd_median <- median(sce$PCD1)
# 根据中位数分组
sce$PCDgroup <- ifelse(sce$PCD1 > pcd_median, "High", "Low")
p2 <- DimPlot(sce, reduction = "umap", group.by = "PCDgroup", 
              cols = c("#ED6767", "#AFBED2"))  
print(p2)

#指定颜色画分组比例图
#设置好细胞类型颜色
colour=c("#86AFBE","#F8B9AB","#B288AB", "#C3CAAC","#AE8867","#F9E0AB")

table(sce$PCDgroup)
prop.table(table(Idents(sce)))  
table(Idents(sce), sce$PCDgroup)  
Cellratio <- prop.table(table(Idents(sce), sce$PCDgroup), margin = 2) 
Cellratio <- as.data.frame(Cellratio)
colnames(Cellratio) <- c("celltype","PCDgroup","ratio")
write.csv(Cellratio,"分组细胞比例.csv")

colourCount = length(unique(Cellratio$PCDgroup)) 
ggplot(Cellratio) +
  geom_bar(aes(x = PCDgroup, y = ratio, fill = celltype), stat = "identity", width = 0.7, size = 0.5, colour = 'NA') +  
  theme_classic() + 
  labs(x = 'PCDgroup', y = 'Ratio') +  
  coord_flip() +  
  theme(panel.border = element_rect(fill = NA, color = "NA", size = 0.5, linetype = "solid"))+  
  scale_fill_manual(values = colour)  

#直立柱状图
ggplot(Cellratio) + 
  geom_bar(aes(x =PCDgroup, y= ratio, fill = celltype),stat = "identity",width = 0.7,size = 0.5,colour = 'NA')+ 
  theme_classic() +
  labs(x='PCDgroup',y = 'Ratio')+
  scale_fill_manual(values = colour)+
  theme(panel.border = element_rect(fill=NA,color="NA", size=0.5, linetype="solid"))

###小提琴图
VlnPlot(sce, features = 'PCD1', pt.size = 0, adjust = 2, cols = colour)


mydata<- FetchData(sce,vars = c("umap_1","umap_2","PCD1","PCDgroup"))
a <- ggplot(mydata,aes(x = umap_1,y =umap_2,colour = PCD1))+
  geom_point(size = 1)+scale_color_gradientn(values = seq(0,1,0.2),
                                             colours = c('#4e79a7',"#AFBED2",'#ff9da7','#e15759'))
a+ theme_bw() + theme(panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"),
                      panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")) +
  labs(title = "PCD") +theme(plot.title = element_text(hjust = 0.5,size = 15, face = "bold", color = "black"))


####分组UMAP
# 提取 High 组的数据
sce_high <- subset(sce, subset = PCDgroup == "High")
sce_low <- subset(sce, subset = PCDgroup == "Low")
p1 <- DimPlot(sce_high, reduction = "umap", group.by = "celltype", 
              cols = colour, pt.size = 0.5, label = TRUE) +
  NoLegend() +
  ggtitle("High Group") +
  theme(plot.title = element_text(hjust = 0.5))
# 绘制 Low 组的 UMAP 图
p2 <- DimPlot(sce_low, reduction = "umap", group.by = "celltype", 
              cols = colour, pt.size = 0.5, label = TRUE) +
  ggtitle("Low Group") +
  theme(plot.title = element_text(hjust = 0.5))
p1 + p2 + plot_layout(ncol = 2)



library(Seurat)
library(ggplot2)
library(dplyr)
library(SingleCellExperiment)
library(tidyr)
metadata <- sce@meta.data  

head(metadata)
# 计算每种细胞类型在 High 和 Low 组中的百分比
cell_percentages <- metadata %>%
  group_by(PCDgroup, celltype) %>%  
  summarise(count = n(), .groups = 'drop') %>%  
  mutate(percentage = count / sum(count) * 100)  
# 绘制折线图
ggplot(cell_percentages, aes(x = PCDgroup, y = percentage, color = celltype, group = celltype,)) +
  geom_line(size = 1.5) + 
  geom_point(size = 3) + 
  scale_color_manual(values = colour) + 
  labs(x = "Group", y = "Percentage of Cells", color = "Cell Type") + 
  
  
  save(sce,file="评分后.Rdata")
