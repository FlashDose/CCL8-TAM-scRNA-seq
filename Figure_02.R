# Figure 2：肿瘤细胞状态与通讯
# Figure 2: Tumor cell states and communication
# Created by: Haonan Yang

## 环境设置与依赖
## Environment setup and packages
library(CytoTRACE)
library(Seurat)
library(UCell)
library(irGSEA)
library(dorothea)
library(tidyverse)
library(viper)
library(pheatmap)
library(paletteer)
library(CellChat)
library(patchwork)
library(NMF)
library(ggalluvial)
library(COSG)
library(harmony)
library(ggplot2)
library(clustree)
library(cowplot)
library(stringr)
library(ggsci)
library(ggpubr)
library(RColorBrewer)
library(future)
library(dplyr)
library(tidydr)
library(reshape2)
library(ggsignif)

## 肿瘤UMAP、细胞组成、干性评分、CytoTRACE、ssGSEA及转录因子活性（Fig 2A–H）
## Tumor states, stemness, pathway scores and transcription factor activity
## 肿瘤细胞UMAP
## Tumor cell UMAP
load('subtumor_combine.Rdata')
sce <- sce.all.int
Idents(sce) <- sce$RNA_snn_res.0.5
color = pal_npg('nrc', alpha = 1)(10)
P1 = DimPlot(sce, reduction = "umap",
              # group.by = "celltype",
              cols = color,
              pt.size = 0.1,
              label = T, label.box = TRUE, label.size = 3)
P1 = P1 + theme(panel.border = element_blank(),
                  axis.line=element_blank(),
                  axis.text = element_blank(),
                  axis.ticks = element_blank(),
                  panel.grid = element_blank(),
                  title = element_blank()
)+theme_dr(xlength = 0.2, ylength = 0.2, 
           arrow = grid::arrow(length = unit(0.05, "inches"), type = "closed"))+
  theme(aspect.ratio = 1 ,panel.grid = element_blank(),
        axis.title.x = element_text(size = 6, hjust = 0.05),
        axis.title.y = element_text(size = 6, hjust = 0.05),
        legend.key.size = unit(0.8,'lines'))+NoLegend()
ggsave(plot = P1, file="dimplot_cluster_umap.pdf",width = 5,height = 4)

## NT与RT分组UMAP
## UMAP by NT and RT group
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

color2 = c("#1F77B4E5",'#FF7F0EE5')
P2 = DimPlot(subset(sce, orig.ident%in% c("BCON",'B70')), reduction = "umap",
              group.by = "group",
              cols = color2,
              pt.size = 0.1,
              label = F, label.box = FALSE, label.size = 2)
P2 = P2 + theme(panel.border = element_blank(),
                  axis.line=element_blank(),
                  axis.text = element_blank(),
                  axis.ticks = element_blank(),
                  panel.grid = element_blank())+
  theme_dr(xlength = 0.2, ylength = 0.2, 
           arrow = grid::arrow(length = unit(0.05, "inches"), type = "closed"))+
  theme(aspect.ratio = 1 ,panel.grid = element_blank(),
        axis.title.x = element_text(size = 6, hjust = 0.05),
        axis.title.y = element_text(size = 6, hjust = 0.05),
        legend.key.size = unit(0.8,'lines'),title = element_blank())
ggsave(plot = P2, file="group_umap.pdf",width = 5,height = 4)

## 肿瘤亚群组成比例
## Tumor cluster proportions
phe = sce@meta.data
x = phe$group
y = phe$RNA_snn_res.0.5
tbl =  table(x,y)
df = dcast(as.data.frame(tbl),x~y)
ptb = round(100*tbl/rowSums(df[,-1]),2)
df = as.data.frame(ptb)
colnames(df)=c('group','cluster','Percentage')

P3 <- ggplot(df,aes(x=cluster,y=Percentage,fill=group))+
  geom_bar(stat='identity',
           width=0.8,
           position='dodge')+
  scale_fill_manual(values = color2)+
  theme_bw()+
  theme(axis.text.x = element_text(face = "bold",color = "black",hjust=0.5, vjust=0.5,size = 9), 
        plot.title=element_text(face="bold.italic",size="20", color="brown",hjust = 0.5),
        axis.text.y = element_text(face = "bold",color = "black",size = 9) ,
        axis.title = element_text(size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank() #remove border
  ) + 
  scale_y_continuous(limits=c(0,30),expand = c(0,0))+ # start point of x and y axis
  theme(axis.line = element_line(color = "black")) # x & y axis lines

ggsave(plot = P3, "cluster_by_group_barplot.pdf",width = 5,height = 3)

## 肿瘤细胞干性评分
## Tumor stemness scores
# 小鼠干性基因集（115个基因），来源：doi: 10.3390/genes14030745 补充表3
geneupdate <- list(Stemness = c(
  'Phc1', 'Trim28', 'Cdk4', 'Dag1', 'Tead2', 'Ppic', 'Ccnd1', 'Cdkn1c',
  'Hey1', 'Notch1', 'Col18a1', 'Mycn', 'Tspan6', 'Fkbp9', 'Bgn', 'Col4a1',
  'Eif4ebp1', 'Myc', 'Rnf2', 'Tjp1', 'Tnc', 'Zmat3', 'Wdr61', 'Sox2',
  'Gfer', 'Apex1', 'Dnmt3a', 'Smarcad1', 'Rpsa', 'Mcm3', 'Msh2', 'Nek2',
  'Upp1', 'Ercc5', 'Zscan21', 'Impdh2', 'Lage3', 'Dctpp1', 'Mrpl45', '2700060E02Rik',
  'Serpinh1', 'F2r', 'Bax', 'Bmp4', 'Cdk1', 'Cdkn1a', 'Dll1', 'Hspd1',
  'Id1', 'Itgb1', 'Smad7', 'Pbx1', 'Sin3a', 'Trp53', 'Chek2', 'Ccnb1',
  'Pou5f1', 'Marcksl1', 'Ctr9', 'Nr0b1', 'Chek1', 'Cdk2ap1', 'Gab1', 'Gart',
  'Gsta4', 'Hells', 'Igfbp2', 'Itga6', 'Ktn1', 'Mcm2', 'Mcm4', 'Mybl2',
  'Myef2', 'Plk1', 'Rnps1', 'Polr1c', 'Srsf3', 'Eftud2', 'Dtymk', 'Ttk',
  'Wbp5', 'Zfx', 'Mpdu1', 'Shroom3', 'Pttg1', 'Eif3d', 'Rnf138', 'Nme4',
  'Pno1', 'Ddx18', 'Mrps18b', 'Cdt1', 'Wfdc2', 'Ppa1', 'Wdr55', 'Cad',
  'Dph5', 'St13', 'Ddit4', 'Dusp9', 'Eci2', 'Nme2', 'Pkd2', 'Prpsap1',
  'Rcn1', 'Srsf6', 'Crtap', 'Tbrg1', 'Sfr1', 'Sh3d19', 'Smad1', 'Sox3',
  'Krtcap2', 'Acot1', 'Fzd2'
))
Idents(sce) = sce$RNA_snn_res.0.5
scores = AddModuleScore(sce, features = geneupdate, name = 'stemness')
P4 <- VlnPlot(scores, features = 'stemness1', cols = color, pt.size = 0) +
  ggtitle('Stemness Score')
ggsave(plot = P4, 'Stemness Score.pdf', width = 5.5, height = 5)

## CytoTRACE分化潜能评估
## Differentiation potential inferred by CytoTRACE
dir.create('CytoTRACE', showWarnings = FALSE)
setwd('CytoTRACE')

load('../subtumor_combine.Rdata')
table(sce.all.int$RNA_snn_res.0.5)
sce <- sce.all.int
table(sce@active.ident)
pbmc3k.final <- sce

# 提取表型文件
phe <- pbmc3k.final$RNA_snn_res.0.5
phe = as.character(phe)
names(phe) <- rownames(pbmc3k.final@meta.data)
# 提取表达矩阵
mat_3k <- as.matrix(pbmc3k.final@assays$RNA@counts)
results <- CytoTRACE(mat = mat_3k)
plotCytoGenes(results, numOfGenes = 10)
# 使用seurat umap结
# 来源https://github.com/EskelandLab/scNeuronaldiff/blob/main/neurodiff_d0_d20_scRNAseq_sctransform.Rmd#L1164
cyto_umap <- pbmc3k.final@reductions$umap@cell.embeddings
plotCytoTRACE(results, phenotype = phe, emb = cyto_umap) 

setwd('../')

## irGSEA通路评分及ssGSEA热图
## irGSEA pathway scores and ssGSEA heatmap
dir.create('irGSEA', showWarnings = FALSE)
setwd('irGSEA')
load('../subtumor_combine.Rdata')
table(sce.all.int$RNA_snn_res.0.5)
sce <- sce.all.int

# Calculate enrichment score
sce <- irGSEA.score(object = sce, assay = "RNA", 
                    slot = "data", seeds = 123, ncores = 1,
                    min.cells = 3, min.feature = 0,
                    custom = F, geneset = NULL, msigdb = T, 
                    species = "Mus musculus", category = "H",  
                    subcategory = NULL, geneid = "symbol",
                    method = c("AUCell", "UCell", "singscore", 
                               "ssgsea"),
                    aucell.MaxRank = NULL, ucell.MaxRank = NULL, 
                    kcdf = 'Gaussian')

# Create a list for all results
result.dge <- irGSEA.integrate(object = sce, 
                               group.by = "RNA_snn_res.0.5",
                               metadata = NULL, col.name = NULL,
                               method = c("AUCell","UCell","singscore",
                                          "ssgsea"))

# Visualization

# 1. heatmap  method = ssgsea

P6 <- irGSEA.heatmap(object = result.dge, 
                                      method = "ssgsea",
                                      top = 50, 
                                      show.geneset = NULL,
                                      cluster_rows = FALSE,
                                      cluster.color = color)
ggsave(plot = P6, file="irGSEA_heatmap.pdf",width = 8,height = 7)

setwd('../')

## DoRothEA转录因子活性推断
## Transcription factor activity inferred by DoRothEA
dir.create('DoRothEA', showWarnings = FALSE)
setwd('DoRothEA')

load('../subtumor_combine.Rdata')
table(sce.all.int$RNA_snn_res.0.5)
sce <- sce.all.int

### 读取小鼠调控网络
### Load mouse regulons
dorothea_regulon_mouse <- get(data("dorothea_mm", package = "dorothea")) #修改为mouse
regulon <- dorothea_regulon_mouse %>%
  dplyr::filter(confidence %in% c("A","B","C"))
### 计算转录因子活性
### Run VIPER
sce <- run_viper(sce, regulon,
                 options = list(method = "scale", minsize = 4, 
                                eset.filter = FALSE, cores = 1,  
                                verbose = FALSE))
### 切换活性矩阵
### Select the activity assay
DefaultAssay(object = sce) <- "dorothea"
table(Idents(sce))

### 筛选差异活性转录因子
### Identify differential transcription factor activity
plan("multisession", workers = 4)
sce.markers <- FindAllMarkers(object = sce, 
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25)
pro='dorothea-markers-for-tumor'
write.csv(sce.markers,file=paste0(pro,'_sce.markers.csv'))
save(sce.markers,file = paste0(pro, '_sce.markers.Rdata'))

sce.markers$pct_diff = sce.markers$pct.1 - sce.markers$pct.2   # 表达比例差（pct.1 - pct.2）
top10 <- sce.markers %>% group_by(cluster) %>% top_n(10, pct_diff)
top10 =top10[top10$pct_diff > 0.1,]
sce <- ScaleData(sce )
P7 <- DoHeatmap(sce,top10$gene,size=3,slot = 'scale.data')

viper_scores_df <- GetAssayData(sce, slot = "scale.data", 
                                assay = "dorothea") %>%
  data.frame(check.names = F) %>%
  t()

### 整理细胞与聚类信息
### Create a data frame containing cells and their clusters
CellsClusters <- data.frame(cell = names(Idents(sce)), 
                            cell_type = as.character(Idents(sce)),
                            check.names = F)

### 整理细胞水平VIPER评分
### Create a data frame of VIPER scores and cell clusters
viper_scores_clusters <- viper_scores_df  %>%
  data.frame() %>% 
  rownames_to_column("cell") %>%
  gather(tf, activity, -cell) %>%
  inner_join(CellsClusters)

### 按细胞群汇总VIPER评分
### Summarize VIPER scores by cell population
summarized_viper_scores <- viper_scores_clusters %>% 
  group_by(tf, cell_type) %>%
  summarise(avg = mean(activity),
            std = sd(activity))

### 筛选高变转录因子
### Select variable transcription factors
highly_variable_tfs <- summarized_viper_scores %>%
  group_by(tf) %>%
  mutate(var = var(avg))  %>%
  ungroup() %>%
  top_n(400, var) %>%
  distinct(tf)

### 整理绘图数据
### Prepare data for plotting
summarized_viper_scores_df <- summarized_viper_scores %>%
  semi_join(highly_variable_tfs, by = "tf") %>%
  dplyr::select(-std) %>%   
  spread(tf, avg) %>%
  data.frame(row.names = 1, check.names = FALSE) 
palette_length = 100
my_color = colorRampPalette(c("Darkblue", "white","red"))(palette_length)

my_breaks <- c(seq(min(summarized_viper_scores_df), 0, 
                   length.out=ceiling(palette_length/2) + 1),
               seq(max(summarized_viper_scores_df)/palette_length, 
                   max(summarized_viper_scores_df), 
                   length.out=floor(palette_length/2)))

P8 <- pheatmap(t(summarized_viper_scores_df),fontsize=10, 
                       fontsize_row = 8, 
                       color=my_color, breaks = my_breaks, 
                       main = "DoRothEA (ABC)", angle_col = 45,
                       treeheight_col = 0,  border_color = NA) 
ggsave(plot = P8$gtable, filename = 'TF_top400_heatmap.pdf', width = 4.8, height = 6)

# 保存文件
save(viper_scores_clusters, summarized_viper_scores, file = 'DoRothEA_subtumor.Rdata')

### 筛选高变转录因子
### Select variable transcription factors
highly_variable_tfs <- summarized_viper_scores %>%
  group_by(tf) %>%
  mutate(var = var(avg))  %>%
  ungroup() %>%
  top_n(270, var) %>%
  distinct(tf)

### 整理绘图数据
### Prepare data for plotting
summarized_viper_scores_df <- summarized_viper_scores %>%
  semi_join(highly_variable_tfs, by = "tf") %>%
  dplyr::select(-std) %>%   
  spread(tf, avg) %>%
  data.frame(row.names = 1, check.names = FALSE) 

my_breaks <- c(seq(min(summarized_viper_scores_df), 0, 
                   length.out=ceiling(palette_length/2) + 1),
               seq(max(summarized_viper_scores_df)/palette_length, 
                   max(summarized_viper_scores_df), 
                   length.out=floor(palette_length/2)))


my_color = colorRampPalette(c("#0072B5FF", "white", "#DC0000FF"))(100)

P9 <- pheatmap(t(summarized_viper_scores_df),fontsize=10, fontsize_row = 8, 
                       color=my_color, breaks = my_breaks, 
                       treeheight_col = 0,  border_color = 'black',angle_col = 0,
                       cluster_cols = F, treeheight_row = 0,
                       legend = TRUE) 
ggsave(plot = P9$gtable, filename = 'TF_top270_heatmap.pdf', width = 4.9, height = 7.2)

setwd('../')

## 肿瘤细胞通讯建模与CSF通路分析（Fig 2I–K相关）
## Tumor cell communication and CSF signaling
# Blog: http://www.bio-info-trainee.com/
# Forum:  http://www.biotrainee.com/thread-1376-1-1.html
 
options(stringsAsFactors = F) 

d='figures-single_cellchat/'
dir.create(d)
setwd(d) 


load('input/step1output.Rdata')
run_CellChat_single_mice <- function(scRNA, pro='single'){
  # Select the analysis group using the pro argument.
  pro <- match.arg(pro, c("single", "combine", "NT", "RT"))
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  d=paste0(pro,'_single_cellchat')
  if (dir.exists(d)) stop("输出目录已存在，请选择新的运行目录")
  if (!dir.create(d)) stop("无法创建输出目录")
  setwd(d) 

  options(stringsAsFactors = FALSE)

  # CellChat要求输入标准化后的表达数据
  data.input <- GetAssayData(scRNA, assay = "RNA", slot = "data")
  identity <- subset(scRNA@meta.data, select = "celltype")
  
  # 创建cellchat对象
  cellchat <- createCellChat(data.input)
  cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
  cellchat <- setIdent(cellchat, ident.use = "labels") 
  groupSize <- as.numeric(table(cellchat@idents)) # 后面有用
  
  # 设置参考数据库
  # 使用小鼠配体–受体数据库。
  CellChatDB <- CellChatDB.mouse  
  # CellChatDB$interaction
  # 使用"Secreted Signaling"用于细胞通讯分析
  # CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
  CellChatDB.use <- CellChatDB
  # 将数据库传递给cellchat对象
  cellchat@DB <- CellChatDB.use 
  
  # 配体-受体分析
  # 提取数据库支持的数据子集
  cellchat <- subsetData(cellchat)
  future::plan("multisession", workers = 4) 
  # 识别过表达基因
  cellchat <- identifyOverExpressedGenes(cellchat)
  # 识别配体-受体对
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # 将配体、受体投射到PPI网络
  cellchat <- projectData(cellchat, PPI.mouse)
  
  # 推测细胞通讯网络
  cellchat <- computeCommunProb(cellchat)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  
  par(mfrow = c(1,2), xpd=TRUE)
  pdf(paste0(pro,"_cell-cell_communication_network_summary.pdf"),
      width = 8,height = 8)
  netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                   weight.scale = T, label.edge= F, 
                   title.name = "Number of interactions")
  netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                   weight.scale = T, label.edge= F, 
                   title.name = "Interaction weights/strength")
  dev.off()
  
  
  # 按照细胞类别拆分
  mat <- cellchat@net$weight
  
  par(mfrow = c(3,4), xpd=TRUE)
  pdf(paste0(pro,"_cell-cell_communication_network_each_cell_group.pdf"),width = 8,height = 8)
  for (i in 1:nrow(mat)) {
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
  }
  dev.off()
  
  
  vertex.receiver = seq(2,5)          #指定靶细胞的索引
  path = cellchat@netP$pathways             #查看富集到的信号通路
  dir.create('each-path')
  setwd('each-path')
  
  # 计算信号网络中心性（netP）
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

  lapply(path , function(type){
    pathways.show <- type             #指定需要展示的通路
    # Hierarchy plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_hierarchy.pdf"),
        width = 1000/100, height = 650/100)
    netVisual_aggregate(cellchat, signaling = pathways.show,  
                        vertex.receiver = vertex.receiver,layout = "hierarchy",
                        vertex.weight = groupSize)
    dev.off()
    # Circle plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_circle.pdf"),
        width = 650/100, height = 600/100)
    netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", vertex.weight = groupSize)
    dev.off()
    # chord plot
    pdf(file = paste0(pro,"_",type,"_sig_pathway_chord.pdf"), 
        width = 650/100, height = 600/100)
    netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", vertex.weight = groupSize)
    dev.off()
    # Heatmap
    pdf(file = paste0(pro,"_",type,"_sig_pathway_heatmap.pdf"),
        width = 650/100, height = 600/100)
    P10 <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
    print(P10)
    dev.off()
    # 计算配体-受体对信号网络的贡献度
    pdf(file = paste0(pro,"_",type,"_sig_pathway_L-R.pdf"), 
        width = 8, height = 6)
    print(  netAnalysis_contribution(cellchat, signaling = pathways.show))
    dev.off()
    
    # 分析细胞在信号网络中角色（netP，表示推断的信号通路的细胞间通讯网络）
    pdf(file = paste0(pro,"_",type,"_sig_pathway_role.pdf"), 
        width = 8, height = 6)
    netAnalysis_signalingRole_network(cellchat, signaling = pathways.show,
                                      width = 10, height = 2.5, font.size = 10)
    dev.off()
    
  })
  
  num_cell <- length(levels(cellchat@idents))
  for (i  in 1:num_cell) {
    
    P11 <- netVisual_bubble(cellchat, sources.use = i, targets.use = 1:length(levels(cellchat@idents)), remove.isolate = FALSE)
    ggsave(plot = P11, file = paste0(pro,"_",i,"_Bubble_plot_LR_signaling_pathways.pdf"), width = 6.5, height = 6)
  }
  
  setwd('../')

  # 细胞通讯模式和信号网络
  
  nPatterns = 5
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
  # river plot
  P12 = netAnalysis_river(cellchat, pattern = "outgoing")
  ggsave(paste0(pro,"_com_pattern_outgoing_river.pdf"), P12, width = 12, height = 6)
  # dot plot
  P13 = netAnalysis_dot(cellchat, pattern = "outgoing",dot.size = 4)
  ggsave(paste0(pro,"_com_pattern_outgoing_dot.pdf"), P13, width = 7, height = 3)
  
  
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", 
                                            k = nPatterns)
  # river plot
  P14 = netAnalysis_river(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_river.pdf"), P14, width = 12, height = 6)
  # dot plot
  P15 = netAnalysis_dot(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_dot.pdf"), P15, width = 9, height = 6)
  
  setwd('../')
  
  save(cellchat, file = paste0(pro,"_cellchat.Rdata"))
   
}


# 分组分析
# sce <- sce.all.int
sce.tumor <- subset(sce.all, ident= c('Tumor cells'))
table(sce.tumor$celltype)
load('../submacro/submac_anno.Rdata')
table(sce.all.int$celltype)
sce.mac <- sce.all.int
sce <- merge(sce.tumor,sce.mac)
table(sce$celltype)
# 增加分组信息
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)


scRNA = sce[, sce$group == 'NT']
run_CellChat_single_mice(scRNA,'NT')
scRNA = sce[, sce$group == 'RT']
run_CellChat_single_mice(scRNA,'RT')

## CSF信号通路展示（5类细胞：Tumor cells, Macrophages, Monocytes, T cells, Neutrophils）
sce.5 <- subset(sce.all, celltype %in% c('Tumor cells','Macrophages','Monocytes','T cells','Neutrophils'))
if (!file.exists('Combine_cellchat.Rdata')) run_CellChat_single_mice(sce.5, 'Combine')
load('Combine_cellchat.Rdata')
pro <- 'Combine'
groupSize <- as.numeric(table(cellchat@idents))
vertex.receiver <- seq(2,5)          #指定靶细胞的索引

type = "CSF"
pathways.show <- type             #指定需要展示的通路
# Hierarchy plot
pdf(file = paste0(pro,"_",type,"_sig_pathway_hierarchy.pdf"),
    width = 1000/100, height = 650/100)
netVisual_aggregate(cellchat, signaling = pathways.show,  
                    vertex.receiver = vertex.receiver,layout = "hierarchy",
                    vertex.weight = groupSize)
dev.off()
# Circle plot
pdf(file = paste0(pro,"_",type,"_sig_pathway_circle.pdf"),
    width = 650/100, height = 600/100)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", vertex.weight = groupSize)
dev.off()
# chord plot
pdf(file = paste0(pro,"_",type,"_sig_pathway_chord.pdf"), 
    width = 650/100, height = 600/100)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", vertex.weight = groupSize)
dev.off()
# Heatmap
pdf(file = paste0(pro,"_",type,"_sig_pathway_heatmap.pdf"),
    width = 650/100, height = 600/100)
P20 <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
print(P20)
dev.off()
# 计算配体-受体对信号网络的贡献度
pdf(file = paste0(pro,"_",type,"_sig_pathway_L-R.pdf"), 
    width = 8, height = 6)
print(  netAnalysis_contribution(cellchat, signaling = pathways.show))
dev.off()

# 分析细胞在信号网络中角色
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
# netP，表示推断的信号通路的细胞间通讯网络
pdf(file = paste0(pro,"_",type,"_sig_pathway_role.pdf"), 
    width = 8, height = 6)
netAnalysis_signalingRole_network(cellchat, signaling = pathways.show,
                                  width = 10, height = 2.5, font.size = 10)
dev.off()


cellchat@idents = factor(cellchat@idents,levels=(c('Macrophages',  ' Monocytes', ' T cells','Neutrophils','Tumor cells')))
P21=netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", 
                       vertex.weight = groupSize)

## CSF相关基因的单细胞表达展示
## Single-cell expression of CSF genes
table(sce.all$celltype)

sce = subset(sce.all, celltype %in% c('Tumor cells','Macrophages','Monocytes','T cells','Neutrophils'))
table(sce$celltype)

siglist <- c('Csf1','Csf1r','Spp1','Cd44','Itgav','Itgb1')
P22 <- VlnPlot(sce,features = siglist, cols = color,
               group.by  = 'celltype',split.by = "celltype",
               flip = T,stack = T)
ggsave(plot = P22, paste0("signaling_vln_new.pdf"),width = 5,height = 5)
P23 <- DotPlot(sce, features = siglist, cols = "RdYlBu")+
  RotatedAxis()
ggsave(plot = P23, paste0("signaling_dotplot.pdf"),width = 5,height = 5)


## 肿瘤细胞单基因表达与统计标注
## Tumor gene expression and statistical annotations
# 肿瘤细胞单基因检验仅使用肿瘤细胞
sce <- subset(sce, celltype == 'Tumor cells')
table(sce$celltype)

# 增加分组信息 ###
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

# source: https://mp.weixin.qq.com/s/FZeFSFz8zSFb2MT9zzo8lg

singlecell_gene_test <- function(SerautObj, 
                                 genes.use, 
                                 group.by=NULL, 
                                 assay = "RNA", 
                                 comp = NULL, 
                                 alpha_start = .05, 
                                 Bonferroni = T,
                                 only_postive =F) {
  p_val.out <- c()
  stat.out <- c()
  condition.out <- c()
  gene.out <- c()
  for (gene in genes.use){
    group1_cellname = rownames(SerautObj@meta.data[SerautObj@meta.data[[group.by]] == comp[1],])
    group1_exp = SerautObj@assays[[assay]]@data[gene, group1_cellname]
    group2_cellname = rownames(SerautObj@meta.data[SerautObj@meta.data[[group.by]] == comp[2],])
    group2_exp = SerautObj@assays[[assay]]@data[gene, group2_cellname]
    # only_postive = TRUE时仅比较表达量大于0的细胞
    if (only_postive){
      group1_exp <- group1_exp[which(group1_exp>0)]
      group2_exp <- group2_exp[which(group2_exp>0)]
    }
    t_out = t.test(group1_exp, group2_exp)
    cond = paste(comp[1], comp[2], sep = "_")
    condition.out <- c(condition.out, cond)
    stat.out <- c(stat.out, t_out[["statistic"]])
    p_val.out <- c(p_val.out, t_out[["p.value"]])
    gene.out <- c(gene.out, gene)
  }

  # 显著性判断与图中星号使用同一组校正p值。
  dfOUT <- data.frame(
    gene = gene.out, condition = condition.out,
    p_val = p_val.out, statistic = stat.out
  )
  # 根据Bonferroni选项设置多重检验校正。
  # 同次调用中的基因检验构成校正家族。
  dfOUT$p_adj <- p.adjust(
    dfOUT$p_val,
    method = if (Bonferroni) "bonferroni" else "none"
  )
  dfOUT$significant <- dfOUT$p_adj < alpha_start
  dfOUT$sig <- as.character(cut(
    dfOUT$p_adj,
    breaks = c(-Inf, 1e-4, 1e-3, 1e-2, .05, Inf),
    labels = c("****", "***", "**", "*", "ns"),
    right = FALSE
  ))

  return(dfOUT)
}

A <- singlecell_gene_test(sce, 
                          genes.use = 'Csf1',
                          group.by = 'group', 
                          comp = c("RT", "NT"))

anno_sig <- A$sig

P24 <- VlnPlot(sce, 
                         # cols = c("#377EB8", "#E41A1C"),
                         cols = c("#1F77B4E5",'#FF7F0EE5'),
                         pt.size = 0,
                         group.by = "group",
                         features = 'Csf1', 
                         ncol = 3, 
                         log = FALSE,
                         combine = FALSE)

for(i in 1:length(P24)) {
  data <- P24[[i]]$data
  colnames(data)[1] <- 'gene'
  P24[[i]] <- P24[[i]] + 
    theme_classic() + 
    theme(axis.text.x = element_text(size = 10,color="black"),
          axis.text.y = element_text(size = 10,color="black"),
          axis.title.y= element_text(size=10,color="black"),
          axis.title.x = element_blank(),
          legend.position='none',plot.title = element_text(hjust = 0.5))+
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))+
    scale_x_discrete(labels = c("NT","RT"))+
    geom_signif(annotations = anno_sig[i],
                y_position = max(data$gene)+0.5,
                xmin = 1,
                xmax = 2,
                tip_length = 0)
}
P25 <- CombinePlots(P24)

ggsave(plot = P25, 'Tumor_CSf1_vln.pdf', width = 5.7, height = 4.4)

