# Figure 1：单细胞分析代码
# Figure 1: Single-cell analysis code
# Created by: Haonan Yang

## 1. 环境设置与依赖
## Environment setup and packages
library(Seurat)
library(harmony)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(stringr)
library(ggsci)
library(patchwork)
library(COSG)
library(celldex)
library(SingleR)
library(paletteer)
library(tidydr)

rm(list=ls())
options(stringsAsFactors = F)

## 2. 导入数据与创建对象
## Data import and object creation
dir='../matrix/'
samples=list.files(dir)
samples

sceList = lapply(samples,function(pro){
  print(pro)
  sce=CreateSeuratObject(counts =  Read10X(file.path(dir,pro) ) ,
                         project =  pro,
                         min.cells = 3,
                         min.features = 200)
  return(sce)
})

names(sceList) = samples
### 2.1 合并样本
### Sample merging
sce.all <- merge(sceList[[1]], y= sceList[-1] ,
                 add.cell.ids =  samples)


## 3. 质量控制
## Quality control
# QC代码基于生信技能树（Bioinfo-skills）修改 | QC code adapted from Bioinfo-skills

### 3.1 定义质控函数
### QC function definition
basic_qc <- function(input_sce) {
  gene_sets <- list(
    percent_mito = grep("^MT-", rownames(input_sce), ignore.case = TRUE, value = TRUE),
    percent_ribo = grep("^Rp[sl]", rownames(input_sce), ignore.case = TRUE, value = TRUE),
    percent_hb = grep("^Hb[^(p)]", rownames(input_sce), ignore.case = TRUE, value = TRUE)
  )
  for (metric in names(gene_sets)) {
    input_sce <- PercentageFeatureSet(input_sce, features = gene_sets[[metric]], col.name = metric)
  }

  # 输出过滤前后的质控分布。
  plot_qc <- function(obj, suffix = "") {
    n_samples <- length(unique(obj$orig.ident))
    p1 <- VlnPlot(obj, group.by = "orig.ident",
                  features = c("nFeature_RNA", "nCount_RNA"), pt.size = 0, ncol = 2) + NoLegend()
    p2 <- VlnPlot(obj, group.by = "orig.ident",
                  features = c("percent_mito", "percent_ribo", "percent_hb"),
                  pt.size = 0, ncol = 3) + NoLegend()
    ggsave(paste0("Vlnplot1", suffix, ".pdf"), p1, width = n_samples/3 + 5, height = 5)
    ggsave(paste0("Vlnplot2", suffix, ".pdf"), p2, width = n_samples/2 + 5, height = 5)
  }
  plot_qc(input_sce)
  p_scatter <- FeatureScatter(input_sce, "nCount_RNA", "nFeature_RNA",
                             group.by = "orig.ident", pt.size = 0.5)
  ggsave("Scatterplot.pdf", p_scatter)

  # 筛选基因和细胞后，依次按线粒体、核糖体和血红蛋白基因比例过滤。
  selected_c <- WhichCells(input_sce, expression = nFeature_RNA > 200 & nFeature_RNA < 6000)
  selected_f <- rownames(input_sce)[Matrix::rowSums(input_sce@assays$RNA@counts > 0) > 3]
  filtered <- subset(input_sce, features = selected_f, cells = selected_c)
  selected_mito <- WhichCells(filtered, expression = percent_mito < 20)
  selected_ribo <- WhichCells(filtered, expression = percent_ribo > 0)
  selected_hb <- WhichCells(filtered, expression = percent_hb < 0.75)
  filtered <- subset(filtered, cells = selected_mito)
  filtered <- subset(filtered, cells = selected_ribo)
  filtered <- subset(filtered, cells = selected_hb)

  # 汇总各样本过滤前后的细胞数量，保留零细胞样本。
  sample_ids <- unique(as.character(input_sce$orig.ident))
  qc_summary <- data.frame(
    sample = sample_ids,
    before = as.integer(table(factor(input_sce$orig.ident, levels = sample_ids))),
    after = as.integer(table(factor(filtered$orig.ident, levels = sample_ids)))
  )
  write.csv(qc_summary, "QC_cell_counts.csv", row.names = FALSE)
  plot_qc(filtered, "_filtered")
  return(filtered)
}

### 3.2 执行质控
### Run quality control
dir.create("./1-QC")
setwd("./1-QC")
sce.all.filt <- basic_qc(sce.all)
setwd("../")

## 4. Harmony整合与聚类
## Harmony integration and clustering

### 4.1 定义整合函数
### Integration function definition
run_harmony <- function(input_sce){
  
  print(dim(input_sce))
  input_sce <- NormalizeData(input_sce, 
                             normalization.method = "LogNormalize",
                             scale.factor = 1e4) 
  input_sce <- FindVariableFeatures(input_sce)
  input_sce <- ScaleData(input_sce)
  input_sce <- RunPCA(input_sce, features = VariableFeatures(object = input_sce))
  seuratObj <- RunHarmony(input_sce, "orig.ident")
  seuratObj <- RunUMAP(seuratObj,  dims = 1:30, 
                       reduction = "harmony")
  
  input_sce=seuratObj
  input_sce <- FindNeighbors(input_sce, reduction = "harmony",
                             dims = 1:30) 
  input_sce.all=input_sce
  
  # 比较不同分辨率的聚类结果。
  for (res in c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5,0.8,1)) {
    input_sce.all=FindClusters(input_sce.all,
                               resolution = res, algorithm = 1)
  }
  
  p1_dim=plot_grid(ncol = 3, DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.01") + 
                     ggtitle("louvain_0.01"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.1") + 
                     ggtitle("louvain_0.1"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.2") + 
                     ggtitle("louvain_0.2"))
  ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_low.pdf",width = 14)
  
  p1_dim=plot_grid(ncol = 3, DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.8") + 
                     ggtitle("louvain_0.8"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.1") + 
                     ggtitle("louvain_1"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.3") + 
                     ggtitle("louvain_0.3"))
  ggsave(plot=p1_dim, filename="Dimplot_diff_resolution_high.pdf",width = 18)
  
  p2_tree=clustree(input_sce.all@meta.data, prefix = "RNA_snn_res.")
  ggsave(plot=p2_tree, filename="Tree_diff_resolution.pdf")
  saveRDS(input_sce.all, "sce.all_int.rds")
  return(input_sce.all)
}

### 4.2 运行整合
### Run integration
dir.create("2-harmony")
setwd("2-harmony")
sce.all.int = run_harmony(sce.all.filt)
setwd('../')

## 降维与细胞聚类
## Dimensionality reduction and cell clustering
### 标记基因集合
### Marker gene sets
gastric_cancer_markers = c('PTPRC', 
                   'MUC2' , 'ITLN1',
                   'FABP1' , 'APOA1',
                   'CEACAM5' , 'CEACAM6',
                   'EPCAM', 'KRT18', 'MUC1',
                   'MUC6' , 'TFF2',
                   'PGA4' , 'PGA3',
                   'MUC5AC' , 'TFF1','CHGA' , 'CHGB') 
Myo=c("Krt17", "Krt14", "Krt5", "Acta2", "Myl9", "Mylk", "Myh11")
Lum=c("Krt19", "Krt18", "Krt8")
Hs=c("Prlr", "Cited1", "Pgr", "Prom1", "Esr1")  
AV=c("Mfge8", "Trf", "Csn3", "Wfdc18", "Elf5", "Ltf")
Lp=c("Kit", "Aldh1a3", "Cd14")
Fib=c("Col1a1", "Col1a2", "Col3a1", "Fn1")
GSE150580_breast_cancer_markers_list =list(
  Myo=Myo,
  Lum=Lum,
  Hs=Hs, 
  AV=AV,
  Lp=Lp,  
  Fib=Fib 
  
) 

# macrophages (Adgre1, Cd14, and Fcgr3),
# cDCs (Xcr1, Flt3, and Ccr7),
# pDCs (Siglech, Clec10a, and Clec12a), 
# monocytes (Ly6c2 and Spn), 
# neutrophils (Csf3r, S100a8, and Cxcl3),
macrophages=c('Adgre1', 'Cd14',  'Fcgr3')
cDCs=c('Xcr1', 'Flt3',  'Ccr7')
pDCs=c('Siglech', 'Clec10a',  'Clec12a')  
monocytes=c('Ly6c2' , 'Spn')
neutrophils=c('Csf3r', 'S100a8',  'Cxcl3') 
SCP1661_meyloids_markers_list =list(
  macrophages=macrophages,
  cDCs=cDCs,
  pDCs=pDCs, 
  monocytes=monocytes,
  neutrophils=neutrophils  
) 
 
lung_epi_markers =  c('TPPP3',"SPRR3","GDPD3","SPRR1A","SPRR2A","RARRES2","TMPRSS11E",
                    "ASCL3","CFTR","FOXI2","1SG20","FOXI1",
                    "SAA4","SAA2","EFHC1","CCDC153","CCDC113","SAA1","CDC20B","FOXJ1",
                    "MYCL","FOXN4","CCNO",
                    "PIGR","BP1","MUC5A","VMO1","SCGB3A1","CYP2A13","CYP2B6","SCGB1A1",
                    "BCAM","KRT15","KRT5","TP63")

myeloids_markers_list1 =list(
  CM=c("TTN","MYH7","MYH6","TNNT2") ,
  EC=c("VWF", "IFI27", "PECAM1","MGP"),
  FB=c("DCN", "C7" ,"LUM","FBLN1","COL1A2"),
  MP=c("CD163", "CCL4", "CXCL8","PTPRC"),
  SMC=c("ACTA2", "CALD1", "MYH11"),
  Tc=c("CD3D","CD3E"),
  DC1 = c( 'Clec9a', 'Xcr1',   'Wdfy4'), 
  DC2 = c('Itgax', 'Sirpa',   'Cd209a'), 
  mregDCs= c('Ccr7', 'Cd80', 'Cd200',   'Cd247') ,
  hypoxia=c('Hif1a', 'Slc2a1', 'Vegfa', 'Hmox1', 
            'Bnip3', 'Nos2', 'Mmp2', 'Sod3', 
            'Cited2', 'Ldha'),
  peric=c("ABCC9","PDGFRB","RGS5")
)

myeloids_markers_list2 = list(pDC = c("CLEC4C","IRF7","TCF4","GZMB"),
                      cDC1 = c("XCR1","CLNK","CLEC9A"),
                      cDC2 = c("FCER1A","HLA-DPB1","HLA-DQB1","CD1E","CD1C","CLEC10A","HLA-DQA2"),
                      DC3 = c("CCL19","LAMP3","IDO1","IDO2","LAD1","FSCN1","CCR7","LY75","CCL22","CD40","BIRC3","NFKB2"),
                      Macrophages = c("APOC1","HLA-DRB5","C1QA","C1QB"),
                      RTMs = c("THBS1"),#Resident tissue macrophages
                      Lam = c("APOE"),#Lipid associated macrophages
                      Monocytes = c("LYZ","HLA-DRB1","TIMP1","S100A11","CXCL8","IL1B","PTGS2","S100A9","S100A8","MMP19"),
                      Mono_C = c('CD14'),#Mono_CD14
                      Mono_F = c('FCGR3A'),#Mono_FCGR3A
                      Mast = c('TPSAB1' , 'TPSB2'))

Tcells_markers = c('PTPRC', 'CD3D', 'CD3E', 'CD4','CD8A',
                   'CCR7', 'SELL' , 'TCF7','CXCR6' , 'ITGA1',
                   'FOXP3', 'IL2RA',  'CTLA4','GZMB', 'GZMK','CCL5',
                   'IFNG', 'CCL4', 'CCL3' ,
                   'PRF1' , 'NKG7') 
# CD4 T细胞标记。
CD4_markers_list =list(
  Tc=c("CD3D","CD3E"),
  CD4=c("CD4" ),
  Treg=c("TNFRSF4","BATF","TNFRSF18","FOXP3","IL2RA","IKZF2"),
  naive=c("CCR7","SELL","CD5"),
  Tfh=c("CXCR5","BCL6","ICA1","TOX","TOX2","IL6ST"),#滤泡辅助性T细胞
  ILC=c("TNFRSF25","KRT81","LST1","AREG","LTB","CD69")
) 

# CD8 T细胞标记。
CD8_markers_list1 =list(
  CD8=c("CD8A","CD8B"),
  TN_TCM=c("CCR7","SELL","TCF7","LEF1"),
  TEM=c("GZMK"  ),
  TEFF=c("TBX21","FCGR3A","FGFBP2"),
  TRM=c("XCL1","XCL2","ITGAE","CD69"),
  IEL_T = c("TMIGD2"),
  yT1c=c("GNLY","PTGDS","GZMB","TRDC"),
  yT2c=c("TMN1","HMGB2","TYMS"),
  MAIT_T = c("SLC4A10")
) 
CD8_markers_list2 =list(
  CD8T=c("CD8A","CD8B"),
  MAIT=c("ZBTB16","NCR3","RORA"),
  ExhaustedCD8T=c("LAG3","TIGIT","PDCD1","HAVCR2","CTLA4"),
  EffMemoryCD8=c("EOMES","ITM2C"),
  Resting_NK=c("XCL1","XCL2","KLRC1"),
  Cytotoxic_NK=c("CX3CR1","FGFBP2","FCGR3A","KLRD1"),
  Pre_exhausted=c("IFNG","PRF1","GNLY","GZMA","NKG7","GZMK")
)
 
cd4_and_cd8T_markers_list  =list( 
  naive=c("CCR7","SELL","TCF7","IL7R","CD27","CD28","LEF1","S1PR1"),
  CD8Trm=c("XCL1","XCL2","MYADM"),
  NKTc=c("GNLY","GZMA"), 
  Tfh=c("CXCR5","BCL6","ICA1","TOX","TOX2","IL6ST"),
  th17=c("IL17A","KLRB1","CCL20","ANKRD28","IL23R","RORC","FURIN","CCR6","CAPG","IL22"),
  CD8Tem=c("CXCR4","GZMH","CD44","GZMK"),
  Treg=c("FOXP3","IL2RA","TNFRSF18","IKZF2"),
  MAIT=c("KLRB1","ZBTB16","NCR3","RORA"),
  yT1c=c("GNLY","PTGDS","GZMB","TRDC"),
  yT2c=c("TMN1","HMGB2","TYMS"),
  yt=c("TRGV9","TRDV2")
) 

# CD20 (MS4A1)表达于除plasma B 之外的所有B，很关键的区分naive 和plasma的marker
# SDC1 = CD138 plasma B （接受抗原，可表达抗体） 
Bcels_markers_list = list(
  All = c('MS4A1','SDC1','CD27','CD38','CD19', 'CD79A'),
  GC_B = c('IL4R','TCL1A','LRMP','SUGCT'),
  IGA_plasm_B= c ( 'IGHA1'), 
  IGG_plasm_B= c ( 'IGHG1')
)  

Hepatic_stellate_markers_list =list(
  qHSC=c("Lrat","Ecm1","Angptl6","Vipr1" ),
  S1=c("Ccl2" ,"Cxcl10" ,"Cxcl1" ,"Ccl7" ),
  S2=c("Acta2" ,"Tpm1" ,"Vim" ,"Tagln","Tnc","Tpm2"),
  S3=c("Col1a1","Col1a2","Col3a1" ,"Lox","Lum" )
)
  
# arteries (HEY1, IGFBP3), capillaries (CD36, CA4), veins (ACKR1) and
# lymphatic ECs (LECs; CCL21, PROX1). 
stromal_markers = c('TEK',"PTPRC","EPCAM","PDPN",
                   "PECAM1",'PDGFRB',"PLVAP",'PROX1','ACKR1','CA4','HEY1',
                   'CSPG4','GJB2', 'RGS5','ITGA7',
                   'ACTA2','RBP1','CD36', 
                   'ADGRE5','COL11A1','FGF7', 'MME') 

last_markers = c('PTPRC', 'CD3D', 'CD3E', 'CD4','CD8A',
                   'CD19', 'CD79A', 'MS4A1' ,
                   'IGHG1', 'MZB1', 'SDC1',
                   'CD68', 'CD163', 'CD14', 
                   'TPSAB1' , 'TPSB2',  # mast cells,
                   'RCVRN','FPR1' , 'ITGAM' ,
                   'C1QA',  'C1QB',  # mac
                   'S100A9', 'S100A8', 'MMP19',# monocyte
                   'FCGR3A',
                   'LAMP3', 'IDO1','IDO2',## DC3 
                   'CD1E','CD1C', # DC2
                   'KLRB1','NCR1', # NK 
                   'FGF7','MME', 'ACTA2', ## human  fibo 
                 'GJB2', 'RGS5',
                   'DCN', 'LUM',  'GSN' , ## mouse PDAC fibo 
                   'MKI67' , 'TOP2A', 
                   'PECAM1', 'VWF',  ## endo 
                 "PLVAP",'PROX1','ACKR1','CA4','HEY1',
                   'EPCAM' , 'KRT19','KRT7', # epi 
                   'FYXD2', 'TM4SF4', 'ANXA4',# cholangiocytes
                   'APOC3', 'FABP1',  'APOA1',  # hepatocytes
                   'Serpina1c',
                   'PROM1', 'ALDH1A1' )


markers = c('gastric_cancer_markers','lung_epi_markers',
            'Tcells_markers',
            'stromal_markers', 
            'last_markers' )
markers_list <- c(
  'GSE150580_breast_cancer_markers_list' ,
  'SCP1661_meyloids_markers_list' ,
  'myeloids_markers_list1' ,
  'myeloids_markers_list2' ,
  'CD4_markers_list' ,
  'CD8_markers_list1' ,
  'CD8_markers_list2' ,
  'cd4_and_cd8T_markers_list'   ,
  'Bcels_markers_list' ,
  'Hepatic_stellate_markers_list' 
)

dir.create('3-Clusters')
setwd('3-Clusters')
sel.clust = "RNA_snn_res.0.8"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 


lapply(markers, function(x){
  genes_to_check=str_to_title(get(x)) 
  DotPlot(sce.all.int , features = genes_to_check )  + 
    coord_flip() + 
    theme(axis.text.x=element_text(angle=45,hjust = 1))
  
  h=length( genes_to_check )/6+3
  ggsave(paste('check_for_',x,'.pdf'),height = h)
})
lapply(markers_list, function(x){
  
  genes_to_check = lapply(get(x), str_to_title)
  dup=names(table(unlist(genes_to_check)))[table(unlist(genes_to_check))>1]
  genes_to_check = lapply(genes_to_check, function(x) x[!x %in% dup])
  
  DotPlot(sce.all.int , features = genes_to_check )  + 
    # coord_flip() + 
    theme(axis.text.x=element_text(angle=45,hjust = 1))
  
  w=length( unique(unlist(genes_to_check)) )/5+6
  ggsave(paste('check_for_',x,'.pdf'),width  = w)
})

last_markers_to_check <- str_to_title(last_markers)

## 聚类标记基因可视化
## Cluster marker visualization
p_umap = DimPlot(sce.all.int, reduction = "umap", label = T, repel = T)
p_all_markers = DotPlot(sce.all.int , features = last_markers_to_check )  + 
  coord_flip() + 
  theme(axis.text.x=element_text(angle=45,hjust = 1)) 
p_all_markers+p_umap
h=length( last_markers_to_check )/6+3
w=length( unique( Idents(sce.all.int)) )/5+10
ggsave(paste('last_markers_and_umap.pdf'),width  = w,height = h)

## COSG标记基因筛选
## Marker identification with COSG
marker_cosg <- cosg(
  sce.all.int,
  groups='all',
  assay='RNA',
  slot='data',
  mu=1,
  n_genes_user=100)

save(marker_cosg, file = 'marker_cosg.Rdata')

## SingleR参考注释
## Reference-based annotation with SingleR

sce.all <- sce.all.int
DefaultAssay(sce.all) <- "RNA"


ref <- celldex::MouseRNAseqData() # 使用小鼠参考数据。
#ref <- celldex::ImmGenData()
pred.scRNA <- SingleR(test = sce.all@assays$RNA@data, 
                      ref = ref,
                      labels = ref$label.main, 
                      clusters = sce.all@active.ident)
plotScoreHeatmap(pred.scRNA, clusters=pred.scRNA@rownames, fontsize.row = 9,show_colnames = T)

## 合并细胞注释
## Assign predicted cell labels
new.cluster.ids <- pred.scRNA$pruned.labels
names(new.cluster.ids) <- levels(sce.all)
sce.all <- RenameIdents(sce.all,new.cluster.ids)
UMAPPlot(object = sce.all, pt.size = 0.5, label = TRUE)

## 整合经典标记与SingleR结果
## Manual annotation using canonical markers and SingleR
new.cluster.ids <- pred.scRNA$pruned.labels
new.cluster.ids <- gsub('Fibroblasts', 'Tumor cells',new.cluster.ids)
new.cluster.ids <- gsub('Granulocytes', 'Neutrophils',new.cluster.ids)
new.cluster.ids <- gsub('NK cells', 'T cells',new.cluster.ids)
new.cluster.ids[19] <- c('Fibroblasts')
names(new.cluster.ids) <- levels(sce.all)
sce.all <- RenameIdents(sce.all,new.cluster.ids)
UMAPPlot(object = sce.all, pt.size = 0.5, label = TRUE)

sce.all$celltype <- sce.all@active.ident
table(sce.all$celltype)

## 保存全局注释对象（保存至项目根目录，供后续Figure读取）
## Save the annotated object to the project root
save(sce.all, file = "../step1output.Rdata")

## 全局UMAP及基因特征图
## Global UMAP and gene expression plots

sce = sce.all
table(sce@active.ident) 
table(sce$celltype)

## 设置NT与RT分组
## Assign NT and RT groups
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

## 按细胞类型展示UMAP
## UMAP by cell type
color <- c(paletteer_d(`"ggsci::nrc_npg"`))   # 设置绘图配色。

Idents(sce) = sce$celltype
p11 = DimPlot(sce, reduction = "umap", 
              #group.by = "celltype",
              cols = color,
              pt.size = 0.01,
              label = F)
p11 = p11 + theme(panel.border = element_blank(),
                  axis.line=element_blank(),
                  axis.text = element_blank(),
                  axis.ticks = element_blank(),
                  panel.grid = element_blank(),
                  title = element_blank()
)+theme_dr(xlength = 0.2, ylength = 0.2, 
           arrow = grid::arrow(length = unit(0.05, "inches"), type = "closed"))+
  theme(aspect.ratio = 1 ,panel.grid = element_blank(),
        axis.title.x = element_text(size = 6, hjust = 0.05),
        axis.title.y = element_text(size = 6, hjust = 0.05))
ggsave(file="celltype_umap.pdf",width = 5,height = 4)

## 按聚类展示UMAP
## UMAP by cluster
Idents(sce) = sce$RNA_snn_res.0.8
colorpro = colorRampPalette(pal_npg('nrc',alpha = 1)(10))(nlevels(Idents(sce)))
p12 = DimPlot(sce, reduction = "umap",
              #group.by = "celltype",
              cols = colorpro,
              pt.size = 0.1,
              label = T, label.box = FALSE, label.size = 2)
p12 = p12 + theme(panel.border = element_blank(),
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
ggsave(file="dimplot_cluster_umap.pdf",width = 5,height = 4)

## 细胞类型组成比例
## Cell-type proportions
table(sce@meta.data$group)# 查看各组细胞数。
table(Idents(sce), sce@meta.data$group)# 查看各组细胞群数量。
Cellratio <- prop.table(table(Idents(sce), sce@meta.data$group), margin = 2)# 计算各组细胞群比例。
Cellratio <- as.data.frame(Cellratio)

ggplot(Cellratio) +
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7)+
  theme_bw()+
  scale_fill_npg()+
  labs(x='Group',y = 'Ratio')+
  theme(panel.border = element_rect(linewidth = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5,'cm')
  )
ggsave('cellratio_barplot.pdf', height = 3, width = 4)

## 细胞群标记基因筛选
## Cell-type marker identification
Idents(sce) <- sce$celltype
future::plan("multisession", workers = 4) # 设置并行任务。
scemarkers <- FindAllMarkers(sce, only.pos = T, min.pct = 0.25, logfc.threshold = 0.5, verbose = T)
mks <- scemarkers %>% group_by(cluster) %>% top_n(n=5, wt=avg_log2FC)
g <- mks$gene
pdf("Seurat_top5_dotplot.pdf", width = 16) 
DotPlot(sce, features = g, cols = "RdYlBu")+ RotatedAxis()
dev.off()
### 保存标记基因
### Save marker results
save(scemarkers, file = "markers_seurat.Rdata")

## 经典标记基因表达图
## Canonical marker expression
pdf('fig-FeaturePlot-Ptprc.pdf',width = 8,height = 5)
genelist= c('Myc','Ptprc','Cd68','Nkg7','Retnlg','Mcam')
FeaturePlot(sce,features = genelist ,ncol = 3,order = T,raster = T, pt.size = 2) & 
  theme(plot.title = element_text(size=12),
        axis.title = element_text(size=10),
        axis.text = element_text(size=10)) & 
  scale_colour_continuous(low = 'lightgrey',high = 'red') & 
  theme(legend.key.size = unit(0.4, "cm"),legend.text = element_text(size = 7))
dev.off()

