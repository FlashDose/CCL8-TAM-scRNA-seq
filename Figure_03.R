# Figure 3：髓系细胞特征与拟时序
# Figure 3: Myeloid cell states and trajectories
# Created by: Haonan Yang

## 环境设置与依赖
## Environment setup and packages
library(celldex)
library(SingleR)
library(GSVA)
library(pheatmap)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(stringr)
library(ggsci)
library(patchwork)
library(ggpubr)
library(RColorBrewer)
library(tidydr)
library(future)
library(paletteer)
library(COSG)
library(sur)
library(reshape2)
library(scRNAtoolVis)
library(scales)
library(clusterProfiler)
library(dorothea)
library(tidyverse)
library(viper)
library(monocle)
library(harmony)
library(dplyr)

## 1. 髓系细胞预处理与整合
## 1. Myeloid cell preprocessing and integration

options(stringsAsFactors = F) 

### 导入数据并提取细胞亚群
### Import data and subset cells

load('../step1output.Rdata')
table(sce.all$celltype)
sce.mac <- subset(sce.all, ident = c('Macrophages','Monocytes','Dendritic cells'))
table(sce.mac$celltype)
sce.all <- sce.mac

### 质量控制
### Quality control
# 保留200 < nFeature_RNA < 6000的细胞，以及在超过3个细胞中检出的基因。
# 依次保留percent_mito < 20、percent_ribo > 0、percent_hb < 1的细胞；比例单位为%。
dir.create("./1-QC")
setwd("./1-QC")
# QC代码基于生信技能树修改。
basic_qc <- function(input_sce){
  #计算线粒体基因比例
  mito_genes=rownames(input_sce)[grep("^MT-", rownames(input_sce),ignore.case = T)] 

  #input_sce=PercentageFeatureSet(input_sce, "^MT-", col.name = "percent_mito")
  input_sce=PercentageFeatureSet(input_sce, features = mito_genes, col.name = "percent_mito")

  #计算核糖体基因比例
  ribo_genes=rownames(input_sce)[grep("^Rp[sl]", rownames(input_sce),ignore.case = T)]

  input_sce=PercentageFeatureSet(input_sce,  features = ribo_genes, col.name = "percent_ribo")

  # 计算血红蛋白基因表达比例。
  Hb_genes=rownames(input_sce)[grep("^Hb[^(p)]", rownames(input_sce),ignore.case = T)]

  input_sce=PercentageFeatureSet(input_sce,  features = Hb_genes,col.name = "percent_hb")

  #可视化细胞的上述比例情况
  feats <- c("nFeature_RNA", "nCount_RNA")
  P1=VlnPlot(input_sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
    NoLegend()
  w=length(unique(input_sce$orig.ident))/3+5
  ggsave(filename="Vlnplot1.pdf",plot=P1,width = w,height = 5)
  
  feats <- c("percent_mito", "percent_ribo", "percent_hb")
  P2=VlnPlot(input_sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3, same.y.lims=T) + 
    scale_y_continuous(breaks=seq(0, 100, 5)) +
    NoLegend()
  w=length(unique(input_sce$orig.ident))/2+5
  ggsave(filename="Vlnplot2.pdf",plot=P2,width = w,height = 5)
  
  P3=FeatureScatter(input_sce, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5)
  ggsave(filename="Scatterplot.pdf",plot=P3)
  
  #根据上述指标，过滤低质量细胞/基因
  #过滤指标1:最少表达基因数的细胞&最少表达细胞数的基因
  selected_c <- WhichCells(input_sce, expression = nFeature_RNA > 200 & nFeature_RNA < 6000)
  selected_f <- rownames(input_sce)[Matrix::rowSums(input_sce@assays$RNA@counts > 0 ) > 3]
  input_sce.filt <- subset(input_sce, features = selected_f, cells = selected_c)

  C=subset(input_sce.filt,downsample=100)@assays$RNA@counts

  C=Matrix::t(Matrix::t(C)/Matrix::colSums(C)) * 100

  most_expressed <- order(apply(C, 1, median), decreasing = T)[50:1]
  
  pdf("TOP50_most_expressed_gene.pdf",width=14)
  boxplot(as.matrix(Matrix::t(C[most_expressed, ])),
          cex = 0.1, las = 1, 
          xlab = "% total count per cell", 
          col = (scales::hue_pal())(50)[50:1], 
          horizontal = TRUE)
  dev.off()
  rm(C)
  
  # 按线粒体、核糖体和血红蛋白基因表达比例过滤细胞。
  selected_mito <- WhichCells(input_sce.filt, expression = percent_mito < 20)
  selected_ribo <- WhichCells(input_sce.filt, expression = percent_ribo > 0)
  selected_hb <- WhichCells(input_sce.filt, expression = percent_hb < 1 )

  input_sce.filt <- subset(input_sce.filt, cells = selected_mito)
  input_sce.filt <- subset(input_sce.filt, cells = selected_ribo)
  input_sce.filt <- subset(input_sce.filt, cells = selected_hb)

  #可视化过滤后的情况
  feats <- c("nFeature_RNA", "nCount_RNA")
  P4=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 2) + 
    NoLegend()
  w=length(unique(input_sce.filt$orig.ident))/3+5
  ggsave(filename="Vlnplot1_filtered.pdf",plot=P4,width = w,height = 5)
  
  feats <- c("percent_mito", "percent_ribo", "percent_hb")
  P5=VlnPlot(input_sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 3) + 
    NoLegend()
  w=length(unique(input_sce.filt$orig.ident))/2+5
  ggsave(filename="Vlnplot2_filtered.pdf",plot=P5,width = w,height = 5) 
  return(input_sce.filt) 
  
}

sce.all.filt = basic_qc(sce.all)
print(dim(sce.all))
print(dim(sce.all.filt))
setwd('../')

### 髓系子集的Harmony整合与聚类
### Harmony integration and clustering of the myeloid subset
# 在髓系子集上重新归一化、选择高变基因并计算PCA，按orig.ident运行Harmony。
dir.create("2-harmony")
setwd("2-harmony")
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
  
  #设置不同的分辨率，观察分群效果(选择哪一个？)
  for (res in c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5,0.8,1)) {
    input_sce.all=FindClusters(input_sce.all, #graph.name = "CCA_snn", 
                               resolution = res, algorithm = 1)
  }
  P6=plot_grid(ncol = 3, DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.01") + 
                     ggtitle("louvain_0.01"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.1") + 
                     ggtitle("louvain_0.1"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.2") + 
                     ggtitle("louvain_0.2"))
  ggsave(plot=P6, filename="Dimplot_diff_resolution_low.pdf",width = 14)
  
  P6=plot_grid(ncol = 3, DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.8") + 
                     ggtitle("louvain_0.8"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.1") + 
                     ggtitle("louvain_1"), DimPlot(input_sce.all, reduction = "umap", group.by = "RNA_snn_res.0.3") + 
                     ggtitle("louvain_0.3"))
  ggsave(plot=P6, filename="Dimplot_diff_resolution_high.pdf",width = 18)
  
  P7=clustree(input_sce.all@meta.data, prefix = "RNA_snn_res.")
  ggsave(plot=P7, filename="Tree_diff_resolution.pdf")
  saveRDS(input_sce.all, "sce.all_int.rds")
  return(input_sce.all)
  
}

# 默认 ScaleData 没有添加"nCount_RNA", "nFeature_RNA"
sce.all.int = run_harmony(sce.all.filt)
setwd('../')

## 2. 标记基因检查与细胞亚群注释
## 2. Marker inspection and cell population annotation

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

### 0.8分辨率聚类的标记基因检查
### Marker inspection at clustering resolution 0.8
table(Idents(sce.all.int))
table(sce.all.int$seurat_clusters)
table(sce.all.int$RNA_snn_res.0.1) 
table(sce.all.int$RNA_snn_res.0.8) 

dir.create('check-by-0.8')
setwd('check-by-0.8')
sel.clust = "RNA_snn_res.0.8"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 

P8=DimPlot(sce.all.int, reduction = "umap",label = T,repel = T) 

 lapply(markers, function(x){
   #x=markers[1]
   genes_to_check=str_to_title(get(x)) 
   DotPlot(sce.all.int , features = genes_to_check )  + 
     coord_flip() + 
     theme(axis.text.x=element_text(angle=45,hjust = 1))
   
   h=length( genes_to_check )/6+3
   ggsave(paste('check_for_',x,'.pdf'),height = h)
 })
 lapply(markers_list, function(x){
   # x=markers_list[1]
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

P9 = DotPlot(sce.all.int , features = last_markers_to_check )  + 
coord_flip() + 
theme(axis.text.x=element_text(angle=45,hjust = 1)) 
P9+P8
h=length( last_markers_to_check )/6+3
w=length( unique( Idents(sce.all.int)) )/5+10
ggsave(paste('last_markers_and_umap.pdf'),width  = w,height = h)

pro = 'qc-'
#可视化细胞的上述比例情况
feats <- c("nFeature_RNA", "nCount_RNA")
P1=VlnPlot(sce.all.int , features = feats, pt.size = 0, ncol = 2) + 
NoLegend()
w=length(unique(sce.all.int$orig.ident))/3+5
ggsave(filename=paste0(pro,"Vlnplot1.pdf"),plot=P1,width = w,height = 5)

feats <- c("percent_mito", "percent_ribo", "percent_hb")
P2=VlnPlot(sce.all.int,  features = feats, pt.size = 0, ncol = 3, same.y.lims=T) + 
scale_y_continuous(breaks=seq(0, 100, 5)) +
NoLegend()
w=length(unique(sce.all.int$orig.ident))/2+5
ggsave(filename=paste0(pro,"Vlnplot2.pdf"),plot=P2,width = w,height = 5)

P3=FeatureScatter(sce.all.int , "nCount_RNA", "nFeature_RNA", 
                pt.size = 0.5)
ggsave(filename=paste0(pro,"Scatterplot.pdf"),plot=P3)

marker_cosg <- cosg(
sce.all.int,
groups='all',
assay='RNA',
slot='data',
mu=1,
n_genes_user=100)

save(marker_cosg,file = paste0(pro,'_marker_cosg.Rdata'))

# 检查COSG筛选的前10个标记基因。

top_10 <- unique(as.character(apply(marker_cosg$names,2,head,10)))
width <- 15+0.5*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_10)

sce.Scale <- ScaleData(sce.all.int ,features =  top_10  )  

DoHeatmap(  sce.Scale , top_10 , 
          size=3)

ggsave(filename=paste0(pro,'DoHeatmap_check_top10_markers_by_clusters.pdf') ,
     # limitsize = FALSE,
     units = "cm",width=width,height=height)
width <- 8+0.6*length(unique(Idents(sce.all.int)))
height <- 8+0.2*length(top_10)
DotPlot(sce.all.int, features = top_10 ,
      assay='RNA'  )  + coord_flip() +FontSize(y.text = 4)
ggsave(paste0(pro,'DotPlot_check_top10_markers_by_clusters.pdf'),
     units = "cm",width=width,height=height)

# 检查COSG筛选的前3个标记基因。
top_3 <- unique(as.character(apply(marker_cosg$names,2,head,3)))

width <- 15+0.2*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_3)

sce.Scale <- ScaleData(sce.all.int ,features =  top_3  )  

DoHeatmap(  sce.Scale , top_3 , 
          size=3)
ggsave(filename=paste0(pro,'DoHeatmap_check_top3_markers_by_clusters.pdf') ,
     units = "cm",width=width,height=height)

width <- 8+0.2*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_3)
DotPlot(sce.all.int, features = top_3 ,
      assay='RNA'  )  + coord_flip()
ggsave(paste0(pro,'DotPlot_check_top3_markers_by_clusters.pdf'),width=width,height=height)

setwd('../') 


save(sce.all.int, file = "sce_submac_combine.Rdata")

# 检查CSF1,CSF1R
# sce.all.int <- SetIdent(sce.all.int, value = 'RNA_snn_res.0.8')
VlnPlot(sce.all.int, features = c('Csf1','Csf1r','Maf','Ccl8'), pt.size = 0)
DotPlot(sce.all.int, features = c('Csf1','Csf1r','Maf','Ccl8'))  + coord_flip()
FeaturePlot(sce.all.int, features = c('Csf1','Csf1r','Maf','Ccl8'))

### 细胞亚群注释
### Cell population annotation
# 根据标记基因表达进行人工注释。
table(sce.all.int$RNA_snn_res.0.8)

# 注释亚群名称
# 探索性分析：根据Ccl8、Csf1表达检查结果评估去除cluster 8和12，正式分析不去除
# sce.all.int <- subset(sce.all.int, ident = c(8,12), invert = TRUE)
table(sce.all.int@active.ident)
celltype=data.frame(ClusterID=c(0:13),
                    celltype= c(0:13)) 
# 定义细胞亚群        
 
celltype[celltype$ClusterID %in% c(0,2),2]='Mac_Ccl8' 
celltype[celltype$ClusterID %in% c(3),2]='Mac_C1'     #Mac-C1 跟cluster0 相近，但不好定义 
celltype[celltype$ClusterID %in% c(7),2]='Mac_Hig2'         # CD14+ Mono
celltype[celltype$ClusterID %in% c(9),2]='Mac_Cd52'          # 3 Thbs1+ TRM; 2 APOE+ Lam
celltype[celltype$ClusterID %in% c(5),2]='Mac_Cxcl2'
celltype[celltype$ClusterID %in% c(1),2]='Mac_Tgfbi'
celltype[celltype$ClusterID %in% c(11),2]='Mac_Stmn1'
celltype[celltype$ClusterID %in% c(4,6),2]='Mono_Plac8'
celltype[celltype$ClusterID %in% c(10),2]='Mono_Olfm1'
celltype[celltype$ClusterID %in% c(13),2]='DCs'

sce.all.int@meta.data$celltype = "NA"

for(i in 1:nrow(celltype)){
  sce.all.int@meta.data[which(sce.all.int@active.ident == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}

Idents(sce.all.int)=sce.all.int$celltype

table(sce.all.int@active.ident) 

### 注释后的标记基因复核
### Marker validation after annotation
dir.create('check-by-celltype')
setwd('check-by-celltype')

P8=DimPlot(sce.all.int, reduction = "umap",label = T,repel = T) 

   lapply(markers, function(x){
     #x=markers[1]
     genes_to_check=str_to_title(get(x)) 
     DotPlot(sce.all.int , features = genes_to_check )  + 
       coord_flip() + 
       theme(axis.text.x=element_text(angle=45,hjust = 1))
     
     h=length( genes_to_check )/6+3
     ggsave(paste('check_for_',x,'.pdf'),height = h)
   })
   lapply(markers_list, function(x){
     # x=markers_list[1]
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

P9 = DotPlot(sce.all.int , features = last_markers_to_check )  + 
  coord_flip() + 
  theme(axis.text.x=element_text(angle=45,hjust = 1)) 
P9+P8
h=length( last_markers_to_check )/6+3
w=length( unique( Idents(sce.all.int)) )/5+10
ggsave(paste('last_markers_and_umap.pdf'),width  = w,height = h)

pro = 'qc-'
#可视化细胞的上述比例情况
feats <- c("nFeature_RNA", "nCount_RNA")
P1=VlnPlot(sce.all.int , features = feats, pt.size = 0, ncol = 2) + 
  NoLegend()
w=length(unique(sce.all.int$orig.ident))/3+5
ggsave(filename=paste0(pro,"Vlnplot1.pdf"),plot=P1,width = w,height = 5)

feats <- c("percent_mito", "percent_ribo", "percent_hb")
P2=VlnPlot(sce.all.int,  features = feats, pt.size = 0, ncol = 3, same.y.lims=T) + 
  scale_y_continuous(breaks=seq(0, 100, 5)) +
  NoLegend()
w=length(unique(sce.all.int$orig.ident))/2+5
ggsave(filename=paste0(pro,"Vlnplot2.pdf"),plot=P2,width = w,height = 5)

P3=FeatureScatter(sce.all.int , "nCount_RNA", "nFeature_RNA", 
                  pt.size = 0.5)
ggsave(filename=paste0(pro,"Scatterplot.pdf"),plot=P3)

marker_cosg <- cosg(
  sce.all.int,
  groups='all',
  assay='RNA',
  slot='data',
  mu=1,
  n_genes_user=100)

save(marker_cosg,file = paste0(pro,'_marker_cosg.Rdata'))

# 检查COSG筛选的前10个标记基因。

top_10 <- unique(as.character(apply(marker_cosg$names,2,head,10)))
width <- 15+0.5*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_10)

sce.Scale <- ScaleData(sce.all.int ,features =  top_10  )  

DoHeatmap(  sce.Scale , top_10 , 
            size=3)

ggsave(filename=paste0(pro,'DoHeatmap_check_top10_markers_by_clusters.pdf') ,
       # limitsize = FALSE,
       units = "cm",width=width,height=height)
width <- 8+0.6*length(unique(Idents(sce.all.int)))
height <- 8+0.2*length(top_10)
DotPlot(sce.all.int, features = top_10 ,
        assay='RNA'  )  + coord_flip() +FontSize(y.text = 4)
ggsave(paste0(pro,'DotPlot_check_top10_markers_by_clusters.pdf'),
       units = "cm",width=width,height=height)

# 检查COSG筛选的前3个标记基因。
top_3 <- unique(as.character(apply(marker_cosg$names,2,head,3)))

width <- 15+0.2*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_3)

sce.Scale <- ScaleData(sce.all.int ,features =  top_3  )  

DoHeatmap(  sce.Scale , top_3 , 
            size=3)
ggsave(filename=paste0(pro,'DoHeatmap_check_top3_markers_by_clusters.pdf') ,
       units = "cm",width=width,height=height)

width <- 8+0.2*length(unique(Idents(sce.all.int)))
height <- 8+0.1*length(top_3)
DotPlot(sce.all.int, features = top_3 ,
        assay='RNA'  )  + coord_flip()
ggsave(paste0(pro,'DotPlot_check_top3_markers_by_clusters.pdf'),width=width,height=height)

setwd('../') 

phe=sce.all.int@meta.data
save(phe,file = 'phe.Rdata')

pdf('orig.ident-vs-celltype.pdf',height = 7,width =  15)
gplots::balloonplot(table(sce.all.int$celltype,sce.all.int$orig.ident))
dev.off()
 
pdf('orig.ident-vs-RNA_snn_res.0.3.pdf',height = 7,width =  15)
gplots::balloonplot(table(sce.all.int$RNA_snn_res.0.3,sce.all.int$orig.ident))
dev.off()

save(sce.all.int, file = "submac_anno.Rdata")

### SingleR参考注释
### Reference annotation with SingleR

sce.all <- sce.all.int
DefaultAssay(sce.all) <- "RNA"

ref <- celldex::MouseRNAseqData() # Celldex选择Mouse数据库
# ref <- celldex::ImmGenData()
pred.scRNA <- SingleR(test = sce.all@assays$RNA@data, 
                      ref = ref,
                      labels = ref$label.main, 
                      clusters = sce.all@active.ident,
                      check.missing = F)
pred.scRNA$pruned.labels
plotScoreHeatmap(pred.scRNA, clusters=pred.scRNA@rownames, fontsize.row = 9,show_colnames = T)

# 添加注释名字
new.cluster.ids <- pred.scRNA$pruned.labels
names(new.cluster.ids) <- levels(sce.all)
sce.all <- RenameIdents(sce.all,new.cluster.ids)
UMAPPlot(object = sce.all, pt.size = 0.5, label = TRUE)

VlnPlot(sce.all, features = c('Csf1','Csf1r','Maf','Ccl8'), pt.size = 0)

### 免疫标记基因集评分
### Immune marker gene set scoring

load('../pan_immunecell_markers.Rdata')

DimPlot(sce.all.int, label = T)

expr <- AverageExpression(sce.all.int, assays = "RNA", slot = "counts")[[1]]
expr <- expr[rowSums(expr)>0,]  #过滤细胞表达量全为零的基因
expr <- as.matrix(expr)

# 计算GSVA

# 将markers转换为mouse
genemm <- lapply(pancancer_immune_set, str_to_title)
geneset <- genemm

gsva_counts <- gsva(expr=expr, 
                    gset.idx.list=geneset,
                    method = "ssgsea",
                    kcdf= "Poisson" ,#"Gaussian" for logCPM,logRPKM,logTPM, "Poisson" for counts
                    verbose=T, 
                    parallel.sz = parallel::detectCores())#调用所有核

pheatmap(gsva_counts, show_colnames = T, 
         scale = "row",angle_col = "45", fontsize_row = 8,
         cluster_row = T,cluster_col = T, treeheight_col = 0, treeheight_row = 0,
         color = colorRampPalette(c("#2fa1dd", "white", "#f87669"))(50))

## 3. 髓系亚群UMAP、标记基因与细胞组成（Fig 3A–D）
## 3. Myeloid UMAP, markers and cell proportions


dir.create('paper-figures/')
setwd('paper-figures/')

load('../submac_anno.Rdata')
load('../phe.Rdata')
sce =sce.all.int

table(sce@active.ident) 
table(sce$celltype)

# 检查并增加分组信息
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

color <- c(paletteer_d(`"ggsci::nrc_npg"`))   # 设置绘图配色
P10=DimPlot(sce, reduction = "umap",
                # split.by = "orig.ident",
                group.by = "celltype",label = F,pt.size = 0.1,
                cols = color)+
  theme(plot.title = element_text(size=12),
        axis.title = element_text(size=10),
        axis.text = element_text(size=10),
        legend.text = element_text(size=10))
ggsave(P10,filename = "umap_by_celltype_without_label.pdf",
       width = 6,height = 6)

th=theme(axis.text.x = element_text(angle = 45, 
                                    vjust = 0.5, hjust=0.5))  

selected_genes <-  c( 'PECAM1', 'VWF',  ## endo 
                     'DCN', 'LUM',  'GSN' , ##  fibo 
                     "PDPN","PECAM1",'PDGFRB',
                     'CSPG4','GJB2', 'RGS5',
                     'ITGA7',  'ACTA2',
                     'CD3D', 'CD3E', 'CD4','CD8A',  # Tcells 
                     'CD68', 'CD163', 'CD14',  # myeloids  
                     'C1QA',  'C1QB' # mac
) 
selected_genes = unique(str_to_title(selected_genes))
P11 <- DotPlot(sce, features = selected_genes,
             assay='RNA' ,group.by = 'celltype' ) +th

ggsave(plot=P11, filename="check_marker_by_celltype.pdf", 
       width = 9,height = 5)

P12 <- DimPlot(sce, reduction = "umap", group.by = "RNA_snn_res.0.8",label = F, pt.size = 0.1)+  
  theme(legend.key.size = unit(0.02, 'cm')) + theme(plot.title = element_text(size=12),
                                                    axis.title = element_text(size=10),
                                                    axis.text = element_text(size=10),
                                                    legend.text = element_text(size=10))
P13 <- DimPlot(sce, reduction = "umap", group.by = "celltype",label = F,cols = color,repel = T) +
  theme(legend.key.size = unit(0.02, 'cm')) + theme(plot.title = element_text(size=12),
                                                    axis.title = element_text(size=10),
                                                    axis.text = element_text(size=10),
                                                    legend.text = element_text(size=10))
P14 <- DimPlot(sce, reduction = "umap", group.by = "group",label = T,cols = color,repel = T) +
  theme(plot.title = element_text(size=12),
        axis.title = element_text(size=10),
        axis.text = element_text(size=10),
        legend.text = element_text(size=10))

fig1 <- P12|P13|P14
ggsave(fig1,filename = "fig1.pdf",width = 13,height = 5)

P15 <- DimPlot(sce, reduction = "umap", group.by = "celltype",split.by = 'orig.ident',
                 label = F,cols = color) + theme(plot.title = element_text(size=12),
                                                 axis.title = element_text(size=10),
                                                 axis.text = element_text(size=10))

ggsave(P15,filename = "fig2.pdf",width = 12,height = 5)

fig2 <- (P12|P13|P14)/ P15 + plot_layout(heights = c(2:2))
ggsave(fig2,filename = "fig1-2.pdf",width = 13,height = 8)

P16 <- DimPlot(sce, reduction = "umap", group.by = "celltype",split.by = "orig.ident",ncol = length(table(sce$orig.ident))/2 ,label = F,cols = color) 
ggsave(P16,filename = "fig2-2.pdf",width = 8,height = 6)

pro = 'fig3'
cg = c( 'PTPRC', 'CD3D', 'CD3E', 'CD4','CD8A',
        'CCR7', 'SELL' , 'TCF7','CXCR6' , 'ITGA1',
        'FOXP3', 'IL2RA',  'CTLA4','GZMB', 'GZMK','CCL5',
        'IFNG', 'CCL4', 'CCL3' ,
        'PRF1' , 'NKG7',  'KLRB1','NCR1', # NK 
        'CD19', 'CD79A', 'MS4A1' , 
        'CD19', 'CD22', 'TCL1A',  'CD83', #  naive B cells
        'CD38','TNFRSF17','IGHG1','IGHG4', # plasma B cells,
        'IGHG1', 'MZB1', 'SDC1',
        'CD68', 'CD163', 'CD14', 
        'MRC1','MSR1','ITGAE','ITGAM','ITGAX','SIGLEC7', 
        'MAF','APOE','FOLR2','RELB','BST2','BATF3',
        'TPSAB1' , 'TPSB2',  # mast cells,
        'RCVRN','FPR1' , 'ITGAM' ,
        'C1QA',  'C1QB',  # mac
        'S100A9', 'S100A8', 'MMP19',# monocyte
        'FCGR3A','JCHAIN',
        'LAMP3', 'IDO1','IDO2',## DC3 
        'CD1E','CD1C','Cd209a','Clec9a', # DC2
        'FGF7','MME', 'ACTA2', ## fibo 
        'DCN', 'LUM',  'GSN' , ##  fibo 
        'PDGFRB', 'PDGFRA',
        'CSPG4','GJB2', 'RGS5','ITGA7',
        'MKI67' , 'TOP2A', 
        'PECAM1', 'VWF',  ## endo 
        'EPCAM' , 'KRT19',  
        'AGER','SFTPA1','SCGB1A1','KRT17','TPPP3',
        'KRT4','KRT14','KRT8','KRT18',
        'PROM1', 'ALDH1A1' )
cg = unique(str_to_title(cg))

genes_to_check = cg

table(Idents(sce))
# 点图检查标记基因表达
P9=DotPlot(sce, 
                      group.by  = "celltype",
                      features = genes_to_check,
                      scale = T,assay='RNA' ) + coord_flip() + 
  theme(axis.text.x=element_text(angle=45,hjust = 1))
ggplot2::ggsave(paste0(pro,'_all_genes_to_check-DotPlot.pdf'),height = 15,width = 6)

# npg颜色不够，重新增加了一个颜色向量
cpro <- c(paletteer_d("awtools::bpalette"),
           paletteer_d("awtools::a_palette"),
           paletteer_d("awtools::mpalette"))
# 小提琴图检查标记基因表达
P1 <- VlnPlot(sce,features =  selected_genes,group.by  = "celltype",
              flip = T,stack = T,cols = cpro)
P1 + NoLegend()
ggplot2::ggsave(paste0(pro,'_genes_to_check-VlnPlot-heatmap.pdf'),width = 6, height = 8)

sce.Scale <- ScaleData(subset(sce,downsample=100),features =  cg)  
DoHeatmap(sce.Scale,
          features =  selected_genes,
          group.by = "celltype",
          assay = 'RNA', label = T, size = 3)+
  scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))

ggsave(paste0(pro,"_genes_to_check-pheatmap.pdf"))

pro = 'cosg_celltype_'

marker_cosg <- cosg(
  sce,
  groups='all',
  assay='RNA',
  slot='data',
  mu=1,
  n_genes_user=100)

save(marker_cosg,file = paste0(pro,'_marker_cosg.Rdata'))

### 前10个标记基因
### Top 10 marker genes

top_10 <- unique(as.character(apply(marker_cosg$names,2,head,10)))
width <- 15+0.5*length(unique(Idents(sce)))
height <- 8+0.1*length(top_10)

levels(  Idents(sce) )  = 0:length(levels(  Idents(sce) ))
DoHeatmap( subset(sce,downsample=100), top_10 , 
           size=3) + scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))

ggsave(filename=paste0(pro,'DoHeatmap_check_top10_markers_by_clusters.pdf') ,
       # limitsize = FALSE,
       units = "cm",width=width,height=height)
DotPlot(sce, features = top_10 ,
        assay='RNA'  )  + coord_flip() +FontSize(y.text = 4)
ggsave(paste0(pro,'DotPlot_check_top10_markers_by_clusters.pdf'),
       width=12,height=6)

top_5 <- unique(as.character(apply(marker_cosg$names,2,head,5)))
DotPlot(sce, features = top_5 ,
        assay='RNA')  + FontSize(y.text = 10, x.text = 10) + 
  theme(axis.text.x = element_text(angle = 90))
ggsave(paste0(pro,'DotPlot_check_top5_markers_by_clusters.pdf'),
       width=12,height=6)

### 前3个标记基因
### Top 3 marker genes
top_3 <- unique(as.character(apply(marker_cosg$names,2,head,3)))

width <- 15+0.2*length(unique(Idents(sce)))
height <- 8+0.1*length(top_3)

DoHeatmap(subset(sce,downsample=100), top_3 ,
           size=3)+ scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))
ggsave(filename=paste0(pro,'DoHeatmap_check_top3_markers_by_clusters.pdf') ,
       units = "cm",width=width,height=height)

width <- 8+0.2*length(unique(Idents(sce)))
height <- 8+0.1*length(top_3)
DotPlot(sce, features = top_3 ,
        assay='RNA'  )  + coord_flip()
ggsave(paste0(pro,'DotPlot_check_top3_markers_by_clusters.pdf'),width=width,height=height)
 
top_10 <- unique(as.character(apply(marker_cosg$names,2,head,10))) 
sce.Scale <- ScaleData(subset(sce,downsample=100),features =  top_10  )  
table(sce.Scale$celltype)

table(Idents(sce.Scale)) 

ll =  as.list(as.data.frame(apply(marker_cosg$names,2,head,10)))
# ll = ll[ord]
rmg=names(table(unlist(ll))[table(unlist(ll))>1])
ll = lapply(ll, function(x) x[!x %in% rmg])
DoHeatmap(sce.Scale,
          features = unlist(ll),
          group.by = "celltype",
          assay = 'RNA', label = T, size = 3)+
  scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))

ggsave(filename = "fig4-top10-marker_pheatmap.pdf",units = "cm",width = 25,height = 28)

pdf('fig4-compare_sub_top10_by_VlnPlot.pdf')
lapply(names(ll), function(x){
  cg = ll[[x]]
  VlnPlot(sce,features = cg,group.by = "celltype",split.by = "group",flip = T,stack = T,
          split.plot =T )+scale_fill_d3()
  
})
dev.off()

pdf('fig4-FeaturePlot-top10.pdf',width = 8,height = 8)
lapply(names(ll), function(x){
  # x=1
  cg = ll[[x]]
  FeaturePlot(sce,features = cg ,ncol = 3,order = T,raster = T ) & 
    theme(plot.title = element_text(size=12),
          axis.title = element_text(size=10),
          axis.text = element_text(size=10)) & 
    scale_colour_continuous(low = 'lightgrey',high = 'red') 
  
})
dev.off()

P1 <- VlnPlot(sce,features =  unique(unlist(ll)),flip = T,
              stack = T,
              group.by = "celltype",
              split.by = "celltype")+
  scale_color_npg()

ggsave(P1,filename = "fig4_Vlnplot_top10.pdf",width = 8,height = 25)

phe$group <- "NA"
phe[which(phe$orig.ident %in% "BCON"),"group"] <- "NT"
phe[which(phe$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(phe$group,phe$orig.ident)
cal_table = function(x,y,prefix ){
  # x = phe$orig.ident
  # y = phe$celltype

  tbl =  table(x,y)
  pdf(paste0(prefix,'-table.pdf'),width = 10,height = 10)
  gplots::balloonplot( tbl )
  dev.off() 
  df = dcast(as.data.frame(tbl),x~y)
  write.csv(  df ,paste0(prefix,'-table.csv'))
  
  ptb = round(100*tbl/rowSums(df[,-1]),2)
  
  pdf(paste0(prefix,'-percent-table.pdf'),width = 10,height = 10)
  gplots::balloonplot( ptb )
  dev.off()
  write.csv(  dcast(as.data.frame(ptb),x~y) ,paste0(prefix,'-percent-table.csv')) 
  
}
cal_table(phe$orig.ident,phe$celltype,prefix = 'celltype-vs-orig.ident')
cal_table(phe$group,phe$celltype,prefix = 'celltype-vs-group')

x='celltype';y='group' 
plot_data <- data.frame(table(phe[, y ],
                              phe[, x ]))
plot_data$Total <- apply(plot_data,1,function(x)sum(plot_data[plot_data$Var1 == x[1],3]))
plot_data <- plot_data %>% mutate(Percentage = round(Freq/Total,3) * 100)
colnames(plot_data) <- c("group","cluster","Freq","Total","Percentage") 
ggplot(plot_data,aes(group,Percentage,group= cluster,color =cluster))+
  geom_point(size=4)+
  geom_line(cex=1)+theme_bw()+theme_test(base_size = 20)+
  theme(legend.title = element_blank(),
        legend.text = element_text(size = 12))

ggsave("celltype-vs-group-percent-plot.pdf", width = 5.5, height = 6)

x = phe$orig.ident
y = phe$celltype
tbl =  table(x,y)
df = dcast(as.data.frame(tbl),x~y)
ptb = round(100*tbl/rowSums(df[,-1]),2)
df = as.data.frame(ptb)
colnames(df)=c('orig.ident','celltype','Percentage')
gpinfo=unique(phe[,c('orig.ident','group')])
df=merge(df,gpinfo,by='orig.ident')

P11 <- ggplot(df,aes(x=group,y=Percentage))+
  geom_boxplot(outlier.alpha=0, aes(fill=celltype))+facet_grid(~celltype,scales = "free")+
  geom_jitter(aes(x = group, y = Percentage,color=celltype))+ 
  scale_color_npg() +
  scale_fill_npg() +
  theme_bw()+
  theme(axis.text.x = element_text(face = "bold",angle = 45, hjust=1, vjust=0.5,size = 14), 
        legend.position= "none",
        strip.background = element_rect(color="black",fill = "steelblue3", linetype = "solid"),
        strip.text = element_text(face = "bold", color = "black",hjust = 0.5, size = 12,),
        plot.title=element_text(face="bold.italic",size="20", color="brown",hjust = 0.5),
        axis.text.y = element_text(face = "bold",size = 14) ,
        axis.title = element_text(size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) 
pro='Percentage-of-each--celltype-in-orig.ident-by-group'
ggsave(paste0(pro,"_boxplot.pdf"),width = 12,height = 6)

### 细胞亚群UMAP
### Cell population UMAP
P1 = DimPlot(sce, reduction = "umap", group.by = "celltype",
             cols = color,
             pt.size = 1.5,
             label = F,label.size = 2, label.box = T, )
P1 <- P1 + theme(panel.border = element_blank(),
                 axis.line=element_blank(),
                 axis.title = element_blank(), 
                 axis.text = element_blank(),
                 axis.ticks = element_blank(),
                 panel.grid = element_blank(),
)+
  theme_dr()+
  theme(panel.grid = element_blank())
ggsave(file="dimplot_celltype_umap.pdf",width = 8,height = 6)

### 标记基因点图
### Marker gene dot plot
Idents(sce) <- sce$celltype
future::plan("multisession", workers = 4) ## 因为find all markers计算慢，加入多线程
scemarkers <- FindAllMarkers(sce, only.pos = T, min.pct = 0.25, logfc.threshold = 0.5, verbose = T)
# TOP3
mks <- scemarkers %>% group_by(cluster) %>% top_n(n=3, wt=avg_log2FC)
g <- mks$gene
pdf("Seurat_top3_dotplot.pdf", width = 10, height = 5)
DotPlot(sce, features = g, cols = "RdYlBu")+ RotatedAxis()
dev.off()
# TOP5
mks <- scemarkers %>% group_by(cluster) %>% top_n(n=5, wt=avg_log2FC)
g <- mks$gene
g = unique(g)
pdf("Seurat_top5_dotplot.pdf", width = 10, height = 5)
DotPlot(sce, features = g, cols = "RdYlBu")+ RotatedAxis()
dev.off()
# 保存Seurat文件
save(scemarkers, file = "markers_seurat.Rdata")

### 细胞组成堆叠柱状图
### Stacked cell composition plot
table(sce@meta.data$group)#查看各组细胞数
table(Idents(sce), sce@meta.data$group)#各组不同细胞群细胞数
Cellratio <- prop.table(table(Idents(sce), sce@meta.data$group), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)

ggplot(Cellratio) +
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,linewidth = 0.5)+
  theme_classic() +
  scale_fill_paletteer_d(`"ggsci::nrc_npg"`,name = "Celltype")+
  labs(x='Sample',y = 'Ratio')+
  theme(panel.border = element_rect(fill=NA,color="black", linewidth=0.5 ))
ggsave('cellratio_barplot.pdf', height = 3, width = 4)

### 亚群差异基因展示
### Differential gene visualization by population

jjVolcano(diffData = scemarkers,
          log2FC.cutoff = 1.0, 
          size  = 3, #设置字体的大小，点的大小是pSize
          fontface = 'italic', #设置字体形式
          # aesCol = c('purple','orange'), #设置点的颜色
          tile.col = color, #设置cluster的颜色
          # col.type = "adjustP", #设置矫正方式
          topGeneN = 5 #设置展示topN的基因
)
ggsave('deg_newvolcano.pdf', width = 8, height = 6)

### 指定基因表达展示
### Selected gene expression
pdf('fig-FeaturePlot-Mac.pdf',width = 8,height = 5)
FeaturePlot(sce,features = c('Cd68','Csf1r','Ccl8','Plac8','Apoe','Thbs1') ,ncol = 3,order = F,raster = F, pt.size = 0.1) & 
  theme(plot.title = element_text(size=12),
        axis.title = element_text(size=10),
        axis.text = element_text(size=10)) & 
  scale_colour_continuous(low = 'lightgrey',high = 'red') & 
  theme(legend.key.size = unit(0.4, "cm"),legend.text = element_text(size = 7))
dev.off()

setwd('../')

### 免疫检查点表达
### Immune checkpoint expression
sce <- sce.all.int
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

genes_to_check = c('Cd86','Cd80','Cd274','Fgl1','Lgals9','Pvr')

VlnPlot(sce,features = genes_to_check,group.by = "celltype",split.by = "group",flip = T,stack = T,
         split.plot =T )+scale_fill_d3()

VlnPlot(sce,features = genes_to_check,group.by = "celltype",flip = T,stack = T,
        split.plot =F )+scale_fill_d3()

### 聚类与样本UMAP
### Cluster and sample UMAP
# 更新亚群注释
Idents(sce.all.int) <- sce.all.int$celltype
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mac_C1'),'celltype'] <- 'Mac_Igfbp4'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mac_Cxcl2'),'celltype'] <- 'Mono_Cxcl3'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mac_Tgfbi'),'celltype'] <- 'Mac_Spp1'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mono_Olfm1'),'celltype'] <- 'DCs'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mac_Hig2'),'celltype'] <- 'Mac_Hmox1'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Mac_Cd52'),'celltype'] <- 'Mac_Ftl1'
table(sce.all.int$celltype)
# 检查单核巨噬细胞经典marker (Itgam = Cd11b, Itgax = Cd11c, Adgre1 = F4/80, Fcgr3 = Cd16)
# gene marker source: 
# https://www.rndsystems.com/cn/resources/cell-markers/immune-cells/monocytes/human-non--classical-monocyte-mouse-ly--6c---monocyte-cell-markers

mono_mac_markers = c('Cd68','Cd14','Itgam','Itgax','Adgre1','Fcgr3','Ly6c1','Ccr2','Cx3cr1','Csf1r')
VlnPlot(sce,features = mono_mac_markers ,group.by = "celltype",
        flip = T,stack = T)+scale_fill_npg()
# Mono_Olfm1 低表达Cd14, Cd11b, Adgre1, Fcgr3，高表达MHC-II基因,表达Cd11c
# 重新注释为DC细胞，与原本的DCs细胞合并; Mac_Cxcl2, Mac_Tgfbi注释为Monocytes

# 保存更新注释后的对象
dir.create('figure_update', showWarnings = FALSE)
save(sce.all.int, file = 'figure_update/seurat_anno_update.Rdata')
setwd('./figure_update/')
color = pal_npg('nrc', alpha = 1)(10)
sce=sce.all.int

# 细胞类型UMAP
Idents(sce) = sce$celltype
sce@active.ident = factor(sce@active.ident, levels = c('Mac_Ccl8','Mac_Spp1','Mac_Igfbp4','Mac_Hmox1',
                                                       'Mac_Ftl1','Mac_Stmn1','Mono_Plac8','Mono_Cxcl3','DCs'))

mypal = c("#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF", "#F39B7FFF", "#8491B4FF",
          "#91D1C2FF", "#7E6148FF","#B09C85FF")

P17 = DimPlot(sce, reduction = "umap", 
              # group.by = "celltype",
              cols = mypal,
              pt.size = 0.01,
              label = F, label.size=2.5,label.box = T, repel = T)
P17 = P17 + theme(panel.border = element_blank(),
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
ggsave(file="mac_celltype_umap.pdf",width = 5,height = 4)

# 聚类UMAP
Idents(sce) = sce$RNA_snn_res.0.8
colorpro = colorRampPalette(pal_npg('nrc',alpha = 1)(10))(21)
P18 = DimPlot(sce, reduction = "umap",
              # group.by = "celltype",
              cols = colorpro,
              pt.size = 0.1,
              label = T, label.box = FALSE, label.size = 2)
P18 = P18 + theme(panel.border = element_blank(),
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

# 细胞类型分面图，选择BCON和B70展示
Idents(sce) = sce$celltype
scemini = subset(sce, orig.ident %in% c('BCON','B70'))
table(scemini$orig.ident)
# 增加分组
scemini$group <- "NA"
scemini@meta.data[which(scemini$orig.ident %in% "BCON"),"group"] <- "NT"
scemini@meta.data[which(scemini$orig.ident %in% c("B70")),"group"] <- "RT"
table(scemini$group)

P19 = DimPlot(scemini, reduction = "umap", split.by = 'group',
              # group.by = "celltype",
              cols = color,
              pt.size = 0.005,
              label = F)
P19 = P19 + theme(panel.border = element_blank(),
                  axis.line=element_blank(),
                  axis.text = element_blank(),
                  axis.ticks = element_blank(),
                  panel.grid = element_blank(),
                  title = element_blank(),
                  strip.text = element_text(size = 1)
)+theme_dr(xlength = 0.2, ylength = 0.2, 
           arrow = grid::arrow(length = unit(0.05, "inches"), type = "closed"))+
  theme(aspect.ratio = 1 ,panel.grid = element_blank(),
        axis.title.x = element_text(size = 6, hjust = 0.05),
        axis.title.y = element_text(size = 6, hjust = 0.05))+NoLegend()
ggsave(file="split_umap.pdf",width = 10,height = 4)

# 拼图
(P18 | P17) / P19 + plot_layout(guides = 'collect')
ggsave(file="patchwork_umap.pdf",width = 10,height = 8)

### 分组细胞组成
### Cell composition by experimental group
# cluster 分组柱状图
phe = sce@meta.data
x = phe$group
y = phe$celltype
tbl = table(x,y)
df = dcast(as.data.frame(tbl),x~y)
ptb = round(100*tbl/rowSums(df[,-1]),2)
df = as.data.frame(ptb)
colnames(df)=c('group','celltype','Percentage')

color2 = c("#4DBBD5FF", "#DC0000FF")

P20 <- ggplot(df,aes(x=reorder(celltype, -Percentage),y=Percentage,fill=group))+
  geom_bar(stat='identity',
           width=0.7,
           position='dodge')+
  scale_fill_manual(values = color2)+
  theme_bw()+
  theme(axis.text.x = element_text(face = "bold",color = "black",hjust=0.4, vjust=0.5,size = 8, angle = 30), 
        plot.title=element_text(face="bold.italic",size="20", color="brown",hjust = 0.5),
        axis.text.y = element_text(face = "bold",color = "black",size = 9) ,
        axis.title = element_text(size = 14), axis.title.x = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank() #去除边框
  ) + 
  scale_y_continuous(limits=c(0,40),expand = c(0,0))+ #强制x轴从y轴0开始
  theme(axis.line = element_line(color = "black")) #加上x和y轴线条

pro='celltype_by_group_bar'
ggsave(paste0(pro,"_barplot.pdf"),width = 6,height = 4)

setwd('../')

## 4. M1/M2、血管生成和吞噬功能评分（Fig 3E）
## 4. M1/M2, angiogenesis and phagocytosis signatures

setwd('figure_update/')

# 载入数据
load('seurat_anno_update.Rdata')
table(sce.all.int$celltype)

mat <- sce.all.int
cluster_used <- as.vector(unique(mat@meta.data$celltype))

# M1 and M2 signatures	
M1 <- c('IL23','TNF','CXCL9','CXCL10','CXCL11','CD86','IL1A','IL1B','IL6','CCL5','IRF5','IRF1','CD40','IDO1','KYNU','CCR7')
M2 <- c('IL4R','CCL4','CCL13','CCL20','CCL17','CCL18','CCL22','CCL24','LYVE1','VEGFA','VEGFB','VEGFC','VEGFD','EGF','CTSA','CTSB','CTSC','CTSD','TGFB1','TGFB2','TGFB3','MMP14','MMP19','MMP9','CLEC7A','WNT7B','FASL','TNFSF12','TNFSF8','CD276','VTCN1','MSR1','FN1','IRF4')
M1 <- str_to_title(M1)
M2 <- str_to_title(M2)

# 运行前先定义函数
cal_Macro_sig_score <- function(obj,Clusters,genes){
  # obj: Seurat object
  # Clusters : a vector of Clusters
  # genes : a vector of genes

  genes_filt <- genes[genes %in% rownames(obj@assays$RNA)]
  expression_matrix <- obj@assays$RNA[genes_filt,rownames(obj@meta.data[obj@meta.data$celltype %in% Clusters,])]
  scores <- as.data.frame(colMeans(as.matrix(expression_matrix)))
  colnames(scores) <- "value"
  scores$cluster <- obj@meta.data[rownames(scores),]$celltype
  average_score <- plyr::ddply(scores, "cluster",function(x){mean(x$value)})
  colnames(average_score) <- c("cluster","sig_score")
  average_score$sig_score_scaled <- rescale(average_score$sig_score,to=c(0,5))
  return(average_score)
}

M1_score <- cal_Macro_sig_score(mat,cluster_used, M1)
M2_score <- cal_Macro_sig_score(mat,cluster_used, M2)

M1t <- t(M1_score)
rownames(M1t)[3] <- 'sig_score_scaled_M1'

M2t <- t(M2_score)
rownames(M2t)[3] <- 'sig_score_scaled_M2'

Map <- rbind(M1t,M2t)
colnames(Map) <- Map[1,]
Map <- Map[c(3,6),-1]
Map <- apply(Map, 2, as.numeric)
rownames(Map) <- c('M1_sig_score_scaled','M2_sig_score_scaled')

P21 <- pheatmap::pheatmap(Map,show_rownames = T,
                                 show_colnames = T,cluster_cols=F,
                                 cluster_rows=F, fontsize=6,
                                 border_color ='white', na_col = "grey", angle_col = 45)

ggsave('signature_heatmap.pdf',P21 , width = 6, height = 1.5)

# 定义函数
# source: https://github.com/Sijin-ZhangLab/PanMyeloid/blob/master/Signature_gene_sets_analysis.R

# angiogenesis & phagocytosis signatures
angiogenesis <- c("CCND2","CCNE1","CD44","CXCR4","E2F3","EDN1","EZH2","FGF18","FGFR1","FYN","HEY1","ITGAV","JAG1","JAG2","MMP9","NOTCH1","PDGFA","PTK2","SPP1","STC1","TNFAIP6","TYMP","VAV2","VCAN","VEGFA")
phagocytosis <- c("MRC1", "CD163", "MERTK", "C1QB")
angio <- str_to_title(angiogenesis)
phago <- str_to_title(phagocytosis)

angio_score <- cal_Macro_sig_score(mat,cluster_used, angio)
phago_score <- cal_Macro_sig_score(mat,cluster_used, phago)

angiot <- t(angio_score)
rownames(angiot)[3] <- 'sig_score_scaled_angio'

phagot <- t(phago_score)
rownames(phagot)[3] <- 'sig_score_scaled_phago'

angpha <- rbind(angiot,phagot)
colnames(angpha) <- angpha[1,]
angpha <- angpha[c(3,6),-1]
angpha <- apply(angpha, 2, as.numeric)
rownames(angpha) <- c('angio_sig_score_scaled','phago_sig_score_scaled')

P22 <- pheatmap::pheatmap(angpha,show_rownames = T,
                                 show_colnames = T,cluster_cols=F,
                                 cluster_rows=F, fontsize=6,
                                 border_color ='white', na_col = "grey", angle_col = 45)

ggsave('angio_signature_heatmap.pdf',P22 , width = 6, height = 1.5)

my_color = colorRampPalette(c("#0072B5FF", "white", "#DC0000FF"))(20)
comb <- rbind(Map, angpha)
rownames(comb) <- c('M1',"M2","Angiogenesis","Phagocytosis")
P23 <- pheatmap::pheatmap(comb,show_rownames = T, color = my_color,
                                 show_colnames = T,cluster_cols=F,
                                 cluster_rows=F, fontsize=8,
                                 border_color ='white', na_col = "grey", angle_col = 45,
                                 )
ggsave('combine_signature_heatmap.pdf',P23 , width = 6, height = 3)

## 5. 髓系细胞亚群功能富集（Fig 3G相关）
## 5. Functional enrichment across myeloid populations
# ClusterProfiler Enrichment

# 基于更新后的注释计算各亚群标记基因
if (file.exists('markers_seurat.Rdata')) {
  load('markers_seurat.Rdata')
} else {
  Idents(sce.all.int) <- sce.all.int$celltype
  scemarkers <- FindAllMarkers(sce.all.int, only.pos = T, min.pct = 0.25, logfc.threshold = 0.5)
  save(scemarkers, file = 'markers_seurat.Rdata')
}

### 亚群功能富集
### Functional enrichment by population

# 去掉DC
scemarkers = filter(scemarkers, cluster != 'DCs')
# 基因过滤
sce.markers = scemarkers
markers <- sce.markers |> group_by(cluster) |>
  filter(p_val_adj < 0.001) |>
  ungroup()

# 转换ID
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb= 'org.Mm.eg.db')
markers <- full_join(markers, gid, by=c('gene' = 'SYMBOL'))
# 去除NA
markers = na.omit(markers)

# KEGG
kk = compareCluster(ENTREZID ~ cluster, organism='mmu',
                   data = markers, fun='enrichKEGG')
# 删除kk中‘ - Mus musculus (house mouse)’部分再可视化
kk@compareClusterResult$Description = str_remove(kk@compareClusterResult$Description,
                                                 " - Mus musculus \\(house mouse\\)")

# 指定展示的通路
selected_pathways <- kk@compareClusterResult$Description[c(1,2,18,22,31,36,44,49,54,
                                                           64,83,85,112,114,117,118)]

# sub后的内容是删除横坐标括号 #source:https://mp.weixin.qq.com/s/_W1OT8fEcD8k3pLgCB0Oqw
P1=dotplot(kk, label_format=50,showCategory=selected_pathways) + 
  aes(x=sub("\n.*", "", Cluster)) + 
  xlab(NULL)

# 美化代码source:
# https://mp.weixin.qq.com/s/i8nzZDq1gFA15rIbQaN9hQ

# 定义美化函数
draw_beautifuk_dotplot <- function(raw_plot){
  data <- raw_plot$data
  P1 = ggplot(data,aes(Cluster,Description,size = GeneRatio))+
    geom_point(shape=21,aes(fill= pvalue),position =position_dodge(0))+
    theme_minimal()+xlab(NULL)+ylab(NULL) +
    scale_size_continuous(range=c(1,6))+
    theme_bw()+
    scale_fill_gradient(low = "#E54924", high = "#498EA4")+
    theme(legend.position = "right",legend.box = "vertical",
          legend.margin=margin(t= 0, unit='cm'),
          legend.spacing = unit(0,"in"),
          axis.text.x  = element_text(color="black",size=8, angle = 45, hjust = 1),
          axis.text.y  = element_text(color="black",size=8),
          legend.text = element_text(size =6,color="black"),
          legend.title = element_text(size =6,color="black"))
  return(P1)
}

P2 = draw_beautifuk_dotplot(P1)+ 
  aes(x=sub("\n.*", "", Cluster)) + 
  theme(legend.key.size = unit(0.4,'cm'))+
  xlab(NULL)

ggsave('Mac_KEGG_dotplot.pdf', width = 5,height = 4)

# GOMF
go = compareCluster(ENTREZID ~ cluster, OrgDb= 'org.Mm.eg.db',
                    data = markers, fun='enrichGO')

P3=dotplot(go, showCategory=2) + theme(axis.text.x = element_text(angle=45, hjust=1))

P24 = draw_beautifuk_dotplot(P3)+ 
  aes(x=sub("\n.*", "", Cluster)) + 
  theme(legend.key.size = unit(0.4,'cm'))+
  xlab(NULL)

ggsave('Mac_GOMF_dotplot.pdf', width = 5,height = 4)

## 6. 髓系细胞转录因子活性（Fig 3H）
## 6. Myeloid transcription factor activity


Idents(sce.all.int) = sce.all.int$celltype
sce= subset(sce.all.int, idents = "DCs", invert=TRUE)
table(sce@active.ident)
table(sce$celltype)

# Down sample 用于试跑确认分析流程
# sce <- subset(sce, downsample = 300)

DimPlot(sce,label = T,repel = T) 

dorothea_regulon_mouse <- get(data("dorothea_mm", package = "dorothea")) #修改为mouse
# Obtain the regulons based on interactions with confidence level A, B and C
regulon <- dorothea_regulon_mouse %>%
  dplyr::filter(confidence %in% c("A","B","C"))

sce <- run_viper(sce, regulon,
                 options = list(method = "scale", minsize = 4, 
                                eset.filter = FALSE, cores = 1,  
                                verbose = FALSE))
# 修改Seurat的Assays
DefaultAssay(object = sce) <- "dorothea"
table(Idents(sce))

plan("multisession", workers = 4)

sce.markers <- FindAllMarkers(object = sce, 
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              thresh.use = 0.25)
pro='dorothea-markers-for-submac'
write.csv(sce.markers,file=paste0(pro,'_sce.markers.csv'))
save(sce.markers,file = paste0(pro, '_sce.markers.Rdata'))

sce.markers$fc = sce.markers$pct.1 - sce.markers$pct.2
top10 <- sce.markers %>% group_by(cluster) %>% top_n(10, fc)
top10 =top10[top10$fc > 0.1,] # 按需调整
sce <- ScaleData(sce )
DoHeatmap(sce,top10$gene,size=3,slot = 'scale.data')

# Transform Viper scores, scaled by seurat, into a data frame to better 
# handling the results
viper_scores_df <- GetAssayData(sce, slot = "scale.data", 
                                assay = "dorothea") %>%
  data.frame(check.names = F) %>%
  t()

### 整理细胞与聚类信息
### Create a data frame of cells and clusters
CellsClusters <- data.frame(cell = names(Idents(sce)), 
                            cell_type = as.character(Idents(sce)),
                            check.names = F)

### 整理VIPER评分与聚类信息
### Create a data frame of VIPER scores and clusters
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

P25 <- pheatmap(t(summarized_viper_scores_df),fontsize=10, 
                       fontsize_row = 8, 
                       color=my_color, breaks = my_breaks, 
                       main = "DoRothEA (ABC)", angle_col = 45,
                       treeheight_col = 0,  border_color = NA) 
ggsave(filename = 'TF_top_heatmap.pdf', width = 4.8, height = 6)


# 保存文件
save(viper_scores_clusters, summarized_viper_scores, file = 'DoRothEA_Macro_Sub.Rdata')

subviper <- summarized_viper_scores[summarized_viper_scores$cell_type %in% c('Mac_Ccl8','Mac_Hmox1','Mono_Plac8', 'Mono_Cxcl3'),]     

### 筛选高变转录因子
### Select variable transcription factors
highly_variable_tfs <- subviper %>%
  group_by(tf) %>%
  mutate(var = var(avg))  %>%
  ungroup() %>%
  top_n(180, var) %>%
  distinct(tf)

### 整理绘图数据
### Prepare data for plotting
summarized_viper_scores_df <- subviper %>%
  semi_join(highly_variable_tfs, by = "tf") %>%
  dplyr::select(-std) %>%   
  spread(tf, avg) %>%
  data.frame(row.names = 1, check.names = FALSE) 

my_color = colorRampPalette(c("#0072B5FF", "white", "#DC0000FF"))(100)

P25 <- pheatmap(t(summarized_viper_scores_df),fontsize=7, fontsize_row = 8, 
                       color=my_color, #breaks = my_breaks, 
                       treeheight_col = 0,  border_color = 'black',angle_col = 45,
                       cluster_cols = TRUE, treeheight_row = 0,
                       legend = FALSE) 
ggsave(P25,filename = 'TF_top20_Mac_heatmap.pdf', width = 3, height = 5)
ggsave(P25,filename = 'TF_top20_Mac_NoLegend.pdf', width = 2.8, height = 5)
setwd('../')

## 7. Monocle2轨迹、细胞分布与基因拟时序表达（Fig 3I–K）
## 7. Monocle2 trajectories and pseudotime expression
# Source: https://mp.weixin.qq.com/s/e7LxZnZJQJZlzcArZQDjSQ


# 基于 Seurat对象构建 cds
dir.create('monocle')
setwd('monocle')

# Analysis
load('../figure_update/seurat_anno_update.Rdata')
Idents(sce.all.int) = sce.all.int$celltype
table(sce.all.int@active.ident)
# subset四个细胞亚群
# Down sample 用于试跑确认分析流程；拟时序分析未使用抽样
pbmc <- subset(sce.all.int, ident = c('Mac_Ccl8','Mac_Hmox1','Mono_Plac8','Mono_Cxcl3'))
# pbmc <- subset(sce.all.int, ident = c('Mac_Ccl8','Mac_Hmox1','Mono_Plac8','Mono_Cxcl3'),
#                downsample = 1000)
table(pbmc$celltype)

# 准备CellDataSets对象所需的数据文件
# 表达矩阵
umi <- as(pbmc@assays$RNA@counts, 'sparseMatrix')
# phenoData
pData <- pbmc@meta.data
pData$celltype <- pbmc@active.ident

# featureData
fData <- data.frame(
  gene_short_name = row.names(pbmc),
  row.names = row.names(pbmc)
)

# 构建CDS对象
pd <- new('AnnotatedDataFrame', data=pData)
fd <- new('AnnotatedDataFrame', data=fData)
cds <- newCellDataSet(
  umi,
  phenoData = pd,
  featureData = fd,
  lowerDetectionLimit = 0.1,
  expressionFamily = negbinomial.size()
)

# 数据预处理
# size factor：对细胞间mRNA的差异进行归一化，去除由于样本批次带来的影响（去批次效应）
# dispersion：帮助我们以后进行差异表达分析
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

# 计算表达特定基因的细胞数量 (过滤掉在小于10个细胞中表达的基因)
cds <- detectGenes(cds, min_expr = 0.1)

expressed_genes <- row.names(
  subset(fData(cds), 
         num_cells_expressed >= 10)
)

# 过滤细胞 QC环节已过滤，此处省略


### 选择轨迹排序基因
### Select trajectory ordering genes
# 基于dpFeatures方法：选取不同细胞类型间差异表达最显著（qval < 0.01）的前500个基因作为排序基因
diff <- differentialGeneTest(cds[expressed_genes,],fullModelFormulaStr = "~celltype", cores = 4)
deg <- subset(diff,qval<0.01)
deg <- deg[order(deg$qval,decreasing = F),]
ordergene <- row.names(deg)[order(deg$qval)][1:500]
cds <- setOrderingFilter(cds, ordergene)
plot_ordering_genes(cds)

### 轨迹降维
### Trajectory dimensionality reduction
cds <- reduceDimension(cds, max_components = 2,
                       method = 'DDRTree')

### 拟时序细胞排序
### Order cells in pseudotime

# 默认是使用上述计算的细胞状态进行排序（根是state 1）
cds <- orderCells(cds)
plot_cell_trajectory(cds)
P1=plot_cell_trajectory(cds, color_by = "celltype")
P2=plot_cell_trajectory(cds, color_by = "Pseudotime")
P1+P2

# 也可以使用 root_state 指定根节点
cds <- orderCells(cds, root_state = 3)
P3=plot_cell_trajectory(cds, color_by = "celltype", show_branch_points = FALSE) + scale_color_npg() + 
  theme(legend.key.size = unit(0.3,'cm'), legend.title = element_blank()) + guides(color = guide_legend(nrow = 2))
P24=plot_cell_trajectory(cds, color_by = "Pseudotime", show_branch_points = FALSE) + 
  theme(legend.key.width = unit(0.4,'cm'),legend.key.height =unit(0.5,'cm'), legend.title = element_text(vjust = 0.9), legend.text = element_text(hjust = 0.3))
P3+P24
ggsave('trajectory_state_3.pdf',width = 7, height = 4)

# 可视化
plot_cell_trajectory(cds, color_by = "Pseudotime")
ggsave('trajectory_pseudotime.pdf')

plot_cell_trajectory(cds, color_by = "celltype")
ggsave('trajectory_celltype.pdf')

plot_cell_trajectory(cds, color_by = "State") +
  facet_wrap("~State", nrow = 3)
ggsave('trajectory_state_facet.pdf', width = 3.8, height = 5.4)

plot_complex_cell_trajectory(cds, x = 1, y = 2, 
                             color_by = "celltype")
ggsave('trajectory_complex.pdf')

# 提取感兴趣的细胞群状态用于后续分析
saveRDS(cds, file = "Monocle_cds.rds")

# 将基因表达量映射到轨迹图中

# 提取贡献最大的前3个基因
topN <- head(ordergene, 3)
topN_cds <- cds[topN,]

# 沿着伪时间的表达变化
P1 <-plot_genes_in_pseudotime(topN_cds, color_by = "Pseudotime")
P2 <-plot_genes_in_pseudotime(topN_cds, color_by = "celltype")
P1+P2
ggsave('trajectory_top3genes.pdf', width = 7.9, height = 5.3)
# 抖动图，小提琴图绘制
P_jitter <- plot_genes_jitter(cds[topN,], grouping = "State", color_by = "State")
P_violin <- plot_genes_violin(cds[topN,], grouping = "State", color_by = "State")
P_jitter+P_violin
ggsave('trajectory_jitter_top3genes.pdf', width = 7.9, height = 5.3)

# 将单个基因表达量映射到轨迹的UMAP上
pData(cds)$Ccl8 <- log2(exprs(cds)['Ccl8',]+1)
P26=plot_cell_trajectory(cds, color_by = "Ccl8",show_branch_points = FALSE) + scale_color_gsea() +
  theme(legend.key.width = unit(0.4,'cm'),legend.key.height =unit(0.5,'cm'), legend.title = element_text(vjust = 0.9), legend.text = element_text(hjust = 0.3))
P3+P24+P26
ggsave('Ccl8_Pseudotime.pdf', width = 10, height = 4)

# 指定基因可视化 选择pseudotime, celltype & jitter
sel.genes <- c('Ccl8',"Csf1r", "Maf")
P27 <-plot_genes_in_pseudotime(cds[sel.genes,], color_by = "Pseudotime")
P28 <-plot_genes_in_pseudotime(cds[sel.genes,], color_by = "celltype")
P27 | P28
ggsave('SelectGenes_Pseudotime.pdf', width = 8.3, height = 4.5)

# 基于时序的基因heatmap
# 这里是把排序基因 ordergene 提取出来做回归分析，来找它们是否跟拟时间有显著的关系
# 如果不设置，就会用所有基因来做它们与拟时间的相关性
Time_diff <- differentialGeneTest(cds[ordergene,],cores = 4,
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)")
Time_diff<- Time_diff[,c(5,2,3,4,1,6,7)] #把gene放前面，也可以不改
write.csv(Time_diff,"Time_diff_all.csv", row.names = F)
Time_genes <- Time_diff %>% pull(gene_short_name) %>% as.character()
P11=plot_pseudotime_heatmap(cds[Time_genes,], num_clusters=4, show_rownames=T, return_heatmap=T)
ggsave("Time_heatmapAll.pdf",width = 5, height = 10)

# Top差异基因热图
Time_genes <- top_n(Time_diff, n=3, desc(qval)) %>% pull(gene_short_name) %>% as.character()
P29 = plot_pseudotime_heatmap(cds[Time_genes[1:12],], num_clusters=2, show_rownames=T, 
                          return_heatmap=T, cluster_rows = TRUE)
ggsave(P29, file='Time_heatmap_top10.pdf',width = 3, height = 2)

# 提取差异基因名称用于富集分析 from 生信技能树
clusters <- cutree(P29$tree_row, k = 2)
clustering <- data.frame(clusters)
clustering[,1] <- as.character(clustering[,1])
colnames(clustering) <- "Gene_Clusters"
table(clustering)
write.csv(clustering, file='pseudo_deg_top10.csv')

# 时序细胞分布图
df <- pData(cds)  ### 取出cds@phenoData@data内容
ggplot(df, aes(Pseudotime, colour = celltype, fill = celltype))+ scale_x_continuous(limits = c(0, 12), breaks = seq(0, 12, 4))+
  geom_density(bw=0.5, linewidth=2, alpha=0.5)+ theme_classic2()+ labs(color = "Celltype", fill="Celltype")+
  scale_color_npg()+scale_fill_npg()
ggsave('cell_pseudo_density.pdf', width = 4, height = 3)

