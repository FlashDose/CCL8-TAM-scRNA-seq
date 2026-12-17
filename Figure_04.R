# Figure 4：淋巴细胞状态与通讯
# Figure 4: Lymphoid cell states and communication
# Created by: Haonan Yang

## 环境设置与依赖
## Environment setup and packages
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
library(EnhancedVolcano)
library(CellChat)
library(NMF)
library(ggalluvial)
library(data.table)
library(ComplexHeatmap)
library(harmony)
library(dplyr)

## 1. 淋巴细胞预处理与整合
## 1. Lymphoid cell preprocessing and integration

options(stringsAsFactors = F) 

### 导入数据并提取细胞亚群
### Import data and subset cells

load('../step1output.Rdata')
table(sce.all$celltype)
sce.t <- subset(sce.all, ident = c('T cells'))
table(sce.t$celltype)
sce.all <- sce.t

### 质量控制
### Quality control
# 保留200 < nFeature_RNA < 2500的细胞，以及在超过3个细胞中检出的基因。
# 依次保留percent_mito < 20、0 < percent_ribo < 25、percent_hb < 0.01的细胞；比例单位为%。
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
  selected_c <- WhichCells(input_sce, expression = nFeature_RNA > 200 & nFeature_RNA < 2500)
  selected_f <- rownames(input_sce)[Matrix::rowSums(input_sce@assays$RNA@counts > 0 ) > 3]
  input_sce.filt <- subset(input_sce, features = selected_f, cells = selected_c)

  # C=subset(input_sce.filt,downsample=100)@assays$RNA@counts
  C=input_sce.filt@assays$RNA@counts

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
  selected_ribo <- WhichCells(input_sce.filt, expression = percent_ribo > 0 & percent_ribo < 25)
  selected_hb <- WhichCells(input_sce.filt, expression = percent_hb < 0.01 )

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

### 淋巴细胞子集的Harmony整合与聚类
### Harmony integration and clustering of the lymphoid subset
# 在淋巴细胞子集上重新归一化、选择高变基因并计算PCA，按orig.ident运行Harmony。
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


save(sce.all.int, file = "sce_subt_combine.Rdata")

### 细胞亚群注释
### Cell population annotation

# 注释亚群名称
table(sce.all.int@active.ident)

# Cluster 7  Top差异基因全部是Rpl及Cd52，决定去除该部分细胞
sce.all.int <- subset(sce.all.int, ident = 7, invert = T)
table(sce.all.int@active.ident)

# 检查几个基因的表达情况 Cd56(Ncam1), Cd16(Fcgr3a)
DotPlot(sce.all.int, features = c('Ncam1', 'Fcgr3a','Rgs1'))

celltype=data.frame(ClusterID=c(0:6),
                    celltype= c(0:6)) 
# 定义细胞亚群        
 
celltype[celltype$ClusterID %in% c(0,6),2]='NK_Gzma' 
celltype[celltype$ClusterID %in% c(1),2]='CD8_Exhausted'
celltype[celltype$ClusterID %in% c(2),2]='CD8_Proliferating'         # Hmgb2 +
celltype[celltype$ClusterID %in% c(3),2]='CD8_Memory'          # Tem Cxcr4+
celltype[celltype$ClusterID %in% c(4),2]='Tregs'
celltype[celltype$ClusterID %in% c(5),2]='CD8_Cxcl2'         # Cd44+
celltype[celltype$ClusterID %in% c(6),2]='NK_Gzmd'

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
 
pdf('orig.ident-vs-RNA_snn_res.0.8.pdf',height = 7,width =  15)
gplots::balloonplot(table(sce.all.int$RNA_snn_res.0.8,sce.all.int$orig.ident))
dev.off()

save(sce.all.int, file = "T_sub_anno.Rdata")

## 3. 淋巴细胞UMAP、标记基因和细胞组成
## 3. Lymphoid UMAP, markers and proportions


dir.create('paper-figures/')
setwd('paper-figures/')

load('../T_sub_anno.Rdata')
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
                 label = F,cols = color + theme(plot.title = element_text(size=12),
                                                 axis.title = element_text(size=10),
                                                 axis.text = element_text(size=10)))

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

# sce.Scale <- ScaleData(subset(sce,downsample=100),features =  cg)
sce.Scale <- ScaleData(sce,features =  cg)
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
# DoHeatmap( subset(sce,downsample=100), top_10 ,
DoHeatmap( sce, top_10 ,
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

# DoHeatmap(subset(sce,downsample=100), top_3 ,
DoHeatmap(sce, top_3 ,
           size=3)+ scale_fill_gradientn(colors = c("#2fa1dd", "white", "#f87669"))
ggsave(filename=paste0(pro,'DoHeatmap_check_top3_markers_by_clusters.pdf') ,
       units = "cm",width=width,height=height)

width <- 8+0.2*length(unique(Idents(sce)))
height <- 8+0.1*length(top_3)
DotPlot(sce, features = top_3 ,
        assay='RNA'  )  + coord_flip()
ggsave(paste0(pro,'DotPlot_check_top3_markers_by_clusters.pdf'),width=width,height=height)
 
top_10 <- unique(as.character(apply(marker_cosg$names,2,head,10))) 
# sce.Scale <- ScaleData(subset(sce,downsample=100),features =  top_10  )
sce.Scale <- ScaleData(sce,features =  top_10  )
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
ggsave('cellratio_barplot.pdf', height = 4, width = 5)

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

check_list_1 <- c('Pdcd1','Ctla4','Havcr2','Tigit','Lag3','Icos')
check_list_3 <- c('Prf1','Ifng','Tnf','Gzma','Gzmb','Gzmg','Gzmd')

pdf('fig-FeaturePlot-Tcells.pdf',width = 10,height = 12)
FeaturePlot(sce,features = check_list_1 ,ncol = 2,order = T,raster = F ) & 
  theme(plot.title = element_text(size=12),
        axis.title = element_text(size=10),
        axis.text = element_text(size=10)) & 
  scale_colour_continuous(low = 'lightgrey',high = 'red')
dev.off()

# 小提琴图

P2 <- VlnPlot(sce,features = check_list_1, cols = c('#3C5488B2','#E64B35B2'),
               group.by  = 'celltype',split.by = "group",
               flip = T,stack = T)
P2 + theme(axis.text.x = element_text(size = 9),
           axis.title.x = element_blank(),
           legend.position = 'top',
           legend.key.size = unit(0.5,'cm'),
           legend.justification = "top",
           legend.text = element_text(size = 10) 
           )
ggsave("checkpoint_T_vln.pdf",width = 5,height = 5)
DotPlot(sce, features = check_list_1, cols = "RdYlBu") + RotatedAxis()

P3 <- VlnPlot(sce,features = check_list_3, cols = c('#3C5488B2','#E64B35B2'),
              group.by  = 'celltype',split.by = "group",
              flip = T,stack = T)
P3 + theme(axis.text.x = element_text(size = 9),
           axis.title.x = element_blank(),
           legend.position = 'top',
           legend.key.size = unit(0.5,'cm'),
           legend.justification = "top",
           legend.text = element_text(size = 10))
ggsave("effectgenes_T_vln.pdf",width = 5,height = 5)

### 聚类与样本UMAP
### Cluster and sample UMAP
dir.create('figure_update')
setwd('./figure_update/')
color = pal_npg('nrc', alpha = 1)(10)

# 修改名称，Tregs修改为CD4_Tregs
sce.all.int@meta.data[which(sce.all.int@active.ident == 'Tregs'),'celltype'] <- 'CD4_Tregs'
sce.all.int@meta.data[which(sce.all.int@active.ident == 'CD8_Cxcl2'),'celltype'] <- 'CD8_Ccl2'
table(sce.all.int$celltype)
sce = sce.all.int
save(sce.all.int, file = 'T_annotation_update.Rdata')
# 细胞类型UMAP
sce$celltype = factor(sce$celltype, levels = c('NK_Gzma','NK_Gzmd','CD4_Tregs','CD8_Exhausted',
                                               'CD8_Proliferating','CD8_Memory','CD8_Ccl2'))
Idents(sce) = sce$celltype
P17 = DimPlot(sce, reduction = "umap", 
              # group.by = "celltype",
              cols = color,
              pt.size = 0.5,
              label = F)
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
ggsave(file="celltype_umap.pdf",width = 5,height = 4)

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

### 分组细胞组成
### Cell composition by experimental group
# cluster 分组柱状图
# 增加分组
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70",'B79','B80')),"group"] <- "RT"
table(sce$group)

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
  theme(axis.text.x = element_text(face = "bold",color = "black",hjust=1, vjust=0.5,size = 7, angle = 90), 
        plot.title=element_text(face="bold.italic",size="20", color="brown",hjust = 0.5),
        axis.text.y = element_text(face = "bold",color = "black",size = 9) ,
        axis.title = element_text(size = 14), axis.title.x = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank() #去除边框
  ) + 
  scale_y_continuous(limits=c(0,30),expand = c(0,0))+ #强制x轴从y轴0开始
  theme(axis.line = element_line(color = "black")) #加上x和y轴线条

ggsave("celltype_barplot.pdf",width = 6,height = 4)

# 拼图 UMAP + 细胞比例
(P17 | P20)  + plot_layout(guides = 'collect')
ggsave(file="patchwork_umap.pdf",width = 10,height = 8)

setwd('../')

## 4. 淋巴细胞条件差异基因分析
## 4. Differential expression in lymphoid populations


setwd('figure_update/')

sce <- sce.all.int
Idents(sce) = sce$celltype
table(sce@active.ident)

# 设置NT和RT实验组。
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

gplots::balloonplot(table(sce$group,sce$celltype ))

# 分别subset CD8，CD4，NK三组细胞 ###
sce.cd8 = subset(sce, idents = c('CD8_Ccl2','CD8_Memory','CD8_Exhausted','CD8_Proliferating'))
sce.cd4 = subset(sce, idents= 'CD4_Tregs')
sce.nk = subset(sce, idents = c('NK_Gzma','NK_Gzmd'))

# 计算cd8差异基因
Idents(sce.cd8) = sce.cd8$group
deg.cd8 = FindMarkers(sce.cd8,ident.1 = 'RT',
                      ident.2 = 'NT')
save(deg.cd8, file = 'deg_cd8_RT_NT.Rdata')
deg.cd8 = mutate(deg.cd8, genes = rownames(deg.cd8))

# 计算cd4差异基因
Idents(sce.cd4) = sce.cd4$group
deg.cd4 = FindMarkers(sce.cd4,ident.1 = 'RT',
                      ident.2 = 'NT')
save(deg.cd4, file = 'deg_cd4_RT_NT.Rdata')
deg.cd4 = mutate(deg.cd4, genes = rownames(deg.cd4))
# 计算nk差异基因
Idents(sce.nk) = sce.nk$group
deg.nk = FindMarkers(sce.nk,ident.1 = 'RT',
                      ident.2 = 'NT')
save(deg.nk, file = 'deg_nk_RT_NT.Rdata')
deg.nk = mutate(deg.nk, genes = rownames(deg.nk))

# 比较T细胞效应基因表达水平组间差异
genes.list= c('Prf1','Ifng','Tnf','Gzma','Gzmb','Gzmg','Gzmd')
VlnPlot(sce.cd8, features = genes.list, ncol = 3,group.by = 'group', pt.size = 0)
DotPlot(sce.cd8, features = genes.list, group.by = 'celltype',split.by = 'group')

# 以下是按细胞亚型计算差异基因
Idents(sce) = sce$group
table(Idents(sce))
degs = lapply(unique(sce$celltype), function(x){
  FindMarkers(sce[,sce$celltype==x],ident.1 = 'RT',
              ident.2 = 'NT')
})
# 保存差异基因list
saveRDS(degs, file = 'degs_RT_NT.rds')

names(degs)=unique(sce$celltype)

lapply(names(degs), function(x){
  res=degs[[x]]
  EnhancedVolcano(res,
                  lab = rownames(res),
                  x = 'avg_log2FC',
                  y = 'p_val_adj')
  ggsave(paste0('EnhancedVolcano_for_',x,'.pdf'),width = 8,height = 7)
})

# 新的可视化形式 ###

# 数据处理：jjvolcano的输入数据为Findallmarkers结果，数据形式是data.frame，必须有cluster和gene column
# 对每一个cluster findmarkers结果是list，需要转换成一个长表数据框

# 将基因名加入差异表达结果。
deg <- degs
test <- lapply(deg, function(x){mutate(x, gene = rownames(x))})

# 按行合并各细胞群的差异表达结果。
# 有帮助的信息来源:https://cloud.tencent.com/developer/article/1983755

sce_marker <- data.table::rbindlist(test, idcol = 'cluster')

colour=pal_npg("nrc")(10)

P1 = jjVolcano(diffData = sce_marker,
          log2FC.cutoff = 0.25, 
          size  = 3, #设置字体的大小，点的大小是pSize
          fontface = 'italic', #设置字体形式
          # aesCol = c('purple','orange'), #设置点的颜色
          tile.col = colour, #设置cluster的颜色
          # col.type = "adjustP", #设置矫正方式
          topGeneN = 3, #设置展示topN的基因
          legend.position = 'none'
)


setwd('../')

# 火山图
res=degs[[1]]
top_up <- top_n(res, 10, wt = avg_log2FC)
top_down <- top_n(res, -10, wt = avg_log2FC)
top_genes <- rbind(top_up, top_down)

P21 <- EnhancedVolcano(res,
                     lab = rownames(res),
                     x = 'avg_log2FC',
                     y = 'p_val_adj',
                     ylab = '-Log10(adjusted P value)',
                     title = 'RT vs NT',
                     subtitle = NULL,
                     caption = NULL,
                     FCcutoff = 0.5,
                     pCutoff = 1e-02,
                     col = c("grey","grey","grey","red"),
                     pointSize = 1.5,
                     colAlpha = 1,
                     labSize = 3.5,
                     selectLab = c(rownames(top_genes)),
                     drawConnectors = TRUE,
                     widthConnectors = 0.75,
                     boxedLabels = TRUE
                     )

P21 + theme_classic() + theme(legend.position = 'none')

## 5. 细胞毒性相关基因小提琴图及显著性标注
## 5. Cytotoxic gene expression and statistical annotations

# 设置NT和RT实验组。
sce = sce.all.int
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

check_list <- c('Prf1','Ifng','Tnf','Gzma','Gzmb','Gzmg','Gzmd')

sce.CD8Exh = subset(sce, idents = 'CD8_Exhausted')

# source: https://mp.weixin.qq.com/s/FZeFSFz8zSFb2MT9zzo8lg

### 单基因统计检验函数
### Single-gene statistical testing function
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

A <- singlecell_gene_test(sce.CD8Exh, 
                          genes.use = check_list,
                          group.by = 'group', 
                          comp = c("RT", "NT"))

anno_sig <- A$sig

P22 <- VlnPlot(sce.CD8Exh, 
                         # cols = c("#377EB8", "#E41A1C"),
                         cols = c('#3C5488B2','#E64B35B2'),
                         pt.size = 0,
                         group.by = "group",
                         features = c('Prf1','Ifng','Gzmb'), 
                         ncol = 3, 
                         log = FALSE,
                         combine = FALSE)

for(i in seq_along(P22)) {
  data <- P22[[i]]$data
  colnames(data)[1] <- 'gene'
  P22[[i]] <- P22[[i]] + 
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
CombinePlots(P22, ncol = 3)

ggsave('CD8exhausted_vln.pdf', width = 8, height = 2.6)

## 6. Mac_Ccl8与淋巴细胞通讯建模
## 6. Mac_Ccl8–lymphocyte communication modeling
# Blog: http://www.bio-info-trainee.com/
# Forum:  http://www.biotrainee.com/thread-1376-1-1.html
 

d='figures-single_cellchat/'
dir.create(d)
setwd(d) 

load("input/submac_anno.Rdata")
submac <- sce.all.int
load('input/T_sub_anno.Rdata')
subt <- sce.all.int

# 从submac取出mac-ccl8
ccl8 <- subset(submac, idents = 'Mac_Ccl8')
table(ccl8$celltype)
# 将ccl8与t融合
sce.all <- merge(ccl8, subt)

sce <- sce.all
table(sce$celltype)
# scRNA = subset(sce,downsample=4000)
scRNA <- sce
DimPlot(scRNA,label = T) 

### 小鼠细胞通讯建模函数
### Mouse cell communication modeling function
run_CellChat_single_mice <- function(scRNA, pro='single'){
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

  vertex.receiver = seq(1,4)          #指定靶细胞的索引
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
    P11 <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
    print(P11)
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
    
    netVisual_bubble(cellchat, sources.use = i, targets.use = 1:length(levels(cellchat@idents)), remove.isolate = FALSE)
    ggsave(file = paste0(pro,"_",i,"_Bubble_plot_LR_signaling_pathways.pdf"), width = 6.5, height = 6)
  }
  
  setwd('../')

  # 细胞通讯模式和信号网络
  
  nPatterns = 5   #默认为5
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
  # river plot
  P11 = netAnalysis_river(cellchat, pattern = "outgoing")
  ggsave(paste0(pro,"_com_pattern_outgoing_river.pdf"), P11, width = 12, height = 6)
  # dot plot
  P11 = netAnalysis_dot(cellchat, pattern = "outgoing",dot.size = 4)
  ggsave(paste0(pro,"_com_pattern_outgoing_dot.pdf"), P11, width = 9, height = 6)

  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", 
                                            k = nPatterns)
  # river plot
  P11 = netAnalysis_river(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_river.pdf"), P11, width = 12, height = 6)
  # dot plot
  P11 = netAnalysis_dot(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_dot.pdf"), P11, width = 9, height = 6)
  
  
  setwd('../')
  
  save(cellchat, file = paste0(pro,"_cellchat.Rdata"))
   
}

### 按实验组分析
### Analyze experimental groups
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

# scRNA = subset(sce[,sce$group=='NT'],downsample=2000)
scRNA = sce[,sce$group=='NT']
run_CellChat_single_mice(scRNA,'NT')
# scRNA = subset(sce[,sce$group=='RT'],downsample=6000)
scRNA = sce[,sce$group=='RT']
run_CellChat_single_mice(scRNA,'RT')

## 7. Mac_Ccl8与淋巴细胞通讯组间比较
## 7. Comparison of Mac_Ccl8–lymphocyte communication


object.list=list()
load('./NT_cellchat.Rdata')
object.list[[1]] = cellchat
load('./RT_cellchat.Rdata')
object.list[[2]] = cellchat

gp = c('NT','RT')
names(object.list) <- gp

object.list[[1]] <- netAnalysis_computeCentrality(object.list[[1]])
object.list[[2]] <- netAnalysis_computeCentrality(object.list[[2]])

# 查看1 2 的显著通路
path1 <- object.list[[1]]@netP$pathways
path2 <- object.list[[2]]@netP$pathways
path_over <- intersect(path1,path2)

# 将两个cellchat对象合并
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

dir.create("comp_cellchat")
setwd("comp_cellchat")

### 通讯数量与强度比较
### Compare communication counts and strengths
# 比较总体连接数和连接强度
P23 <- compareInteractions(cellchat, show.legend = F, group = names(object.list)  )
P24 <- compareInteractions(cellchat, show.legend = F, group = names(object.list)  , measure = "weight")
P23 + P24
ggsave("total_number_of_interactions_and_interaction_strength.pdf",height = 6,width = 8)

# 不同细胞类群的差异
par(mfrow = c(1,2), xpd=TRUE)
pdf("Differential_number_of_interactions_or_interaction_strength.pdf",height = 6,width = 7)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
dev.off()

# heamap 红色增加  蓝色减少
pdf("Heatmap_differential_number_of_interactions_or_interaction_strength.pdf",height = 8,width = 10)
P23 <- netVisual_heatmap(cellchat)
P24 <- netVisual_heatmap(cellchat, measure = "weight")
P23 + P24
dev.off()

weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
pdf("The_number_interactions_between_database.pdf",height = 8,width = 10)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, 
                   label.edge= F, edge.weight.max = weight.max[2],
                   edge.width.max = 12, 
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()

num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets

gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], 
                                               title = names(object.list)[i], 
                                               weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg)
ggsave("major_sources_targets.pdf",height = 8,width = 12)

table(cellchat@meta$labels)
# 从上面的scatter plot 查看两组中较大的分组
P23 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Mac_Ccl8")
P24 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Tumor cells")
P11=patchwork::wrap_plots(plots = list(P23,P24))
ggsave("sig_signaling_change_between_database.pdf",
       plot = P11,
       height = 6,width = 14)


# step2 #识别保守和特殊的通路#####
# 根据功能/结构相似度，识别差异较大(或较小)的信号网络
# 根据功能相似性
# 根据两个信号通路或两对配体-受体具有相似或者重叠的作用，不适用于不同细胞类型的数据集
### 通讯网络相似性聚类函数
### Communication network similarity clustering function
net_Clus_mod <- function (object, slot.name = "netP", type = c("functional", 
                                             "structural"), comparison = NULL, k = NULL, methods = "kmeans", 
        do.plot = TRUE, fig.id = NULL, do.parallel = TRUE, nCores = 4, 
        k.eigen = NULL) 
{
type <- match.arg(type)
if (object@options$mode == "single") {
  comparison <- "single"
  cat("Classification learning of the signaling networks for a single dataset", 
      "\n")
}
else if (object@options$mode == "merged") {
  if (is.null(comparison)) {
    comparison <- 1:length(unique(object@meta$datasets))
  }
  cat("Classification learning of the signaling networks for datasets", 
      as.character(comparison), "\n")
}
comparison.name <- paste(comparison, collapse = "-")
Y <- methods::slot(object, slot.name)$similarity[[type]]$dr[[comparison.name]]
data.use <- Y
if (methods == "kmeans") {
  if (!is.null(k)) {
    clusters = kmeans(data.use, k, nstart = 10)$cluster
  }
  else {
    N <- nrow(data.use)
    kRange <- seq(2, min(N - 1, 10), by = 1)
    if (do.parallel) {
      future::plan("multisession", workers = nCores)
      options(future.globals.maxSize = 1000 * 1024^2)
    }
    my.sapply <- ifelse(test = future::nbrOfWorkers() == 
                          1, yes = pbapply::pbsapply, no = future.apply::future_sapply)
    results = my.sapply(X = 1:length(kRange), FUN = function(x) {
      idents <- kmeans(data.use, kRange[x], nstart = 10)$cluster
      clusIndex <- idents
      adjMat0 <- Matrix::Matrix(as.numeric(outer(clusIndex, 
                                                 clusIndex, FUN = "==")), nrow = N, ncol = N)
      return(list(adjMat = adjMat0, ncluster = length(unique(idents))))
    }, simplify = FALSE)
    adjMat <- lapply(results, "[[", 1)
    CM <- Reduce("+", adjMat)/length(kRange)
    res <- computeEigengap(as.matrix(CM))
    numCluster <- res$upper_bound
    clusters = kmeans(data.use, numCluster, nstart = 10)$cluster
    if (do.plot) {
      gg <- res$gg.obj
      ggsave(filename = paste0("estimationNumCluster_", 
                               fig.id, "_", type, "_dataset_", comparison.name, 
                               ".pdf"), plot = gg, width = 3.5, height = 3, 
             units = "in", dpi = 300)
    }
  }
}
else if (methods == "spectral") {
  A <- as.matrix(data.use)
  D <- apply(A, 1, sum)
  L <- diag(D) - A
  L <- diag(D^-0.5) %*% L %*% diag(D^-0.5)
  evL <- eigen(L, symmetric = TRUE)
  plot(rev(evL$values)[1:30])
  Z <- evL$vectors[, (ncol(evL$vectors) - k.eigen + 1):ncol(evL$vectors)]
  clusters = kmeans(Z, k, nstart = 20)$cluster
}
if (!is.list(methods::slot(object, slot.name)$similarity[[type]]$group)) {
  methods::slot(object, slot.name)$similarity[[type]]$group <- NULL
}
methods::slot(object, slot.name)$similarity[[type]]$group[[comparison.name]] <- clusters
return(object)
}

cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
cellchat <- net_Clus_mod(cellchat, type = "functional")
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5)
ggsave("diff_pathway_function.pdf", width = 12, height = 7)

# 根据结构相似性
# 在不考虑发送方和接收方相似度的情况下，采用结构相似度来比较的信号网络结构。
# 结构相似度分析适用于cell类型组成相同或cell类型组成相差很大的多个数据集。
cellchat <- computeNetSimilarityPairwise(cellchat, type = "structural")
cellchat <- netEmbedding(cellchat, type = "structural")
cellchat <- net_Clus_mod(cellchat, type = "structural")
# Visualization in 2D-space
netVisual_embeddingPairwise(cellchat, type = "structural", label.size = 3.5)
ggsave("diff_pathway_structural.pdf", width = 20, height = 14)
# netVisual_embeddingPairwiseZoomIn(cellchat, type = "structural", nCol = 2)
# #> 2D visualization of signaling networks from datasets 1 2

# 可视化通路距离
# 距离越大，意味着两个数据集之间的通信网络在功能相似性或结构相似性方面的差异越大。
rankSimilarity(cellchat, type = "functional")
# 如果是三个数据集可以通过comparison来定义
ggsave("diff_pathway_distance_between_groups.pdf")

# 定义并可视化保守和特殊的信号通路
# 有四种状态 (i) turn off, (ii) decrease, (iii) turn on or (iv) increase
P23 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
P24 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
P23 + P24
ggsave("conserved_and_context-specific_signaling_pathways.pdf",height = 7,width = 12)


# 比较与每个细胞群相关的传出(或传入)信号

i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", 
                                        signaling = pathway.union, title = names(object.list)[i], 
                                        width = 5, height = 12)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing",
                                        signaling = pathway.union, title = names(object.list)[i+1], 
                                        width = 5, height =12)
pdf("compare_outgoing_signaling_associated_cell_population.pdf",width = 8,height = 8)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# incoming
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", 
                                        signaling = pathway.union, title = names(object.list)[i], 
                                        width = 5, height = 12, color.heatmap = "GnBu")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming",
                                        signaling = pathway.union, title = names(object.list)[i+1],
                                        width = 5, height = 12, color.heatmap = "GnBu")
pdf("compare_incoming_signaling_associated_cell_population.pdf",width = 8,height = 8)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# all
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "all", 
                                        signaling = pathway.union, title = names(object.list)[i],
                                        width = 5, height = 12, color.heatmap = "OrRd")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all",
                                        signaling = pathway.union, title = names(object.list)[i+1],
                                        width = 5, height = 12, color.heatmap = "OrRd")
pdf("compare_All_signaling_associated_cell_population.pdf",width = 8,height = 8)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

### 差异配体受体对
### Differential ligand–receptor pairs
# sources.use指定发送细胞群，targets.use指定接收细胞群。
netVisual_bubble(cellchat, sources.use = 11, targets.use = c(1:11),  comparison = c(1, 2), angle.x = 45)
ggsave("Comparing_communications_11_merged_object.pdf")

P23 <- netVisual_bubble(cellchat, sources.use = 11, targets.use = c(2:10),  comparison = c(1, 2),
                        max.dataset = 2, 
                        title.name = "Increased signaling in RT", 
                        angle.x = 45, remove.isolate = T)
P24 <- netVisual_bubble(cellchat, sources.use = 11, targets.use = c(2:10),  comparison = c(1, 2), 
                        max.dataset = 1, 
                        title.name = "Decreased signaling in RT",
                        angle.x = 45, remove.isolate = T)
P23 + P24
ggsave("Increased_and_decreased_signaling_between_two_group.pdf",width = 10,height = 4)

# 通过差异表达分析来识别通路
# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = gp[1]
# define a char name used for storing the results of differential expression analysis
features.name = pos.dataset
# perform differential expression analysis
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets",
                                       pos.dataset = pos.dataset, features.name = features.name,
                                       only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name)

# extract the ligand-receptor pairs with upregulated ligands in LS
net.up <- subsetCommunication(cellchat, net = net, datasets = gp[1],ligand.logFC = 0.2, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated recetptors in NL, i.e.,downregulated in LS
net.down <- subsetCommunication(cellchat, net = net, datasets = gp[2],ligand.logFC = -0.1, receptor.logFC = -0.1)

pairLR.use.up = net.up[, "interaction_name", drop = F]
P23 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, sources.use = 11, targets.use = c(2:10), 
                        comparison = c(1, 2),  angle.x = 90, remove.isolate = T,
                        title.name = paste0("Up-regulated signaling in ", names(object.list)[1]))
pairLR.use.down = net.down[, "interaction_name", drop = F]
P24 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, sources.use = 11, targets.use = c(2:10), 
                        comparison = c(1, 2),  angle.x = 90, remove.isolate = T,
                        title.name = paste0("Down-regulated signaling in ", names(object.list)[1]))
P23 + P24
ggsave("Increased_and_decreased_signaling_between_two_group_by_diff_gene.pdf",width = 10,height = 5)

# Chord diagram
par(mfrow = c(1,2), xpd=TRUE)
# small.gap 调整角度
# lab.cex 调整
pdf("Chord_diagram_Increased_and_decreased_signaling_between_two_group_by_diff_gene.pdf",width = 10,height = 6)
netVisual_chord_gene(object.list[[2]], sources.use = 4, targets.use = c(1:12), 
                     slot.name = 'net', net = net.up, lab.cex = 1, small.gap = 8,
                     title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
netVisual_chord_gene(object.list[[1]], sources.use = 4, targets.use = c(1:12), 
                     slot.name = 'net', net = net.down, lab.cex = 1, small.gap = 8, 
                     title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
dev.off()

### 细胞通讯网络展示
### Visualize cell communication networks
# 每个通路都是3个图：
lapply(path_over, function(path){
  pathways.show <- path
  weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
  par(mfrow = c(1,2), xpd=TRUE)
  pdf(paste0(path,"_circle_signaling_pathway.pdf"),width = 8,height = 4)
  for (i in 1:length(object.list)) {
    netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
  }
  dev.off()

  par(mfrow = c(1,2), xpd=TRUE)
  ht <- list()
  for (i in 1:length(object.list)) {
    ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
  }
  pdf(paste0(path,"_heatmap_signaling_pathway.pdf"),width = 8,height = 4)
  ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
  dev.off()
  
  # Chord diagram
  
  par(mfrow = c(1,2), xpd=TRUE)
  pdf(paste0(path,"_chord_signaling_pathway.pdf"),width = 8,height = 4)
  for (i in 1:length(object.list)) {
    netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "chord",
                        small.gap = 12,
                        signaling.name = paste(pathways.show, names(object.list)[i]) )
  }
  dev.off()
})

# 选择想要查看的群
# 设定
par(mfrow = c(1, 1), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 10, targets.use = c(3:9),
                       lab.cex = 0.5, small.gap = 6,
                       title.name = paste0("Signaling from  - ", names(object.list)[i]))
}

# 按指定发送细胞群和接收细胞群展示通讯。
par(mfrow = c(1, 2), xpd=TRUE)

for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 10,
                       targets.use = c(3:9),  
                       title.name = paste0("Signaling received by  - ", 
                                           names(object.list)[i]), legend.pos.x = 10)
}

# show all the significant signaling pathways
par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 10, targets.use = c(3:9),slot.name = "netP", title.name = paste0("Signaling pathways sending from tumor cells - ", names(object.list)[i]), legend.pos.x = 10)
}

# step 5 #####
plotGeneExpression(cellchat, signaling = "CSF", split.by = "datasets", colors.ggplot = T)
ggsave("Violin_gene_expression_in_every_celltype.pdf")
# 保存对象
save(cellchat, file = "cellchat_comparisonAnalysis.Rdata")

# 差异比较 去除SPP1通路
pairs <- setdiff(cellchat@netP$RT$pathways, 'SPP1')
netVisual_bubble(cellchat, signaling = pairs, sources.use = 11, targets.use = c(1:11),  
                 comparison = c(1, 2), angle.x = 45)
ggsave("Comparing_communications_SPP1_merged_object.pdf", width = 8.5, height = 9)

# information flow
P23 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
P24 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
P23 + P24
ggsave("info_flow.pdf", width = 8, height = 10)

