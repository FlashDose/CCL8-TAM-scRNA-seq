# Figure 5：Mac_Ccl8差异表达与通讯
# Figure 5: Mac_Ccl8 differential expression and communication
# Created by: Haonan Yang

## 环境设置与依赖
## Environment setup and packages
library(EnhancedVolcano)
library(scRNAtoolVis)
library(Seurat)
library(clusterProfiler)
library(ggsci)
library(ggplot2)
library(stringr)
library(patchwork)
library(DOSE)
library(enrichplot)
library(CellChat)
library(NMF)
library(ggalluvial)
library(cowplot)
library(data.table)
library(ComplexHeatmap)
library(ggpubr)
library(RColorBrewer)
library(future)
library(dplyr)

## 1. Mac_Ccl8条件差异、火山图、基因表达和签名展示
## 1. Mac_Ccl8 differential expression and signature visualization

options(stringsAsFactors = F) 

d='figures-deg_then_anno/'
dir.create(d)  

setwd('figure_update/')
load('seurat_anno_update.Rdata')
Idents(sce.all.int) = sce.all.int$celltype  # 因step1保存时未修改ident，所以需手动设置
table(sce.all.int@active.ident)
sce = sce.all.int

# 设置NT和RT实验组。
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

gplots::balloonplot(table(sce$group,sce$celltype ))

Idents(sce) = sce$group
table(Idents(sce))
degs = lapply(unique(sce$celltype), function(x){
  FindMarkers(sce[,sce$celltype==x],ident.1 = 'RT',
              ident.2 = 'NT')
})
names(degs) <- as.character(unique(sce$celltype))
stopifnot(!anyDuplicated(names(degs)))
# 保存差异基因list
saveRDS(degs, file = 'degs_RT_NT_named.rds')

lapply(names(degs), function(x){
  res=degs[[x]]
  EnhancedVolcano(res,
                  lab = rownames(res),
                  x = 'avg_log2FC',
                  y = 'p_val_adj')
  ggsave(paste0('EnhancedVolcano_for_',x,'.pdf'),width = 8,height = 7)
})

setwd('../')

# 新的可视化形式 ###

# 数据处理：jjvolcano的输入数据为Findallmarkers结果，数据形式是data.frame，必须有cluster和gene column
# 对每一个cluster findmarkers结果是list，需要转换成一个长表数据框

setwd(d)

# 将基因名加入差异表达结果。
deg=degs
test <- lapply(deg, function(x){mutate(x, gene = rownames(x))})

# 按行合并各细胞群的差异表达结果。
# 有帮助的信息来源:https://cloud.tencent.com/developer/article/1983755

condition_degs <- data.table::rbindlist(test, idcol = 'cluster')

colour=pal_npg("nrc")(10)

P2 = jjVolcano(diffData = condition_degs,
          log2FC.cutoff = 0.25, 
          size  = 3, #设置字体的大小，点的大小是pSize
          fontface = 'italic', #设置字体形式
          # aesCol = c('purple','orange'), #设置点的颜色
          tile.col = colour, #设置cluster的颜色
          # col.type = "adjustP", #设置矫正方式
          topGeneN = 10, #设置展示topN的基因
          legend.position = 'none'
)

ggsave('Mac_deg_complexheatmap.pdf', width = 10.8, height = 6.8)

setwd('../')

# 设置热图样式。
stopifnot("Mac_Ccl8" %in% names(degs))
res=degs[["Mac_Ccl8"]]
genes_display = c('Ier3','Ccl8','C1qb','Fth1','Lgals3bp','Wfdc17','Pf4','Mmp9','Lyve1','Icam1',
                  'H2-Eb1','H2-Aa','H2-Ab1','Il1b','Ccl4','Ifnb1','Cxcl10','Cxcl9','Tnf')

P1 <- EnhancedVolcano(res,
                     lab = rownames(res),
                     x = 'avg_log2FC',
                     y = 'p_val_adj',
                     ylab = '-Log10(adjusted P value)',
                     title = 'DEGs of Mac_Ccl8', titleLabSize = 14,
                     subtitle = NULL,
                     caption = NULL,
                     FCcutoff = 0.5,
                     pCutoff = 1e-03,
                     col = c("grey","grey","grey","red"),
                     pointSize = 1.5,
                     colAlpha = 1,
                     labSize = 2.5,
                     xlim = c(-2.5, 2.5),
                     ylim = c(0, 100),
                     selectLab = c(genes_display),
                     drawConnectors = TRUE,
                     widthConnectors = 0.75,
                     boxedLabels = TRUE
                     )

P1 + theme_bw() + theme(legend.position = 'none', plot.title = element_text(hjust = 0.5, size = 12),
                       panel.border = element_rect(linewidth = 0.5),
                       panel.grid.major = element_blank(),
                       panel.grid.minor = element_blank())

ggsave('Mac_Ccl8_deg_heatmap.pdf', width = 4.5, height = 4)

# 单核巨噬细胞不分细胞类型，直接比较组间CCL和M2基因表达情况
Idents(sce) = sce$celltype
sce_dcinvert = subset(sce, ident='DCs',invert = TRUE)

ccl_mini = c(paste0('Ccl',c(2,3,4,7,8,12)))
M1 <- c('IL23','TNF','CXCL9','CXCL10','CXCL11','CD80','CD86','IL1A','IL1B','IL6','CCL5','IRF5','IRF1','CD40','IDO1','KYNU','CCR7')
# M2 <- c('IL4R','CCL4','CCL13','CCL20','CCL17','CCL18','CCL22','CCL24','LYVE1','VEGFA','VEGFB','VEGFC','VEGFD','EGF','CTSA','CTSB','CTSC','CTSD','TGFB1','TGFB2','TGFB3','MMP14','MMP19','MMP9','CLEC7A','WNT7B','FASL','TNFSF12','TNFSF8','CD276','VTCN1','MSR1','FN1','IRF4')
M2 <- c('IL10','IL4R','CSF1R','CCL1','CCL4','CCL13','LYVE1','VEGFA','EGF','CTSA','CTSB','CTSC','CTSD','TGFB1','MMP14','MMP19','MMP9','CLEC7A','WNT7B','FASL','CD276','VTCN1','MRC1','MSR1','FN1','IRF4')
M1_check <- str_to_title(M1)
M2_check <- str_to_title(M2)

### M1标记基因表达
### M1 marker gene expression
P3 <- VlnPlot(sce_dcinvert,features = M1_check, cols = c('#3C5488B2','#E64B35B2'),
              group.by  = 'group',split.by = "group",
              flip = T,stack = T)
P4 = P3 + theme(axis.text.x = element_text(size = 9, angle = 0, hjust = 0.5, vjust = 0.8),
           strip.text.y.right = element_text(size = 8),
           axis.title.x = element_blank(),
           legend.position = 'top',
           legend.key.size = unit(0.5,'cm'),
           legend.justification = "top",
           legend.text = element_text(size = 10)) + 
            labs(title = 'M1 Signature') + theme(plot.title = element_text(size = 8, hjust = 0.5))
ggsave(P4,file="M1_genes_Myeloid_vln.pdf",width = 2,height = 4)

### M2标记基因表达
### M2 marker gene expression
P5 <- VlnPlot(sce_dcinvert,features = M2_check, cols = c('#3C5488B2','#E64B35B2'),
              group.by  = 'group',split.by = "group",
              flip = T,stack = T)
P6 = P5 + theme(axis.text.x = element_text(size = 9, angle = 0, hjust = 0.5), 
           strip.text.y.right = element_text(size = 8),
           axis.title.x = element_blank(),
           legend.position = 'top',
           legend.key.size = unit(0.5,'cm'),
           legend.justification = "top",
           legend.text = element_text(size = 10)) +
  labs(title = 'M2 Signature') + theme(plot.title = element_text(size = 8, hjust = 0.5, vjust = 0.8))
ggsave(P6, file="M2_genes_Myeloid_vln.pdf",width = 2,height = 4)

# Patchwork拼图

(P4 | P6) + plot_layout(guides = 'collect') & theme(legend.position = 'null') 
ggsave("M1_M2_combined_Myeloid_vln.pdf",width = 4,height = 4)

sce_ccl8 = subset(sce, idents = 'Mac_Ccl8')
DotPlot(sce_ccl8, features = ccl_mini,group.by = 'group')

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

A <- singlecell_gene_test(sce_ccl8, 
                          genes.use = ccl_mini,
                          group.by = 'group', 
                          comp = c("RT", "NT"))

anno_sig <- A$sig

P7 <- VlnPlot(sce_ccl8, 
                         cols = c("#377EB8", "#E41A1C"),
                         pt.size = 0,
                         group.by = "group",
                         features = ccl_mini, 
                         ncol = 3, 
                         log = FALSE,
                         combine = FALSE)

for(i in 1:length(P7)) {
  data <- P7[[i]]$data
  colnames(data)[1] <- 'gene'
  P7[[i]] <- P7[[i]] + 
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
CombinePlots(P7)

ggsave('Mac_ccl8_ccgenes_vln.pdf', width = 5.7, height = 4.4)

P8 = VlnPlot(sce_ccl8, features = 'Ccl7',group.by = 'group', pt.size = 0)
data <- P8$data
colnames(data)[1] <- 'gene'
P8 + theme_classic() + 
  theme(axis.text.x = element_text(size = 10,color="black"),
        axis.text.y = element_text(size = 10,color="black"),
        axis.title.y= element_text(size=12,color="black"),
        axis.title.x = element_blank(),
        legend.position='none')+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))+
  scale_x_discrete(labels = c("NT","RT"))+
  geom_signif(annotations = A$sig[A$gene == 'Ccl7'],
              y_position = max(data$gene)+0.5,
              xmin = 1,
              xmax = 2,
              tip_length = 1)

## 2. Mac_Ccl8差异基因功能富集
## 2. Functional enrichment of Mac_Ccl8 differential genes

### 富集分析输入
### Enrichment analysis inputs
# ClusterProfiler Enrichment

setwd('./figure_update/')

### Mac_Ccl8组间功能富集
### Functional enrichment of Mac_Ccl8 differential genes
stopifnot(!is.null(names(degs)), "Mac_Ccl8" %in% names(degs))

# 取Mac_Ccl8亚群差异基因
deg = degs[["Mac_Ccl8"]]
# 将基因名作为symbol列
deg <- mutate(deg,symbol=rownames(deg))
logFC_t=1
p_t = 0.05
k1 = (deg$p_val < p_t)&(deg$avg_log2FC < -logFC_t)
k2 = (deg$p_val < p_t)&(deg$avg_log2FC > logFC_t)
deg <- mutate(deg,change = ifelse(k1,"down",ifelse(k2,"up","stable")))
table(deg$change)
### 基因标识符转换
### Convert gene identifiers
s2e <- bitr(deg$symbol, 
            fromType = "SYMBOL",
            toType = "ENTREZID",
            OrgDb = 'org.Mm.eg.db') #人类Hs
# 其他物种http://bioconductor.org/packages/release/BiocViews.html#___OrgDb
deg <- inner_join(deg,s2e,by=c("symbol"="SYMBOL"))

# 输入数据
gene_up = deg$ENTREZID[deg$change == 'up'] 
gene_down = deg$ENTREZID[deg$change == 'down'] 

### 上调基因GO富集
### GO enrichment of upregulated genes
ego <- enrichGO(gene          = gene_up,
                OrgDb         = org.Mm.eg.db,
                ont           = "MF",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.01,
                qvalueCutoff  = 0.05,
                readable      = TRUE)

# 可视化
P6 = barplot(ego, showCategory=10) 
P9 = P6 + labs(title = 'RT Upregulation') + theme(plot.title = element_text(face = 'bold',size=10,hjust = 0.5),
                                             axis.text.y = element_text(size = 9))
ggsave('Mac_Ccl8_UP_GOMF.pdf', width = 5.4, height = 4.3)

### 下调基因GO富集
### GO enrichment of downregulated genes
ego_down <- enrichGO(gene     = gene_down,
                OrgDb         = org.Mm.eg.db,
                ont           = "MF",
                pAdjustMethod = "BH",
                pvalueCutoff  = 0.01,
                qvalueCutoff  = 0.05,
                readable      = TRUE)

# 可视化
selected_pathways = ego_down@result$Description[c(1,2,7,8,10,12,17,18,19,21,22)]
P10 = barplot(ego_down, showCategory=selected_pathways) 
P11 = P10 + labs(title = 'RT Downregulation') + theme(plot.title = element_text(face = 'bold',size=10,hjust = 0.5),
                                             axis.text.y = element_text(size = 9))
  
ggsave('Mac_Ccl8_Down_GOMF.pdf', width = 5.4, height = 4.3)

# 拼图

(P11|P9) 
ggsave('Mac_Ccl8_GOMF_combine.pdf', width = 11, height = 4.3)

### 上调基因KEGG富集
### KEGG enrichment of upregulated genes
kk_up <- enrichKEGG(gene      = gene_up,
                 organism     = 'mmu',
                 pvalueCutoff = 0.05)

# 可视化
# 删除kk中‘ - Mus musculus (house mouse)’部分再可视化
kk_up@result$Description = str_remove(kk_up@result$Description,
                                                 " - Mus musculus \\(house mouse\\)")
selected_pathways = kk_up@result$Description[c(2,5,6,12,13,15,16,20,21,24,36)]
P9 = barplot(kk_up, showCategory=selected_pathways) 
P9 + labs(title = 'RT UPregulation') + theme(plot.title = element_text(face = 'bold',size=10,hjust = 0.5),
                                               axis.text.y = element_text(size = 9))
ggsave('Mac_Ccl8_UP_KEGG.pdf', width = 5.4, height = 4.3)

### 下调基因KEGG富集
### KEGG enrichment of downregulated genes
kk_down <- enrichKEGG(gene      = gene_down,
                    organism     = 'mmu',
                    pvalueCutoff = 0.05)

# 可视化
# 删除kk中‘ - Mus musculus (house mouse)’部分再可视化
kk_down@result$Description = str_remove(kk_down@result$Description,
                                      " - Mus musculus \\(house mouse\\)")
selected_pathways = kk_down@result$Description[c(1,4,10,15,24,26,28,41,69,74)]
P9 = barplot(kk_down, showCategory=selected_pathways) 
P9 + labs(title = 'RT Downregulation') + theme(plot.title = element_text(face = 'bold',size=10,hjust = 0.5),
                                             axis.text.y = element_text(size = 9))
ggsave('Mac_Ccl8_Down_KEGG.pdf', width = 5.4, height = 4.3)

## 3. Mac_Ccl8基因集富集分析
## 3. Gene set enrichment analysis of Mac_Ccl8

### 准备基因与效应量
### Prepare gene identifiers and fold changes
deglist = deg[,c('avg_log2FC','ENTREZID')]
### 按效应量排序
### Rank genes by fold change
genelist = deglist[,1]
names(genelist) = deglist[,2]
geneList = sort(genelist, decreasing = TRUE)
### 读取GMT基因集
### Read GMT gene sets
geneset <- read.gmt("input/mh.all.v2023.2.Mm.entrez.gmt")  
geneset$term = str_remove(geneset$term,"HALLMARK_")

### HALLMARK富集
### HALLMARK enrichment
edo2 <- GSEA(geneList, TERM2GENE = geneset)
gseaplot2(edo2, geneSetID = 1, title = edo2$Description[1])
pdf('ccl8_deg_gsea.pdf', width = 5, height = 4.4)
P12 = gseaplot2(edo2, geneSetID = c(1,4))
P12[[1]]=P12[[1]]+ theme(legend.text = element_text(hjust = 0.05, size = 6),legend.key.size = unit(0.5,'cm'))
dev.off()
### WikiPathways富集
### WikiPathways enrichment
genesetwiki <- read.gmt("input/m2.cp.wikipathways.v2023.2.Mm.entrez.gmt")  
genesetwiki$term = str_remove(genesetwiki$term,"WP_")
edo3 <- GSEA(geneList, TERM2GENE = genesetwiki)
gseaplot2(edo3, geneSetID = 1, title = edo3$Description[1])

### REACTOME基因集富集
### REACTOME gene set enrichment
genesetREA <- read.gmt("input/m2.cp.reactome.v2023.2.Mm.entrez.gmt")  
genesetREA$term = str_remove(genesetREA$term,"REACTOME_")
edo4 <- GSEA(geneList, TERM2GENE = genesetREA)
gseaplot2(edo4, geneSetID = 10, title = edo4$Description[10])

setwd("../")

## 4. 细胞通讯单组建模与CCL网络分析
## 4. Cell communication modeling
# Blog: http://www.bio-info-trainee.com/
# Forum:  http://www.biotrainee.com/thread-1376-1-1.html
 
d='figures-single_cellchat/'
dir.create(d)
setwd(d) 

### 小鼠细胞通讯建模函数
### Mouse cell communication modeling function
run_CellChat_single_mice <- function(scRNA, pro='single'){
  d=paste0(pro,'_single_cellchat')
  dir.create(d)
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
  # 使用完整数据库（不限定Secreted Signaling）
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
  path = cellchat@netP$pathways             #富集到的信号通路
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
    P13 <- netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Reds")
    print(P13)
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
  
  nPatterns = 3   # k值由selectK(cellchat, pattern = "outgoing")评估选择
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
  # river plot
  P13 = netAnalysis_river(cellchat, pattern = "outgoing")
  ggsave(paste0(pro,"_com_pattern_outgoing_river.pdf"), P13, width = 12, height = 6)
  # dot plot
  P13 = netAnalysis_dot(cellchat, pattern = "outgoing",dot.size = 4)
  ggsave(paste0(pro,"_com_pattern_outgoing_dot.pdf"), P13, width = 9, height = 6)

  nPatterns = 3 
  cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", 
                                            k = nPatterns)
  # river plot
  P13 = netAnalysis_river(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_river.pdf"), P13, width = 12, height = 6)
  # dot plot
  P13 = netAnalysis_dot(cellchat, pattern = "incoming")
  ggsave(paste0(pro,"_com_pattern_incoming_dot.pdf"), P13, width = 9, height = 6)
  
  
  setwd('../')
  
  save(cellchat, file = paste0(pro,"_cellchat.Rdata"))
   
}

### 按实验组分析
### Analyze experimental groups
load('input/subtumor_combine.Rdata')
Idents(sce.all.int)=sce.all.int$celltype
sce.tumor <- subset(sce.all.int, ident= c('Tumor cells'))
# sce.tumor = subset(sce.tumor, downsample=10000)  # 不取子集，使用全部肿瘤细胞
table(sce.tumor$celltype)
load("../figure_update/seurat_anno_update.Rdata")
Idents(sce.all.int)=sce.all.int$celltype
table(sce.all.int@active.ident)
sce.mac=sce.all.int
sce <- merge(sce.tumor,sce.mac)
table(sce$celltype)

# 细胞通讯分析使用全部细胞，不取子集
# scRNA = subset(sce,downsample=4000)

# 全局cellchat
run_CellChat_single_mice(sce,'Combine')

# 增加分组信息
sce$group <- "NA"
sce@meta.data[which(sce$orig.ident %in% "BCON"),"group"] <- "NT"
sce@meta.data[which(sce$orig.ident %in% c("B70","B79","B80")),"group"] <- "RT"
table(sce$group)

scRNA = sce[,sce$group=='NT']
run_CellChat_single_mice(scRNA,'NT')
scRNA = sce[,sce$group=='RT']
run_CellChat_single_mice(scRNA,'RT')

# 取子集去除DC再绘制pattern river plot
# netAnalysis_river可通过sources.use限定发送细胞群。
# source https://github.com/sqjin/CellChat/issues/210
### 细胞通讯对象子集函数
### Cell communication subsetting function
SUBCellchat <- function (object, cells.use = NULL, idents.use = NULL, group.by = NULL, 
          invert = FALSE, thresh = 0.05) {
  if (!is.null(idents.use)) {
    if (is.null(group.by)) {
      labels <- object@idents
      if (object@options$mode == "merged") {
        message("Use the joint cell labels from the merged CellChat object")
        labels <- object@idents$joint
      }
    }
    else {
      labels <- object@meta[[group.by]]
    }
    if (!is.factor(labels)) {
      labels <- factor(labels)
    }
    level.use0 <- levels(labels)
    level.use <- levels(labels)[levels(labels) %in% unique(labels)]
    if (invert) {
      level.use <- level.use[!(level.use %in% idents.use)]
    }
    else {
      level.use <- level.use[level.use %in% idents.use]
    }
    cells.use.index <- which(as.character(labels) %in% level.use)
    cells.use <- names(labels)[cells.use.index]
  }
  else if (!is.null(cells.use)) {
    labels <- object@idents
    if (object@options$mode == "merged") {
      message("Use the joint cell labels from the merged CellChat object")
      labels <- object@idents$joint
    }
    level.use0 <- levels(labels)
    level.use <- levels(labels)[levels(labels) %in% unique(as.character(labels[cells.use]))]
    cells.use.index <- which(names(labels) %in% cells.use)
  }
  else {
    stop("USER should define either `cells.use` or `idents.use`!")
  }
  cat("The subset of cell groups used for CellChat analysis are ", 
      level.use, "\n")
  if (nrow(object@data) > 0) {
    data.subset <- object@data[, cells.use.index]
  }
  else {
    data.subset <- matrix(0, nrow = 0, ncol = 0)
  }
  if (nrow(object@data.project) > 0) {
    data.project.subset <- object@data.project[, cells.use.index]
  }
  else {
    data.project.subset <- matrix(0, nrow = 0, ncol = 0)
  }
  data.signaling.subset <- object@data.signaling[, cells.use.index]
  meta.subset <- object@meta[cells.use.index, , drop = FALSE]
  if (object@options$mode == "merged") {
    idents <- object@idents[1:(length(object@idents) - 1)]
    group.existing <- level.use0[level.use0 %in% level.use]
    group.existing.index <- which(level.use0 %in% level.use)
    net.subset <- vector("list", length = length(object@net))
    netP.subset <- vector("list", length = length(object@netP))
    idents.subset <- vector("list", length = length(idents))
    names(net.subset) <- names(object@net)
    names(netP.subset) <- names(object@netP)
    names(idents.subset) <- names(object@idents[1:(length(object@idents) - 
                                                     1)])
    images.subset <- vector("list", length = length(idents))
    names(images.subset) <- names(object@idents[1:(length(object@idents) - 
                                                     1)])
    for (i in 1:length(idents)) {
      cat("Update slots object@images, object@net, object@netP, object@idents in dataset ", 
          names(object@idents)[i], "\n")
      images <- object@images[[i]]
      for (images.j in names(images)) {
        values <- images[[images.j]]
        if (images.j %in% c("coordinates")) {
          values.new <- values[cells.use.index, ]
          images[[images.j]] <- values.new
        }
        if (images.j %in% c("distance")) {
          values.new <- values[group.existing.index, 
                               group.existing.index, drop = FALSE]
          images[[images.j]] <- values.new
        }
      }
      images.subset[[i]] <- images
      net <- object@net[[i]]
      for (net.j in names(net)) {
        values <- net[[net.j]]
        if (net.j %in% c("prob", "pval")) {
          values.new <- values[group.existing.index, 
                               group.existing.index, ]
          net[[net.j]] <- values.new
        }
        if (net.j %in% c("count", "sum", "weight")) {
          values.new <- values[group.existing.index, 
                               group.existing.index]
          net[[net.j]] <- values.new
        }
      }
      net.subset[[i]] <- net
      netP = computeCommunProbPathway(net = net.subset[[i]], 
                                      pairLR.use = object@LR[[i]]$LRsig, thresh = thresh)
      netP$centr = netAnalysis_computeCentrality(net = net.subset[[i]]$prob)
      netP.subset[[i]] <- netP
      idents.subset[[i]] <- idents[[i]][names(idents[[i]]) %in% 
                                          cells.use]
      idents.subset[[i]] <- factor(idents.subset[[i]], 
                                   levels = levels(idents[[i]])[levels(idents[[i]]) %in% 
                                                                  level.use])
    }
    idents.subset$joint <- factor(object@idents$joint[cells.use.index], 
                                  levels = level.use)
  }
  else {
    cat("Update slots object@images, object@net, object@netP in a single dataset...", 
        "\n")
    group.existing <- level.use0[level.use0 %in% level.use]
    group.existing.index <- which(level.use0 %in% level.use)
    images <- object@images
    for (images.j in names(images)) {
      values <- images[[images.j]]
      if (images.j %in% c("coordinates")) {
        values.new <- values[cells.use.index, ]
        images[[images.j]] <- values.new
      }
      if (images.j %in% c("distance")) {
        values.new <- values[group.existing.index, group.existing.index, 
                             drop = FALSE]
        images[[images.j]] <- values.new
      }
    }
    images.subset <- images
    net <- object@net
    for (net.j in names(net)) {
      values <- net[[net.j]]
      if (net.j %in% c("prob", "pval")) {
        values.new <- values[group.existing.index, group.existing.index, ,
                             drop = FALSE]
        net[[net.j]] <- values.new
      }
      if (net.j %in% c("count", "sum", "weight")) {
        values.new <- values[group.existing.index, group.existing.index, 
                             drop = FALSE]
        net[[net.j]] <- values.new
      }
    }
    net.subset <- net
    netP = computeCommunProbPathway(net = net.subset, pairLR.use = object@LR$LRsig, 
                                    thresh = thresh)
    netP$centr = netAnalysis_computeCentrality(net = net.subset$prob)
    netP.subset <- netP
    idents.subset <- object@idents[cells.use.index]
    idents.subset <- factor(idents.subset, levels = level.use)
  }
  object.subset <- methods::new(Class = "CellChat", data = data.subset, 
                                data.signaling = data.signaling.subset, data.project = data.project.subset, 
                                images = images.subset, net = net.subset, netP = netP.subset, 
                                meta = meta.subset, idents = idents.subset, var.features = object@var.features, 
                                LR = object@LR, DB = object@DB, options = object@options)
  return(object.subset)
}

# 载入全部细胞的CellChat对象
load('Combine_cellchat.Rdata')
pro <- 'Combine'

cellchat_nodc = SUBCellchat(cellchat, idents.use = 'DCs', invert = TRUE) # 直接subset报错，原因不详

nPatterns = 3   # k值由selectK(cellchat, pattern = "outgoing")评估选择
cellchat_nodc <- identifyCommunicationPatterns(cellchat_nodc, pattern = "outgoing", k = nPatterns)
# river plot
P13 = netAnalysis_river(cellchat_nodc, pattern = "outgoing")
ggsave(paste0("Update_com_pattern_outgoing_river.pdf"), P13, width = 12, height = 6)

# 通讯network加入数字显示,数字较多时可视化效果不佳
pdf(paste0(pro,"_cell-cell_communication_network_summary.pdf"),
    width = 8,height = 8)
netVisual_circle(cellchat@net$count, #vertex.weight = groupSize,
                 weight.scale = T, label.edge= T, 
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, #vertex.weight = groupSize, 
                 weight.scale = T, label.edge= T, 
                 title.name = "Interaction weights/strength")
dev.off()

## 5. 细胞通讯组间比较与CCL通路展示
## 5. Comparison of cell communication and CCL signaling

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
P14 <- compareInteractions(cellchat, show.legend = F, group = names(object.list)  )
P15 <- compareInteractions(cellchat, show.legend = F, group = names(object.list)  , measure = "weight")
P14 + P15
ggsave("total_number_of_interactions_and_interaction_strength.pdf",height = 6,width = 8)

# 不同细胞类群的差异
par(mfrow = c(1,2), xpd=TRUE)
pdf("Differential_number_of_interactions_or_interaction_strength.pdf",height = 6,width = 7)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
dev.off()

# heamap 红色增加  蓝色减少
pdf("Heatmap_differential_number_of_interactions_or_interaction_strength.pdf",height = 8,width = 10)
P14 <- netVisual_heatmap(cellchat)
P15 <- netVisual_heatmap(cellchat, measure = "weight")
P14 + P15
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
P14 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Mac_Ccl8")
P14 = P14 + theme(legend.position = c(0.78,0.4), legend.text = element_text(size=6), 
                   legend.background = element_rect(fill=NA))
P15 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "Tumor cells")
P15 = P15 + theme(legend.position = c(0.78,0.3), legend.text = element_text(size=6), 
                  legend.background = element_rect(fill=NA))
P13=patchwork::wrap_plots(plots = list(P14,P15))
ggsave("sig_signaling_change_between_database.pdf",
       plot = P13,
       height = 6,width = 8)


# 识别保守和特殊的通路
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
P14 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
P15 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
P14 + P15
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
# 选择通路进行可视化
path_sel = path_over[path_over!='TNF' & path_over!='APP' & path_over!='CD45'& path_over!='CD137']
netVisual_bubble(cellchat, signaling = path_sel, sources.use = 2, targets.use = c(2:10),  comparison = c(1, 2), angle.x = 45)
ggsave("Comparing_communications_11_merged_object.pdf",width = 6.6,height = 7.4)

P14 <- netVisual_bubble(cellchat, sources.use = 2, targets.use = c(2:10),  comparison = c(1, 2),
                        max.dataset = 2, 
                        title.name = "Increased signaling in RT", 
                        angle.x = 45, remove.isolate = T)
P15 <- netVisual_bubble(cellchat, sources.use = 2, targets.use = c(2:10),  comparison = c(1, 2), 
                        max.dataset = 1, 
                        title.name = "Decreased signaling in RT",
                        angle.x = 45, remove.isolate = T)
P14 + P15
ggsave("Increased_and_decreased_signaling_between_two_group.pdf",width = 10,height = 6)

# 通过差异表达分析来识别通路
# define a positive dataset, i.e., the dataset with positive fold change against the other dataset
pos.dataset = gp[2]
# define a char name used for storing the results of differential expression analysis
features.name = pos.dataset
# perform differential expression analysis
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets",
                                       pos.dataset = pos.dataset, features.name = features.name,
                                       only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name)

# extract the ligand-receptor pairs with upregulated ligands in RT
net.up <- subsetCommunication(cellchat, net = net, datasets = gp[2],ligand.logFC = 0.2, receptor.logFC = NULL)
# extract the ligand-receptor pairs with downregulated ligands and receptors in RT, i.e., upregulated in NT
net.down <- subsetCommunication(cellchat, net = net, datasets = gp[1],ligand.logFC = -0.1, receptor.logFC = -0.1)

pairLR.use.up = net.up[, "interaction_name", drop = F]
P14 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, sources.use = 2, targets.use = c(2:10), 
                        comparison = c(1, 2),  angle.x = 90, remove.isolate = T,
                        title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
pairLR.use.down = net.down[, "interaction_name", drop = F]
P15 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, sources.use = 2, targets.use = c(2:10), 
                        comparison = c(1, 2),  angle.x = 90, remove.isolate = T,
                        title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
P14 + P15
ggsave("Increased_and_decreased_signaling_between_two_group_by_diff_gene.pdf",width = 10,height = 7)

# Chord diagram
par(mfrow = c(1,2), xpd=TRUE)
# small.gap 调整角度
# lab.cex 调整
pdf("Chord_diagram_Increased_and_decreased_signaling_between_two_group_by_diff_gene.pdf",width = 8,height = 6)
netVisual_chord_gene(object.list[[2]], sources.use = 2, targets.use = c(2:10), 
                     slot.name = 'net', net = net.up, lab.cex = 0.5, small.gap = 3.5,
                     title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
netVisual_chord_gene(object.list[[1]], sources.use = 2, targets.use = c(2:10), 
                     slot.name = 'net', net = net.down, lab.cex = 0.5, small.gap = 3.5, 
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
  netVisual_chord_gene(object.list[[i]], sources.use = 2, targets.use = c(1:10),
                       lab.cex = 0.5, small.gap = 6,
                       title.name = paste0("Signaling from  - ", names(object.list)[i]))
}

# 按指定发送细胞群和接收细胞群展示通讯。
par(mfrow = c(1, 2), xpd=TRUE)

for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 2,
                       targets.use = c(1:10),  
                       title.name = paste0("Signaling received by  - ", 
                                           names(object.list)[i]), legend.pos.x = 10)
}

# show all the significant signaling pathways
par(mfrow = c(1, 2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_chord_gene(object.list[[i]], sources.use = 2, targets.use = c(1:10),slot.name = "netP", title.name = paste0("Signaling pathways sending from tumor cells - ", names(object.list)[i]), legend.pos.x = 10)
}

plotGeneExpression(cellchat, signaling = c("CSF",'CCL'), split.by = "datasets", colors.ggplot = T)
ggsave("Violin_gene_expression_in_every_celltype.pdf")
# 保存对象
save(cellchat, file = "cellchat_comparisonAnalysis.Rdata")

# 差异比较 去除SPP1通路
pairs <- setdiff(cellchat@netP$RT$pathways, 'SPP1')
netVisual_bubble(cellchat, signaling = pairs, sources.use = 11, targets.use = c(1:11),  
                 comparison = c(1, 2), angle.x = 45)
ggsave("Comparing_communications_SPP1_merged_object.pdf", width = 8.5, height = 9)

# information flow
P14 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
P15 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
P14 + P15
ggsave("info_flow.pdf", width = 8, height = 10)

