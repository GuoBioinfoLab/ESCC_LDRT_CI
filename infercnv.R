rm(list=ls())
options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)
library(future)
#revise
plan(multisession, workers = 10)  
options(future.globals.maxSize = 100000 * 1024^4)
setwd("Epithelial/") 
dir.create("CNV")
setwd("CNV")
set.seed(12345)
sce=readRDS( "../sce.annote.rds")
resolution1 <- "RNA_snn_res.0.2"
table(sce$RNA_snn_res.0.2)
epi <- sce[,!(sce$RNA_snn_res.0.2 %in% c(8,9))]

umap =DimPlot(epi, reduction = "umap",
              group.by = resolution1,label = T) #+
umap
ggsave(paste0(resolution1,'_umap.pdf'),width = 9,height = 7)

cancer1 <- c("ITGA6","KRT1","UCHL1","SERPINE1","CCND1")
#Single-cell profiling of response to neoadjuvant chemo-immunotherapy in surgically resectable esophageal squamous cell carcinoma
DotPlot(epi, features = cancer1,group.by = resolution1) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,       # 调整字体大小
      vjust = 0.5     # 垂直对齐微调
    ),
    plot.margin = margin(10, 10, 10, 30)  # 增加底部边距（防止标签被裁剪）
  )

cancer1 <- c("EPCAM", "TSTA3", "NECTIN4", "SFN", 
              "KRT5", "KRT16", "KRT18", "KRT17", "KRT19", "KRT6A", "KRT6B")
DotPlot(epi, features = cancer1,group.by = resolution1) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,       # 调整字体大小
      vjust = 0.5     # 垂直对齐微调
    ),
    plot.margin = margin(10, 10, 10, 30)  # 增加底部边距（防止标签被裁剪）
  )
###CNV分析确证####
#1.准备输入文件开始分析之前，需要准备三个文件，https://github.com/broadinstitute/inferCNV/wiki/File-Definitions
#1.1表达矩阵文件。counts矩阵，每列为一个细胞，每行为一个基因。
library(infercnv)
dir.create("CNV")
setwd("CNV") 

###吃亏上当一百年，如果不加前缀，后面0-20直接变成了1-21
load("../../../Tcell/finaltype2/t_meta.Rdata")
tcell <- rownames(t_meta)
tcell <- sample(tcell, size = 500, replace = FALSE)

load("../../../Bcell/finaltype2/t_meta.Rdata")
bcell <- rownames(t_meta)
bcell <- sample(bcell, size = 500, replace = FALSE)

sce <- readRDS("../../../../3-auto_annotate/sce.clean.rds")
epi_meta <- data.frame(epi@meta.data)
epi_meta$rowname <- rownames(epi_meta)
epi_meta2 <-  epi_meta %>%
  group_by(RNA_snn_res.0.2) %>%
  sample_n(size = min(500, n()), replace = FALSE) %>%
  ungroup()
epi_meta2$RNA_snn_res.0.2 <- paste0("C",epi_meta2$RNA_snn_res.0.2)
epi_n <- epi_meta2$rowname
sce <- sce[,colnames(sce) %in% c(tcell,bcell,epi_n)]
sce <- sce[rowSums(sce) > 0,]
dim(sce)

groupinfo=data.frame(v1= c(tcell,bcell,epi_n),
                     v2=c(rep('tcell',length(tcell)),
                           rep('bcell',length(bcell)),
                     epi_meta2$RNA_snn_res.0.2))
rownames(groupinfo) <- groupinfo$v1
groupinfo <- groupinfo[colnames(sce),]
sum(colnames(sce) != groupinfo$v1)
counts <- GetAssayData(sce, layer = "counts")

library(AnnoProbe)
geneInfor=annoGene(rownames(counts),"SYMBOL",'human')
colnames(geneInfor)
geneInfor <- geneInfor %>% select(SYMBOL,chr,start,end)
z <- as.data.frame(table(geneInfor$SYMBOL))
z <- z$Var1[z$Freq > 1]
geneInfor <- geneInfor[!duplicated(geneInfor$SYMBOL), ]
z %in% geneInfor$SYMBOL
unique(geneInfor$chr)
## 1) remove mitochondrial genes (names starting with "MT-")
keep <- !grepl("^MT-|^mt-", rownames(geneInfor))
# 2) remove ribosomal genes (RPS/RPL) and hemoglobin genes
keep <- keep & !grepl("^RPS|^RPL|^HBA|^HBB", rownames(geneInfor), ignore.case = TRUE)
keep <- keep & !(geneInfor$chr %in% c("chrX","chrY","chrM"))
geneInfor <- geneInfor[keep,]
unique(geneInfor$chr)
## 这里可以去除性染色体
# 也可以把染色体排序方式改变
counts <- counts[rownames(counts) %in% geneInfor$SYMBOL,]
counts <- counts[match(geneInfor$SYMBOL,rownames(counts)),]

library(infercnv)
rownames(groupinfo) <- groupinfo$v1
groupinfo <- groupinfo %>% select(-v1)
rownames(geneInfor) <- geneInfor$SYMBOL
geneInfor <- geneInfor %>% select(-SYMBOL)
infercnv_obj = CreateInfercnvObject(raw_counts_matrix=counts,
                                    annotations_file=groupinfo,
                                    delim="\t",
                                    gene_order_file= geneInfor,
                                    ref_group_names=c('tcell',
                                                      'bcell'))  ## 这个取决于自己的分组信息里面的
unlink("infercnv_output/",recursive = T)
# cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
infercnv_obj2 = infercnv::run(infercnv_obj,
                              cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                              out_dir= "infercnv_output",  # dir is auto-created for storing outputs
                              cluster_by_groups=TRUE ,   # cluster
                              #write_expr_matrix = T, #评分文件
                              output_format = "pdf",
                              num_threads = 5,
                              hclust_method="ward.D2", 
                              plot_steps=TRUE)
# infercnv::plot_cnv(
#   infercnv_obj2,
#   output_filename = "infercnv_recolor",
#   output_format   = "pdf",
#   plot_chr_scale  = TRUE,
#   # 关键：包成函数，而不是直接给向量
#   custom_color_pal = colorRampPalette(c("#053061", "white", "#67001F"))
# )
#save(groupinfo,geneInfor,dat,epi_sce,file = 'infercnv.Rdata')

#应用infercnv的结果
infer_CNV_obj<-readRDS('infercnv_output/run.final.infercnv_obj')
expr<-infer_CNV_obj@expr.data
expr[1:4,1:4]
data_cnv<-as.data.frame(expr)
dim(expr)
colnames(data_cnv)
rownames(data_cnv)

meta = sce@meta.data
###如果从CNV图实在分不清，也可以看看CNVscore
#run.final.infercnv_obj对象文件

tmp1 = expr[,infer_CNV_obj@reference_grouped_cell_indices$tcell]
tmp2 = expr[,infer_CNV_obj@reference_grouped_cell_indices$bcell]
tmp= cbind(tmp1,tmp2)
down=mean(rowMeans(tmp)) - 2 * mean( apply(tmp, 1, sd)) ## 定义拷贝数减少的阈值
up=mean(rowMeans(tmp)) + 2 * mean( apply(tmp, 1, sd)) ### 定义拷贝数增加的阈值
oneCopy=up-down
#正态分布：假设基因表达数据在正常细胞中服从正态分布，那么大部分（约95%）的正常细胞的表达值会落在平均值加减两倍标准差的范围内。
#阈值设定：通过设定 down 和 up 阈值，可以区分出显著低于或高于正常范围的表达值，从而推断拷贝数的减少或增加。
#单位拷贝变化：oneCopy 的计算是为了量化拷贝数变化的程度，便于后续对拷贝数变异进行分类和评分
oneCopy
a1= down- 2*oneCopy
a2= down- 1*oneCopy
down;up
a3= up +  1*oneCopy
a4= up + 2*oneCopy 
  
cnv_score_table<-infer_CNV_obj@expr.data
cnv_score_table[1:4,1:4]
cnv_score_mat <- as.matrix(cnv_score_table)
  
# Scoring
cnv_score_table[cnv_score_mat > 0 & cnv_score_mat < a2] <- "A" #complete loss. 2pts
cnv_score_table[cnv_score_mat >= a2 & cnv_score_mat < down] <- "B" #loss of one copy. 1pts
cnv_score_table[cnv_score_mat >= down & cnv_score_mat <  up ] <- "C" #Neutral. 0pts
cnv_score_table[cnv_score_mat >= up  & cnv_score_mat <= a3] <- "D" #addition of one copy. 1pts
cnv_score_table[cnv_score_mat > a3  & cnv_score_mat <= a4 ] <- "E" #addition of two copies. 2pts
cnv_score_table[cnv_score_mat > a4] <- "F" #addition of more than two copies. 2pts
  
# Check
table(cnv_score_table[,1])
# Replace with score 
cnv_score_table_pts <- cnv_score_mat
rm(cnv_score_mat)
# 
cnv_score_table_pts[cnv_score_table == "A"] <- 2
cnv_score_table_pts[cnv_score_table == "B"] <- 1
cnv_score_table_pts[cnv_score_table == "C"] <- 0
cnv_score_table_pts[cnv_score_table == "D"] <- 1
cnv_score_table_pts[cnv_score_table == "E"] <- 2
cnv_score_table_pts[cnv_score_table == "F"] <- 2
  
cnv_score_table_pts[1:4,1:4]
str(  as.data.frame(cnv_score_table_pts[1:4,1:4])) 
cell_scores_CNV <- as.data.frame(colSums(cnv_score_table_pts))
  
colnames(cell_scores_CNV) <- "cnv_score" 
head(cell_scores_CNV) 
score=cell_scores_CNV
sum(rownames(score) != rownames(groupinfo))

score$group = groupinfo$v2
colnames(score)
library(ggthemes)
library(ggplot2)
score$group <- gsub("tcell","Tcell",score$group)
score$group <- gsub("bcell","Bcell",score$group)
p <- ggplot(score, aes(x = group, y = cnv_score, fill = group)) +
  geom_boxplot() +
  theme(legend.position = "none") +
  labs(x = "", y = "CNV Score") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.grid = element_blank(), panel.background = element_rect(fill = 'transparent', color = 'black',linewidth = 1))
p

ggsave(p, file = "CNV_score.pdf", width = length(unique(score$group)) / 1.5, height = 5)
###推测3有可能是正常上皮
data1 <- score %>%
  group_by(group) %>%                # 按分组列分组
  summarise(median_value = median(cnv_score)) %>%  # 计算每组中位数
  mutate(is_gt_1500 = median_value > 700)    # 判断中位数是否大于1500
idt <- data1$group[data1$is_gt_1500]
#setwd('../')
#####细胞生物学命名
length1 <- length(unique(epi$RNA_snn_res.0.2))
celltype=data.frame(ClusterID= 0:c(length1 - 1),
                    celltype=  0:c(length1 - 1)) 
# 这里强烈依赖于生物学背景，看dotplot的基因表达量情况来人工审查单细胞亚群名字
#idt <- gsub("C","",idt)
meta <- read.delim("../../../../../../meta.txt")
meta1 <- meta %>% select(id,surgery,effect,number,group1,group2)

#3为正常细胞
epi$subtype <-  as.character(epi$RNA_snn_res.0.2)
epi@meta.data <- epi@meta.data %>%
  mutate(subtype = ifelse(subtype == "3", "Normal cell", "Malignant cell"))
umap =DimPlot(epi, reduction = "umap",
              group.by = "subtype",label = T) #+
umap

########final score################
unique(score$group)
score$celltype <- score$group
score$celltype[score$celltype %in% paste0("C",0:7)] <- "Malignant cell"
score$celltype[score$group %in% ("C3")] <- "Normal cell"
score$celltype[score$group %in% ("Tcell")] <- "T/NK"
comp1 <- list(c("Malignant cell","Normal cell"))


p <- ggplot(score, aes(x = celltype, y = cnv_score, color = celltype)) +
  geom_violin() +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.2,
    color = "black",
    size = 0.1
  ) +
  scale_color_manual(values = c(
    "T/NK" = "#FF6B6B", # 更柔和的红色
    "Bcell" = "#33A02C",      # 绿色
    "Malignant cell" = "#4E79A7",  # 沉稳的蓝灰色
    "Normal cell" = "#E69F00"    # 温暖的橙黄色
  )) + 
  theme_classic() +
  labs(x = "", y = "CNV Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 0.5),
        legend.position = "none",
        panel.grid = element_blank(), panel.background = element_rect(fill = 'transparent')) +
  stat_compare_means(paired = F,
                     method = "wilcox.test",comparisons = comp1)
p
ggsave(p, file = "CNV_score2.pdf", width = 5.5, height = 5)

#ggsave(paste0(resolution1,'_umap.pdf'),width = 9,height = 7)
##############样品比较#############################
data1 <- data.frame(table(epi$orig.ident,epi$subtype))
data2 <- data1 %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = 100 * Freq / `sum(Freq)`) 
colnames(data2)[1:2] <- c("id","type")
meta <- read.delim("../../../../../../meta.txt")
meta <- meta[meta$class1 == "scRNA",]
meta2 <- meta %>% select(id,group1,group2,number)
data2 <- data2 %>% select(id,type,percent) %>% left_join(meta2,by = c("id" = "id"))
#comp1 <- list(c("Post_R","Pre_R"),c("Post_R","Post_NR"),c("Post_NR","Pre_NR"),c("Pre_R","Pre_NR"))
comp1 <- list(c("Post_R","Pre_R"),c("Post_R","Post_NR"),c("Post_NR","Pre_NR"))
order1 <- c("Pre_NR","Post_NR","Pre_R","Post_R")
color1 <- c("#4682B4","#87CEFA","#BC8F8F","#D2B48C")
data2$group <- data2$group1
data2$group <- factor(data2$group, levels = order1)
library(ggpubr)
library(stringr)
#data2$type <- factor(data2$type,levels = c("Tpex","Tex-term"))
#type_id <- c("CD4 Tcm","CD4 Treg-GNG8","CD4 Treg-RTKN2","CD8 Tcm-ANXA1","CD8 Temra")
data3 <- data2
p1 <- ggplot(data3, aes(x = group, y = percent)) +
  geom_boxplot(aes(color = group), show.legend = F, width = 0.6,outlier.color = NA) +  #箱线图
  geom_point(size = 0.5) +
  scale_color_manual(values = color1) +  #设置颜色
  #geom_line(aes(group = number), color = 'gray', lwd = 0.5) +  #配对样本间连线
  facet_wrap(~ type, scales = "free_y") +
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),  # 移除背景框
        axis.line = element_line(colour = 'black', linewidth = 0.25),
        axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
        panel.background = element_blank(),
        plot.title = element_text(size = 15, hjust = 0.5),
        plot.subtitle = element_text(size = 15, hjust = 0.5),
        axis.text = element_text(size = 15, color = 'black'),
        axis.title = element_text(size = 15, color = 'black')) +
  labs(x = '', y = "Relative abundance (%)", title = '')+
  stat_compare_means(mapping =  aes(x = group, y = o_percent),
                     method = "wilcox.test", comparisons = comp1,
                     ,vjust = 0)
p1
l1 <- length(unique(data3$type))
wh <- sqrt(l1)
if (l1 > 3){
  wh1 <- wh * 4
  wh2 <- wh * 4
}else{
  wh1 <- wh * 4
  wh2 <- 4
}
ggsave(p1, file = paste0("four_effect.png"),width = wh1, height = wh2)
ggsave(p1, file = paste0("four_effect.pdf"),width = wh1, height = wh2)
# comp1 <- list(c("Post_Low","Pre_Low"),c("Post_Low","Post_High"),c("Post_High","Pre_High"),c("Pre_Low","Pre_High"))
# order1 <- c("Pre_Low","Post_Low","Pre_High","Post_High")
# color1 <- c("#4682B4","#87CEFA","#BC8F8F","#D2B48C")
# data2$group <- data2$group2
# data2$group <- factor(data2$group, levels = order1)
# #type_id <- c("CD8 Tcm-ANXA1","CD8 Temra")
# data3 <- data2
# p1 <- ggplot(data3, aes(x = group, y = percent)) +
#   geom_boxplot(aes(fill = group), show.legend = F, width = 0.6,outlier.color = NA) +  #箱线图
#   geom_jitter(width = 0.2) +
#   scale_fill_manual(values = color1) +  #设置颜色
#   geom_line(aes(group = number), color = 'gray', lwd = 0.5) +  #配对样本间连线
#   facet_wrap(~ type, scales = "free_y") +
#   theme(panel.grid = element_blank(),
#         axis.line = element_line(colour = 'black', linewidth = 1),
#         axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
#         panel.background = element_blank(),
#         plot.title = element_text(size = 15, hjust = 0.5),
#         plot.subtitle = element_text(size = 15, hjust = 0.5),
#         axis.text = element_text(size = 15, color = 'black'),
#         axis.title = element_text(size = 15, color = 'black')) +
#   labs(x = '', y = "Relative abundance (%)", title = '')+
#   stat_compare_means(mapping =  aes(x = group, y = o_percent),
#                      method = "wilcox.test", comparisons = comp1,
#                      ,vjust = 1.5)
# l1 <- length(unique(data3$type))
# wh <- sqrt(l1)
# if (l1 > 3){
#   wh1 <- wh * 4
#   wh2 <- wh * 4
# }else{
#   wh1 <- wh * 4
#   wh2 <- 4
# }
# p1
# ggsave(p1, file = paste0("four_dose.png"),width = wh1, height = wh2)
###################marker################################################
t_meta <- epi@meta.data
save(t_meta,file = "t_meta.Rdata")
umap =DimPlot(epi, reduction = "umap",
              group.by = "subtype",label = T) #+
umap
ggsave(umap, file = 'celltype.pdf',width = 9,height = 7)

cancer1 <- c("ITGA6","KRT1","UCHL1","SERPINE1","CCND1")
#Single-cell profiling of response to neoadjuvant chemo-immunotherapy in surgically resectable esophageal squamous cell carcinoma
DotPlot(epi, features = cancer1,group.by = "subtype") +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,       # 调整字体大小
      vjust = 0.5     # 垂直对齐微调
    ),
    plot.margin = margin(10, 10, 10, 30)  # 增加底部边距（防止标签被裁剪）
  )

cancer1 <- c("MKI67","EPCAM", "BCL2","TSTA3", "NECTIN4", "KRT1",
             "KRT5", "KRT16", "KRT18", "KRT17", "KRT19", "KRT6A", "KRT6B")
p1 <- DotPlot(epi, features = cancer1,group.by = "subtype") +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8,       # 调整字体大小
      vjust = 0.5     # 垂直对齐微调
    ),
    plot.margin = margin(10, 10, 10, 30)  # 增加底部边距（防止标签被裁剪）
  ) + labs(x = "", y= "")
p1
ggsave(p1, file = "final_marker.pdf",height = 4, width = 7.5) 

############final infercnv#########################################
groupinfo$v2[groupinfo$v2 %in% paste0("C",c(0:2,4:7))] <- "Malignant cell"
groupinfo$v2[groupinfo$v2 %in% paste0("C",c(3))] <- "Normal cell"
groupinfo$v2[groupinfo$v2 %in% ("bcell")] <- "Bcell"
groupinfo$v2[groupinfo$v2 %in% ("tcell")] <- "Tcell"
infercnv_obj = CreateInfercnvObject(raw_counts_matrix=counts,
                                    annotations_file=groupinfo,
                                    delim="\t",
                                    gene_order_file= geneInfor,
                                    ref_group_names=c('Tcell',
                                                      'Bcell'))  ## 这个取决于自己的分组信息里面的
unlink("infercnv_output2/",recursive = T)
# cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
infercnv_obj2 = infercnv::run(infercnv_obj,
                              cutoff=0.1, # cutoff=1 works well for Smart-seq2, and cutoff=0.1 works well for 10x Genomics
                              out_dir= "infercnv_output2",  # dir is auto-created for storing outputs
                              cluster_by_groups=TRUE ,   # cluster
                              #write_expr_matrix = T, #评分文件
                              output_format = "pdf",
                              num_threads = 5,
                              hclust_method="ward.D2", 
                              plot_steps=TRUE)