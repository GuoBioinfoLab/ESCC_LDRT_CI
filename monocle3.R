library(Seurat)
library(ggplot2)
library(harmony)
library(tidyverse)
library(clustree)
library(cowplot)
library(data.table)
rm(list=ls())
options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(tidyverse)
setwd("Tcell/")
tcell <- readRDS("sce.all_int.rds")
load("finaltype2/t_meta.Rdata")
sce <- tcell[,rownames(t_meta)]
a <- sum(colnames(sce) != rownames(t_meta))
if (a > 0){
  print("something was wqrong")
}
sce@meta.data <- t_meta
dir.create("cyctoxic_time")
setwd("cyctoxic_time/")
meta <- read.delim("../../../../../meta.txt")
meta <- meta[meta$class1 == "scRNA",]

sce$group <- meta$group1[match(sce$orig.ident,meta$id)]
sce$surgery <- meta$surgery[match(sce$orig.ident,meta$id)]
unique(sce$subtype)
cd8_cytotoxicity <- sce[,sce$subtype %in% c("CD8 Tc","CD8 Tpex","CD8 Tex-term")]

DimPlot(cd8_cytotoxicity,group.by = "subtype")
#重新归一化结果不好
# sce_cyc <- NormalizeData(cd8_cytotoxicity) %>%           # 标准化
#   FindVariableFeatures() %>%    # 找高可变基因
#   ScaleData() %>%                               # 缩放
#   RunPCA(npcs = 30)                             # PCA
# ElbowPlot(sce_cyc, ndims = 30)  # 选择合适的主成分数
# sce_cyc <- RunUMAP(sce_cyc,
#                    reduction = "pca",
#                    dims = 1:30,           # 根据ElbowPlot调整
#                    #n.neighbors = 30,      # 可调整
#                    #min.dist = 0.3,        # 可调整
#                    seed.use = 42)
# DimPlot(sce_cyc,group.by = "subtype")


group1 <- unique(meta$group1)

cd8 <- cd8_cytotoxicity
umap <-  Embeddings(cd8, "umap")

colors_set3_named <- c(
  `CD4 Tcm` = "#8DD3C7",      # 青绿色
  `CD4 Tfh` = "#E58606",       # 橙红色
  `CD4 Th17` = "#BEBADA",     # 淡紫色
  `CD4 Treg` = "#FDB462",       # 橙色
  `CD8 Proliferation` = "#80B1D3", # 天蓝色
  `CD8 Tc` = "#FB8072",     # 珊瑚红
  `CD8 Tcm-ANXA1` = "#B3DE69", # 黄绿色
  `CD8 Tcm-FOS` = "#FCCDE5",  # 粉色
  `CD8 Tem` = "#D9D9D9",      # 浅灰色
  `CD8 Temra` = "#BC80BD",    # 紫红色
  `CD8 Tex-term` = "#CCEBC5", # 淡绿色
  `CD8 Tpex` = "#ECCBAE", # 米色
  `NK` = "#8DA0CB"           # 淡蓝色
)
cd82 <- cd8_cytotoxicity
library(monocle3)
expression_matrix <- cd82[["RNA"]]$counts
cell_metadata <- cd82@meta.data
gene_metadata <- data.frame(
  gene_short_name = rownames(expression_matrix),
  row.names = rownames(expression_matrix)
)

cds <- new_cell_data_set(
  expression_data = expression_matrix,
  cell_metadata = cell_metadata,
  gene_metadata = gene_metadata
)
cds <- preprocess_cds(cds, num_dim = 30)
plot_pc_variance_explained(cds)  #observe whether num_dim is enough
cds <- align_cds(cds, alignment_group = "sample") #adjust batch 

cds <- reduce_dimension(cds)
cds <- cluster_cells(cds,resolution = 1e-5)
# 获取Seurat的UMAP坐标
#reducedDims(cds)$UMAP <- Embeddings(cd82, "umap")
# 使用Seurat的聚类结果
#cds@clusters$UMAP$clusters <- cd82$RNA_snn_res.1
plot_cells(cds, label_groups_by_cluster=FALSE,  color_cells_by = "subtype")


ciliated_genes <- c("GZMK", # look some genes
                    "TCF7",
                    "CCR7")

plot_cells(cds,
           genes=ciliated_genes,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

plot_cells(cds, color_cells_by = "partition")

cds <- learn_graph(cds, 
                   use_partition = FALSE,
                   learn_graph_control = list(
                     #minimal_branch_len = 100,  # 设置很大的值来抑制分支
                     #ncenter = 1000,            # 增加中心点使轨迹更平滑
                     prune_graph = TRUE
                   ))
plot_cells(cds,
           color_cells_by = "subtype",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE)

# plot_cells(cds,
#            color_cells_by = "embryo.time.bin",
#            label_cell_groups=FALSE,
#            label_leaves=TRUE,
#            label_branch_points=TRUE,
#            graph_label_size=1.5)
cds <- order_cells(cds)  #Manual node selection
# # 例如，选择naive T细胞标记基因高表达的细胞作为起点
# if ("TCF7" %in% rownames(cds) & "CCR7" %in% rownames(cds)) {
#   naive_score <- colSums(as.matrix(counts(cds)[c("TCF7", "CCR7"), ]))
#   root_cells <- names(sort(naive_score, decreasing = TRUE)[1:10])
#   cds <- order_cells(cds, root_cells = root_cells)
# }
# 获取拟时序值
# pseudotime_values <- pseudotime(cds)
# 
# # 添加到Seurat对象的metadata
# cd8_seurat$pseudotime <- pseudotime_values[match(Cells(cd8_seurat), names(pseudotime_values))]

p1 <- plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)
p1


ggsave(p1, file = "cd8.pdf",width = 6,height = 4)

p2 <- plot_cells(cds,
           color_cells_by = "pseudotime",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           trajectory_graph_segment_size = 0,
           rasterize  = T,
           graph_label_size = 0,  #隐藏所有图标签
           label_branch_points=FALSE) +
  scale_color_gradientn(colors = c("#4361EE", "#9D4EDD", "#FF70A6","red")) +
  labs(color = "Pseudotime")
z1 <- p2@data
segment_data <- layer_data(p2, i = 3)
library(ggrastr)
p2 <- ggplot(z1, aes(x = data_dim_1 , y = data_dim_2, color = cell_color)) +
  # 关键：使用 rasterise() 包裹 geom_point()
  rasterise(
    geom_point(alpha = 1,size = 0.2),
    dpi = 300,        # 分辨率
    dev = "ragg"      # 渲染设备，可选 "ragg"、"cairo" 或 "ragg_png"
  ) +
  geom_segment(
    data = segment_data,
    aes(x = x, y = y, xend = xend, yend = yend),
    color = "gray",        # 线段颜色
    size = 0.4,            # 线段粗细
    lineend = "round",     # 线段端点样式
    alpha = 0.7            # 透明度
  ) +
  scale_color_gradientn(colors = c("#4361EE", "#9D4EDD", "#FF70A6","red")) +
  labs(color = "Pseudotime") +
  theme_classic()
p2

ggsave(p2, file = "cd82.pdf",width = 5.5,height = 4)
ggsave(p2, file = "cd82.png",width = 5.5,height = 4)
save(cds,file = "time.Rdata")
load("time.Rdata")
#reducedDims(cds)$UMAP <- Embeddings(cd82, "umap")
cd83 <- cd82
# 确保两个对象的细胞相同且顺序一致
cells_seurat <- colnames(cd83)
cells_monocle <- colnames(cds)
identical(cells_monocle,cells_seurat)

# 获取Monocle的UMAP坐标
umap_coords <- reducedDim(cds, type = "UMAP")
# 确保列名正确
if (is.null(colnames(umap_coords))) {
  colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
}

# 设置行名为细胞名称
rownames(umap_coords) <- colnames(cd83)

# 创建DimReduc对象
umap_reduction <- CreateDimReducObject(
  embeddings = umap_coords,
  key = "UMAP_",  # 注意下划线，Seurat会自动添加
  assay = DefaultAssay(cd83)
)
# 替换或添加到Seurat对象
cd83[["umap"]] <- umap_reduction
p1 <- DimPlot(cd83,group.by = "subtype") +
  scale_color_manual(values = colors_set3_named) 
p1
ggsave(p1,file = "cyctoxic.pdf",width = 5.5, height = 4) 
ggsave(p1,file = "cyctoxic.png",width = 5.5, height = 4) 

marker_genes <- c("GZMB","PRF1","FASLG","KLRK1","ITGB2","IFNG","XCL1", "XCL2","CCL4")
p2 <- plot_genes_in_pseudotime(cds[marker_genes,],
                               color_cells_by = "subtype",
                               min_expr = 0.1,
                               nrow = 5,ncol = 2) + 
  scale_color_manual(values = colors_set3_named) +
  guides(color = guide_legend(override.aes = list(size = 4)))+
  labs(x = "Pseudotime", color = "")
#+
#guides(color = guide_legend(override.aes = list(alpha = 0.5,size = 3))) 
p2
z1 <- p2@data

library(ggrastr)
# p3 <- ggplot(z1, aes(x = pseudotime , y = expression, color = subtype)) +
#   # 关键：使用 rasterise() 包裹 geom_point()
#   facet_wrap(.~f_id,ncol = 2) +
#   #geom_point()
#   rasterise(
#     geom_point(alpha = 1,size = 0.5),
#     dpi = 300,        # 分辨率
#     dev = "ragg"      # 渲染设备，可选 "ragg"、"cairo" 或 "ragg_png"
#   ) +
#   scale_y_log10(
#     #breaks = c(0.1, 1, 10, 100),      # 指定刻度位置
#     #labels = c("0.1", "1", "10", "100")  # 刻度标签
#   ) +
#   
#   scale_color_manual(values = colors_set3_named) +
#   labs(color = "Pseudotime") +
#   theme_classic() + 
#   geom_line(aes(x = pseudotime , y = expectation)
#             ,color = "black", size = 0.3)
# p3
# ggsave(p3, file = "cd8_im1.png",width = 6, height = 6)
# ggsave(p3, file = "cd8_im1.pdf",width = 6, height = 6)

pseudotime_values <- pseudotime(cds)
identical(names(pseudotime_values),colnames(cd83))
exp_data <- FetchData(cd83, 
                      vars = c(marker_genes, "group","orig.ident")#,  # 基因和group列
                      #slot = "data"
)  # 使用标准化数据
exp_data$pesudotime <- pseudotime_values

exp_data_long <- exp_data %>% select(-group,-orig.ident) %>%
  pivot_longer(
    cols = all_of(marker_genes),  # 要转换的基因列
    names_to = "gene",           # 新列名：存放基因名称
    values_to = "expression"     # 新列名：存放表达值
  )
exp_data_long2 <- exp_data_long %>% slice_sample(prop = 0.1)
p1 <- ggplot(exp_data_long2, aes(x = pesudotime, y = expression, color = gene)) +
  geom_smooth(method = "loess", se = TRUE, size = 1, alpha = 0.2) +
  #geom_point(size = 0.5, alpha = 0.3) +  # 添加原始数据点（可选）
  theme_classic(base_size = 12) +
  labs(
    title = "",
    x = "Pseudotime",
    y = "Expression Level",
    color = "gene"
  ) +
  facet_wrap(~ gene, scales = "free_y")  # 每个基因单独面板
p1
ggsave(p1, file = "cd8_im2.png",width = 8, height = 6)
ggsave(p1, file = "cd8_im2.pdf",width = 8, height = 6)


#Cryoablation plus sintilimab and lenvatinib in advanced or metastatic intrahepatic cholangiocarcinoma: a phase 2 trial
Proliferation <- c("STMN1","MKI67","CDC20","TOP2A")
Progenitor <- c("TCF7","LEF1","CCR7","SELL")
Migration <- c("GZMK","CXCR4","CXCR6","CXCR5")
Exhaustion <- c("PDCD1","CXCL13","LAG3","TIGIT","HAVCR2","CTLA4","ENTPD1")
Effector <- c("GZMK","EOMES","CD28","TNF","CD69","ICOS","IFNG")
Cytotoxicity <- c("GZMA","GZMB","GZMH","PRF1","NKG7","FASLG")
Progenitor_exhaustion = c("CTLA4", "HNF1A", "SLAMF6", "CD8A", "CD8B", "TNF", "ICOS", 
                          "TNFSF14", "SATB1", "EOMES", "ID3", "TCF7", "CXCR3", "GZMK", 
                          "SELL", "IL7R", "CCR7", "CXCL10", "CD44", "BCL6", "CD27", "CD28")
Terminal_exhaustion = c("CXCL13", "ENTPD1", "PRF1", "GZMH", "GZMB", "GZMA", "LYST", 
                        "BATF", "TIGIT", "LAG3", "HAVCR2", "PDCD1", "PRDM1", "RBPJ", 
                        "SLAMF7", "CCL4", "TNFSF10", "TBX21", "NFATC1", "HIF1A", 
                        "TNFRSF4", "CXCR6", "PTPN7", "EWSR1", "HLA-DPB1", "HLA-DPA1", 
                        "UBXN1", "PSMB9", "LY6E", "CCNDBP1", "IRF9", "LCP2", "CD38")

#library(GSVA)  #太慢了，并且结果和addmoduel差不多。
geneset1 <- list(Proliferation = Proliferation,
                 Progenitor = Progenitor,
                 Migration = Migration,
                 Exhaustion = Exhaustion,
                 Effector = Effector,
                 Cytotoxicity = Cytotoxicity,
                 Progenitor_exhaustion = Progenitor_exhaustion,
                 Terminal_exhaustion = Terminal_exhaustion)
# 方法1：逐个基因集评分（推荐，便于控制命名）
for (i in 1:length(geneset1)) {
  geneset_name <- names(geneset1)[i]
  cat("正在计算:", geneset_name, "\n")
  
  # 使用AddModuleScore计算评分
  cd83 <- AddModuleScore(
    object = cd83,
    features = list(geneset1[[i]]),
    name = paste0(geneset_name, "_")
  )
  
  # 调整列名，去除自动添加的数字"1"
  colnames(cd83@meta.data)[ncol(cd83@meta.data)] <- paste0(geneset_name)
}


# matrix1 <-  GetAssayData(cd83, assay = "RNA", slot = "counts")
# gsvaPar <- gsvaParam(matrix1, geneset1, kcdf="Poisson")
# ssgsea_mat <- ssgseaParam(matrix1, geneset1)
# ##参数kcdf："Gaussian" for logCPM,logRPKM,logTPM, "Poisson" for counts
# gsva.es <- gsva(gsvaPar, verbose=FALSE)
# ssgsea.es <- gsva(ssgsea_mat, verbose=FALSE)
# gsva_data <- list(gsva = gsva.es, ssgsea = ssgsea.es)
# save(gsva_data, file = "gsva_data.Rdata")
#load("gsva_data.Rdata")
meta_temp <- cd83@meta.data
meta_temp$id <- rownames(meta_temp)

pseudotime_values <- pseudotime(cds)
identical(names(pseudotime_values),meta_temp$id)
meta_temp$pseudotime <- pseudotime_values

meta_temp3 <- meta_temp %>% select(subtype,29:38,-id)
meta_temp4 <- meta_temp3 %>% pivot_longer(cols = -c(subtype,pseudotime),
                                          names_to = "Score",
                                          values_to = "Value")
library(ggrastr)

order_c <- c("CD8 Tc","CD8 Tpex","CD8 Tex-term")
meta_temp4$subtype <- factor(meta_temp4$subtype,levels = order_c)
meta_temp5 <- meta_temp4 %>% slice_sample(prop = 0.1)
p_facet <- ggplot(meta_temp5, aes(x = pseudotime, y = Value)) +
  geom_point(aes(color = subtype),alpha = 1, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE, size = 1) +
  facet_wrap(~ Score, scales = "free", ncol = 3) +  # 自由y轴，4列排列
  theme_classic() +
  labs(
    x = "Pseudotime",
    y = "Score Value",
    color = "Subtype",
    title = "Gene Set Scores along Pseudotime"
  ) +
  scale_color_manual(values = colors_set3_named)
p_facet
ggsave(p_facet,file = "score1.pdf",width = 8, height = 7)  
ggsave(p_facet,file = "score1.png",width = 8, height = 7)  
meta_temp5 <- meta_temp4 %>% 
  #filter(Score %in% c("Effector","Exhaustion","Progenitor")) %>%
  slice_sample(prop = 0.2)
           
p_facet <- ggplot(meta_temp5, aes(x = pseudotime, y = Value)) +
  #geom_point(aes(color = subtype),alpha = 0.3, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE, size = 1,color = "pink") +
  facet_wrap(~ Score, scales = "free_y", ncol = 2) +  # 自由y轴，4列排列
  theme_classic() +
  labs(
    x = "Pseudotime",
    y = "Score Value",
    #color = "Subtype",
    title = "Gene Set Scores along Pseudotime"
  ) #+
  #scale_color_brewer(palette = "Set2")  
p_facet  
ggsave(p_facet,file = "score2.pdf",width = 8, height = 7)
ggsave(p_facet,file = "score2.png",width = 8, height = 7)

marker_genes <-  c("XCL1", "XCL2", "IFNG","GZMB","GZMK","PRF1","KLRK1","CCL4")
# 方法1.1：修改整个Seurat对象的metadata
cd83$subtype <- factor(cd83$subtype, levels = order_c)
p1 <- DotPlot(cd83,features = marker_genes,group.by = "subtype")
p1
ggsave(p1,file = "gene1.png",width = 10,height = 4)  
