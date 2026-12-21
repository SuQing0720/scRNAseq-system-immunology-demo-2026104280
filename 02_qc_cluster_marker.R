# 02_qc_cluster_marker.R
# 质控、降维、聚类、marker 分析
library(Seurat)

seurat_obj <- readRDS("seurat_obj.rds")

# 标准化、找高可变基因、缩放、PCA
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)

# 聚类 + UMAP
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)

# 找 marker 基因
markers <- FindAllMarkers(seurat_obj)
print(head(markers))

cat("质控、聚类流程演示结束\n")