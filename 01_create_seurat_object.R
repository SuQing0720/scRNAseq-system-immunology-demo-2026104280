# 01_create_seurat_object.R
# 创建 Seurat 对象示例
library(Seurat)

count_matrix <- matrix(rpois(1200, lambda = 2), nrow = 120, ncol = 10)
rownames(count_matrix) <- paste0("gene_", 1:120)
colnames(count_matrix) <- paste0("cell_", 1:10)

seurat_obj <- CreateSeuratObject(
  counts = count_matrix,
  project = "scRNA_demo",
  min.cells = 1,
  min.features = 10
)

saveRDS(seurat_obj, "seurat_obj.rds")
cat("Seurat 对象创建完成，已保存\n")
