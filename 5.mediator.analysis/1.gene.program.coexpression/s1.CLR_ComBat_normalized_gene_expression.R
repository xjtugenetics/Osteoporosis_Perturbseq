library(Seurat)
library(dplyr)
library(SingleCellExperiment)
library(stringr)
library(sva)
library(Matrix)

input_dir <- "filtered_expression_matrix" #2.CNMF/s2.filtered_cell_expression_matrix.R output
output_dir <- "normalized_filtered_expression_matrix/"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}
counts <- Read10X(data.dir = input_dir)
seurat_obj <- CreateSeuratObject(
  counts = counts,
  project = "10x_processed"
)

barcodes <- colnames(seurat_obj) 
batch <- as.numeric(str_extract(barcodes, "\\d+$"))
if (any(is.na(batch))) {
  warning("Invalid barcode detected, setting batch to NA:", barcodes[is.na(batch)])
  batch[is.na(batch)] <- 0
}
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = batch,
  col.name = "batch"
)

seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method = "CLR",
  scale.factor = 1e6
)
expr_matrix <- GetAssayData(seurat_obj, slot = "data")
mod <- model.matrix(~1, data = seurat_obj@meta.data)
print(dim(mod))
combat_result <- ComBat(
  dat = expr_matrix,
  batch = seurat_obj@meta.data$batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
seurat_obj[["RNA"]]@data <- combat_result
normalized_counts <- GetAssayData(seurat_obj, slot = "data")
if (!inherits(normalized_counts, "sparseMatrix")) {
  normalized_counts <- as(normalized_counts, "sparseMatrix")
}

writeMM(normalized_counts, file.path(output_dir, "matrix.mtx"))
write.table(
  data.frame(
    V1 = rownames(normalized_counts),
    V2 = rownames(normalized_counts),
    V3 = "Gene Expression"
  ),
  file.path(output_dir, "features.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
write.table(
  data.frame(V1 = colnames(normalized_counts)),
  file.path(output_dir, "barcodes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
write.csv(
  seurat_obj@meta.data,
  file.path(output_dir, "metadata.csv"),
  quote = FALSE
)
print("Data processing and saving completed!")
