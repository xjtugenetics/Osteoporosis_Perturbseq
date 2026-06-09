library(Seurat)
library(Matrix)
library(data.table)

data_dir <- "example.data/feature_matrix"
negative_barcodes_file <- "r1.filtered.removed.barcodes.txt"
filtered_data_dir <- "filtered_expression_matrix"  #output path
negative_barcodes <- readLines(negative_barcodes_file)

features_file <- file.path(data_dir, "features.tsv.gz")
features <- fread(
  features_file, 
  header = FALSE, 
  col.names = c("feature_id", "gene_name", "assay_type"),
  sep = "\t"
)

gene_exp_features <- features[assay_type == "Gene Expression", gene_name]
counts_list <- Read10X(data.dir = data_dir)
counts_matrix <- counts_list[["Gene Expression"]]
head(rownames(counts_matrix))
counts_matrix <- counts_matrix[rownames(counts_matrix) %in% gene_exp_features, ]
filtered_matrix <- counts_matrix[, !colnames(counts_matrix) %in% negative_barcodes]

if (!dir.exists(filtered_data_dir)) {
  dir.create(filtered_data_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(filtered_data_dir)) stop("Failed to create directory")
}
head(filtered_matrix)

writeMM(filtered_matrix, file = file.path(filtered_data_dir, "matrix.mtx"))
features_subset <- features[gene_name %in% rownames(filtered_matrix), ]
head(features_subset)
write.table(
  features_subset[, c("feature_id", "gene_name")],
  file = file.path(filtered_data_dir, "features.tsv"),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)

write.table(
  data.frame(colnames(filtered_matrix)),
  file = file.path(filtered_data_dir, "barcodes.tsv"),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)

cat("Successfully saved filtered 10X format data to:", filtered_data_dir, "\n")
