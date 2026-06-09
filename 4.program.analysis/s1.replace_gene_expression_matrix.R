library(Seurat)
library(Matrix)
library(data.table)

data_dir <- "example.data/feature_matrix"
negative_barcodes_file <- "example.data/r1.filtered.removed.barcodes.txt"
grna_target_file <- "example.data/screening.82snp.grna_target_data_frame.ENSG.txt"
gene_expression_file <- "example.data/batchcorrect.usages.k_25.dt_0_2.consensus_transposed.txt"
merged_dir <- "output_matrix"
negative_barcodes <- readLines(negative_barcodes_file)

features_file <- file.path(data_dir, "features.tsv.gz")
features <- fread(
  features_file, 
  header = FALSE, 
  col.names = c("feature_id", "gene_name", "assay_type"),
  sep = "\t"
)
grna_targets <- fread(
  grna_target_file,
  header = TRUE,
  sep = "\t"
)$grna_id
crispr_features <- features[
  assay_type == "CRISPR Guide Capture", 
  gene_name
]

counts_list <- Read10X(data.dir = data_dir)
crispr_matrix <- counts_list[["CRISPR Guide Capture"]]
crispr_matrix <- crispr_matrix[rownames(crispr_matrix) %in% crispr_features, ]
crispr_matrix <- crispr_matrix[, !colnames(crispr_matrix) %in% negative_barcodes]

gene_exp_data <- fread(
  gene_expression_file,
  header = TRUE,
  sep = "\t"
)
rownames(gene_exp_data) <- gene_exp_data$cellid
print(rownames(gene_exp_data))
gene_exp_data$cellid <- NULL
gene_exp_matrix <- as.matrix(gene_exp_data)
common_cells <- intersect(colnames(crispr_matrix), colnames(gene_exp_matrix))
gene_exp_matrix <- gene_exp_matrix[, common_cells]
crispr_matrix <- crispr_matrix[, common_cells]
stopifnot(all(colnames(gene_exp_matrix) == colnames(crispr_matrix)))
cat("Successfully verified: gene expression and CRISPR cell barcodes match\n")
gene_exp_sparse <- as(gene_exp_matrix, "dgCMatrix")

print(rownames(gene_exp_data))
gene_exp_features <- data.frame(
  feature_id = rownames(gene_exp_data),
  gene_name = rownames(gene_exp_data),
  assay_type = "Gene Expression"
)
crispr_features_subset <- features[
  gene_name %in% rownames(crispr_matrix) & 
    assay_type == "CRISPR Guide Capture", 
  c("feature_id", "gene_name", "assay_type")
]
all_features <- rbind(gene_exp_features, crispr_features_subset)
cat("Total number of merged features:", nrow(all_features), "\n")
rownames(gene_exp_sparse) <- gene_exp_features$gene_name
rownames(crispr_matrix) <- crispr_features_subset$gene_name
merged_matrix <- rbind(gene_exp_sparse, crispr_matrix)
cat("Dimensions of merged matrix:", dim(merged_matrix), "\n")

if (!dir.exists(merged_dir)) {
  dir.create(merged_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(merged_dir)) stop("Failed to create directory")
}
writeMM(merged_matrix, file = file.path(merged_dir, "matrix.mtx"))
write.table(
  all_features[, c("feature_id", "gene_name", "assay_type")], 
  file = file.path(merged_dir, "features.tsv"),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)
print(head(colnames(merged_matrix)))
write.table(
  data.frame(colnames(merged_matrix)),
  file = file.path(merged_dir, "barcodes.tsv"),
  sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
)
cat("Successfully merged gene expression and CRISPR data into 10X format, saved at:", merged_dir, "\n")
cat("Feature order: first", nrow(gene_exp_features), "Gene Expression features, then", nrow(crispr_features_subset), "CRISPR Guide Capture features\n")
