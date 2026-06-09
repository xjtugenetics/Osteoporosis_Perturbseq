#Rscript xxx.R xxx(format:gene_id\tgroup\tGC\texpression)
argv <- commandArgs(TRUE)
library(MatchIt)

all_genes_df <- read.table(argv[1],header=T)
all_genes_df$group <- factor(all_genes_df$group, levels = c("control", "target"))
matched_data <- matchit(
  group ~ GC + expression,
  data = all_genes_df,
  method = "nearest",
  ratio = 1,
  replace = FALSE,
  distance = "glm"
)

summary(matched_data)
plot(summary(matched_data), abs = FALSE)

matched_df <- match.data(matched_data)
control_matched_ids <- matched_df$gene_id[matched_df$group == "control"]

write.table(control_matched_ids, file = paste(argv[1],".matched.control",sep=""), row.names = FALSE, col.names = FALSE, quote = FALSE)
