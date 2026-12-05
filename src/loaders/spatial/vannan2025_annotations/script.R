## VIASH START
par <- list(
  input = "seurat.rds",
  sample = "VUHD116A",
  output = "annotations.csv"
)
## VIASH END

# the columns of the cell metadata that are read, by their name in the output
COLUMNS <- c(cell_id = "cell_id", cell_type = "final_CT", cell_type_lineage = "final_lineage")
SAMPLE <- "sample"

# without Seurat, whose class is not needed to read one slot
cat(">> Reading '", par$input, "'\n", sep = "")
meta_data <- attr(readRDS(par$input), "meta.data")
if (!is.data.frame(meta_data)) {
  stop("The object in '", par$input, "' has no data frame in the slot meta.data")
}

absent <- setdiff(c(SAMPLE, COLUMNS), colnames(meta_data))
if (length(absent) > 0) {
  stop("The cell metadata has no column(s): ", paste(absent, collapse = ", "))
}

samples <- as.character(meta_data[[SAMPLE]])
if (!par$sample %in% samples) {
  stop("The object has no sample '", par$sample, "', it has: ", paste(sort(unique(samples)), collapse = ", "))
}
keep <- samples %in% par$sample
cat(">> ", sum(keep), " of ", length(keep), " cells are in sample '", par$sample, "'\n", sep = "")

# rename the columns, the labels stay as they are
annotations <- as.data.frame(lapply(COLUMNS, function(column) as.character(meta_data[[column]][keep])))

n_missing <- sum(is.na(annotations$cell_id) | annotations$cell_id == "")
if (n_missing > 0) {
  stop("The sample has ", n_missing, " cell(s) without a cell_id")
}
duplicated_ids <- unique(annotations$cell_id[duplicated(annotations$cell_id)])
if (length(duplicated_ids) > 0) {
  stop(length(duplicated_ids), " cell id(s) occur more than once: ", paste(head(duplicated_ids, 5), collapse = ", "))
}

cat(">> Cell types:\n")
print(sort(table(annotations$cell_type, useNA = "ifany"), decreasing = TRUE))

cat(">> Writing '", par$output, "'\n", sep = "")
write.csv(annotations, par$output, row.names = FALSE, na = "", fileEncoding = "UTF-8")

cat(">> Done\n")
