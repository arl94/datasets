## VIASH START
meta <- list(
  executable = "target/executable/loaders/spatial/vannan2025_annotations/vannan2025_annotations",
  temp_dir = "/tmp"
)
## VIASH END

# a stand-in for a Seurat object, whose class is not defined in the process of the component either
setClass("SeuratLike", slots = c("assays" = "list", "meta.data" = "data.frame"))

meta_data <- data.frame(
  sample = factor(c("S1", "S2", "S1", "S1", "S2", "S1")),
  # the ids of cells are only unique in a sample
  cell_id = c("aaaa-1", "aaaa-1", "0012", "aaab-1", "aaac-1", "aaad-1"),
  final_CT = factor(c("AT1", "AT2", "KRT5-/KRT17+, \"basal\"", NA, "AT2", "Müller")),
  final_lineage = c("Epithelial", "Epithelial", "Epithelial", "Immune", "Epithelial", NA),
  CNiche = paste0("C", 1:6),
  stringsAsFactors = FALSE
)
rownames(meta_data) <- paste0("cell", 1:6)

save_object <- function(meta_data, name) {
  path <- file.path(meta$temp_dir, name)
  saveRDS(new("SeuratLike", assays = list(RNA = matrix(0, 2, 2)), meta.data = meta_data), path)
  path
}

run <- function(input, sample, output) {
  log <- suppressWarnings(system2(
    meta$executable,
    shQuote(c("--input", input, "--sample", sample, "--output", output)),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(log, "status")
  list(status = if (is.null(status)) 0 else status, log = paste(log, collapse = "\n"))
}

expect_failure <- function(message, input, sample = "S1") {
  output <- file.path(meta$temp_dir, "fails.csv")
  out <- run(input, sample, output)
  if (out$status == 0) stop("Expected a failure with '", message, "', but the component succeeded")
  if (!grepl(message, out$log, fixed = TRUE)) stop("Expected a failure with '", message, "', got:\n", out$log)
  stopifnot(!file.exists(output))
}

input <- save_object(meta_data, "object.rds")
output <- file.path(meta$temp_dir, "annotations.csv")

cat(">> The cells of the sample are kept, with renamed columns\n")
out <- run(input, "S1", output)
cat(out$log, "\n")
stopifnot(out$status == 0)
lines <- readLines(output, encoding = "UTF-8")
expected <- c(
  "\"cell_id\",\"cell_type\",\"cell_type_lineage\"",
  "\"aaaa-1\",\"AT1\",\"Epithelial\"",
  "\"0012\",\"KRT5-/KRT17+, \"\"basal\"\"\",\"Epithelial\"",
  "\"aaab-1\",,\"Immune\"",
  "\"aaad-1\",\"Müller\","
)
if (!identical(enc2utf8(lines), enc2utf8(expected))) stop("Unexpected CSV:\n", paste(lines, collapse = "\n"))
stopifnot(grepl("4 of 6 cells are in sample 'S1'", out$log, fixed = TRUE))

cat(">> Running twice gives the same file\n")
again <- file.path(meta$temp_dir, "again.csv")
stopifnot(run(input, "S1", again)$status == 0)
stopifnot(identical(unname(tools::md5sum(output)), unname(tools::md5sum(again))))

cat(">> An unknown sample fails, and the samples are named\n")
expect_failure("no sample 'S3', it has: S1, S2", input, "S3")

cat(">> A part of the name of a sample is not a sample\n")
expect_failure("no sample 'S', it has: S1, S2", input, "S")

cat(">> An id that occurs twice in the sample fails\n")
duplicated_id <- meta_data
duplicated_id$cell_id[3] <- "aaaa-1"
expect_failure("occur more than once: aaaa-1", save_object(duplicated_id, "duplicated.rds"))

cat(">> An id that is missing fails\n")
for (id in c(NA, "")) {
  missing_id <- meta_data
  missing_id$cell_id[3] <- id
  expect_failure("1 cell(s) without a cell_id", save_object(missing_id, "missing_id.rds"))
}

cat(">> A missing column fails\n")
for (column in c("sample", "cell_id", "final_CT", "final_lineage")) {
  without <- meta_data[, setdiff(colnames(meta_data), column)]
  expect_failure(paste("has no column(s):", column), save_object(without, "no_column.rds"))
}

cat(">> An object without cell metadata fails\n")
path <- file.path(meta$temp_dir, "list.rds")
saveRDS(list(a = 1), path)
expect_failure("has no data frame in the slot meta.data", path)

cat(">> All tests passed\n")
