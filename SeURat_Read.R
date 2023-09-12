library(Seurat)
library(Matrix)
# Initialize a Seurat object with the first sample's count matrix
data_dir <- "~/TRAC-DL/scRadio_Data1"
sample_names <- c("GSM6499593_Ctrl_1", "GSM6499594_Ctrl_2","GSM6499595_Ctrl_3","GSM6499596_Ctrl_4", "GSM6499597_Ctrl_5")  # Replace with your sample names

# Load the count matrix for the first sample
first_sample_name <- sample_names[1]
count_matrix <- readMM(paste0(data_dir, "/", first_sample_name, "_count_matrix.mtx.gz"))
barcodes <- read.table(paste0(data_dir, "/", first_sample_name, "_barcodes.tsv.gz"))
genes <- read.table(paste0(data_dir, "/", first_sample_name, "_genes.tsv.gz"))

colnames(count_matrix) <- paste0(first_sample_name, "_", barcodes$V1 )

row.names(count_matrix)<-genes$V1
# Create the Seurat object
merged_seurat <- CreateSeuratObject(counts = count_matrix)
#colnames(merged_seurat) <- paste0(first_sample_name, "_", colnames(merged_seurat) )

# Loop through the remaining samples and add them to the Seurat object
for (i in 2:length(sample_names)) {
  sample_name <- sample_names[i]
  count_matrix <- readMM(paste0(data_dir, "/", sample_name, "_count_matrix.mtx.gz"))
  barcodes <- read.table(paste0(data_dir, "/", sample_name, "_barcodes.tsv.gz"))
  genes <- read.table(paste0(data_dir, "/", sample_name, "_genes.tsv.gz"))
  colnames(count_matrix) <- paste0(sample_name, "_", barcodes$V1 )
  row.names(count_matrix)<-genes$V1

  # Create a temporary Seurat object for the current sample
  temp_seurat <- CreateSeuratObject(counts = count_matrix)
  
  # Rename the columns to avoid conflicts when merging
  #colnames(temp_seurat) <- paste0(colnames(temp_seurat), "_", sample_name)
  
  # Merge the current sample with the merged_seurat object
  merged_seurat <- merge(merged_seurat, y = temp_seurat)
}

# normalize and perform other preprocessing steps on the merged object
# merged_seurat <- NormalizeData(merged_seurat)

# Save the merged Seurat object
saveRDS(merged_seurat, file = "merged_seurat.rds")
