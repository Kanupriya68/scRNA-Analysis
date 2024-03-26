## CiRA main - DoubletFinder prediction ##
## Script used to predict doublets on raw CellRanger Seurat objects ##
## 12/12/2023 ##

library(Seurat)
library(dplyr)
library(DoubletFinder)

output <- readRDS(file.path("00_data", "seurat", "intermediate", "deprecated_intermediates", "individual_seurat_objects.RDS"))

# Equation for doublet estimation #
# y = 1250x, y = ncells, x = doublet percentage
# Therefore, ncells / 1250 = doublet percentage

calculate_doublets_on_seurat_list <- function(output_list){
  
  output <- vector("list", length = length(output_list))
  
  # ncells <- c()
  # pct_doublets <- c()
  # Create ncells vector 
  # ncells <- c(ncells, ncol(tmp))
  
  for (i in 1:length(output)){
    print(paste("Processing sample", i))
    
    tmp <- output_list[[i]]
    
    ## Seurat steps to run DoubletFinder ##
    tmp <- NormalizeData(tmp)
    tmp <- FindVariableFeatures(tmp, selection.method = "vst", nfeatures = 2000)
    tmp <- ScaleData(tmp)
    tmp <- RunPCA(tmp)
    tmp <- RunUMAP(tmp, dims = 1:10)
    tmp <- FindNeighbors(tmp, dims = 1:30)
    tmp <- FindClusters(tmp, resolution = 0.05)
    
    
    ## Find optimal parameters ##
    sweep_list <- paramSweep(tmp, PCs = 1:10, sct = FALSE)
    sweep_list <- summarizeSweep(sweep_list, GT = FALSE)
    bcmvn <- find.pK(sweep_list)
    
    bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
    optimal.pk <- bcmvn.max$pK
    optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]
    
    ncells <- ncol(tmp)
    percent_doublets <- ncells/1250/100
    
    nExp_poi <- round(percent_doublets*nrow(tmp@meta.data)) 
    
    
    ## Run DoubletFinder ##
    output[[i]] <- doubletFinder(tmp,
                                 PCs = 1:10,
                                 pN = 0.25,
                                 pK = 0.09,
                                 nExp = nExp_poi,
                                 reuse.pANN = FALSE,
                                 sct = FALSE)
    
  }
  
  return(output)
  
}

if(!file.exists(file.path("00_data", "seurat", "intermediate", "doubletfinder", "individual_seuart_objects_doublets.RDS"))){
  doublet_list <- calculate_doublets_on_seurat_list(output[1:50])
  saveRDS(doublet_list, file.path("00_data", "seurat", "intermediate", "individual_seurat_objects_doublets.RDS"))
}


#### Generate metadata doublet tibble ####
if(!file.exists(file.path("00_data", "seurat", "intermediate", "doubletfinder", "doublet_df.rds"))){
  df_doublet_list <- vector("list", length = length(doublet_list))
  
  ## Dataframe merging and manipulation ##
  for(i in 1:length(doublet_list)){
    
    df_doublet_list[[i]] <- 
      doublet_list[[i]]@meta.data %>% as_tibble(rownames = "barcode") %>% 
      mutate(barcode = paste0(barcode, "_", i))  
  }
  doublet_df <- bind_rows(df_doublet_list)
  
  combined_classifications <- doublet_df %>% select(contains("classifications")) %>% colnames()
  combined_pann_names <- doublet_df %>% select(contains("pANN")) %>% colnames()
  
  
  doublet_df <- 
    doublet_df  %>%
    mutate(doublet_classification =coalesce(!!! rlang::syms(combined_classifications)),
           pANN = coalesce(!!! rlang::syms(combined_pann_names))) %>% 
    select(!contains("pANN_") & !contains("DF.classifications")) 
  
  ## Doublet barcodes to remove ##
  doublet_barcodes <- doublet_df %>% filter(doublet_classification != "Singlet") %>% pull(barcode)
  saveRDS(doublet_barcodes, file.path("00_data", "seurat", "intermediate", "doubletfinder", "doublet_barcodes.rds"))
  
  singlet_barcodes <- doublet_df %>% filter(doublet_classification == "Singlet") %>% pull(barcode)
  saveRDS(singlet_barcodes, file.path("00_data", "seurat", "intermediate", "doubletfinder", "singlet_barcodes.rds"))
  
  
  saveRDS(doublet_df, file.path("00_data", "seurat", "intermediate", "doubletfinder", "doublet_df.rds"))
  
}

















