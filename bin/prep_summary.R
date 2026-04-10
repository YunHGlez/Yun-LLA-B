#!/usr/bin/env Rscript

## The arguments that are mentioned after you run this script are 
## the files that are going to be summarized in the following order:
#___________________________________________________________________
# 1) Samples_Sheet  2) BP_Consensus  3) RaScALL_Folder
# 4) Cluster_Folder 5) CRLF2_Internal_Duplicates_Folder
#_______________________Esto se tiene que modificar para recibir 7 parametros?____________________________________________
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
  cat("Please provide all five arguments.\n\n")
  cat("Usage: Rscript prep_summary.R <Samples_Sheet> <BP_Consensus> <RaScALL_Folder> <Clusters_Sheet> <CRLF2_Internal_Duplicates_Folder> \n\n")
  cat("Arguments: \n")
  cat("\t<arg1>\t\t: Samples_Sheet path\n")
  cat("\t<arg2>\t\t: BP_Consensus path\n")
  cat("\t<arg3>\t\t: RaScALL_Folder\n")
  cat("\t<arg4>\t\t: Clusters_Sheet\n")
  cat("\t<arg5>\t\t: CRLF2_Internal_Duplicates_Folder\n\n")
  cat("Example usage:\n")
  cat("\tRscript prep_summary.R /Users/gerardo.quiroga.25/Documents/Completar_TODOs/MT331/Sample__MT331/MT331_sample_sheet.tsv /Users/gerardo.quiroga.25/Documents/Completar_TODOs/MT331/BP_MT331/MT331_bp_consensus_report.csv /Users/gerardo.quiroga.25/Documents/Completar_TODOs/MT331/Rascal_MT331/ /Users/gerardo.quiroga.25/Documents/Completar_TODOs/MT331/CRLF2_3 clusters/log2tpm_CRLF2_3_clusters.tsv /Users/gerardo.quiroga.25/Documents/Completar_TODOs/MT331/CRLF2_ITD/\n\n")
  cat("Please make sure to provide all the required arguments in the correct order.\n\n")
  q("no", status = 1)
}


# This are the libraries necessary to run the code
library(tidyr)
library(dplyr)
library(vroom)
library(purrr)
library(tidyverse)
library(stringr)
##Personal Functions
remove_duplicates <- function(data.col){
  separados <- lapply(data.col, function(x)strsplit(x, ";"))
  reorder1 <- lapply(separados, function(x)lapply(x,function(y)strsplit(y, "--|-")))
  reorder2 <- lapply(reorder1, function(x)lapply(x,function(y)lapply(y,function(z)sort(unlist(z)))))
  recover1 <- lapply(reorder2, function(x)lapply(x,function(y)lapply(y,function(z)paste(unique(z), collapse = "--"))))
  recover2 <- flatten(recover1)
  duplicate.catcher <- lapply(recover2, function(x) unique(unlist(unlist(x))))
  fuse.togeather <- lapply(duplicate.catcher, function(x)paste(x, collapse = ";"))
  
}

downloadOrPrint <- function(data, file_name = "reporte.tsv") {
  flattenList <- function(lst) {
    if (is.list(lst))
      vapply(lst, flattenList, character(1))
    else
      lst
  }
  
  if (is.null(data) || nrow(data) == 0) {
    cat("No data to download or print.\n")
    return()
  }
  
  if ("FusionName" %in% colnames(data))
    data$FusionName <- sapply(data$FusionName, function(x) paste(flattenList(x), collapse = "--"))
  
  write.table(data, file = file_name, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("\nFile", file_name, "created.\n\n")
}

correctFusionNames <- function(data, key) {
  correct_order <- function(fusion) {
    corrected_pairs <- character(length(fusion))
    
    for (i in seq_along(fusion)) {
      pairs <- unlist(strsplit(fusion[i], ";"))
      corrected <- character(length(pairs))
      
      for (j in seq_along(pairs)) {
        components <- strsplit(pairs[j], "--")[[1]]
        
        if (length(components) == 2) {
          pattern <- paste0("^", components[2], "--", components[1])
          matching_key <- grep(pattern, key, value = TRUE)
          
          if (length(matching_key) > 0) {
            corrected[j] <- matching_key
          } else {
            corrected[j] <- pairs[j]
          }
        } else {
          corrected[j] <- pairs[j]
        }
      }
      
      corrected_pairs[i] <- paste(corrected, collapse = ";")
    }
    
    corrected_pairs
  }
  
  data$FusionName <- sapply(data$FusionName, function(fusion) {
    fusion <- unlist(fusion)
    corrected <- correct_order(fusion)
    paste(corrected, collapse = ";")
  })
  
  data
}

correctLowQualityFusions <- function(data, key) {
  correct_order <- function(fusion) {
    corrected_pairs <- character(length(fusion))
    
    for (i in seq_along(fusion)) {
      pairs <- unlist(strsplit(fusion[i], ";"))
      corrected <- character(length(pairs))
      
      for (j in seq_along(pairs)) {
        components <- strsplit(pairs[j], "--")[[1]]
        
        if (length(components) == 2) {
          pattern <- paste0("^", components[2], "--", components[1])
          matching_key <- grep(pattern, key, value = TRUE)
          
          if (length(matching_key) > 0) {
            corrected[j] <- matching_key
          } else {
            corrected[j] <- pairs[j]
          }
        } else {
          corrected[j] <- pairs[j]
        }
      }
      
      corrected_pairs[i] <- paste(corrected, collapse = ";")
    }
    
    corrected_pairs
  }
  
  data$Low_Quality_Fusions <- sapply(data$Low_Quality_Fusions, function(fusion) {
    fusion <- unlist(fusion)
    corrected <- correct_order(fusion)
    paste(corrected, collapse = ";")
  })
  
  data
}

corrected_LQ <- function(data) {
  data$Low_Quality_Fusions <- sapply(data$Low_Quality_Fusions, function(fusion) {
    fusion <- unlist(strsplit(fusion, ";"))
    fusion <- fusion[!fusion %in% unlist(strsplit(data$FusionName, ";"))]
    paste(fusion, collapse = ";")
  })
  
  data
}

key <- c("BCR--ABL1", "ETV6--RUNX1", "TCF3--PBX1", "TCF3--HLF", "IGH--IL3")
###

###### Read inputs
print(paste0("reading ",args[1]))
samples = read.table(args[1],header=T,sep="\t")  

print(paste0("reading ",args[2]))
bp <- read.table(args[2],header=T,sep="\t")

print(paste0("reading ",args[3]))
Rascall_Folder <- args[3]

print(paste0("reading ",args[4]))
Cluster_File <- read.table(args[4],header=T,sep="\t")

print(paste0("reading ",args[5]))
Dup_CRLF2_Folder <- args[5]
###### End Read inputs
#
# Extract the "low quality" or "confidence = low" fusions for quality control

# Lista de nombre de fusiones
nombre_fusiones = "BCR--ABL1|ABL1--BCR|ETV6--RUNX1|RUNX1--ETV6|TCF3--PBX1|PBX1--TCF3|TCF3--HLF|HLF--TCF3|TCF4-–HLF|HLF--TCF4|IGH--IL3|IL3--IGH|TCF3--PBX1|PBX1--TCF3|KMT2A|ETV6|CRLF2|JAK2|ABL|EPOR|PDGFRB|DUX4|MEF2D|ZNF384|SMARCA2--ZNF362|ZNF362--SMARCA2|TAF15--ZNF362|ZNF362--TAF15|PAX5|P2RY8--CRLF2|CRLF2--P2RY8|BCL6|BCL2|MYC|NUTM1|IKZF1|DDX3X|USP9X|PAX5|IGH--CEBPE|CEBPE--IGH.x"

known <- bp %>%
  select(Sample, FusionName, additional_info) %>%
  filter(grepl(nombre_fusiones, FusionName)) %>%
  select(-additional_info) %>%
  group_by(Sample) %>% 
  summarise(across(everything(), 
                   ~ paste(unique(.x[!is.na(.x)]), 
                           collapse = ";"))) %>% 
  ungroup() %>%
  rename(Low_Quality_Fusions = FusionName)

# Extract the "high quality" or "confidence = high" fusions for quality control
hq <- bp %>%
  filter(!is.na(FusionName)) %>%
  filter(
    (!grepl("confidence=low|LQ|RT", additional_info) | Methods_count == 3) &
    Supporting_reads >= 10
  ) %>%
  select(Sample, FusionName, Methods_list) %>%
  rename(Lista_Metodos_Fusiones = Methods_list)

#
# This are the RaScALL patients
Rascall_file_names <- list.files(Rascall_Folder, pattern="_final_variants.csv",recursive=T,full.names=F)
#
# This creates a data frame with the RaScALL patients
Rascall.data <- vroom(paste0(Rascall_Folder,"/",Rascall_file_names),
                      col_select = c("File","Target_Type","Alteration","Type"))


print(Rascall.data)
# This are the names in the CRLF2 file
CRLF2.Dup_names <- list.files(Dup_CRLF2_Folder, pattern="_all_ITD.txt")
#
# This are the appearances of CRLF2 in the CRLF2.Dup_names
CRLF2.Dup_data <- vroom(paste0(Dup_CRLF2_Folder,"/", CRLF2.Dup_names),
                        col_select = c("sample", "geneA"))%>%
  filter(geneA == "CRLF2")%>%
  separate(sample, into = c("sample"), remove = FALSE)%>%
  rename(Sample = sample)%>%
  rename(CRLF2_Duplications = geneA)%>%
  mutate(CRLF2_Duplications = "CRLF2 Duplicado")

# Extract the data in the Cluster_File
Cluster <- Cluster_File %>%
  rename(Sample = sample)%>%
  rename(CRLF2_expression = cluster)%>%
  select(-CRLF2)

# This is the fusion results in the RaScALL data
Fusion.Rascall <- Rascall.data %>%
  filter(grepl("Fusion", Target_Type)) %>%
 #  filter( Target_Type == 0 | grepl("focalDeletion", Target_Type, ignore.case = TRUE)) %>%
  filter(!is.na(Alteration)) %>%
  filter(!grepl("-NA$|^NA-|--NA|NA--", Alteration)) %>%
  select(-Target_Type) %>%
  rename(Sample = File) %>%
  rename(FusionName = Alteration) %>%
  mutate(Lista_Metodos_Fusiones = "RaScALL") %>%
  mutate(FusionName = gsub("-", "--", FusionName)) %>%
  select(FusionName, Sample, Lista_Metodos_Fusiones)


# This is the SNV - RaScALL results in the RaScALL data
SNV_RaScALL.RaScALL<-Rascall.data %>%
  filter(grepl("SNV",Target_Type))%>%
  select(-Target_Type)%>%
  rename(Sample = File)%>%
  rename(SNV_RaScALL = Alteration)

# This are the Focal Deletions in the RaScALL data
  FocalDeletion_RaScALL.Rascall <- Rascall.data %>%
# Filtro para modificar el nombre de los archivos
  mutate(Sample = sub("-.*$", "", sub("\\..*", "", File))) %>%
  filter(!is.na(Alteration)) %>%
  filter(grepl("\\bdel\\b", Alteration, ignore.case = TRUE)) %>%
  transmute(
    Sample,
    FocalDeletion_RaScALL = Alteration
  ) %>%
  group_by(Sample) %>%
  summarise(
    FocalDeletion_RaScALL = paste(unique(FocalDeletion_RaScALL), collapse = ";"),
    .groups = "drop"
  )


# This are the Focal Deletions in the RaScALL data
Dux4_rearangements_RaScALL.Rascall<-Rascall.data %>%
  filter(grepl("DUX4",Target_Type))%>%
  select(-Target_Type)%>%
  rename(Sample = File)%>%
  rename(Dux4_RaScALL = Alteration)%>%
  group_by(Sample) %>%
  summarise(across(everything(),
                   ~ paste(unique(.x[!is.na(.x)]), 
                           collapse = ";"))) %>% 
  ungroup()

# We enhance the high quality data with the RaScALL fusion results
full_hq<- rbind(hq,Fusion.Rascall)

# We create a pre-collapse data frame to add the RaScALL to the method_list
pre_collapsed <- full_hq %>%
  group_by(Sample, FusionName) %>%
  summarise(across(Lista_Metodos_Fusiones,
                   ~ paste(.x, collapse = ","))) %>%
  ungroup()

# We group together the fusions of each sample in one line
collapsed <- pre_collapsed %>% 
             group_by(Sample) %>% 
             summarise(across(everything(), 
                              ~ paste(unique(.x[!is.na(.x)]), 
                                     collapse = ";")))%>% 
             ungroup()

# Before merging it, we have to order the fusions by
# the priority of the methods validating the fusion, 
# that is the job of this function
reorganize_lists <- function(Fusiones, Metodos) {
  reorganized_fusiones <- vector("character", length(Fusiones))
  reorganized_metodos <- vector("character", length(Metodos))

  for (i in seq_along(Fusiones)) {
    fusiones_i <- trimws(unlist(strsplit(Fusiones[i], ";")))
    metodos_i <- trimws(unlist(strsplit(Metodos[i], ";")))

    if (length(fusiones_i) != length(metodos_i)) {
      warning(paste("Desalineación en muestra", i,
                    "- Fusiones:", length(fusiones_i),
                    "- Métodos:", length(metodos_i)))
      # Dejar los valores originales sin ordenar
      reorganized_fusiones[i] <- Fusiones[i]
      reorganized_metodos[i] <- Metodos[i]
      next
    }

    num_metodos <- sapply(strsplit(metodos_i, ","), length)
    orden <- order(num_metodos, decreasing = TRUE)

    reorganized_fusiones[i] <- paste(fusiones_i[orden], collapse = ";")
    reorganized_metodos[i] <- paste(metodos_i[orden], collapse = ";")
  }

  list(
    Fusiones_reorganized = reorganized_fusiones,
    Metodos_reorganized = reorganized_metodos
  )
}

# We apply the previous function
reorganizado <- reorganize_lists(collapsed$FusionName, collapsed$Lista_Metodos_Fusiones)

# Assign the reorganized values back to the data frame
collapsed$FusionName <- reorganizado$Fusiones_reorganized
collapsed$Lista_Metodos_Fusiones <- reorganizado$Metodos_reorganized

# We bind the collapsed values to the sample sheet so that all the samples
# of the run have a line of results even though they have no fusions
merged <- merge(samples[,1:2],collapsed,all.x = T)

# Library with all the relevant subtypes
merged$Subtipos_Relevantes <- case_when(
  grepl("BCR--ABL1|ABL1--BCR",merged$FusionName) ~ "Ph",
  grepl("ETV6--RUNX1|RUNX1--ETV6",merged$FusionName) ~ "ETV6--RUNX1", 
  grepl("TCF3--PBX1|PBX1--TCF3",merged$FusionName)  ~ "TCF3--PBX1",
  grepl("TCF3-–HLF|HLF--TCF3|TCF4-–HLF|HLF--TCF4",merged$FusionName)  ~ "TCF3–HLF",
  grepl("IGH–-IL3|IL3--IGH",merged$FusionName)  ~ "IGH-–IL3",
  grepl("KMT2A",merged$FusionName) ~ "KMT2Ar",
  grepl("ETV6",merged$FusionName) ~ "ETV6-like",
  grepl("CRLF2|JAK2|ABL|EPOR|PDGFRB",merged$FusionName) ~ "Ph-like",
  TRUE ~ "-")

# Library with all the emerging subtypes
Subtipos_Completos <- merged %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("DUX4", merged$FusionName), " DUX4", ",")) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("MEF2D", merged$FusionName), paste0(Subtipos_Emergentes, " MEF2D", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("ZNF384", merged$FusionName), paste0(Subtipos_Emergentes, " ZNF384", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("SMARCA2--ZNF362|ZNF362--SMARCA2|TAF15--ZNF362|ZNF362--TAF15", merged$FusionName), paste0(Subtipos_Emergentes, " ZNF384-like", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("BCL6|BCL2|MYC", merged$FusionName), paste0(Subtipos_Emergentes, " BCL/MYC", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("NUTM1", merged$FusionName), paste0(Subtipos_Emergentes, " NUTM1", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("IKZF1", merged$FusionName), paste0(Subtipos_Emergentes, " IKZF1", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("DDX3X&USP9X", merged$FusionName), paste0(Subtipos_Emergentes, " CRLF2r", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("PAX5", merged$FusionName), paste0(Subtipos_Emergentes, " PAX5r", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(grepl("IGH--CEBPE|CEBPE--IGH", merged$FusionName), paste0(Subtipos_Emergentes, " IGH--CEBPE", sep = ","), Subtipos_Emergentes)) %>%
  mutate(Subtipos_Emergentes = ifelse(Subtipos_Emergentes == ",", "-", Subtipos_Emergentes))%>%
  mutate(Subtipos_Emergentes = gsub("^,|,$", "", Subtipos_Emergentes))



# Reorder the columns to their proper positions
merged <- select(Subtipos_Completos,Sample,LLA_B,FusionName,Lista_Metodos_Fusiones,Subtipos_Relevantes,Subtipos_Emergentes)

# Join SNVs (SIN resumir todavía)
merged.SNV_RaScALL <- full_join(
  merged,
  SNV_RaScALL.RaScALL,
  by = "Sample",
)
#print(SNV_RaScALL.RaScALL)



merged.SNV_RaScALL.Deletions <- left_join(
  merged.SNV_RaScALL,
  FocalDeletion_RaScALL.Rascall,
  by = "Sample"
)

#print(merged.SNV_RaScALL.Deletions)


merged.SNV_RaScALL.Deletions <- merged.SNV_RaScALL.Deletions %>%
  mutate(
    FocalDeletion_RaScALL =
      ifelse(is.na(FocalDeletion_RaScALL), "-", FocalDeletion_RaScALL)
  )

# Join Cluster
sub_reporte_final1 <- left_join(
  merged.SNV_RaScALL.Deletions,
  Cluster,
  by = "Sample"
) %>%
  mutate(
    CRLF2_expression = case_when(
      grepl("c1", CRLF2_expression) ~ "Bajo-c1",
      grepl("c2", CRLF2_expression) ~ "Medio-c2",
      grepl("c3", CRLF2_expression) ~ "Alto-c3",
      TRUE ~ "-"
    )
  )

# Join Low Quality / known
sub_reporte_final <- left_join(
  sub_reporte_final1,
  known,
  by = "Sample"
) %>%
  group_by(Sample) %>%
  summarise(
    across(everything(),
           ~ paste(unique(.x[!is.na(.x)]),
                   collapse = ";")),
    .groups = "drop"
  )

print(sub_reporte_final)

sin_duplicates <- sub_reporte_final%>%
	mutate(FusionName = remove_duplicates(FusionName))%>%
	mutate(Low_Quality_Fusions = remove_duplicates(Low_Quality_Fusions))
sin_duplicates <- correctLowQualityFusions(sin_duplicates, key)
sin_duplicates <- correctFusionNames(sin_duplicates, key)
sin_duplicates$Low_Quality_Fusions <- sapply(sin_duplicates$Low_Quality_Fusions, paste, collapse = ";")
sin_duplicates <- corrected_LQ(sin_duplicates)
reporte_casi_final <- left_join(sin_duplicates, CRLF2.Dup_data, by = "Sample")
#se elimina Type para evitar doble columna en el reporte y LLA_B porque ya no es necesario
reporte_casi_final$Type <- NULL
reporte_casi_final$LLA_B <- NULL
reporte_casi_casi_final <- merge(reporte_casi_final, Dux4_rearangements_RaScALL.Rascall, by = "Sample", all.x = T)
reporte_final <- correctFusionNames(reporte_casi_casi_final, key)
#cambiando nombres de las columnas
reporte_final_espanol <- reporte_final
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "Sample"] <- "Muestra"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "FusionName"] <- "Nombre_Fusion"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "FocalDeletion_RaScALL"] <- "Deleciones_Focales_RaScALL"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "Low_Quality_Fusions"] <- "Fusiones_Baja_Calidad"

colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "Type"] <- "Tipo"

colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "CRLF2_Duplications"] <- "Duplicacion_CRLF2"

colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "CRLF2_expression"] <- "Expresion_CRLF2"



print(Dux4_rearangements_RaScALL.Rascall)

run <- strsplit(basename(args[1]),"_")[[1]][1]
downloadOrPrint(reporte_final_espanol, paste0(run, "_report_summary.tsv"))


# Nueva tabla con Muestra, Fusion Name, Subtipos Relevantes, Breakpoint, y SR fusiones
BP_table <- bp %>%
  mutate(
    Sample = sub("-.*$", "", Sample)
  ) %>%
  filter(!is.na(FusionName)) %>%
  transmute(
    Sample,
    FusionName,
    Breakpoint = best_bp,
    additional_info
  ) %>%
  group_by(Sample, FusionName) %>%
  summarise(
    Breakpoint = paste(unique(Breakpoint), collapse = ";"),
    additional_info = paste(unique(additional_info), collapse = ";"),
    .groups = "drop"
  )

merged <- select(Subtipos_Completos,Sample,FusionName,Lista_Metodos_Fusiones,Subtipos_Relevantes,Subtipos_Emergentes)

tabla_fusiones_base <- merged %>%
  filter(!is.na(FusionName), FusionName != "-") %>%
  select(
    Sample,
    FusionName,
    Subtipos_Relevantes
  )

tabla_fusiones_final <- left_join(
  tabla_fusiones_base,
  BP_table,
  by = c("Sample", "FusionName")
)

info_global <- reporte_final %>%
	select(
		Sample,
		FusionName,
		SNV_RaScALL,
		FocalDeletion_RaScALL,
		CRLF2_expression,
		Low_Quality_Fusions,
		Dux4_RaScALL
		) %>%
  	rename(
		Fusiones_Globales = FusionName
	       )

  fusion_breakpoints_completa <- tabla_fusiones_final %>%
	    left_join(
		          info_global,
			      by = "Sample"
			    ) %>%
    mutate(across(everything(), ~ ifelse(is.na(.), "-", .)))


tabla_fusiones_final <- tabla_fusiones_final %>%
  mutate(
    Breakpoint = ifelse(is.na(Breakpoint), "-", Breakpoint),
    Subtipos_Relevantes = ifelse(is.na(Subtipos_Relevantes), "-", Subtipos_Relevantes)
  )


# Separar los supporting reads de additional info para que tengan su propia columna

tabla_fusiones_final <- tabla_fusiones_final %>%
	mutate(
	  SR_arriba = str_extract(additional_info, "arriba:SR=\\d+") %>%
	  str_remove("arriba:SR="),
			       
	  SR_cicero = str_extract(additional_info, "cicero:SR=\\d+") %>%
	  str_remove("cicero:SR="),
				         
	  SR_fusioncatcher = str_extract(additional_info, "fusioncatcher:SR=\\d+") %>%
          str_remove("fusioncatcher:SR=")
	) %>%
 	mutate(
	  	SR_arriba = ifelse(is.na(SR_arriba), "-", SR_arriba),
 		SR_cicero = ifelse(is.na(SR_cicero), "-", SR_cicero),
	  	SR_fusioncatcher = ifelse(is.na(SR_fusioncatcher), "-", SR_fusioncatcher)
	)

info_global <- reporte_final %>%
	  select(
		Sample,
		FusionName,
		SNV_RaScALL,
		FocalDeletion_RaScALL,
		CRLF2_expression,
		Low_Quality_Fusions,
		Dux4_RaScALL
		) %>%
  	rename(
	     	Fusiones_Globales = FusionName
	       )

fusion_breakpoints_completa <- tabla_fusiones_final %>%
	left_join(
	#full_join(
		info_global,
		by = "Sample"
		) %>%
	mutate(across(everything(), ~ ifelse(is.na(.), "-", .)))


#fusion_breakpoints_completa <- fusion_breakpoints_completa %>%
#	        select(-additional_info,-Fusiones_Globales,-Subtipos_Relevantes)
tabla_fusiones_final <- tabla_fusiones_final %>%
	select(-additional_info)


run <- strsplit(basename(args[1]),"_")[[1]][1]


downloadOrPrint(
  	tabla_fusiones_final,
	#fusion_breakpoints_completa,
  	paste0(run, "_fusion_breakpoints.tsv")
)

#tabla de otros hallazgos, esta incluye muestra, nombre fusion, 


fusion_breakpoints_completa <- fusion_breakpoints_completa %>%
	        select(-additional_info,-Fusiones_Globales,-Subtipos_Relevantes, -Breakpoint)


run <- strsplit(basename(args[1]),"_")[[1]][1]


downloadOrPrint(
  	#tabla_fusiones_final,
	fusion_breakpoints_completa,
  	paste0(run, "_otros_hallazgos.tsv")
)

