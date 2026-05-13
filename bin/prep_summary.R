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
  fuse.together <- lapply(duplicate.catcher, function(x)paste(x, collapse = ";"))
}

remove_duplicates <- function(x) {
  sapply(x, function(fusion) {
    parts <- unlist(strsplit(fusion, ";"))
    normalized <- sapply(parts, function(p) {
      genes <- unlist(strsplit(p, "--"))
      paste(sort(genes), collapse = "--")
    })
    paste(unique(normalized), collapse = ";")
  })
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

key <- c("BCR--ABL1", "ETV6--RUNX1", "TCF3--PBX1", "TCF3--HLF", "IGH--IL3", "ASH1L--YY1AP1")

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


# funcion para encontrar la calidad de la fusion
build_calidad_fusion <- function(metodos_str, additional_info) {
  # Determina calidad global
  calidad_global <- ifelse(
    grepl("confidence=low|LQ", additional_info, ignore.case = TRUE), "LQ",
    ifelse(
      grepl("RT", additional_info, ignore.case = TRUE), "RT"
    )
  )
  # separa metodos
  metodos <- unlist(strsplit(metodos_str, ","))
  metodos <- unique(trimws(metodos))

  resultado <- c()
  if ("arriba" %in% metodos) {
    resultado <- c(resultado, paste0("arriba:", calidad_global))
  }
  if ("cicero" %in% metodos) {
    resultado <- c(resultado, paste0("cicero:", calidad_global))
  }
  paste(resultado, collapse = ",")
}

# funcion para eliminar sustituir los espacios vacios "", "NA" por un "-".
clean_empty <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA")] <- NA
  x[is.na(x)] <- "-"
  return(x)
}

###### Read inputs

# Sample_sheet
print(paste0("reading ",args[1]))
samples = read.table(args[1],header=T,sep="\t")

# bp_consensus
print(paste0("reading ",args[2]))
bp <- read.table(args[2],header=T,sep="\t")

print(paste0("reading ",args[3]))
Rascall_Folder <- args[3]

print(paste0("reading ",args[4]))
Cluster_File <- read.table(args[4],header=T,sep="\t")

print(paste0("reading ",args[5]))
Dup_CRLF2_Folder <- args[5]

# ============================================================================
# TABLA: reporte.tsv
# ----------------------------------------------------------------------------
# Esta tabla integra resultados de fusiones provenientes de:
#   - Breakpoint consensus (bp)
#   - RaScALL
#
# CRITERIOS DE FILTRADO PARA FUSIONES DE ALTA CALIDAD:
#
#   1. La fusion no debe contener genes NA.
#   2. Se eliminan fusiones:
#         - readthrough (RT)
#         - confidence=low
#         - LQ
#      excepto si fueron detectadas por 3 metodos.
#   3. Deben tener al menos 10 lecturas de soporte.
#
# COLUMNAS:
#
# Muestra
#  - Identificador de la muestra proveniente del sample sheet.
#
# Nombre_Fusion
#  - Nombre de la fusion genetica.
#      Se obtiene de:
#         - bp$FusionName
#         - RaScALL$Alteration
#      Despues se colapsa en una sola fila
#
# Lista_Metodos_Fusiones
#  - Metodos que detectaron la fusión.
#      Puede incluir:
#         - arriba
#         - cicero
#         - fusioncatcher
#         - RaScALL
#      Se origina de:
#         - bp$Methods_list
#         - Fusion.Rascall para los resultados se pone un valor fijo "RaScALL"
#      Despues se colapsa en una sola fila
#
# Subtipos_Relevantes
#   -> Clasificacion molecular relevante a  partir de un filtro aplicado a los nombre de fusion de merged$FusionName.
#      Ejemplos:
#         - Ph
#         - Ph-like
#         - ETV6--RUNX1
#         - KMT2Ar
#
# Subtipos_Emergentes
#   -> Clasificacion molecular emergente a partir de un filtro aplicado a los nombre de fusion en merged$FusionName
#      Ejemplos:
#         - DUX4
#         - MEF2D
#         - ZNF384
#         - PAX5r
#
# Mejor_breakpoint
#   -> Breakpoint seleccionado como representativo de la fusion.
#      Proviene de bp$best_bp.
#      Cuando existen multiples registros para una misma fusion,
#      se selecciona el asociado al mayo numero total de supporting reads.
#
# SR_arriba
#   -> Supporting reads reportados por Arriba.
#      Extraido desde additional_info usando:
#         "arriba:SR="
#
# SR_cicero
#   -> Supporting reads reportados por CICERO.
#      Extraido desde additional_info usando:
#         "cicero:SR="
#
# SR_fusioncatcher
#   -> Supporting reads reportados por FusionCatcher.
#      Extraidos desde additional_info usando:
#         "fusioncatcher:SR="
# ============================================================================


# Criterios para obtener fusiones de alta calidad
# Descartar:
#  1. si hay NA en nombre de uno de los genes
#  2. si es readthrough (RT), o tiene baja calidad cicero (LQ) o arriba (low) a menos que la hayan detectado 3 metodos
#  3. si no tiene al menos 10 lecturas de soporte
hq <- bp %>%
  filter(!is.na(FusionName)) %>%
  filter(
    (!grepl("confidence=low|LQ|RT", additional_info) | Methods_count == 3) &
    Supporting_reads >= 10
  ) %>%
  select(Sample, FusionName, Methods_list, additional_info, best_bp) %>%
  rename(Lista_Metodos_Fusiones = Methods_list)


print(hq)

# Crea tabla con todos los resultados de Rascall para la corrida
Rascall_file_names <- list.files(Rascall_Folder, pattern="_final_variants.csv",recursive=T,full.names=F)
Rascall.data <- vroom(paste0(Rascall_Folder,"/",Rascall_file_names),
                      col_select = c("File","Target_Type","Alteration","Type"))
#print(Rascall.data)

# Crea tabla con fusiones de Rascall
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
# We enhance the high quality data with the RaScALL fusion results
#print(h)
#dim(hq)
print("Fusion.Rascall")
print(Fusion.Rascall)
full_hq <- bind_rows(hq, Fusion.Rascall)



# eliminamos duplicados
full_hq <- full_hq%>%
	mutate(FusionName = remove_duplicates(FusionName))

full_hq <- correctFusionNames(full_hq, key)

# para elegir el mejor brekpoint, toma los supporting reads de cada muestra y los suma
full_hq <- full_hq %>%
  mutate(
    SR_total = rowSums(
      cbind(
        as.numeric(str_extract(additional_info, "arriba:SR=\\d+") %>% str_remove("arriba:SR=")),
        as.numeric(str_extract(additional_info, "cicero:SR=\\d+") %>% str_remove("cicero:SR=")),
        as.numeric(str_extract(additional_info, "fusioncatcher:SR=\\d+") %>% str_remove("fusioncatcher:SR="))
      ),
      na.rm = TRUE
    )
  )

# reduce varias filas Lista_Metodos_Fusiones, best_bp y additional_infqo a una fila con base en Sample y FusionName
collapsed <- full_hq %>%
  group_by(Sample, FusionName) %>%
  arrange(desc(SR_total)) %>%
  summarise(
    Lista_Metodos_Fusiones = paste(unique(unlist(strsplit(Lista_Metodos_Fusiones, ","))), collapse = ","),
    best_bp = first(best_bp),
    additional_info = paste(unique(na.omit(additional_info)), collapse = ";"),
    .groups = "drop"
  )

# We apply the previous function
reorganizado <- reorganize_lists(collapsed$FusionName, collapsed$Lista_Metodos_Fusiones)


# Assign the reorganized values back to the data frame
collapsed$FusionName <- reorganizado$Fusiones_reorganized
collapsed$Lista_Metodos_Fusiones <- reorganizado$Metodos_reorganized

# We bind the collapsed values to the sample sheet so that all the samples
# of the run have a line of results even though they have no fusions
merged <- merge(samples[,1:2],collapsed,all.x = T)

print(merged)

# eliminar muestras sin fusiones reales
merged <- merged %>%
  filter(!is.na(FusionName) & FusionName != "" & FusionName != "-")

# Library with all the relevant subtypes
merged$Subtipos_Relevantes <- case_when(
  grepl("BCR--ABL1|ABL1--BCR",merged$FusionName) ~ "Ph",
  grepl("ETV6--RUNX1|RUNX1--ETV6",merged$FusionName) ~ "ETV6--RUNX1",
  grepl("TCF3--PBX1|PBX1--TCF3",merged$FusionName)  ~ "TCF3--PBX1",
  grepl("TCF3-–HLF|HLF--TCF3|TCF4-–HLF|HLF--TCF4",merged$FusionName)  ~ "TCF3–HLF",
  grepl("IGH–-IL3|IL3--IGH",merged$FusionName)  ~ "IGH-–IL3",
  grepl("KMT2A",merged$FusionName) ~ "KMT2Ar",
  grepl("CRLF2|JAK2|ABL|EPOR|PDGFRB",merged$FusionName) ~ "Ph-like",
  grepl("ETV6",merged$FusionName) ~ "ETV6-like",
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
merged <- select(Subtipos_Completos,Sample,LLA_B,FusionName,Lista_Metodos_Fusiones,Subtipos_Relevantes,Subtipos_Emergentes, best_bp, additional_info)

# Separar los supporting reads de additional_info para que tengan su propia columna
merged_SR <- merged %>%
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

# elimina additional_info
tabla_report_summary <- merged_SR %>%
	select(-additional_info, -LLA_B)

# cambio de nombre
colnames(tabla_report_summary)[colnames(tabla_report_summary) =="FusionName"] <- "Nombre_Fusion"
colnames(tabla_report_summary)[colnames(tabla_report_summary) =="Sample"] <- "Muestra"
colnames(tabla_report_summary)[colnames(tabla_report_summary) =="best_bp"] <- "Mejor_breakpoint"

# elimina los NAs, espacios vacios y los sustituye por un guion
tabla_report_summary <- tabla_report_summary %>%
  mutate(across(everything(), clean_empty))

# descarga la tabla
run <- strsplit(basename(args[1]),"_")[[1]][1]
downloadOrPrint(tabla_report_summary, paste0(run, "_reporte.tsv"))


print("otros hallazgos")

# ============================================================================
# tabla: "otros_hallazgos.tsv"
# ----------------------------------------------------------------------------
# Esta tabla integra:
#   - Fusiones de baja calidad provenientes de bp_consensus (Fungi)
#   - Hallazgos de RaScALL
#   - Expresion de CRLF2 obtenida de ExpressionClusters
#   - Duplicaciones de CRLF2 obtenida de Cicero
#
# CRITERIOS DE FILTRADO PARA FUSIONES LQ:
#
#   1. La fusion debe tener:
#         - confidence=low
#         - LQ
#         - RT
#   2. Debe haber sido detectada por exactamente 2 metodos.
#   3. Debe tener menos de 10 supporting reads.
#   4. Si CICERO detectó la fusión, el valor:
#         medal > 2
#   5. Se eliminan fusiones con genes NA.
#
# COLUMNAS:
#
# Muestra
#   - Identificador de la muestra proveniente del sample sheet.
#
# Nombre_Fusion
#   - Nombre de la fusion genetica.
#      Se obtiene de:
#         - bp$FusionName
#         - RaScALL$Alteration
#
# Lista_Metodos_Fusiones
#   - Metodos que detectaron la fusion.
#      Puede incluir:
#         - arriba
#         - cicero
#         - fusioncatcher
#         - RaScALL
#
# Calidad_fusion
#   - Resumen de calidad por metodo para cada fusion.
#      Generado mediante build_calidad_fusion() usando:
#         - Lista_Metodos_Fusiones
#         - additional_info
#
# SNV_RaScALL
#   -> Variantes tipo SNV detectadas por RaScALL.
#      Proviene de:
#         Rascall.data$Alteration
#      filtrando:
#         Target_Type == "SNV"
#
# Deleciones_Focales_RaScALL
#   - Deleciones focales detectadas por RaScALL.
#      Se extraen de:
#         Rascall.data$Alteration
#      filtrando:
#         "del"
#
# Expresion_CRLF2
#   - Nivel de expresión de CRLF2 inferido por ExpressionClusters.
#      Cluster_File$cluster
#      Conversion:
#         c1 -> Bajo-c1
#         c2 -> Medio-c2
#         c3 -> Alto-c3
#
# Duplicacion_CRLF2
#   - Se obtiene al filtrar del archivo *_all_ITD.txt :
#         geneA == "CRLF2"
#
# Dux4_RaScALL
#   - Proviene de Rascall.data$Alteration filtrando:
#         Target_Type con "DUX4"
#
# ============================================================================


# Filtra las muestras que ciciro encontro donde 'medal' > 2 desde la columna 'additional_info' de 'bp_consenus'
lq <- bp %>%
  mutate(
    medal = as.numeric(str_extract(additional_info, "(?<=medal=)\\d+"))
  ) %>%
  filter(
    !grepl("cicero", Methods_list, ignore.case = TRUE) |
    medal > 2
  )
print("bp")
head(lq)

# Filtra las muestras de baja calidad
# 1. confidence = low, LQ o RT
# 2. dos metodos de busqueda de fusiones lo encontraron
# 3. tiene menos de 10 supporting reads
lq <- lq %>%
  filter(!is.na(FusionName)) %>%
  #calidad = str_extract(additional_info, "confidence=low|LQ|RT")
  #print(calidad)
  filter(grepl("confidence=low|LQ|RT", additional_info) &
    	Methods_count == 2 &
    	Supporting_reads < 10
  ) %>%
  select(Sample, FusionName, Methods_list, additional_info) %>%
  rename(Lista_Metodos_Fusiones = Methods_list)

print("lq")
print(lq)
#
#print("hq head")
#print(hq)

# This are the RaScALL patients
Rascall_file_names <- list.files(Rascall_Folder, pattern="_final_variants.csv",recursive=T,full.names=F)
#
# This creates a data frame with the RaScALL patients
Rascall.data <- vroom(paste0(Rascall_Folder,"/",Rascall_file_names),
                      col_select = c("File","Target_Type","Alteration","Type"))

#print("rascall.data")
#print(Rascall.data)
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

# Evitamos duplicados
CRLF2.Dup_data <- CRLF2.Dup_data %>%
  group_by(Sample) %>%
  summarise(
    CRLF2_Duplications = paste(unique(CRLF2_Duplications), collapse = ";"),
    .groups = "drop"
  )

# Extract the data in the Cluster_File
Cluster <- Cluster_File %>%
  rename(Sample = sample)%>%
  rename(CRLF2_expression = cluster)%>%
  select(-CRLF2)

# This is the fusion results in the RaScALL data
Fusion.Rascall <- Rascall.data %>%
  filter(grepl("Fusion", Target_Type)) %>%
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
    .groups ="drop"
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

#print(Dux4_rearangements_RaScALL.Rascall)

# hacemos un join entre entre Fusion.Rascall y hq solo se usen las fusiones que encontro hq
Fusion.Rascall.filtered <- Fusion.Rascall %>%
  inner_join(
    lq %>% select(Sample, FusionName),
    by = c("Sample", "FusionName")
  )

# agregamos lo encontrado por Rascall a las fusiones
full_lq<- rbind(lq,Fusion.Rascall.filtered)




full_lq <- full_lq%>%
	mutate(FusionName = remove_duplicates(FusionName))

full_lq <- correctFusionNames(full_lq, key)



# busca la calidad de la fusion
full_lq$Calidad_detalle <- mapply(
  build_calidad_fusion,
  full_lq$Lista_Metodos_Fusiones,
  full_lq$additional_info
)

# We create a pre-collapse data frame to add the RaScALL to the method_list
pre_collapsed <- full_lq %>%
  group_by(Sample, FusionName) %>%
  summarise(
    Lista_Metodos_Fusiones = paste(unique(unlist(strsplit(Lista_Metodos_Fusiones, ","))), collapse = ","),
    additional_info = paste(unique(na.omit(additional_info)), collapse = ";"),
    Calidad_fusion = paste(unique(unlist(strsplit(paste(Calidad_detalle, collapse=","), ","))),collapse = ","),
    .groups = "drop"
  )

#print("pre_collapsed")
#print(pre_collapsed)
# We group together the fusions of each sample in one line
collapsed <- pre_collapsed

#print("collapsed")
#print(collapsed)
# We apply the previous function
reorganizado <- reorganize_lists(collapsed$FusionName, collapsed$Lista_Metodos_Fusiones)

#print("reorganizado")
#head(reorganizado)

# Assign the reorganized values back to the data frame
collapsed$FusionName <- reorganizado$Fusiones_reorganized
collapsed$Lista_Metodos_Fusiones <- reorganizado$Metodos_reorganized

# We bind the collapsed values to the sample sheet so that all the samples
# of the run have a line of results even though they have no fusions
merged <- merge(samples[,1:2],collapsed,all.x = T)

#print("merged")
#print(merged)

# eliminas las muestras sin fusiones
merged <- merged %>%
  filter(!is.na(FusionName) & FusionName != "" & FusionName != "-")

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
sub_reporte_final <- left_join(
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


reporte_casi_final <- left_join(sub_reporte_final, CRLF2.Dup_data, by = "Sample")




#se elimina Type para evitar doble columna en el reporte y LLA_B porque ya no es necesario
reporte_casi_final$Type <- NULL
Dux4_rearangements_RaScALL.Rascall$Type <- NULL
reporte_casi_final$LLA_B <- NULL
reporte_casi_final$additional_info <- NULL

# se juntan las tablas con los encuentros de DUX4 en rascall
reporte_casi_casi_final <- merge(reporte_casi_final, Dux4_rearangements_RaScALL.Rascall, by = "Sample", all.x = T)
reporte_final <- correctFusionNames(reporte_casi_casi_final, key)

#cambiando nombres de las columnas
reporte_final_espanol <- reporte_final
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "Sample"] <- "Muestra"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "FusionName"] <- "Nombre_Fusion"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "FocalDeletion_RaScALL"] <- "Deleciones_Focales_RaScALL"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "CRLF2_Duplications"] <- "Duplicacion_CRLF2"
colnames(reporte_final_espanol)[colnames(reporte_final_espanol) == "CRLF2_expression"] <- "Expresion_CRLF2"

#sin_duplicates <- reporte_final_espanol%>%
	#mutate(FusionName = remove_duplicates(Nombre_Fusion))

# elimina los NAs, espacios vacios y los sustituye por un guion
reporte_final_espanol <- reporte_final_espanol %>%
  mutate(across(everything(), clean_empty))

run <- strsplit(basename(args[1]),"_")[[1]][1]
downloadOrPrint(reporte_final_espanol, paste0(run, "_otros_hallazgos.tsv"))
