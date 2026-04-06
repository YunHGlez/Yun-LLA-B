#!/usr/bin/env Rscript           

#BiocManager::install("tximport")
# Este archivo recolecta la cuantificacion de las muestras que recibió Salmon, y se genera una matriz con los tpm de las muestras junto con las matriz de referencia que tiene más muestras en un panel de genes

library(tximport)
# se tiene q agregar al contendeor junto con tximport
#install.packages("readr")
library(readr)
library(dplyr)
library(ggplot2)
library(vroom)
args = commandArgs(trailingOnly=TRUE)

# separamos por la coma las rutas de los archivos de cuantificacion
files = strsplit(args[1], ",")

# pasamos de lista a vector
files <- unlist(files)

# obtenemos el nombre de la muestra del la ruta del archivo 
nombres <- gsub(".*/(CA[0-9]+)\\.quant\\.sf", "\\1", files)

# sacamos los nombres de las muestras 
names(files) <- nombres

# leemos el archivo de referencia
archivoRef <- read.table(args[2], sep="\t", header=F)
colnames(archivoRef) <- c("gene_id","transcript_id","gene_name")

tx2gene <- archivoRef[,c("transcript_id","gene_id")]

ejemplo <- read_tsv(files[1])

colnames(tx2gene) <- c("transcript_id","gene_id")

txi <- tximport(files,
		type = "salmon",
		tx2gene = tx2gene,
		ignoreTxVersion = F,
		dropInfReps=TRUE)

table.out <- txi$abundance

geneId_geneName <- unique(archivoRef[,-2])
table.out.names <- merge(geneId_geneName,table.out,by.x='gene_id',by.y=0)
dim(table.out.names)

write.table(table.out.names,
	    	file="exprTable.tsv", 
	    	sep="\t",
		quote=F,
		col.names=T,
		row.names=F)

# 
tablaGenes <- table.out.names
tablaGenes$gene_id <- sub("\\..*", "", tablaGenes$gene_id)

tabla92 <- read.table(args[3], sep="\t", header=T)

# eliminamos gene_name de tablaGenes
tablaGenes$gene_name <- NULL

tablasMerged <- merge(tabla92, tablaGenes, by.x = "ensembl_id", by.y = "gene_id", all.x = T)

write.table(tablasMerged, file="merged_exprTable.tsv", sep="\t", quote=F, col.names=T, row.names=F)


# 1. Ver columnas repetidas
cols_comunes <- intersect(colnames(tabla92), colnames(tablaGenes))

# 2. Quitar duplicadas excepto gene_id
tablaGenes_clean <- tablaGenes[, !(colnames(tablaGenes) %in% cols_comunes & colnames(tablaGenes) != "gene_id")]

# 3. Merge
tablasMerged2 <- merge(
			tabla92,
			tablaGenes_clean,
			by.x = "ensembl_id",
			by.y = "gene_id",
			all.x = TRUE
			)

# Aqui se genera la tabla sin columnas repetidas
tablasMerged2 <- tablasMerged2 %>% distinct(across(1), .keep_all = TRUE)

#summary(tablasMerged2)
#any(is.na(tablasMerged2))
tablasMerged2 <- na.omit(tablasMerged2)

tablasMerged2$ensembl_id <- NULL

# Se escribe el la nueva tabla con los TPM
write.table(tablasMerged2, file="tpm.tsv", sep="\t", quote=F, col.names=T, row.names=F)
