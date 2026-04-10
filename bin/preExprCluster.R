#!/usr/bin/env Rscript           

#BiocManager::install("tximport")
# Este archivo recolecta la cuantificacion de las muestras que recibe Salmon, y se genera una matriz con los tpm de las muestras 
# junto con las matriz de referencia que tiene mas muestras en un panel de genes

library(tximport)
# se tiene q agregar al contendeor junto con tximport
#install.packages("readr")
library(readr)
library(dplyr)
library(ggplot2)
library(vroom)
args = commandArgs(trailingOnly=TRUE)

# separa por la coma las rutas de los archivos de cuantificacion
files = strsplit(args[1], ",")

# convierte de lista a vector
files <- unlist(files)

# obtiene el nombre de la muestra del la ruta del archivo
nombres <- gsub(".*/(CA[0-9]+)\\.quant\\.sf", "\\1", files)

# obtiene los nombres de las muestras
names(files) <- nombres

# lee el archivo de referencia

# hay que ver como se llaman las columnas del archivo de referencia

archivoRef <- read.table(args[2], sep="\t", header=F)
colnames(archivoRef) <- c("gene_id","transcript_id","gene_name")

# extrae del archivo de referencia las columnas transcript_id y gene_name
tx2gene <- archivoRef[,c("transcript_id","gene_id")]

# asigna los nombres para las columnas transcript_id y gene_id
colnames(tx2gene) <- c("transcript_id","gene_id")

# se utiliza tximport para leer y resumir las cuantificaciones de Salmon 
txi <- tximport(files,
		type = "salmon",
		tx2gene = tx2gene,
		ignoreTxVersion = F,
		dropInfReps=TRUE)

# toma los tpm de txi
table.out <- txi$abundance

# del archivo de referencia obtiene  ??
geneId_geneName <- unique(archivoRef[,-2])
table.out.names <- merge(geneId_geneName,table.out,by.x='gene_id',by.y=0)
dim(table.out.names)

# ?
write.table(table.out.names,
	    	file="exprTable.tsv", 
	    	sep="\t",
			quote=F,
			col.names=T,
			row.names=F)

# 
tablaGenes <- table.out.names

# elimina la version del gene_id?
tablaGenes$gene_id <- sub("\\..*", "", tablaGenes$gene_id)

# lee la matriz de muestras y genes con su tpm
tabla92 <- read.table(args[3], sep="\t", header=T)

# elimina gene_name de tablaGenes
tablaGenes$gene_name <- NULL

# une tabla92 y tablaGenes usando como referencia ensembl_id y gene_id
tablasMerged <- merge(tabla92, tablaGenes, by.x = "ensembl_id", by.y = "gene_id", all.x = T)

# escribe tablasMerged como merged_exprTable.tsv
write.table(tablasMerged, 	file="merged_exprTable.tsv",
							sep="\t",
							quote=F,
							col.names=T,
							row.names=F)

# selecciona columnas repetidas
cols_comunes <- intersect(colnames(tabla92), colnames(tablaGenes))

# quita duplicados excepto gene_id
tablaGenes_clean <- tablaGenes[, !(colnames(tablaGenes) %in% cols_comunes & colnames(tablaGenes) != "gene_id")]

# une la tabla92 con tablaGenes_clean
tablasMerged2 <- merge(
			tabla92,
			tablaGenes_clean,
			by.x = "ensembl_id",
			by.y = "gene_id",
			all.x = TRUE
			)

# Genera la tabla sin columnas repetidas
tablasMerged2 <- tablasMerged2 %>% distinct(across(1), .keep_all = TRUE)

# elimina NAs
tablasMerged2 <- na.omit(tablasMerged2)

# elimina la columna ensembl_id
tablasMerged2$ensembl_id <- NULL

# escribe la nueva tabla con los TPM de tabla92 junto con las nuevas muestras
write.table(tablasMerged2, file="tpm.tsv", sep="\t", quote=F, col.names=T, row.names=F)
