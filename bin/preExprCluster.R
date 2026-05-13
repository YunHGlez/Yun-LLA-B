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

print(nombres)

print(files)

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

write.table(table.out,
	    	file="txiAbundance.tsv", 
	    	sep="\t",
		quote=F,
		col.names=T,
		row.names=T)
 

# del archivo de referencia obtiene  ??
geneId_geneName <- unique(archivoRef[,-2])
table.out.names <- merge(geneId_geneName,table.out,by.x='gene_id',by.y=0)
dim(table.out.names)

write.table(table.out.names,
	    		file="exprTable.tsv", 
	    		sep="\t",
			quote=F,
			col.names=T,
			row.names=F)


tablaGenes <- table.out.names

# elimina la version del gene_id?
tablaGenes$gene_id <- sub("\\..*", "", tablaGenes$gene_id)

# lee la matriz de muestras y genes con su tpm
tabla92 <- read.table(args[3], sep="\t", header=T)

# elimina gene_name de tablaGenes
tablaGenes$gene_name <- NULL

colnames(tablaGenes) <- sub("\\..*", "", colnames(tablaGenes))

# une tabla92 y tablaGenes usando como referencia ensembl_id y gene_id
tablasMerged <- merge(tabla92, tablaGenes, by.x = "ensembl_id", by.y = "gene_id", all.x = T)

# escribe tablasMerged como merged_exprTable.tsv
write.table(tablasMerged, 
	    	file="merged_exprTable.tsv",
		sep="\t",
		quote=F,
		col.names=T,
		row.names=F)


# sumamos las filas repetidas
tablasMergedSum <- tablasMerged %>%
	group_by(ensembl_id) %>%
	summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)),across(where(~ !is.numeric(.)), ~ first(.x)))

# reordenamos la tabla
tablasMergedSum <- tablasMergedSum[, c("ensembl_id", "gene_names", setdiff(colnames(tablasMergedSum),c("ensembl_id","gene_names")))]

write.table(tablasMergedSum,
	   	file="exprTableSuma.tsv",
	   	sep="\t",
		quote=FALSE,
		row.names=FALSE)

# en este punto puede haber columnas repetidas, conservamos las que vienen de tablasGenes
cols_y <- grep("\\.y$", colnames(tablasMergedSum), value = TRUE)

# elimina el ".y"
cols_base <- sub("\\.y$", "", cols_y)

# paso las columnas a la tablaMergedSum
for (col in cols_base) {
	  tablasMergedSum[[col]] <- tablasMergedSum[[paste0(col, ".y")]]
}

tablasMerged <- tablasMergedSum[, !grepl("\\.x$|\\.y$", colnames(tablasMergedSum))]

# elimina NAs
tablasMerged <- na.omit(tablasMerged)


# elimina la columna ensembl_id
tablasMerged$ensembl_id <- NULL

# imprimea la tabla final
write.table(tablasMerged, 
	    	file="tpm.tsv",
		sep="\t",
		quote=F,
		col.names=T,
		row.names=F)


# escribe la nueva tabla con los TPM de tabla92 junto con las nuevas muestras
#write.table(tablasMerged, file="tpm.tsv", sep="\t", quote=F, col.names=T, row.names=F)
