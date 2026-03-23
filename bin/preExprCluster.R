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

#print("imprimiendo primer argumento")
#print(args[1])

#separamos por la coma
files = strsplit(args[1], ",")

#files = list.files(args[1])
#print("imprimiendo files")
#print(files)

#Del directorio donde estoy parado, listar los que terminan en .sf
#files <- list.files(path=".",pattern="*.sf")
files <- unlist(files)

nombres <- gsub(".*/(CA[0-9]+)\\.quant\\.sf", "\\1", files)
#print("imprimiendo nombres")
#print(nombres)
names(files) <- nombres

#print(files)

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

#class(table.out.names)

# A la tabla de 92 muestras, tomas la columna con los nombres de los genes y usando el codigo de annotationdbi convietes 
# nombres de genes (SYMBOL) a ENSEMBL (esta la obtienes sin numero de version)
# a tu matriz generada con tximport la dejas con los ids ENSG... pero le quitas la version, osea lo despues del punto

# eliminamos la version del gene_id

tablaGenes <- table.out.names
tablaGenes$gene_id <- sub("\\..*", "", tablaGenes$gene_id)
#head(table.out.names)
#head(tablaGenes)


#tabla92 <- read.table("/STORAGE/gpib/proyectos/LDG/LLA_B/ExprData/tpm_expr_92samples.tsv", sep="\t", header=F)

tabla92 <- read.table(args[3], sep="\t", header=T)

#eliminamos gene_name de tablaGenes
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
#tablasMerged2 <- merge(tabla92,tablaGenes[, !(colnames(tablaGenes) %in% colnames(tabla92) & colnames(tablaGenes) != "ensembl_id")], by = "ensembl_id",all.x = TRUE)

#write.table(tablasMerged2, file="exprTable_sinrepetidas.tsv", sep="\t",quote=F,col.names=T,row.names=F)
#eliminamos filas repetidas tomando la primera aparición

tablasMerged2 <- tablasMerged2 %>% distinct(across(1), .keep_all = TRUE)

#summary(tablasMerged2)
#any(is.na(tablasMerged2))
tablasMerged2 <- na.omit(tablasMerged2)

tablasMerged2$ensembl_id <- NULL

# Se escribe el la nueva tabla con los TPM
write.table(tablasMerged2, file="tpm.tsv", sep="\t", quote=F, col.names=T, row.names=F)
