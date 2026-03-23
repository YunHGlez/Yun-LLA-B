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

print("imprimiendo primer argumento")
print(args[1])

#separamos por la coma
files = strsplit(args[1], ",")

#files = list.files(args[1])
print("imprimiendo files")
print(files)

#Del directorio donde estoy parado, listar los que terminan en .sf
#files <- list.files(path=".",pattern="*.sf")
files <- unlist(files)

nombres <- gsub(".*/(CA[0-9]+)\\.quant\\.sf", "\\1", files)
print("imprimiendo nombres")
print(nombres)
names(files) <- nombres

print(files)

archivoRef <- read.table(args[2], sep="\t", header=F)
colnames(archivoRef) <- c("gene_id","transcript_id","gene_name")

tx2gene <- archivoRef[,c("transcript_id","gene_id")]

ejemplo <- read_tsv(files[1])

tx2gene <- archivoRef[, c("transcript_id","gene_id")]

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


class(table.out.names)

# generamos matriz sin el transcripto
matrizGenes <- table.out.names[,-1]

#head(matrizGenes)

# pasamos de matriz a dataframe
tablaGenes <- as.data.frame(matrizGenes)


# importando el tsv con tpm de 92 muestras

#tabla92 <- read.table("/STORAGE/gpib/proyectos/LDG/LLA_B/ExprData/tpm_expr_92samples.tsv", sep="\t", header=F)

tabla92 <- read.table(args[3], sep="\t", header=F)

names(tablaGenes)[1] <- "Rownames"

# usamos la primera fila para ponerselo como nombre a las columnas
colnames(tabla92) <- as.character(tabla92[1, ])
tabla92 <- tabla92[-1, ]

tablasMerged <- merge(tabla92, tablaGenes, by = "Rownames", all.tabla92 = TRUE)

write.table(table.out.names,
	    	file="merged_exprTable.tsv", 
	    	sep="\t",
		quote=F,
		col.names=T,
		row.names=F)
# Aqui se genera la tabla sin columnas repetidas
tablasMerged2 <- merge(tabla92,tablaGenes[, !(colnames(tablaGenes) %in% colnames(tabla92) & colnames(tablaGenes) != "Rownames")], by = "Rownames",all.x = TRUE)

#eliminamos filas repetidas tomando la primera aparición

tablasMerged2 <- tablasMerged2 %>% distinct(across(1), .keep_all = TRUE)

summary(tablasMerged2)
any(is.na(tablasMerged2))

# Se escribe el la nueva tabla con los TPM 
write.table(tablasMerged2, file="tpm.tsv", sep="\t", quote=F, col.names=T, row.names=F)

