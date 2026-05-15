#!/usr/bin/env Rscript

library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

archivo1 <- read.delim(args[1], stringsAsFactors = FALSE)
archivo2 <- read.delim(args[2], stringsAsFactors = FALSE)


cat("archivo1 dim:", dim(archivo1), "\n")
cat("archivo2 dim:", dim(archivo2), "\n")

if (ncol(archivo2) < 3) {
	  stop("archivo2 no tiene suficientes columnas")
}

colnames(archivo1)[1] <- "Name"
colnames(archivo2)[1:3] <- c("gene_id", "Name", "gene_name")

# join normal
resultado <- left_join(archivo1, archivo2, by = "Name")
write.table(resultado,
	                sub("\\.quant\\.sf$", ".gene.quant.txt", args[1]),
			            sep = "\t", quote = FALSE, row.names = FALSE)

# join sin versión
archivo1$Name <- sub("\\..*", "", archivo1$Name)
archivo2$Name <- sub("\\..*", "", archivo2$Name)

resultado_sv <- left_join(archivo1, archivo2, by = "Name")
write.table(resultado_sv,
	                sub("\\.quant\\.sf$", ".gene.sv.quant.txt", args[1]),
			            sep = "\t", quote = FALSE, row.names = FALSE)
