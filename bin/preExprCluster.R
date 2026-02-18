#!/usr/bin/env Rscript		 

#BiocManager::install("tximport")
library(tximport)

args = commandArgs(trailingOnly=TRUE)

#input = read.table(args[1],header=T)

#Del directorio donde estoy parado, listar los que terminan en .sf
files <- list.files(path=".",pattern="*.sf")
print(files)


names(files) <- gsub(files, pattern="\\.quant\\.sf", replacement="")

#Pasando de vector a data frame

files <- as.data.frame(files)

# Nombrando columns

colnames(files) <- c("Muestra","Archivo")

#La función tximport espera un vector con las rutas de los archivo de expresión con el atributo names que corresponda al nombre de la muestra

files <- as.vector(samples$Archivo)
names(files) <- samples$Muestra 



write.csv(files, "files.txt")
