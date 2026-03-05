#!/usr/bin/env Rscript

#Rscript crlf2_kmeans.R samplesheet quantdir all_samples
#Rscript crlf2_kmeans.R /labs/gpib/LDG/LLA_B/Data/MT472/sampleSheet.tsv /labs/gpib/LDG/LLA_B/QuantDir/ /labs/gpib/LDG/LLA_B/master_list.tsv 

##### Parametros
# 1. lista de muestras de esta corrida: puede ser del sampleSheet
# 2. Directorio con todos los archivos de expresion
# 3. lista de muestras a incluir en la matriz


library(dplyr)
library(ggplot2)
library(vroom)


args = commandArgs(trailingOnly=TRUE)

###### Read inputs

sample_sheet = read.table(args[1],header=TRUE)

# en esta lista tenemos los pacientes que queremos incluir, 
# puede que no sea todos para los que tenemos datos dado que a veces se secuencia otro diagnostico
samples_dir = args[3]

gene = args[4]
k = as.integer(args[5])

###### Expression matrix

# crear matriz de nuevos datos

expr_dir <- read.table(args[2],sep="\t",header=TRUE,row.names=1)
print("duplicados")
duplicados <- expr_dir[,1][duplicated(expr_dir[,1])]
print(duplicados)
#rownames(expr_dir) = exp_dir[,1]
# matriz final

#print(head(expr_dir))
tpm <- expr_dir
tpm[is.na(tpm)] <- 0
#quit()

log2tpm <- as.data.frame(log(as.matrix(tpm)+1))
outname=paste0("expr_log2tpm.tsv")                                                              
write.table(data.frame(Genes=rownames(log2tpm),log2tpm),outname,sep="\t",row.names = F)
outname=paste0("expr_tpm.tsv")                                                                  
write.table(data.frame(Genes=rownames(tpm),tpm),outname,sep="\t",row.names = F)    
######

###### Kmeans 

## Kmeans function that creates a ordered dataframe for later use
mykmeans <- function(mat,gene,k) {
  
  mydf <- t(mat[gene,])
 print(mydf)
  if (sum(mydf)<1) 
    return(NULL) 
  km.res <- kmeans(mydf, k, nstart = 25)
  
  cl <- data.frame()
  for (i in 1:k) {
    c <- data.frame(sample=names(km.res$cluster[which(km.res$cluster==order(km.res$centers)[i])]),
                    cluster=paste0('c',i))
    cl <- rbind(cl,c)
  }

  new_df <- merge(mydf,cl,by.x=0,by.y=1)
  colnames(new_df)[1] <- 'sample'
  write.table(new_df,
              paste0("log2tpm_",gene,"_",k,"_clusters.tsv"),
              sep="\t",
              row.names = F)
  
  return(new_df)
}

## kmeans call
kmeans_df <- mykmeans(log2tpm,gene,k)
######

if (!is.null(kmeans_df)){

  ###### Plotting

  # creamos una columna extra con los nombres de las muestras de esta corrida
  plot_df <- kmeans_df
  plot_df$plotname <- kmeans_df$sample
  plot_df <- plot_df %>% 
    mutate(plotname = ifelse(plotname %in% sample_sheet$Sample, plotname, ""))

  p <- ggplot(plot_df, 
              aes(x=cluster,
                  y=!!sym(gene),
                  color=cluster)) +
      geom_boxplot(outlier.shape = NA)

  p1 = p +
    ggtitle(paste0(gene," Expression groups in B-ALL patients")) + 
    theme(plot.title = element_text(hjust = 0.5),axis.text.x=element_blank()) +
    ylab("Log2 TPM Expression") + xlab("Expression groups") +
    scale_color_discrete(name="Events")
  # labels = c('baja','media baja','media alta','alta'))
  p2 = p1 + geom_jitter(shape=16, position=position_jitter(0.2))

  # primer plot general sin etiquetas para las muestras de esta corrida
  ggsave(paste0("boxplot_",gene,".png"),plot = p2,  device = png)

  # segundo plot que indica donde se ubican las muestras de esta corrida
  p3 = p2 + geom_text(aes(label = plotname), size = 4) 
  ggsave(paste0("boxplot_nombres_",gene,".png"),plot = p3,  device = png)
}


