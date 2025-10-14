# Yun-LLA-B
Aplicación bioinformática para la determinación automática de subtipos moleculares de la LLA-B pediátrica

Para esta primera sección, vamos a intentar correr Salmon

# Yun-LLA-B

Aplicación bioinformática para la determinación automática de subtipos moleculares de la LLA-B pediátrica

  

Para esta primera sección, vamos a intentar correr Salmon

## Modulos

### Salmon

Si no se tiene el directorio de referencia de Salmon, es necesario leer primero Salmon_index.

Para poder hacer la cuantificación de las muestras, se requiere:

- referenceDir: indice de referencia para salmon, se genera mediante Salmon_index
- Una tupla con el nombre de la muestra y los archivos de las secuencias a utilizar.

El archivo de salida de cuantificar tiene el formato ".sf", con los campos: 
- Name: nombre de cada transcripción.
- Length: longitud.
- EffectiveLength:
- TPM: abundancia en Terminos de Transcipción por millón.
- NumReads: número de lecturas estimado originado de la transcripción.

Se guardará en el publishDir, en la carpeta "quantification".


### STAR_Aligner

Para poder usar STAR_Aligner, primero se debe de generar el directorio de los indices de referencia del genoma. Leer sección STAR_index.

STAR en su modo para alinear utiliza los siguientes parámetros:

-

### STAR_index

STAR en su modo para generar indices, crea un directorio de referencia a partir de los siguientes parámetros:

- genomeDir: es el directorio de referencia.
- genomeFastaFiles: el genoma de referencia en formato fasta.
- sjdbGTFfile: son las anotaciones correspondientes al genoma de referencia.

Tras la ejecución, indice de referencia se almacenará en el directorio de referencia en la carpeta "STAR_index".


  
  

## Requerimientos

  
  salmon 1.9.0
  STAR 2.7.10b_alpha_23-06-09
  

## nextflow.config

Este es el archivo de configuración de nextflow, contiene los parámetros del pipeline, opciones de configuración de Docker y procesos.

### Parámetros del pipeline

- resultsDir. es el directorio donde los procesos almacenaran los resultados de su ejecución.
- runSampleSheet. debe de ser un archivo de tipo .tsv. Contiene 4 campos, el primero es el nombre de la muestra (Sample), el segundo LLA-B ??, el tercero tiene la ruta 1 (R1) donde ?? y el cuarto la ruta donde ??
- referenceDir. es el directorio de referencia que contiene el genoma de referen>
- annovarHome.
- exprDir
- sampleSheetDir
