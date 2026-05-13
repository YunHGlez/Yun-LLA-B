# Yun-LLA-B

Aplicación bioinformatica para la determinacion automatica de subtipos moleculares de la LLA-B pediatrica

## Modulos

El flujo de trabajo consta de los modulos: 
- ExprClusters
- [Salmon](https://combine-lab.github.io/salmon/) 
- [Rascall](https://github.com/jimmybgammyknee/RaScALL.git) 
- [STAR_aligner](https://github.com/alexdobin/STAR)
- [RNApeg](https://github.com/stjude/RNApeg/)
- [Cicero](https://github.com/stjude/CICERO) 
- [Arriba](https://github.com/suhrig/arriba)
- [FusionCatcher](https://github.com/ndaniel/fusioncatcher)
- FusionList 
- [Fungi](https://bitbucket.org/alejandra_cervera/workspace/projects/FUNGI) 
- FusionSummary

## Requerimientos

- Docker
- Nextflow

## Descarga

```
git clone ---
```

## Instalacion

### Docker
Las dependencias de los modulos se instalan mediante dos contenedores de Docker.

En las carpetas del proyecto se encuentra un con el nombre 'docker', con el archivo 'build_docker.sh', con este se genera el contenedor 'ball_classifier'. Para poder ejecutarlo se le debe de dar permisos de ejecución.

```
chmod u+x build_docker.sh
```

Despues lo ejecutamos.

```
bash ./build_docker.sh
```  

Para activar el contendor de RaScALL, en la carpeta del proyecto se encuentra la carpeta 'Rascall, se debe ejecutar 'buildRascall.sh' para generar el contenedor 'rascall'.

## nextflow.config

Este es el archivo de configuración de nextflow, contiene los parámetros del pipeline, opciones de configuración de Docker y procesos.

### Parámetros del pipeline

- resultsDir. es el directorio donde los procesos almacenaran los resultados de su ejecución.
- runSampleSheet. debe de ser un archivo de tipo .tsv. Contiene 3 campos: identificador de la muestra, ruta 1 y ruta 2 de la muestra. 
- referenceDir. en este se almacenan los indices de Salmon y STAR, genoma de referencia, y anotaciones del genoma de referencia.
- exprDir. es una matriz con las tpm de de un panel de genes de varias muestras.
- threadsSTAR. numero de hilos que usa STAR.
- method_counts. mínimo de numero de metodos de busqueda de fusiones que requiere FusionSummary para incluirlo en el reporte final.
- supporting_reads. mínimo de número de lecturas que se alinean con la secuencia para incluirlo al reporte final. 
- workDir. directorio de trabajo de nextflow.

### generaReferencias.sh

Este script descarga el genoma de referencia, las anotaciones del genoma de referencia y crea la estructura para el directorio de referencia

```
bash generaReferencias.sh /tuRutaParaLasReferencias
```

### generaNextflowConfig.sh

Este script permite generar el archivo de configuracion de nextflow, al ejecutarlo desde la terminal, se pide que se ingresen una por una las rutas de este archivo.

```
bash generaNextflowConfig.sh
```
Este script descarga el genoma de referencia, las anotaciones del genoma de referencia y crea la estructura para el directorio de referencia

## Uso del pipeline

Estando en la carpeta del proyecto, con el siguiente comando se inicia el flujo de trabajo:

```
nextflow run pipeline.nf
```

Si se desea reanudar el flujo de trabajo debido a una interrupción, modificación o error, se puede mediante el suiguiente comando:

```
nextflow run pipeline.nf -resume
```
