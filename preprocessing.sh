
if [ "$#" -ne 1 ] 
then
   echo "./preprocessing.sh corrida"
   echo "Por ejemplo: "
   echo "./preprocessing.sh MT472"
   exit 2
fi

run=$1
src=$(pwd)

host=$( hostname )
source ${src}/config/${host}.config


# creamos un directorio de ejecucion para nextflow para cada corrida
workDir=${nf_workDir}/${run}/Nf_workdirs/
mkdir -p -m 775 ${workDir}

# creamos un directorio para lanzar la ejecucion del pipeline
launchDir=${baseDir}/${run}/Nf_launchdirs/
mkdir -p -m 775 ${launchDir}
cd ${launchDir}
mkdir -p -m 775 bin
cp -p ${src}/main.nf .
cp -p ${src}/pipeline.nf .
cp -p ${src}/modules/modules.nf .
cp -p ${src}/scripts/kmeans.R bin/
cp -p ${src}/scripts/prep_summary.R bin/
chmod +x bin/prep_summary.R

# Prep datos de entrada
mkdir -p ${baseDir}/SampleSheets/
sample_sheet=${baseDir}/SampleSheets/${run}_sample_sheet.tsv
if [ -e ${sample_sheet} ]
then
  echo "- ${sample_sheet} ya existe"
  echo "- Para reescribirla es necesario eliminarla primero"
  echo ""
else 
  echo -e "Sample\tLLA_B\tR1\tR2" > ${sample_sheet}
  dataDir=${baseDir}/${run}/Data
  mkdir -p -m 775 ${dataDir}
  mkdir -p -m 775 ${baseDir}/ExprData

  if [ -d ${dataDir}/*/fastq ] 
  then
    echo "- Saltando copiado de datos"
    echo "- Los fastq y archivos de expresion deben estar en ${dataDir}/fastq and ${dataDir}/quantification"
    echo "- Si no estan o estan incompletos, borrar el directorio ${dataDir} y correr este script de nuevo"
    echo ""
  else
    for i in $( ls -d ${runDir}/${run}*/['CA''SJ']*/['CA''SJ']* )
    do
      key=$( basename $i | cut -d "-" -f1 | grep -E 'CA|SJ' )
      sampleDir=${dataDir}/${key}
      mkdir -p -m 775 ${sampleDir}
      mkdir -p -m 775 ${sampleDir}/fastq
      mkdir -p -m 775 ${sampleDir}/quantification
      ln -s ${i}/filtered/${key}*R1.fastq.gz ${sampleDir}/fastq/${key}_R1.fastq.gz       
      ln -s ${i}/filtered/${key}*R2.fastq.gz ${sampleDir}/fastq/${key}_R2.fastq.gz      
      ln -s ${i}/quantification/['CA''SJ']*.targeted.quant.genes.sf ${sampleDir}/quantification/${key}.targeted.quant.genes.sf 
      cut -f1,4 ${sampleDir}/quantification/${key}.targeted.quant.genes.sf > ${baseDir}/ExprData/${key}_TPM.tsv
      #sed -i "1s/TPM/${key}/" ${baseDir}/ExprData/${key}_TPM.tsv
      cut -f1,5 ${sampleDir}/quantification/${key}.targeted.quant.genes.sf > ${baseDir}/ExprData/${key}_NumReads.tsv
      #sed -i "1s/NumReads/${key}/" ${baseDir}/ExprData/${key}_NumReads.tsv
      echo -e "${key}\tsi\t${sampleDir}/fastq/${key}_R1.fastq.gz\t${sampleDir}/fastq/${key}_R2.fastq.gz" >> ${sample_sheet}
    done
  fi
fi

# creamos el directorio donde vamos a tener los resultados
resultsDir=${baseDir}/${run}/Outputs/
mkdir -p -m 775 ${resultsDir}


# creamos el nextflow.config a partir de un template
cp ${src}/config/template_nextflow.config nextflow.config
sed -i "s|sequencingRun=|sequencingRun='${run}'|" nextflow.config
sed -i "s|resultsDir=|resultsDir='${resultsDir}'|" nextflow.config
sed -i "s|reportsDir=|reportsDir='${resultsDir}/reports'|" nextflow.config
sed -i "s|sampleSheetDir=|sampleSheetDir='${baseDir}/SampleSheets'|" nextflow.config
sed -i "s|runSampleSheet=|runSampleSheet='${sample_sheet}'|" nextflow.config
sed -i "s|referenceDir=|referenceDir='${refDir}'|" nextflow.config
sed -i "s|workDir=|workDir='${workDir}'|" nextflow.config
sed -i "s|annovarHome=|annovarHome='${annovarHome}'|" nextflow.config
sed -i "s|exprDir=|exprDir='${baseDir}/ExprData/'|" nextflow.config
echo La lista de muestras a procesar ${sample_sheet}
cat ${sample_sheet}
echo ""
echo - Si el diagnostico de alguna muestra no es LLA-B usa el siguiente comando:
echo bash cambiar_LLA-B_status.sh lista muestra si/no
echo - ejemplo: 
echo bash cambiar_LLA-B_status.sh ${sample_sheet} CA100 no
echo ""
echo - Para empezar a procesar cambiate al directorio de ejecucion con el siguiente comando:
echo cd ${launchDir}
echo ""
echo - Para correr todo el pipeline usa el siguiente comando:
echo nextflow run pipeline.nf
echo ""
echo -Para solo ejecutar el analisis de expresion de CRLF2 y DUX4 usa el siguiente comando:
echo nextflow run main.nf -entry expr
