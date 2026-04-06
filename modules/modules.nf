

process PreExprCluster {
  cache 'lenient'
  publishDir params.resultsDir+"/preExprCluster", mode: 'copy'
  container 'ball_classifier_pruebas'  

  input: 
    val SalmonCollect
    path tablaGenesReferencia
    path tablaTPM
  output:
    path("exprTable.tsv")
    path("tpm.tsv"), emit: TPM  
  script:
  """
	# filtrando caracteres para que preExprCluster.R pueda leer las rutas
	salmoncsv=\$(echo ${SalmonCollect} | tr -d ' ' | tr -d '[' | tr -d ']')

	preExprCluster.R \${salmoncsv} ${tablaGenesReferencia} ${tablaTPM}
 
  """
}


process FusionSummary {
  cache 'lenient'
  publishDir params.resultsDir+"/reports", mode: 'copy'

  input:
    path SampleSheet
    path bp_consensus
    val rascall
    path cluster
    val method_counts
    val supporting_reads

  output:
    file ('*.tsv')

  script:
  """
     prep_summary.R ${SampleSheet} ${bp_consensus} ${params.resultsDir}"/rascall" ${cluster} ${params.resultsDir}"/fusions/cicero" ${method_counts} ${supporting_reads}
     cut -f1-6,13-15 ${bp_consensus} > extended_summary.tsv
  """
}

process ExprClusters {
  cache 'lenient'
  publishDir params.resultsDir+"/ExprClusters", mode: 'copy'
  publishDir params.resultsDir+"/reports", mode: 'copy', pattern: "*png"
  publishDir params.resultsDir+"/reports", mode: 'copy', pattern: "*cluster*"
  container 'ball_classifier_pruebas'

  input:
    path runSampleSheet
    path exprDir
    path sampleSheetDir

  output:
    path("log2tpm_CRLF2_3_clusters.tsv"), emit: clusters
    path("*tpm.tsv")
    path("*png")

  script:
  """
    kmeans.R ${runSampleSheet} ${exprDir} ${sampleSheetDir} CRLF2 3
    kmeans.R ${runSampleSheet} ${exprDir} ${sampleSheetDir} DUX4 3
  """
}

process Rascall {
  cache 'lenient'
  publishDir params.resultsDir+"/rascall", mode: 'copy'

  input:
  tuple val(sample), file(R1), file(R2)

  output:
  tuple val(sample), file("rascall_dir/*/*/*final_variants.csv"), emit: results

  script:
  """
    mkdir -p rascall_dir/${sample}

    tmp1=\$( readlink -f ${R1} )
    tmp2=\$( readlink -f ${R2} )
    
    data=\$( dirname \${tmp1} )
    
    r1=\$( basename ${R1} )
    r2=\$( basename ${R2} )
    
    ln -s /data/\$(basename \$tmp1) rascall_dir/${sample}/${sample}_R1.fastq.gz
    ln -s /data/\$(basename \$tmp2) rascall_dir/${sample}/${sample}_R2.fastq.gz

    #du -h rascall_dir/${sample}/${sample}_R1.fastq.gz
    #file rascall_dir/${sample}/${sample}_R1.fastq.gz
    
    docker run -v \${data}:/data \
               -v \$PWD/rascall_dir/${sample}:/output \
               rascall:1.0 \
    -c "bash /RaScALL/run_km.sh /output/${sample}_R1.fastq.gz /output/${sample}_R2.fastq.gz ${params.threadsRascall} /RaScALL/ALL_targets/DUX4;
        bash /RaScALL/run_km.sh /output/${sample}_R1.fastq.gz /output/${sample}_R2.fastq.gz ${params.threadsRascall} /RaScALL/ALL_targets/Fusion;
        bash /RaScALL/run_km.sh /output/${sample}_R1.fastq.gz /output/${sample}_R2.fastq.gz ${params.threadsRascall} /RaScALL/ALL_targets/IGH_fusion;
        bash /RaScALL/run_km.sh /output/${sample}_R1.fastq.gz /output/${sample}_R2.fastq.gz ${params.threadsRascall} /RaScALL/ALL_targets/SNV;
        bash /RaScALL/run_km.sh /output/${sample}_R1.fastq.gz /output/${sample}_R2.fastq.gz ${params.threadsRascall} /RaScALL/ALL_targets/focal_deletions;
        Rscript /RaScALL/bin/filter_km_output.R /output"
  """
}

process Fungi { cache 'lenient' publishDir params.resultsDir+"/fungi", mode: 'copy'

  input:
    val list

  output:
    path("fungi_output/consensus/bp_consensus_report.tsv"), emit: bp
    path("fungi_output/consensus/combined_fusions_report.tsv")
  script:
    """
    outdir=\$PWD
    # análisis de fusiones
    docker run -t --rm -v ${workDir}:${workDir} \
    ball_classifier_pruebas \
    fungi-fusion-analyzer -c myConfig.txt -o \${outdir}/fungi_output --input-list ${list} annotate --filter-ensembl 'invalid_gene,same_gene,homologs' --filter-db 'banned,paralog' --filter-min-count 0 
    # consenso
    docker run -t --rm -v ${workDir}:${workDir} \
    ball_classifier_pruebas \
    fungi-fusion-consensus -o \${outdir}/fungi_output/consensus --fungi_annotated \${outdir}/fungi_output/annotated
    """
}


process FusionList {
  cache 'lenient'
  container 'ball_classifier_pruebas'
  publishDir params.resultsDir+"/fusions", mode: 'copy'

  input:
    val fusionList

  output:
    path 'input-list.txt', emit: list

  script:                    
  """
    echo -e "Sample\tTool\tFile" > input-list.txt
    echo "${fusionList.join(',')}" | sed -E 's/(,[^,]*,[^,]*),/\\1\\n/g' | tr ',' '\\t' >> input-list.txt
  """
}

process Salmon {
  """
  
  """
  cache 'lenient'
  container 'ball_classifier_pruebas'
  publishDir params.resultsDir+"/quantification", mode: 'copy'

  input:
    path referenceDir
    tuple val(sample), file(R1), file(R2)
    path salmonResults

  output:
    path '*.sf', emit: sf

  script:
  """
    transcriptome_idx=\$PWD/${referenceDir}/salmon_index
    salmon quant -i \${transcriptome_idx} -l A \
                 -1 ${R1} \
                 -2 ${R2} \
                 -p 4 --validateMappings -o \$PWD/${sample}_quant
        cp \$PWD/${sample}_quant/quant.sf \$PWD/${sample}.quant.sf
	cp \$PWD/${sample}_quant/quant.sf ${salmonResults}/ExprDir/${sample}.quant.sf
  """
}

process STAR_aligner {
  cache 'lenient'
  
  publishDir params.resultsDir+"/alignments", mode: 'copy'
  beforeScript 'chmod o+rw .'

  input:
    path referenceDir
    val threadsSTAR
    tuple val(sample), file(R1), file(R2)
  
  output:
    tuple val(sample),
          file("${sample}_Aligned.sortedByCoord.out.bam"),
          file("${sample}_Aligned.sortedByCoord.out.bam.bai"),
          emit: BAM


  script:
  """
    set -eou pipefail
    genome_idx=/STORAGE/gpib/alumnos/yun/STAR2.7.10b_index
    STAR --runMode alignReads \
       --genomeDir  \${genome_idx} \
       --runThreadN ${threadsSTAR} \
       --readFilesIn ${R1} ${R2} \
       --outFileNamePrefix ${sample}"_" \
       --outReadsUnmapped None \
       --twopassMode Basic \
       --twopass1readsN -1 \
       --readFilesCommand "gunzip -c" \
       --outSAMunmapped Within \
       --outSAMtype BAM SortedByCoordinate \
       --outBAMcompression 0 \
       --outTmpDir ./tmp_star_${sample} \
       --outSAMattributes NH HI NM MD AS nM jM jI XS \
       --chimSegmentMin 20 \
       --chimJunctionOverhangMin 20 \
       --chimOutType WithinBAM

     samtools index ${sample}_Aligned.sortedByCoord.out.bam
  """
}



process Arriba {
  cache 'lenient'
  container 'ball_classifier_pruebas'
  publishDir params.resultsDir + "/fusions/arriba", mode: 'copy'

  input:
    path referenceDir
    tuple val(sample), file(bamfile), file(baifile)

  output:
    tuple val(sample), val('arriba'), file("${sample}_fusions.tsv"), emit: fusions
    path("${sample}_fusions.pdf")

  script:
  """
    # Agregamos variables con los nombres de las rutas que requerimos
    gtf=\$PWD/${referenceDir}/gencode.v37.annotation.gtf
    fasta=\$PWD/${referenceDir}/cicero_references/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa
    arriba_home="/usr/local/lib/arriba_v2.4.0"

    # Correr Arriba
      "\${arriba_home}"/arriba \
      -x ${bamfile} \
      -g "\${gtf}" \
      -a "\${fasta}" \
      -b "\${arriba_home}"/database/blacklist_hg38_GRCh38_v2.4.0.tsv.gz \
      -k "\${arriba_home}"/database/known_fusions_hg38_GRCh38_v2.4.0.tsv.gz \
      -p "\${arriba_home}"/database/protein_domains_hg38_GRCh38_v2.4.0.gff3 \
      -o fusions.tsv

    # Dibujar Fusiones con Arriba

     "\${arriba_home}"/draw_fusions.R \
    --fusions=\$PWD/fusions.tsv \
    --alignments=${bamfile} \
    --output=fusions.pdf \
    --annotation="\${gtf}"


    # Renombrar las fusiones con en nombre de la muestra
    mv \$PWD/fusions.pdf \$PWD/${sample}_fusions.pdf
    mv \$PWD/fusions.tsv \$PWD/${sample}_fusions.tsv

  """
}


process RNApeg {
  cache 'lenient'
  publishDir params.resultsDir+"/junction", mode: 'copy'
  input:
    path(referenceDir)
    tuple val(sample), file(bamfile), file(bai)

  output:
    tuple val(sample), file("${bamfile}.junctions.tab.shifted.tab"), emit: junctions

  script:
  """
    bam=\$( basename ${bamfile} )
    bamfile=\$( readlink ${bamfile} )
    bamdir=\$( dirname \${bamfile} )
    refdir=\$( readlink ${referenceDir} )
    outdir=\$PWD
    echo \$bam \$bamfile \$bamdir \$refdir
    docker run -u \$(id -u):\$(id -g) --rm \
               --mount type=bind,source=\${outdir},target=/results \
               -v "\${refdir}":/references \
               -v "\${bamdir}":/data \
               ghcr.io/stjude/rnapeg \
                    -b /data/\${bam} \
                    -f /references/cicero_references/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa \
                    -r /references/cicero_references/Homo_sapiens/GRCh38_no_alt/mRNA/RefSeq/refFlat.txt
  """
}

process Cicero {
  cache 'lenient'
  publishDir params.resultsDir+"/fusions/cicero", mode: 'copy'

  input:
    path(referenceDir)
    tuple val(sample), file(bamfile), file(bai), file(junctions)

  output:
    tuple val(sample), val('cicero'), file("${sample}_final_fusions.txt"), emit:fusions
    path("${sample}_HQ_only_fusions.txt")
    path("${sample}_all_ITD.txt")

  script:
  """
    mkdir inputs
    mkdir results
    bam=\$( basename ${bamfile} )
    cp -L \${bam} inputs/
    cp -L ${bai} inputs/
    cp -L \${bam} inputs/
    junctions=\$( basename ${junctions} )
    cp -L \${junctions} inputs/
    refdir=\$( readlink ${referenceDir} )
    outdir=\$PWD

    docker run -u \$(id -u):\$(id -g) --rm \
               --mount type=bind,source=\${outdir},target=/cicero \
               -v "\${refdir}":/references \
               ghcr.io/stjude/cicero:latest Cicero.sh \
                       -b /cicero/inputs/\${bam} \
                       -r /references/cicero_references \
                       -g GRCh38_no_alt \
                       -o /cicero/results/${sample} \
                       -j /cicero/inputs/\${junctions} \
                       -no-optimize -n 2

    cp results/${sample}/CICERO_DATADIR/*/final_fusions.txt \$PWD/${sample}_final_fusions.txt
    grep -E 'HQ|medal' \$PWD/${sample}_final_fusions.txt | grep -v ITD > \$PWD/${sample}_HQ_only_fusions.txt
    grep -E 'medal|ITD' \$PWD/${sample}_final_fusions.txt > \$PWD/${sample}_all_ITD.txt
  """
}


process FusionCatcher {
  cache 'lenient'
  container 'ball_classifier_pruebas'
  publishDir params.resultsDir+"/fusions/fusioncatcher", mode: 'copy'

  input:
    path referenceDir
    tuple val(sample), file(R1), file(R2)

  output:
    tuple val(sample), val('fusioncatcher'), file("${sample}_final-list_candidate-fusion-genes.txt"), emit:fusions

  script:
  """
    mkdir \$PWD/input
    mkdir \$PWD/${sample}_output
    ln -s ../${R1} \$PWD/input/r1.fq.gz
    ln -s ../${R2} \$PWD/input/r2.fq.gz
    /opt/fusioncatcher/bin/fusioncatcher.py -d /opt/fusioncatcher/data/current -i \$PWD/input -o \$PWD/${sample}_output
    cp \$PWD/${sample}_output/final-list_candidate-fusion-genes.txt \$PWD/${sample}_final-list_candidate-fusion-genes.txt
  """
}
