process Salmon {
  cache 'lenient'
  container 'ball_classifier'
  publishDir params.resultsDir+"/quantification", mode: 'copy'

  input:
    path referenceDir
    tuple val(sample), file(R1), file(R2)

  output:
    file('*.sf')

  script:
  """
    transcriptome_idx=\$PWD/${referenceDir}/salmon_index
    salmon quant -i \${transcriptome_idx} -l A \
                 -1 ${R1} \
                 -2 ${R2} \
                 -p 4 --validateMappings -o \$PWD/${sample}_quant
    cp \$PWD/${sample}_quant/quant.sf \$PWD/${sample}.quant.sf
  """
}

process STAR_aligner {
  cache 'lenient'
  container 'ball_classifier'
  publishDir params.resultsDir+"/alignments", mode: 'copy'
  beforeScript 'chmod o+rw .'

  input:
    path referenceDir
    tuple val(sample), file(R1), file(R2)

  output:
    tuple val(sample), file("*.bam"), file("*.bai"), emit: BAM
    file('.command*')

  script:
  """
    set -eou pipefail
    genome_idx=\$PWD/${referenceDir}/STAR_2.7.10a_index
    echo \$genome_idx
    STAR --runMode alignReads \
       --genomeDir  \${genome_idx} \
       --runThreadN 4 \
       --readFilesIn ${R1} ${R2} \
       --outFileNamePrefix ${sample}"_" \
       --outReadsUnmapped None \
       --twopassMode Basic \
       --twopass1readsN -1 \
       --readFilesCommand "gunzip -c" \
       --outSAMunmapped Within \
       --outSAMtype BAM SortedByCoordinate \
       --outSAMattributes NH HI NM MD AS nM jM jI XS

    samtools index ${sample}_Aligned.sortedByCoord.out.bam
  """

}

/* 
process ExprClusters {
  cache 'lenient'
  publishDir params.resultsDir+"/ExprClusters", mode: 'copy'
  publishDir params.resultsDir+"/reports", mode: 'copy', pattern: "*png"
  publishDir params.resultsDir+"/reports", mode: 'copy', pattern: "*cluster*"
  container 'ball_classifier'

  input:
    path runSampleSheet
    path exprDir
    path sampleSheetDir

  output:
    path("*tsv")
    path("*png")

  script:
  """
    kmeans.R ${runSampleSheet} ${exprDir} ${sampleSheetDir} CRLF2 3
    kmeans.R ${runSampleSheet} ${exprDir} ${sampleSheetDir} DUX4 3
  """
} */