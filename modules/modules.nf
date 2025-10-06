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