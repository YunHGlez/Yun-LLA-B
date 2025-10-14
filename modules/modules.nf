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
    genome_idx=/STORAGE/gpib/alumnos/yun/STAR2.7.10b_index
    STAR --runMode alignReads \
       --genomeDir  \${genome_idx} \
       --runThreadN 16 \
       --readFilesIn ${R1} ${R2} \
       --outFileNamePrefix ${sample}"_" \
       --outReadsUnmapped None \
       --twopassMode Basic \
       --twopass1readsN -1 \
       --readFilesCommand "gunzip -c" \
       --outSAMunmapped Within \
       --outSAMtype BAM SortedByCoordinate \
       --outTmpDir ./tmp_star_${sample} \
       --outSAMattributes NH HI NM MD AS nM jM jI XS

     samtools index ${sample}_Aligned.sortedByCoord.out.bam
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


process Arriba {
  cache 'lenient'
  container 'ball_classifier'
  publishDir params.resultsDir+"/fusions/arriba", mode: 'copy'

  input:
    path referenceDir
    tuple val(sample), file(R1), file(R2)

  output:
    path("${sample}_Aligned.sortedByCoord.out.bam")
    tuple val(sample), val('arriba'), file("${sample}_fusions.tsv"), emit:fusions

  script:
  """
    gtf=\$PWD/${referenceDir}/gencode.v37.annotation.gtf
    fasta=\$PWD/${referenceDir}/cicero_references/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa
    arriba_home="/usr/local/lib/arriba_v2.4.0"

    "\${arriba_home}"/run_arriba.sh \
    \$PWD/${referenceDir}/STAR_2.7.10a_index \
    "\${gtf}" \
    "\${fasta}" \
    "\${arriba_home}"/database/blacklist_hg38_GRCh38_v2.4.0.tsv.gz \
    "\${arriba_home}"/database/known_fusions_hg38_GRCh38_v2.4.0.tsv.gz \
    "\${arriba_home}"/database/protein_domains_hg38_GRCh38_v2.4.0.gff3 \
    4 ${R1} ${R2}

    mv \$PWD/fusions.tsv \$PWD/${sample}_fusions.tsv
    mv \$PWD/Aligned.sortedByCoord.out.bam \$PWD/${sample}_Aligned.sortedByCoord.out.bam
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
