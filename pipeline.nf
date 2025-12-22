
nextflow.enable.dsl=2

include { 
          STAR_aligner; 
           RNApeg;
           Cicero;
//           Freebayes;
           Salmon;
//           VariantFiltering;
//           Annovar;
//           ExprClusters;
           Arriba;
           FusionCatcher;
           FusionList;
	   Fungi;
	   Rascall;
//           FusionSummary;
//           STAR_index;
//           Salmon_index
          } from './modules/modules.nf'

workflow {

//generamos canal
  //ExprClusters(params.runSampleSheet,params.exprDir,params.sampleSheetDir)
  
  fqs_ch = Channel.fromPath(file(params.runSampleSheet))
  				.splitCsv(header: true, sep: '\t')
  				.map { sample -> [sample["Sample"], file(sample["R1"]), file(sample["R2"])]}
  
  //utilizaremos solamente salmon antes de usar los demas modulos
  // Quantification
  Salmon(params.referenceDir,fqs_ch)

  // Rascall
  Rascall(fqs_ch)

  // Alignment for fusion and variants
  STAR_aligner(params.referenceDir,params.threadsSTAR,fqs_ch) 

  // Fusion callling
  RNApeg(params.referenceDir,STAR_aligner.out.BAM)
  
  cicero_ch = STAR_aligner.out.BAM
    .join(RNApeg.out.junctions)
    //.view()
  
  Cicero(params.referenceDir,cicero_ch)
  
  Arriba(params.referenceDir,STAR_aligner.out.BAM)

  FusionCatcher(params.referenceDir,fqs_ch)

  fusions_ch = Cicero.out.fusions
                     .concat(Arriba.out.fusions, FusionCatcher.out.fusions)
                     .collect()

  FusionList(fusions_ch)
    

  Fungi(FusionList.out.list)
  // Fungi_Analyzer(FusionList.out.list)

  // Fungi_Consensus(params.consensus, Fungi_Analyzer.o 
/*
  // Variant callling and annotation 
  Freebayes(params.referenceDir,STAR_aligner.out.BAM)

  VariantFiltering(Freebayes.out.VCF)

  Annovar(VariantFiltering.out.VCF)


      
  
  

  FusionSummary(Fungi.out.bp,params.runSampleSheet) */
}
