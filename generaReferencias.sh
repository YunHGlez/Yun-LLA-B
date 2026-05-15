#!/bin/bash

set -e

if [[ -z "$1" ]]; then
	echo "No se introdujo una ruta"
	echo "Para generar el directorio de referencias es necesario correr el script de la siguiente manera:"
	echo " bash generaReferencias.sh /la_ruta_completa"
	echo "Ejemplo: bash generaReferencias.sh /home/yun/Documentos/referencias"
	exit 1
fi

# guarda la ruta actual
rutaReferencias="$1"
echo "la ruta para almacenar las referencias es: $1"

cd $rutaReferencias

mkdir -p GRCh38_no_alt
cd GRCh38_no_alt


# descarga referencias del repositorio de Github https://github.com/stjude/CICERO#reference
wget -c https://zenodo.org/records/5088371/files/reference.tar.gz

tar -xvzf reference.tar.gz

#modificamos la estructura de las referencias, eliminando el nivel reference
mv reference cicero_references/
rm reference.tar.gz

# descarga anotaciones
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.annotation.gtf.gz
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_42/gencode.v42.annotation.gff3.gz

# descomprime
gunzip -f gencode.v42.annotation.gtf.gz
gunzip -f gencode.v42.annotation.gff3.gz




# rutas
fasta=$PWD/cicero_references/Homo_sapiens/GRCh38_no_alt/FASTA/GRCh38_no_alt.fa
gtf=$PWD/gencode.v42.annotation.gtf
gff3=$PWD/gencode.v42.annotation.gff3

# Indice STAR

mkdir -p STAR2.7.10b_index

docker run  -u $(id -u):$(id -g) --rm \
		-v $PWD:$PWD \
	        -w $PWD \
		ball_classifier_pruebas \
		STAR \
		--runMode genomeGenerate \
		--genomeDir STAR2.7.10b_index \
		--genomeFastaFiles $fasta \
		--sjdbGTFfile $gtf \
		--runThreadN 4


# Indice Salmon

mkdir -p salmon_index

docker run -u \$(id -u):\$(id -g) --rm \
	    	-v $PWD:$PWD \
	    	-w $PWD \
		ball_classifier_pruebas \
		bash -c "
        		gffread -F -w transcriptome.fa -g $fasta $gff3
		        salmon -t transcriptome.fa -i salmon_index
	    	"

	    	mv transcriptome.fa salmon_index/


# Tabla genes

cat $gtf | grep -w transcript | cut -f9 | cut -d';' -f1,2,5 | cut -d' ' -f2,4,6 | sed -E 's/(havana.*)//' | tr -d '"' | tr -d 'gene_name' | tr -d 'transcript_id' | tr -d ';' | sed 's/\s/\t/g' > tabla_genes.tsv
