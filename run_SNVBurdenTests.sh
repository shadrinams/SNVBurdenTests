#!/bin/bash
# ------------------------------------------------------------------------------
# Script Name:    run_SNVBurdenTests.sh
# Description:    Burden testing for rare non-coding SNVs using a sliding window analysis
# Author:         Mariya Shadrina, Alejandro Martin-Trujillo
# Date:           Aug 1, 2025
# License:        MIT (see above)
# ------------------------------------------------------------------------------

ml plink2 bedtools regenie/3.1.3

NAME_Locus=$1
CHROM_Locus=$2
START_Locus=$3
END_Locus=$4
NAME_Pheno=$5
TYPE_Pheno=$6
DATA_Pheno=$7
PLINK_Files=$8
THREADS=$9

####################################################
## Extract the Locus non-coding region and filter ##
####################################################

plink2 --pfile ${PLINK_Files} --maf 0 --max-maf 0.001 --mac 1 --geno 0.1 --chr $CHROM_Locus --from-bp $START_Locus --to-bp $END_Locus --make-pgen --out ${PLINK_Files}.filt
plink2 --pfile ${PLINK_Files}.filt --exclude 'range' coding_regions.to_remove.bed --make-pgen --out ${PLINK_Files}.filt.noncoding

####################################################
## Annotate with the GERP and JARVIS scores       ##
####################################################
# We keep SNPs with GERP score > 1 OR JARVIS score > 0.49

cat ${PLINK_Files}.filt.noncoding.pvar | grep -v "#" | awk '{OFS="\t"; print $1,$2-1,$2}' | uniq > ${PLINK_Files}.filt.noncoding.bed
bedtools intersect -a ${PLINK_Files}.filt.noncoding.bed -b gerp_conservation_scores.more1.txt.gz -wa -wb > ${PLINK_Files}.filt.noncoding.gerp_more1.bed 
bedtools intersect -a ${PLINK_Files}.filt.noncoding.bed -b jarvis_ranked_deduplicated.more0_49.txt.gz -wa -wb > ${PLINK_Files}.filt.noncoding.jarvis_more0_49.bed

cat ${PLINK_Files}.filt.noncoding.gerp_more1.bed ${PLINK_Files}.filt.noncoding.jarvis_more0_49.bed | cut -f1-3 | sort -k1,1g -k2,2n | uniq > ${PLINK_Files}.filt.noncoding.gerp1_jarvis49.bed
plink2 --pfile  ${PLINK_Files}.filt.noncoding --extract bed0 ${PLINK_Files}.filt.noncoding.gerp1_jarvis49.bed --make-pgen --out ${NAME_Locus}
plink2 --pfile ${NAME_Locus} --freq --out ${NAME_Locus}.freq


####################################################
## Create 500-bp Windows for the Locus region     ##
####################################################
## ${NAME_Locus}.windows_file
# 2	3338530	C	T	2	3338530	3340530	W1	window1	2:3338530:C:T
# 2	3338539	G	C	2	3338530	3340530	W1	window1	2:3338539:G:C
# 2	3338545	G	A	2	3338530	3340530	W1	window1	2:3338545:G:A
# 2	3338549	G	A	2	3338530	3340530	W1	window1	2:3338549:G:A
# 2	3338550	C	T	2	3338530	3340530	W1	window1	2:3338550:C:T
# 2	3338551	G	A	2	3338530	3340530	W1	window1	2:3338551:G:A
# 2	3338552	C	T	2	3338530	3340530	W1	window1	2:3338552:C:T
# 2	3338553	A	C	2	3338530	3340530	W1	window1	2:3338553:A:C
# 2	3338554	G	A	2	3338530	3340530	W1	window1	2:3338554:G:A
# 2	3338554	G	C	2	3338530	3340530	W1	window1	2:3338554:G:C

## Windows/${NAME_Locus}.$W.list
# 2:3338530:C:T	W1	window1
# 2:3338539:G:C	W1	window1
# 2:3338545:G:A	W1	window1
# 2:3338549:G:A	W1	window1
# 2:3338550:C:T	W1	window1
# 2:3338551:G:A	W1	window1
# 2:3338552:C:T	W1	window1
# 2:3338553:A:C	W1	window1
# 2:3338554:G:A	W1	window1
# 2:3338554:G:C	W1	window1

## Windows/${NAME_Locus}.$W.maskFile
# W1	window1

## Windows/${NAME_Locus}.$W.setFile
# W1	2	3338530	2:3338530:C:T,2:3338539:G:C,2:3338545:G:A,2:3338549:G:A,2:3338550:C:T,2:3338551:G:A,2:3338552:C:T,2:3338553:A:C,2:3338554:G:A,2:3338554:G:C

STEP_SIZE=500
WINDOW_SIZE=500

echo "generating sliding windows ..."
SNPlist=${NAME_Locus}.pvar
current_start = `cat ${SNPlist} | grep -v "CHROM" | head -n 1 | cut -f2`
current_end = `cat ${SNPlist} | grep -v "CHROM" | tail -n 1 | cut -f2`

while (( current_start + $WINDOW_SIZE <= current_end )); do
    echo "$current_start $((current_start + $WINDOW_SIZE))"
    current_start=$((current_start + $STEP_SIZE))
done > ${NAME_Locus}.windows_file
echo "$((current_end-$WINDOW_SIZE)) $current_end" >> ${NAME_Locus}.windows_file

echo "annotating sliding windows with name ..." 
cat ${NAME_Locus}.windows_file | awk '{print "'$CHR'",$1,$2,"W"NR,"window"NR}' OFS="\t" > ${NAME_Locus}.windows_file.2
cat ${SNPlist} | grep -v "CHROM" | cut -f3 | tr ":" "\t" | awk '{print $1,$2,$2,$0}' OFS="\t" > ${NAME_Locus}.windows_file.to_intersect

echo "annotating variants per sliding windows ... "
bedtools intersect -a ${NAME_Locus}.windows_file.to_intersect -b ${NAME_Locus}.windows_file.2 -wa -wb | cut -f1-3 --complement | awk '{print $0,$1":"$2":"$3":"$4}' OFS="\t" > ${NAME_Locus}.windows_file
rm -f ${NAME_Locus}.windows_file.2
rm -f ${NAME_Locus}.windows_file.to_intersect

mkdir -p Windows/
cat ${NAME_Locus}.windows_file | cut -f8,9 |sort -V | uniq | while read W window; do
    echo "    extracting $window ..."
    cat ${NAME_Locus}.windows_file | awk -v w=$W -F "\t" '$8==w' | awk '{print $10,"'$W'","'$window'"}' OFS="\t" > Windows/${NAME_Locus}.$W.list
    start=`cat ${NAME_Locus}.windows_file | awk -v w=$W -F "\t" '$8==w' | cut -f2 | head -1`
    cat ${NAME_Locus}.windows_file | awk -v w=$W -F "\t" '$8==w' | cut -f10 | tr "\n" "," | awk '{print "'$W'","'$CHR'","'$start'",$0}' OFS="\t"| awk 'gsub(/,$/,x)' > Windows/${NAME_Locus}.$W.setFile
    echo -e "$W\t$window" > Windows/${NAME_Locus}.$W.maskFile
done

cat ${NAME_Locus}.windows_file | cut -f8,9 | sort -V | uniq > ${NAME_Locus}.windows_file.uniq


####################################################
## Run Regenie Step1 for genomewide common SNPs   ##
####################################################

echo "prepair plink files for Regenie Step1"
sampleList="sampleList.txt"
plink2 --pfile ${PLINK_Files} --maf 0.05 --mac 1 --geno 0.01 --keep $sampleList --make-bed --out ${PLINK_Files}.common.highQC

echo "running $TYPE_Pheno trait for $NAME_Pheno"
CovFile="CovFile.txt.gz"
COVAR='Age,predicted_gender,SNP_PC1,SNP_PC2,SNP_PC3,SNP_PC4,SNP_PC5'
COVAR_cat='predicted_gender'

if [[ ${TYPE_Pheno} == "Quantitative" ]]; then
regenie --step 1 \
      --bed ${PLINK_Files}.common.highQC \
      --keep ${sampleList} \
      --covarFile ${CovFile} \
      --covarColList ${COVAR} \
      --catCovarList ${COVAR_cat} \
      --phenoFile ${DATA_Pheno} \
      --phenoCol ${NAME_Pheno} \
      --strict \
      --bsize 100 \
      --qt \
      --out Regenie.Step1/${NAME_Pheno}.step1 \
      --threads $THREADS \
      --loocv \
      --lowmem \
      --lowmem-prefix Regenie.Step1/${NAME_Pheno}.step1.lowmem 
fi

if [[ ${TYPE_Pheno} == "Binary" ]]; then
regenie --step 1 \
      --bed ${PLINK_Files}.common.highQC \
      --keep ${sampleList} \
      --covarFile ${CovFile} \
      --covarColList ${COVAR} \
      --catCovarList ${COVAR_cat} \
      --phenoFile ${DATA_Pheno} \
      --phenoCol ${NAME_Pheno} \
      --strict \
      --bsize 100 \
      --bt \
      --spa \
      --out Regenie.Step1/${NAME_Pheno}.step1 \
      --threads $THREADS \
      --loocv \
      --lowmem \
      --lowmem-prefix Regenie.Step1/${NAME_Pheno}.step1.lowmem 
fi


####################################################
## Run Regenie Step2 for each window              ##
####################################################

echo "running $TYPE_Pheno trait for $NAME_Pheno"
sampleList="sampleList.txt"
CovFile="CovFile.txt.gz"
COVAR='Age,predicted_gender,SNP_PC1,SNP_PC2,SNP_PC3,SNP_PC4,SNP_PC5'
COVAR_cat='predicted_gender'
MAF=0.001


if [[ ${TYPE_Pheno} == "Quantitative" ]]; then

echo "running associations for each window"
cat ${NAME_Locus}.windows_file.uniq | while read W window; do
    echo "      running Regenie Step 2 ${NAME_Locus} $window ..."
    mkdir -p Regenie.Step2
    regenie --step 2 \
            --pgen ${NAME_Locus} \
            --keep ${sampleList} \
            --pred Regenie.Step1/${NAME_Pheno}.step1_pred.list \
            --covarFile ${CovFile} \
            --covarColList ${COVAR} \
            --catCovarList ${COVAR_cat} \
            --phenoFile ${DATA_Pheno} \
            --phenoColList ${NAME_Pheno} \
            --bsize 100 \
            --qt \
            --aaf-file ${NAME_Locus}.freq.afreq \
            --aaf-bins $MAF \
            --vc-maxAAF $MAF \
            --vc-tests skat,skato,skato-acat,acatv,acato,acato-full \
            --joint sbat,acat \
            --apply-rint \
            --anno-file Windows/${NAME_Locus}.$W.list \
            --set-list Windows/${NAME_Locus}.$W.setFile \
            --mask-def Windows/${NAME_Locus}.$W.maskFile \
            --out Regenie.Step2/${NAME_Locus}.${NAME_Pheno}.$W \
            --threads $THREADS \
            --lowmem \
            --pThresh 0.05
done
fi


if [[ ${TYPE_Pheno} == "Binary" ]]; then

echo "running associations for each window"
cat ${NAME_Locus}.windows_file.uniq | while read W window; do
    echo "      running Regenie Step 2 ${NAME_Locus} $window ..."
    mkdir -p Regenie.Step2
    regenie --step 2 \
            --pgen ${NAME_Locus} \
            --keep ${sampleList} \
            --pred Regenie.Step1/${NAME_Pheno}.step1_pred.list \
            --covarFile ${CovFile} \
            --covarColList ${COVAR} \
            --catCovarList ${COVAR_cat} \
            --phenoFile ${DATA_Pheno} \
            --phenoColList ${NAME_Pheno} \
            --bsize 100 \
            --bt \
            --spa \
            --aaf-file ${NAME_Locus}.freq.afreq \
            --aaf-bins $MAF \
            --vc-maxAAF $MAF \
            --vc-tests skat,skato,skato-acat,acatv,acato,acato-full \
            --joint sbat,acat \
            --anno-file Windows/${NAME_Locus}.$W.list \
            --set-list Windows/${NAME_Locus}.$W.setFile \
            --mask-def Windows/${NAME_Locus}.$W.maskFile \
            --firth \
            --approx \
            --out Regenie.Step2/${NAME_Locus}.${NAME_Pheno}.$W \
            --threads $THREADS \
            --lowmem \
            --pThresh 0.05
done
fi

echo "The end"   




