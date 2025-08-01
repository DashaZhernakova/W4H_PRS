cd /mnt/sannaLAB-Temp/dasha/PRS/data/microarray

plink2 \
    --vcf inclX.MGS_VAGINAL.dp10_noMultiAllelics.vcf.gz \
    --id-delim _ \
    --chr 1-22,X,Y \
    --maf 0.01 \
    --hwe 1e-6 \
    --geno 0.05 \
    --make-bed \
    --out tmp \
    --update-sex sex_info.txt \
    --split-par b38
    #--set-all-var-ids @:# 

plink2 \
    --bfile tmp \
    --mind 0.05 \
    --make-bed \
    --out MGS_VAGINAL.QC
    

sh ../../scripts/liftover.sh MGS_VAGINAL.QC hg19 ../ref_data/hg38ToHg19.over.chain

mv MGS_VAGINAL.QC.hg19.bim MGS_VAGINAL.QC.hg19.bim.tmp
awk 'BEGIN {FS=OFS="\t"}; {$2=$1 ":" $4; print $0 }' MGS_VAGINAL.QC.hg19.bim.tmp > MGS_VAGINAL.QC.hg19.bim


plink2 \
--bfile MGS_VAGINAL.QC.hg19 \
--rm-dup force-first list \
--make-bed \
--out MGS_VAGINAL.QC.hg19.rmdup

sed -i "s:CNRITA-003-::g" MGS_VAGINAL.QC.hg19.rmdup.fam

plink2 \
--bfile MGS_VAGINAL.QC.hg19.rmdup \
--freq \
--out MGS_VAGINAL.QC.hg19.rmdup
