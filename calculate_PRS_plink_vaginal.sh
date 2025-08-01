
##
### Base data QC
##
cd /mnt/sannaLAB-Temp/dasha/PRS/data/

protein=$1
prot_id=`awk -F'\t' -v prot="$protein" '$3 == prot {print $1}' /mnt/sannaLAB-Temp/dasha/PRS/data/olink_protein_names.txt`

echo "Processing $protein, $prot_id"

base_data=pQTLs/invn_${prot_id}_UKBB_PPP_F_only_regenie.gz 

#target_data=microarray/microarray.QC.hg19.rmdup
#out_prefix=../results/Plink/${protein}
#ld_ref=ref_data/1kg_mrcieu/EUR

target_data=vaginal_MGS/MGS_VAGINAL.QC.hg19.rmdup
ld_ref=ref_data/1kg_mrcieu/EUR_chrpos
out_prefix=../results_wgs/Plink/${protein}


cut -f2 ${target_data}.bim > ${target_data}.snplist
zcat $base_data | awk 'BEGIN {FS=OFS="\t"}; {if (NR == 1) {$1 = "chrpos"} else {$1=$3 ":" $4}; print $0}' |
    awk -F'\t' '
    NR == FNR { snps[$1] = 1; next }  # Load SNP IDs from .bim into memory
    FNR == 1 { print; next }          # Print header
    $1 in snps' ${target_data}.snplist - > ${base_data%gz}in_microarray.txt
    
plink2 \
    --bfile ${ld_ref} \
    --clump-p1 1e-3 \
    --clump-r2 0.1 \
    --clump-kb 250 \
    --clump ${base_data%gz}in_microarray.txt \
    --clump-snp-field chrpos \
    --clump-field Pval \
    --out ${out_prefix}.tmp_clumped

awk 'NR!=1{print $3}' ${out_prefix}.tmp_clumped.clumps >  ${out_prefix}.tmp_clumped.valid.snp

# deduplicate the base summary stats!!


### Plink ###

echo "5e-08 0 5e-08" > ../results/Plink/range_list 
echo "0.00001 0 0.00001" >> ../results/Plink/range_list
echo "0.0001 0 0.0001" >> ../results/Plink/range_list
echo "0.001 0 0.001" >> ../results/Plink/range_list

awk '{print $1,$15}' ${base_data%gz}in_microarray.txt > ${base_data%gz}in_microarray.pvalues


plink2 \
    --bfile $target_data \
    --score ${base_data%gz}in_microarray.txt 1 6 11 header \
    --q-score-range ../results/Plink/range_list ${base_data%gz}in_microarray.pvalues min \
    --extract ${out_prefix}.tmp_clumped.valid.snp \
    --read-freq ${target_data}.afreq \
    --out ${out_prefix}

rm ${out_prefix}.tmp_clumped.*
rm ${base_data%gz}in_microarray.pvalues
rm ${base_data%gz}in_microarray.txt



