#!/bin/bash

##########
#### pre-process outcome summarydata
cat output/mrmegaout.result.noMHC.ssf.tsv | \
    csvtk -t rename -f effect_allele,other_allele,effect_allele_frequency,beta,standard_error,p_value,rsid,n -n A1,A2,freq,b,se,p,SNP,N | \
    csvtk -t cut -f SNP,A1,A2,freq,b,se,p,N | \
    csvtk -t grep -F -f SNP -r -p "^$" -v | \
    csvtk -t uniq -f SNP  > temp/meta_4MR.txt


#### pre-process exposure summarydata
#### Each gwas summary data of a plasma protein (exporure) from deCODE
exposure={plasma protein ID}

zcat raw.data/Plasma.proteins/deCODE/${exposure}.txt.gz | \
    csvtk -t cut -f rsids,effectAllele,otherAllele,Beta,SE,minus_log10_pval,N,ImpMAF | \
    csvtk -t rename -f rsids,effectAllele,otherAllele,Beta,SE -n SNP,A1,A2,b,se | \
    tr ":" "_" | \
    csvtk -t uniq -f SNP > temp/${exposure}.temp
Rscript scripts/transformPvalue.R  --exposure=${exposure}
cat temp/${exposure}.txt | \
    csvtk -t uniq -f SNP > temp/${exposure}.txt.unique
rm temp/${exposure}.temp  temp/${exposure}.txt

echo "${exposure} temp/${exposure}.txt.unique" > temp/gsmr_${exposure}.txt
echo "GBCmeta temp/meta_4MR.txt" > temp/gsmr_outcome.txt

#### GSMR analysis with gcta
gcta-1.94.1 \
    --bfile raw.data/LD.ref/EUR_hg38/EUR_hg38_autosomes \
    --gsmr-file temp/gsmr_${exposure}.txt temp/gsmr_outcome.txt \
    --gsmr-direction 0 \
    --gsmr2-beta \
    --diff-freq 0.5 \
    --gwas-thresh 5e-8 \
    --clump-r2 0.05 \
    --gsmr-snp-min 2 \
    --thread-num 1 \
    --out output/gsmr/decode/gsmr_${exposure}

rm temp/gsmr_${exposure}.txt temp/${exposure}.txt.unique
##########