#!/bin/bash


#### pre-process exposure summarydata
#### Each gwas summary data of a plasma protein (exporure) frpm UKBPPP
exposure={plasma protein ID}

Rscript scripts/preprocess_UKBPPP.R  --exposure=${exposure}

echo "${exposure} temp/${exposure}.txt" > temp/gsmr_${exposure}.txt
echo "GBCmeta temp/meta_4MR.txt" > temp/gsmr_outcome.txt

gcta-1.94.1 \
    --bfile raw.data/LD.ref/EUR_hg38/EUR_hg38_autosomes \
    --gsmr-file temp/gsmr_${exposure}.txt temp/gsmr_outcome.txt \
    --gsmr-direction 0 \
    --gsmr2-beta \
    --diff-freq 0.5 \
    --gwas-thresh 5e-8 \
    --clump-r2 0.05 \
    --gsmr-snp-min 2 \
    --out output/gsmr/ukbppp/gsmr_${exposure}
    
rm temp/${exposure}.txt temp/gsmr_${exposure}.txt
##########