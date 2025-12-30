wget -O raw.data/all_hg38.pgen.zst "https://www.dropbox.com/s/j72j6uciq5zuzii/all_hg38.pgen.zst?dl=1"
wget -O raw.data/all_hg38.pvar.zst "https://www.dropbox.com/scl/fi/fn0bcm5oseyuawxfvkcpb/all_hg38_rs.pvar.zst?rlkey=przncwb78rhz4g4ukovocdxaz&dl=1"
wget -O raw.data/all_hg38.psam "https://www.dropbox.com/s/2e87z6nc4qexjjm/hg38_corrected.psam?dl=1"

cd raw.data
mv all_hg38_rs.pvar.zst all_hg38.pvar.zst
mv hg38_corrected.psam all_hg38.psam

plink2 --zst-decompress all_hg38.pgen.zst all_hg38.pgen
plink2 --zst-decompress all_hg38.pvar.zst all_hg38.pvar

plink2 --pfile all_hg38 \
       --chr 1-22 \
       --output-chr chr26 \
       --max-alleles 2 \
       --rm-dup exclude-mismatch \
       --set-missing-var-ids '@_#_$1_$2' \
       --allow-extra-chr \
       --make-pgen \
       --out all_hg38_autosomes

awk 'NR == 1 || $5 == "EUR" {print $1}' all_hg38.psam > EUR_1kg_samples.txt

plink2 --pfile all_hg38_autosomes \
       --keep EUR_1kg_samples.txt \
       --make-pgen \
       --out EUR_hg38_autosomes

plink2 --pfile EUR_hg38_autosomes \
       --make-bed \
       --out EUR_hg38/EUR_hg38_autosomes

awk 'NR == 1 || $5 == "EAS" {print $1}' all_hg38.psam > EAS_1kg_samples.txt

plink2 --pfile all_hg38_autosomes \
       --keep EAS_1kg_samples.txt \
       --make-pgen \
       --out EAS_hg38_autosomes

plink2 --pfile EAS_hg38_autosomes \
       --make-bed \
       --out EAS_hg38/EAS_hg38_autosomes