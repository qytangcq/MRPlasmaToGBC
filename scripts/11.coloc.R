library(dplyr)
library(coloc)
library(R.utils)
library(TwoSampleMR)
library(data.table)
library(vcfR)
library(tidyr)
library(phenoscanner)
library(RadialMR)
library(MRPRESSO)
library(ieugwasr)
library(genetics.binaRies)
library(tibble)
library(ggplot2)

############################
#### CR2 ######
############################
id <- "15570_99_CR2_Complement_receptor_type_2"
exp_data <- fread(paste0("/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/exposure/", id, ".txt.gz", quote = ""), header = T) ## load local data
exp_data$phenotype <- id ## add another column to specify phenotype
paste0("exposure ", id, " was loaded.", " Num. of SNP: ", nrow(exp_data), "\n") %>% cat()
exp_data_sig <- subset(exp_data, Pval < 0.00000005)
paste0("Num. of Sig. SNP: ", nrow(exp_data_sig), "\n") %>% cat()
## LD
exp_data_sig_ld <- ld_clump(
    dplyr::tibble(
        rsid = exp_data_sig$rsids, pval = exp_data_sig$Pval, SNP = exp_data_sig$Name, beta.exposure = exp_data_sig$Beta,
        se.exposure = exp_data_sig$SE, effect_allele.exposure = exp_data_sig$effectAllele, other_allele.exposure = exp_data_sig$otherAllele, id.exposure = exp_data_sig$phenotype, exposure = exp_data_sig$phenotype
    ),
    plink_bin = genetics.binaRies::get_plink_binary(),
    bfile = "/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/LD_ref/EUR"
) ## bfile need downloaded before
paste0("Num. of Sig. SNP passing LD clumping: ", nrow(exp_data_sig_ld), "\n") %>% cat()
exp_data <- format_data(as.data.frame(exp_data_sig_ld), type = "exposure", snp_col = "rsid", beta_col = "beta.exposure", se_col = "se.exposure", effect_allele_col = "effect_allele.exposure", other_allele_col = "other_allele.exposure", phenotype_col = "exposure", pval_col = "pval")
## local outcome data and preprocessing
outcome <- fread("/data3/qiuyi_Tang/GBC_resource/GWAS/gwas-meta_MRMEGA/mrmegaout.result.noMHC.ssf.tsv", header = T) ## load local data
outcome$phenotype <- "GBC.meta" ## add another column to specify phenotype
outcome$chromosome <- paste0("chr", outcome$chromosome)
paste0("outcome ", "GBC.meta", " was loaded.", " Num. of SNP: ", nrow(outcome), "\n") %>% cat()
head(outcome)
outcome_data <- format_data(as.data.frame(outcome), type = "outcome", snps = exp_data$SNP, header = T, phenotype_col = "phenotype", snp_col = "rsid", beta_col = "beta", se_col = "standard_error", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value", chr_col = "chromosome", pos_col = "base_pair_location") ## format outcome data for TwoSampleMR
## harmonise
mydata <- harmonise_data(exposure_dat = exp_data, outcome_dat = outcome_data, action = 2) ## match records included in both exp_data_sig_ld and outcome_data
paste0("Num. of SNP after harmonise: ", nrow(mydata), "\n") %>% cat()
mydata <- mydata[order(mydata$pval.exposure, decreasing = F), ]
chrpos <- paste0(mydata$chr.outcome[1], ":", mydata$pos.outcome[1] - 150000, "-", mydata$pos.outcome[1] + 150000)
print(chrpos)
## extract data
exp_data <- fread(paste0("/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/exposure/", id, ".txt.gz", quote = ""), header = T) ## load local data
head(exp_data)
gwas1 <- exp_data %>% filter(Chrom == mydata$chr.outcome[1] & Pos > (mydata$pos.outcome[1] - 150000) & Pos < (mydata$pos.outcome[1] + 150000))
exp_data <- format_data(as.data.frame(gwas1), type = "exposure", snp_col = "rsids", beta_col = "Beta", se_col = "SE", effect_allele_col = "effectAllele", other_allele_col = "otherAllele", pval_col = "Pval", eaf_col = "ImpMAF", samplesize_col = "N")
outcome_data <- format_data(as.data.frame(outcome), type = "outcome", snps = exp_data$SNP, header = T, snp_col = "rsid", beta_col = "beta", se_col = "standard_error", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value", chr_col = "chromosome", pos_col = "base_pair_location", eaf_col = "effect_allele_frequency", samplesize_col = "n")
temp <- harmonise_data(exposure_dat = exp_data, outcome_dat = outcome_data, action = 2)
head(temp)
gwas1 <- list(
    snp = temp$SNP,
    position = temp$pos.outcome,
    beta = temp$beta.exposure,
    varbeta = temp$se.exposure^2,
    MAF = temp$eaf.exposure,
    type = "quant",
    N = temp$samplesize.exposure,
    pvalues=temp$pval.exposure
)
check_dataset(gwas1)
gwas2 <- list(
    snp = temp$SNP,
    position = temp$pos.outcome,
    beta = temp$beta.outcome,
    varbeta = temp$se.outcome^2,
    MAF = temp$eaf.outcome,
    type = "cc",
    N = temp$samplesize.outcome,
    pvalues=temp$pval.outcome,
    s=426/733455
)
check_dataset(gwas2)
coloc.res <- coloc.abf(dataset1=gwas1,dataset2=gwas2)
subset(coloc.res$results,SNP.PP.H4>0.8)
plot(coloc.res) + 
    ggtitle("Colocalisation Plot for CR2(deCODE) vs GBC") +
    xlab("Genomic Position")+
    theme_bw()
ggsave("output/coloc/CR2-deCODE.GBC.pdf",width = 5,height = 5)

############################
#### NCAM1########
############################
id <- "4498_62_NCAM1_NCAM_120"
exp_data <- fread(paste0("/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/exposure/", id, ".txt.gz", quote = ""), header = T) ## load local data
exp_data$phenotype <- id ## add another column to specify phenotype
paste0("exposure ", id, " was loaded.", " Num. of SNP: ", nrow(exp_data), "\n") %>% cat()
exp_data_sig <- subset(exp_data, Pval < 0.00000005)
paste0("Num. of Sig. SNP: ", nrow(exp_data_sig), "\n") %>% cat()
## LD
exp_data_sig_ld <- ld_clump(
    dplyr::tibble(
        rsid = exp_data_sig$rsids, pval = exp_data_sig$Pval, SNP = exp_data_sig$Name, beta.exposure = exp_data_sig$Beta,
        se.exposure = exp_data_sig$SE, effect_allele.exposure = exp_data_sig$effectAllele, other_allele.exposure = exp_data_sig$otherAllele, id.exposure = exp_data_sig$phenotype, exposure = exp_data_sig$phenotype
    ),
    plink_bin = genetics.binaRies::get_plink_binary(),
    bfile = "/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/LD_ref/EUR"
) ## bfile need downloaded before
paste0("Num. of Sig. SNP passing LD clumping: ", nrow(exp_data_sig_ld), "\n") %>% cat()
exp_data <- format_data(as.data.frame(exp_data_sig_ld), type = "exposure", snp_col = "rsid", beta_col = "beta.exposure", se_col = "se.exposure", effect_allele_col = "effect_allele.exposure", other_allele_col = "other_allele.exposure", phenotype_col = "exposure", pval_col = "pval")
## local outcome data and preprocessing
outcome <- fread("/data3/qiuyi_Tang/GBC_resource/GWAS/gwas-meta_MRMEGA/mrmegaout.result.noMHC.ssf.tsv", header = T) ## load local data
outcome$phenotype <- "GBC.meta" ## add another column to specify phenotype
outcome$chromosome <- paste0("chr", outcome$chromosome)
paste0("outcome ", "GBC.meta", " was loaded.", " Num. of SNP: ", nrow(outcome), "\n") %>% cat()
head(outcome)
outcome_data <- format_data(as.data.frame(outcome), type = "outcome", snps = exp_data$SNP, header = T, phenotype_col = "phenotype", snp_col = "rsid", beta_col = "beta", se_col = "standard_error", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value", chr_col = "chromosome", pos_col = "base_pair_location") ## format outcome data for TwoSampleMR
## harmonise
mydata <- harmonise_data(exposure_dat = exp_data, outcome_dat = outcome_data, action = 2) ## match records included in both exp_data_sig_ld and outcome_data
paste0("Num. of SNP after harmonise: ", nrow(mydata), "\n") %>% cat()
mydata <- mydata[order(mydata$pval.exposure, decreasing = F), ]
chrpos <- paste0(mydata$chr.outcome[1], ":", mydata$pos.outcome[1] - 150000, "-", mydata$pos.outcome[1] + 150000)
print(chrpos)
## extract data
exp_data <- fread(paste0("/data3/qiuyi_Tang/GBC_resource/GWAS/TwosampleMR/exposure/", id, ".txt.gz", quote = ""), header = T) ## load local data
head(exp_data)
gwas1 <- exp_data %>% filter(Chrom == mydata$chr.outcome[1] & Pos > (mydata$pos.outcome[1] - 150000) & Pos < (mydata$pos.outcome[1] + 150000))
exp_data <- format_data(as.data.frame(gwas1), type = "exposure", snp_col = "rsids", beta_col = "Beta", se_col = "SE", effect_allele_col = "effectAllele", other_allele_col = "otherAllele", pval_col = "Pval", eaf_col = "ImpMAF", samplesize_col = "N")
outcome_data <- format_data(as.data.frame(outcome), type = "outcome", snps = exp_data$SNP, header = T, snp_col = "rsid", beta_col = "beta", se_col = "standard_error", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value", chr_col = "chromosome", pos_col = "base_pair_location", eaf_col = "effect_allele_frequency", samplesize_col = "n")
temp <- harmonise_data(exposure_dat = exp_data, outcome_dat = outcome_data, action = 2)
head(temp)
gwas1 <- list(
    snp = temp$SNP,
    position = temp$pos.outcome,
    beta = temp$beta.exposure,
    varbeta = temp$se.exposure^2,
    MAF = temp$eaf.exposure,
    type = "quant",
    N = temp$samplesize.exposure,
    pvalues=temp$pval.exposure
)
check_dataset(gwas1)
gwas2 <- list(
    snp = temp$SNP,
    position = temp$pos.outcome,
    beta = temp$beta.outcome,
    varbeta = temp$se.outcome^2,
    MAF = temp$eaf.outcome,
    type = "cc",
    N = temp$samplesize.outcome,
    pvalues=temp$pval.outcome,
    s=426/733455
)
check_dataset(gwas2)
coloc.res <- coloc.abf(dataset1=gwas1,dataset2=gwas2)
subset(coloc.res$results,SNP.PP.H4>0.8)
plot(coloc.res) + 
    ggtitle("Colocalisation Plot for NCAM1(deCODE) vs GBC") +
    xlab("Genomic Position")+
    theme_bw()
ggsave("output/coloc/NCAM1-deCODE.GBC.pdf",width = 5,height = 5)
