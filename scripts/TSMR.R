suppressPackageStartupMessages({
    library(optparse)
    library(R.utils)
    library(TwoSampleMR)
    library(data.table)
    library(dplyr)
    library(vcfR)
    library(tidyr)
    library(phenoscanner)
    library(RadialMR)
    library(MRPRESSO)
    library(ieugwasr)
    library(genetics.binaRies)
    library(tibble)
})
option_list <- list(
  make_option(c("--id"), action = "store", help = "exposure id")
)
opt <- parse_args(OptionParser(option_list = option_list))


## load exposure data and preprocessing
id <- opt$id
exp_data <- fread(paste0("raw.data/Plasma.proteins/deCODE/", id, ".txt.gz", quote = ""), header = T) ## load local data
exp_data$phenotype <- id ## add another column to specify phenotype
paste0("exposure ",id, " was loaded."," Num. of SNP: ",nrow(exp_data),"\n") %>% cat()
## if estimated effect supplied on OR scale
# exp_data$beta <- log(exp_data$OR)
# exp_data$se <-abs(exp_data$beta/qnorm(exp_data$P/2,lower.tail=F))
head(exp_data)
## P<5e-8
exp_data_sig <- subset(exp_data, Pval < 0.00000005)
paste0("Num. of Sig. SNP: ",nrow(exp_data_sig),"\n") %>% cat()
## LD
exp_data_sig_ld <- ld_clump(
    dplyr::tibble(
        rsid = exp_data_sig$rsids, pval = exp_data_sig$Pval, SNP = exp_data_sig$Name, beta.exposure = exp_data_sig$Beta,
        se.exposure = exp_data_sig$SE, effect_allele.exposure = exp_data_sig$effectAllele, other_allele.exposure = exp_data_sig$otherAllele, id.exposure = exp_data_sig$phenotype, exposure = exp_data_sig$phenotype
    ),
    plink_bin = genetics.binaRies::get_plink_binary(),
    bfile = "raw.data/LD.ref/EUR_hg38/EUR_hg38_autosomes"
) ## bfile need downloaded before
paste0("Num. of Sig. SNP passing LD clumping: ",nrow(exp_data_sig_ld),"\n") %>% cat()
head(exp_data_sig_ld)
exp_data <- format_data(as.data.frame(exp_data_sig_ld), type = "exposure", snp_col = "rsid", beta_col = "beta.exposure", se_col = "se.exposure", effect_allele_col = "effect_allele.exposure", other_allele_col = "other_allele.exposure", phenotype_col = "exposure", pval_col = "pval")
nrow(exp_data)


## local outcome data and preprocessing
outcome <- fread("output/mrmegaout.result.noMHC.ssf.tsv", header = T) ## load local data
outcome$phenotype <- "GBC.meta" ## add another column to specify phenotype
outcome$chromosome <- paste0("chr", outcome$chromosome)
paste0("outcome ","GBC.meta", " was loaded."," Num. of SNP: ",nrow(outcome),"\n") %>% cat()
outcome_data <- format_data(as.data.frame(outcome), type = "outcome", snps = exp_data$SNP, header = T, phenotype_col = "phenotype", snp_col = "rsid", beta_col = "beta", se_col = "standard_error", effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "p_value", chr_col = "chromosome", pos_col = "base_pair_location") ## format outcome data for TwoSampleMR

## harmonise
mydata <- harmonise_data(exposure_dat = exp_data, outcome_dat = outcome_data, action = 2) ## match records included in both exp_data_sig_ld and outcome_data
paste0("Num. of SNP after harmonise: ",nrow(mydata),"\n") %>% cat()

# ## RadialMR method for heterogeneity
# b <- ivw_radial(mydata, 0.05, 2, 0.0001, T)
# plotly_radial(b) ## visualize heterogeneity
# b$outliers$SNP
# for (i in 1:dim(b$outliers)[1]) {
#     mydata <- mydata[-which(mydata$SNP == b$outliers[i, 1]), ]
# } ## exclude outliers detected from RadialMR method

## MR presso for pleiotropy
d <- mr_presso(BetaExposure = "beta.exposure", BetaOutcome = "beta.outcome", SdOutcome = "se.outcome", SdExposure = "se.exposure", data = mydata, OUTLIERtest = T, DISTORTIONtest = TRUE, NbDistribution = 1000, SignifThreshold = 0.05)
for (i in d$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) {
    mydata <- mydata[-i, ]
} ## exclude outliers detected from MR-PRESSO method

# F stat
df <- mydata
df$F_stat <- (df$beta.exposure / df$se.exposure)^2

## MR
res <- mr(mydata)
write.csv(res, file = paste0("output/tsmr/","meta/",id)) ## data output
paste0("MR analysis finished. ","\n") %>% cat()


## leave-out Test
single <- mr_leaveoneout(mydata)
mr_leaveoneout_plot(single)
