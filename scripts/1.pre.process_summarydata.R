library(tidyverse)
library(vcfR)

# pre-process of the GWAS summary data, type: ieu database/.vcf
Gdata <- vcfR::read.vcfR("raw.data/GBC/Japan.ieu-a-1057.vcf")
# extract info from vcfR object
gt  <- Gdata@gt %>% as.data.frame();glimpse(gt);table(gt$FORMAT)
dat <- strsplit(gt[,2],split = ":") %>% unlist()  %>% as.character()  %>% 
            matrix(.,ncol = 6, byrow = TRUE) %>% as.data.frame()
colnames(dat) <- c("ES","SE","LP","AF","SS","ID")
fix <- Gdata@fix %>% as.data.frame()
Gdata <- cbind(fix,dat)
Gdata <- Gdata[,-ncol(Gdata)] # the last ID column was duplicated
Gdata <- Gdata %>% mutate(across(ES:SS,as.numeric)) # transform data type
Gdata$Pvalue <- 10^(0-Gdata$LP)# tansform -log10 p-value to P-value
glimpse(Gdata)
Gdata$SNPID <- paste0(Gdata$CHROM,":",Gdata$POS,":",Gdata$REF,":",Gdata$ALT)
write.table(Gdata,file = "temp/Japan.ieu-a-1057_prepreprocessed",
                    quote = FALSE,sep = "\t",row.names = FALSE,col.names = TRUE)


# pre-process of the GWAS summary data, type: FinnGen R8
Gdata <- read.table("raw.data/GBC/Finn.summary_stats_finngen_R8_C3_GALLBLADDER_EXALLC",header = TRUE, sep = "\t",comment.char = "$")
colnames(Gdata)[1] <- "chrom" # correct the column name
Gdata$SNPID <- paste0(Gdata$chrom,":",Gdata$pos,":",Gdata$ref,":",Gdata$alt)
write.table(Gdata,file = "temp/Finn.R8_C3_preprocessed",
                    quote = FALSE,sep = "\t",row.names = FALSE,col.names = TRUE)


# pre-process of the GWAS summary data, type: KoGES
Gdata <- read.table("raw.data/GBC/Korea.KoGES_GALLCA",header = TRUE, sep = "\t")
Gdata$alt_af <- (Gdata$case_af*12*2+Gdata$control_af*72286*2)/(72298*2) # calculate the general alternative allele frequency 
Gdata$SNPID <- paste0(Gdata$chrom,":",Gdata$pos,":",Gdata$ref,":",Gdata$alt)
write.table(Gdata,file = "temp/Korea.KoGES_GALLCA_preprocessed",
                    quote = FALSE,sep = "\t",row.names = FALSE,col.names = TRUE)


# pre-process of the GWAS summary data, type: Nealab 
Gdata <- read.table("raw.data/GBC/UKB.40001_C23",header = TRUE, sep = "\t",comment.char = "$")
write.table(Gdata,file = "temp/UKB.40001_C23_preprocessed",
                    quote = FALSE,sep = "\t",row.names = FALSE,col.names = TRUE)
