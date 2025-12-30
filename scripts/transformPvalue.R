suppressPackageStartupMessages({
  library(tidyverse)
  library(optparse)
  library(data.table)
})
option_list <- list(
  make_option(c("--exposure"), action = "store", help = "exposure name")
)
opt <- parse_args(OptionParser(option_list = option_list))
data <- fread(paste0("temp/", opt$exposure, ".temp"),
  header = T, sep = "\t", quote = "",nThread = 2
)
data_mod <- data %>%
  mutate(p = 10^(-minus_log10_pval)) %>%
  select(SNP, A1, A2, b, se, p, N)
extra_anno <- fread("raw.data/Plasma.proteins/deCODE/assocvariants.annotated.simple.txt", header = T, sep = "\t", quote = "",nThread = 2)
colnames(extra_anno) <- c("SNP", "freq")
data_o <- left_join(data_mod, extra_anno, by = "SNP")

data_o <- data_o %>%
  filter(!freq %in% NA) %>%
  select(SNP, A1, A2, freq, b, se, p, N)
fwrite(data_o, file = paste0("temp/", opt$exposure, ".txt"),  sep = "\t",nThread = 2)

print(paste0("Exposure: ", opt$exposure, " pre-process done!"))
