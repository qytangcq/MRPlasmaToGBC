suppressPackageStartupMessages({
  library(tidyverse)
  library(optparse)
  library(data.table)
  library(R.utils)
})
option_list <- list(
  make_option(c("--exposure"), action = "store", help = "exposure name")
)
opt <- parse_args(OptionParser(option_list = option_list))

files <- list.files(paste0("raw.data/Plasma.proteins/UKBPPP/raw_data/",opt$exposure),full.names = T)
print(paste0("Exposure: ", opt$exposure, " reading and combining all chromosomes"))
data <- lapply(files, FUN = function(x){
  tmp <- fread(x,header = T,quote = "",nThread = 2)
  return(tmp)
})
data_all <- bind_rows(data)
rm(data)

print(paste0("loading rsids database"))
rsid_anno <- fread("raw.data/Plasma.proteins/UKBPPP/rsid_anno.txt",header = T,quote = "",sep = "\t",nThread = 2)
rsid_anno <- rsid_anno %>% select(ID,rsid)
print(paste0("mapping rsids"))
data_mod <- data_all %>%
  mutate(p = 10^(-LOG10P)) %>%
  rename("A2"="ALLELE0","A1"="ALLELE1","b"="BETA","se"="SE","freq"="A1FREQ") %>% 
  select(ID, A1, A2, b, se, p, N, freq) %>% 
  left_join(.,rsid_anno,by = "ID") %>% 
  select(rsid, A1, A2, freq, b, se, p, N) %>% 
  rename("SNP" = "rsid") %>% 
  distinct(SNP,.keep_all = TRUE)
  
print(paste0("saving"))
fwrite(data_mod %>% filter(grepl("^rs[0-9]+$",SNP)), 
  file = paste0("temp/", opt$exposure, ".txt"), sep = "\t",nThread = 2)
print(paste0("Exposure: ", opt$exposure, " pre-process done!"))
