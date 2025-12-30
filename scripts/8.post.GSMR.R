library(tidyverse)
library(data.table)
library(openxlsx)


#### load and integrate data---decode####
Readdata <- function(path, outcome) {
    list <- list.files(path, pattern = "*.gsmr", full.names = T)
    all <- lapply(list, FUN = fread, header = T, sep = "\t")
    all_df <- bind_rows(all) %>% filter(Outcome %in% outcome)
    return(all_df)
}

meta_data <- Readdata(path = "output/gsmr/decode", outcome = c("GBCmeta"))
exposure_decode <- meta_data %>% pull(Exposure) %>% unique()
exposure_info_decode <- data.frame(Exposure = exposure_decode, 
                                   protein = sub("^(.*?)_(.*?)_(.*?)_(.*)$","\\4",exposure_decode),
                                   gene = sub("^(.*?)_(.*?)_(.*?)_(.*)$","\\3",exposure_decode))
meta_data <- meta_data %>%
    filter(Outcome == "GBCmeta") %>%
    mutate(p.adj = p.adjust(p, method = "BH")) %>% 
    left_join(.,exposure_info_decode,by = "Exposure")
decode2GBC <- list(
    meta = meta_data
)

meta_data <- Readdata(path = "output/gsmr/ubkppp", outcome = c("GBCmeta"))
exposures_ukbppp <- meta_data %>% pull(Exposure) %>% unique()
exposure_info_ukbppp <- data.frame(Exposure = exposures_ukbppp, 
                                   protein = sub("^(.*?)_(.*?)_(.*?)_(.*)$","\\2",exposures_ukbppp),
                                   gene = sub("^(.*?)_(.*?)_(.*?)_(.*)$","\\1",exposures_ukbppp))
meta_data <- res_data %>%
    filter(Outcome == "GBCmeta") %>%
    mutate(p.adj = p.adjust(p, method = "BH")) %>% 
    left_join(.,exposure_info_ukbppp,by = "Exposure") 
UKBPPP2GBC <- list(
    meta = meta_data
)

#### cross-validation
intersection <- bind_rows(list(UKBPPP2GBC[["meta"]] %>% mutate(source = "UKBPPP"),decode2GBC[["meta"]] %>% mutate(source = "decode"))) %>% 
    filter(gene %in% intersect(UKBPPP2GBC[["meta"]] %>% pull(gene),decode2GBC[["meta"]] %>% pull(gene))) %>% 
    arrange(gene,bxy)
write.xlsx(list(intersection,intersection %>% filter(nsnp>=2 & p.adj<0.05)),file = "output/GSMR_intersections.xlsx",rowNames = F,sheetName = c("all","sig"),keepNA = T,na.string = "NA")
