#!/bin/bash

MR-MEGA \
    --name_pos base_pair_location  \
    --name_chr  chromosome   \
    --name_n  n   \
    --name_or_95u  ci_upper  \
    --name_or_95l ci_lower \
    --name_or  odds_ratio  \
    --name_se   standard_error  \
    --name_beta beta   \
    --name_eaf  effect_allele_frequency  \
    --name_nea  other_allele  \
    --name_ea   effect_allele  \
    --name_marker rsid    \
    --no_std_names  \
    -i temp/mr-mega.in \
    -o output/mrmegaout 

