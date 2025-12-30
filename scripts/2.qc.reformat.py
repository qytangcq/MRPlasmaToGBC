import os 
os.getcwd()
import gwaslab as gl
import scipy.stats as ss
import numpy as np

### temp/Japan.ieu-a-1057_prepreprocessed
mysumstats = gl.Sumstats("temp/Japan.ieu-a-1057_prepreprocessed",
                            chrom="CHROM",
                            pos="POS",
                            ea="ALT",
                            nea="REF",
                            neaf="AF",
                            beta="ES",
                            se="SE",
                            p="Pvalue",
                            sep="\t",
                            n=907,
                            build="19",
                            snpid="SNPID",
                            rsid="ID")
mysumstats.data
mysumstats.fill_data(to_fill=["OR","OR_95L","OR_95U"],overwrite = True)
mysumstats.fix_chr()
mysumstats.fix_pos()
mysumstats.fix_id(fixid = True,forcefixid=True,overwrite=True)
mysumstats.fix_allele()
mysumstats.normalize_allele()
mysumstats.check_sanity(OR=(-10,10))
mysumstats.sort_coordinate()
mysumstats.sort_column()
mysumstats.remove_dup(mode="md",remove=True)
mysumstats.liftover(from_build="19", 
                    to_build="38",
                    remove=True,
                    n_cores=3)
mysumstats.plot_mqq(
                  mode="qqm",
                  cut=7,
                #   skip=3, 
                  sig_level = 	5e-5,
                  sig_level_lead  = 5e-5,
                  anno = True,
                  anno_style = "expand",
                #   highlight_windowkb =1000,
                  stratified=True,
                  figargs={"figsize":(15,5),"dpi":300},
                  save="output/Japan.GBC.mqqplots.png",saveargs={"dpi":400,"facecolor":"white"})
mysumstats.to_format("temp/Japan.ieu-a-1057_prepreprocessed", fmt="ssf", exclude_hla=True, build="38",id_use="rsID")

### temp/Finn.R8_C3_prepreprocessed
mysumstats = gl.Sumstats("temp/Finn.R8_C3_prepreprocessed",
                            snpid="SNPID",
                            chrom="chrom",
                            pos="pos",
                            ea="alt",
                            nea="ref",
                            eaf="af_alt",
                            beta="beta",
                            se="sebeta",
                            p="pval",
                            sep="\t",
                            n=259667,
                            build="38",
                            rsid="rsids")
mysumstats.data
mysumstats.fill_data(to_fill=["OR","OR_95L","OR_95U"],overwrite = True)
mysumstats.fix_chr()
mysumstats.fix_pos()
mysumstats.fix_id(fixid = True,forcefixid=True,overwrite=True)
mysumstats.fix_allele()
mysumstats.normalize_allele()
mysumstats.check_sanity(OR=(-10,10))
mysumstats.sort_coordinate()
mysumstats.sort_column()
mysumstats.remove_dup(mode="md",remove=True)
mysumstats.plot_mqq(
                  mode="qqm",
                  cut=10,
                  skip=3, 
                  sig_level = 	5e-5,
                  sig_level_lead  = 5e-6,
                  anno = True,
                  anno_style = "expand",
                  stratified=True,
                  figargs={"figsize":(15,5),"dpi":300},
                  save="output/Finn.GBC.mqqplots.png",saveargs={"dpi":400,"facecolor":"white"})
mysumstats.to_format("temp/Finn.R8_C3_preprocessed", fmt="ssf", exclude_hla=True, build="38",id_use="rsID")

### temp/Korea.KoGES_GALLCA_preprocessed
mysumstats = gl.Sumstats("temp/Korea.KoGES_GALLCA_preprocessed",
                            snpid="SNPID",
                            chrom="chrom",
                            pos="pos",
                            ea="alt",
                            nea="ref",
                            neaf="alt_af",
                            beta="beta",
                            se="sebeta",
                            p="pval",
                            sep="\t",
                            n=72298,
                            build="19",
                            rsid="rsids")
mysumstats.data
mysumstats.fill_data(to_fill=["OR","OR_95L","OR_95U"],overwrite = True)
mysumstats.fix_chr()
mysumstats.fix_pos()
mysumstats.fix_id(fixid = True,forcefixid=True,overwrite=True)
mysumstats.fix_allele()
mysumstats.normalize_allele()
mysumstats.check_sanity(OR=(-10,10))
mysumstats.sort_coordinate()
mysumstats.sort_column()
mysumstats.remove_dup(mode="md",remove=True)
mysumstats.liftover(from_build="19", 
                    to_build="38",
                    remove=True,
                    n_cores=3)
mysumstats.plot_mqq(
                  mode="qqm",
                  cut=7,
                  # skip=3, 
                  sig_level = 	5e-5,
                  sig_level_lead  = 5e-5,
                  anno = True,
                  anno_style = "expand",
                #   highlight_windowkb =1000,
                  stratified=True,
                  figargs={"figsize":(15,5),"dpi":300},
                  save="output/Korea.GBC.mqqplots.png",saveargs={"dpi":400,"facecolor":"white"})
mysumstats.to_format("temp/Korea.KoGES_GALLCA_preprocessed", fmt="ssf", exclude_hla=True, build="38",id_use="rsID")

# temp/UKB.40001_C23_preprocessed
mysumstats = gl.Sumstats("temp/UKB.40001_C23_preprocessed",
                            chrom="chr",
                            pos="pos",
                            ea="alt",
                            nea="ref",
                            beta="beta_EUR",
                            se="se_EUR",
                            eaf="af_cases_EUR",
                            mlog10p="neglog10_pval_EUR",
                            sep="\t",
                            ncase=289,
                            ncontrol=400294)
mysumstats.data
mysumstats.infer_build()
mysumstats.fill_data(to_fill=["OR","OR_95L","OR_95U","P"],overwrite = True)
mysumstats.fix_chr()
mysumstats.fix_pos()
mysumstats.fix_id(fixid = True,forcefixid=True,overwrite=True)
mysumstats.fix_allele()
mysumstats.normalize_allele()
mysumstats.check_sanity(OR=(-10,10))
mysumstats.sort_coordinate()
mysumstats.sort_column()
mysumstats.remove_dup(mode="md",remove=True)
mysumstats.liftover(from_build="19", 
                    to_build="38",
                    remove=True,
                    n_cores=3)
mysumstats.plot_mqq(
                  mode="qqm",
                  cut=8,
                  skip=1, 
                  sig_level = 	5e-5,
                  sig_level_lead  = 5e-6,
                  anno = True,
                  anno_style = "expand",
                #   highlight_windowkb =1000,
                  stratified=True,
                  figargs={"figsize":(15,5),"dpi":300},
                  save="output/UKB.GBC.mqqplots.png",saveargs={"dpi":400,"facecolor":"white"})
mysumstats.to_format("temp/UKB.40001_C23_preprocessed", fmt="ssf", exclude_hla=True, build="38",id_use="rsID")

