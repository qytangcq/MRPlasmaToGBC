import os 
os.getcwd()
os.chdir()
import gwaslab as gl
import scipy.stats as ss
import numpy as np

## viz GWAS-meta result from MRMEGA
mysumstats = gl.Sumstats("output/mrmegaout.result",
                         chrom="Chromosome",
                         pos="Position",
                         ea="EA",
                         nea="NEA",
                         eaf="EAF",
                         n="Nsample",
                         beta="beta_0",
                         se="se_0",
                         p="P-value_association",
                         rsid="MarkerName"
                         )
mysumstats.fill_data(to_fill=["OR","OR_95L","OR_95U"],overwrite = True)
mysumstats.data
mysumstats.basic_check()
mysumstats.check_sanity()
mysumstats.data
mysumstats.plot_mqq(mode="qqm",
                    cut=7,
                    # skip=3, 
                    sig_level = 	5e-5,
                    sig_level_lead  = 5e-5,
                    anno = True,
                    anno_style = "expand",
                    # highlight_windowkb =1000,
                    stratified=True,
                    figargs={"figsize":(15,5),"dpi":300},
                    save="output/mrmega.GBC.qqm-plot.png",saveargs={"dpi":400,"facecolor":"white"})
mysumstats.to_format("output/mrmegaout.result", fmt="ssf", id_use="rsID", build="38",exclude_hla=True)
