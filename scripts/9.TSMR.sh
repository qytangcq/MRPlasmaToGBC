#!/bin/bash

#### pre-process exposure summarydata
#### Each gwas summary data of a plasma protein (exporure) 
exposure={plasma protein ID}

Rscript scripts/TSMR.R  --id=${exposure}
