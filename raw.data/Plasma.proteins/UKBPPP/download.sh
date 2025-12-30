#!/bin/bash

# prerequisites of downloading GWAS summary data from SYNAPSE
### install synapse python client: 
#### mamba create -n synapseclient python=3.9; mamba activate synapseclient; pip install synapseclient
#### authenticate synapse: manully set ~/.synapseConfig file with token


# download UKBPPP gwas summary dataset
location={PATH to store the summary data}
mamba activate synapseclient

synapse get syn51470334 --downloadLocation ${location}

# annotation data
synapse get -r syn51396703 --downloadLocation ${location}

