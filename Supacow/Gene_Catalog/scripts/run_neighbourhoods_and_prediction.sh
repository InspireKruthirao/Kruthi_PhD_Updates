#!/bin/bash
set -eo pipefail
export PYTHONNOUSERSITE=1
W=/mnt/hpccs01/work/microbiome/users/kruthi/intermediate_results/supacow/Gene_Catalog/Neighbourhoods
cd $W/code
/home/n12228516/.conda/envs/kruthi/bin/python3 -s -u 11_smorf_neighbourhoods.py all 16 > $W/neighbourhoods.log 2>&1
cd $W/prediction
/mnt/hpccs01/home/n12228516/Kruthi_PhD_Updates/Urban_Soil/Pixi_Env/.pixi/envs/default/bin/python -u \
  /mnt/hpccs01/home/n12228516/Kruthi_PhD_Updates/Urban_Soil/Pixi_Env/predict_function.py \
  $W/smorf_neighbourhoods.sqlite --save --report > $W/prediction/predict_function.log 2>&1
