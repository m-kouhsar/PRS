# Polygenic Risk Score
Scripts were uptained from [containers](https://github.com/comorment/containers/tree/main/scripts/pgs/LDpred2) repository with some minor changes. 
The pipeline was tested on a sample dataset which is available [here](https://choishingwan.github.io/PRS-Tutorial/).

You can run the analysis by setting your input parameters in run_ldpred2_slurm.sh and the following command:

```
bash run_ldpred2_slurm.sh
```

If you want to submit it as a job on a HPC using Slurm, you can run the following command after setting the Slurm arguments:

```
sbatch run_ldpred2_slurm.sh
```

