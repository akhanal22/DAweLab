#!/bin/bash
#SBATCH --job-name=knob180_density
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# Density figure: knob180 (chr7+8) / centromere / intergenic vs 1,000 genome-wide bedtools shuffles
cd "${SLURM_SUBMIT_DIR:-.}"   # run from the folder holding the script and inputs
ENV=${ENV:-$HOME/ENTER/envs/py310_edta/bin}   # env with python3.10 + bedtools
$ENV/python knob180_region_density.py \
    --bedtools $ENV/bedtools \
    --n-shuffle 1000 \
    --threads $SLURM_CPUS_PER_TASK \
    "$@"
