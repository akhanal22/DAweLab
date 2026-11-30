#!/bin/bash
#SBATCH --job-name=perline_gw_allchr_genic
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# 1000 shuffles per MA line, own SyRI bad bins; knob180 from ALL chr1-10; all regions shuffled genome-wide (no -chrom) + CDS, UTR, intron regions
cd "${SLURM_SUBMIT_DIR:-.}"   # run from the folder holding the scripts and inputs
ENV=${ENV:-$HOME/ENTER/envs/py310_edta/bin}   # env with python3.10 + bedtools
$ENV/python 09-region_enrichment_perline_badbin_knob.py \
    --bedtools $ENV/bedtools \
    --genome-wide \
    --knob-chroms all \
    --genic-parts \
    --n-shuffle 1000 \
    --threads $SLURM_CPUS_PER_TASK
