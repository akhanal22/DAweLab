#!/bin/bash
#SBATCH --job-name=perline_gw_allchr_genic_svfrac_p1Mb
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# same as 09-run_perline_genomewide_allchr_genic.sh, but each SV counts as the fraction of its span in each region (no midpoint)
cd "${SLURM_SUBMIT_DIR:-.}"   # run from the folder holding the scripts and inputs
ENV=${ENV:-$HOME/ENTER/envs/py310_edta/bin}   # env with python3.10 + bedtools
$ENV/python 09-region_enrichment_perline_badbin_knob.py \
    --bedtools $ENV/bedtools \
    --genome-wide \
    --knob-chroms all \
    --genic-parts \
    --sv-fraction \
    --knob-piece-mb 1 \
    --n-shuffle ${NSHUF:-1000} \
    --threads $SLURM_CPUS_PER_TASK \
    "$@"
