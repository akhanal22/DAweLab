#!/bin/bash
#SBATCH --job-name=genome_ssr
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
cd /scratch/ak18787/B73_project/final_vcf/utr_ssr
python3 16a-genome_ssr_scan.py compartments/J702_SSR_raw.bed
sort -k1,1 -k2,2n compartments/J702_SSR_raw.bed > compartments/J702_SSR.bed && rm compartments/J702_SSR_raw.bed
