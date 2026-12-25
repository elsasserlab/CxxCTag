#!/bin/bash
#SBATCH -A naiss2025-22-67
#SBATCH -J TOBIAS
#SBATCH -t 2:00:00
#SBATCH -p shared
## The number of tasks requested
#SBATCH -n 48


condaenv="tobias"
source /cfs/klemming/projects/snic/snic2020-15-9/elsasserenv.sh
conda activate "${condaenv}"

cons_peaks="mESC_CxxC_merged_peaks.bed"
TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome /cfs/klemming/projects/snic/snic2020-15-9/references/mm39/mm39.fa --peaks $cons_peaks --motifs JASPAR_Mm_ChIPseq_Motifs.txt --outdir ChIPseq --cores 48
exit

for i in ../target/mESC_CxxC*CnT.bam
do
  TOBIAS ATACorrect --genome ~/snic2020-15-9/references/mm39/mm39.fa --peaks $cons_peaks --outdir ATACorrect --cores 20 --bam $i
done

for i in ATACorrect/*_corrected.bw
do
  fb=$(basename $i "_corrected.bw")
  echo $i " > " $fb
  TOBIAS FootprintScores --regions $cons_peaks --cores 20 --signal $i --output "ATACorrect/"$fb".footprint.bw"
done

TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome ~/snic2020-15-9/references/mm39/mm39.fa --peaks $cons_peaks --motifs HOCOMOCOv11_core_MOUSE_mono_jaspar_format.txt --outdir HOCOMOCOv11 --cores 20
TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome ~/snic2020-15-9/references/mm39/mm39.fa --peaks $cons_peaks --motifs JASPAR_Mm_ChIPseq_Motifs.txt --outdir ChIPseq --cores 48
