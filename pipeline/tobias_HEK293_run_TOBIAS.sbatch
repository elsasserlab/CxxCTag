#!/bin/bash
#SBATCH -A naiss2024-22-108
#SBATCH -J TOBIAS
#SBATCH -t 10:00:00
#SBATCH -p shared
## The number of tasks requested
#SBATCH -n 20


# consensus peak set: union of CxxC-CnT (ctrl, Aza) and MBD-CnT (Aza) MACS3 peaks
# (bedscout::peaks_universe, min_consensus = 1), annotated by CxxC/MBD class
cons_peaks="CxxC_MBD_peaks_anno.hg38.bed"

#for i in ../target/*.unique.bam
#do
#  TOBIAS ATACorrect --genome ~/snic2020-15-9/references/hg38_latest/hg38.fa --peaks $cons_peaks --outdir ATACorrect --cores 20 --bam $i
#done

#for i in ATACorrect/*.unique_corrected.bw
#do
#  fb=$(basename $i ".unique_corrected.bw")
#  echo $i " > " $fb
#  TOBIAS FootprintScores --regions $cons_peaks --cores 20 --signal $i --output "ATACorrect/"$fb".footprint.bw"
#done

#TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome ~/snic2020-15-9/references/hg38_latest/hg38.fa --peaks $cons_peaks --motifs HOCOMOCOv11_core_HUMAN_mono_jaspar_format.txt --outdir HOCOMOCOv11 --cores 20
TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome ~/snic2020-15-9/references/hg38_latest/hg38.fa --peaks $cons_peaks --motifs JASPAR_Hs_HTSELEX_Motifs.txt --outdir HTSELEX --cores 20
TOBIAS BINDetect --signal ATACorrect/*.footprint.bw --genome ~/snic2020-15-9/references/hg38_latest/hg38.fa --peaks $cons_peaks --motifs JASPAR_Hs_ChIPseq_Motifs.txt --outdir HsChIP --cores 20
