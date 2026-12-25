#!/bin/bash
# Fetches the data files that are too large for the git repository.
# Run from the data/ directory. Public sources are downloaded directly; the
# tracks of this study come from GEO series GSE358505. The derived external
# tracks (mm39 lifts / re-processing of published data and TOBIAS-corrected
# signal) can be regenerated with the scripts in ../pipeline/ (see
# ../pipeline/README.md) or fetched from the archive given in ZENODO below.
set -euo pipefail

ZENODO="https://zenodo.org/records/XXXXXXX/files"   # derived tracks (fill in once the record is live)
GEO="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10264nnn"

get() {  # get <url> <target>
  if [ -s "$2" ]; then echo "exists: $2"; else echo "fetching $2"; curl -L -o "$2" "$1"; fi
}

# --- public, unchanged -----------------------------------------------------
get "https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/78058349-2ef6-477f-a0d8-d2a09df75b36/4DNFIJU9H3YV.bw" \
    external/4DNFIJU9H3YV_HEK293_ATAC.fc.hg38.bw
get "https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/a57d71bf-937f-4720-897b-1ff4ae8527ed/4DNFIXKN3IJB.bb" \
    external/4DNFIXKN3IJB_HEK293_ATAC.optimal.hg38.bb
if [ ! -s external/4DN_HEK293_ATAC.rep1.mean1.hg38.bw ] || [ ! -s external/4DN_HEK293_ATAC.rep2.mean1.hg38.bw ]; then
    mkdir -p tmp
    get "https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/9214d833-861f-4735-8ca0-7e9cbb1e4511/4DNFI8XQ2M8X.bed.gz" tmp/4DNFI8XQ2M8X.bed.gz
    get "https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/0dec8e45-48ce-44c6-8f5b-7ecd79ee7273/4DNFIJG7OLQ4.bed.gz" tmp/4DNFIJG7OLQ4.bed.gz
    python3 ../pipeline/make_4dn_atac_coverage.py tmp/4DNFI8XQ2M8X.bed.gz tmp/4DNFIJG7OLQ4.bed.gz
fi
get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8590nnn/GSM8590390/suppl/GSM8590390_THC0720GPZN_MAX_ChIP1_hg38_PE.bw" \
    external/GSM8590390_THC0720GPZN_MAX_ChIP1_hg38_PE.bw

# --- this study: GEO GSE358505 processed files (bigWigs; peaks are in git) --
# GSM id  library name                     genome
while read -r gsm name genome; do
  get "$GEO/$gsm/suppl/${gsm}_${name}.${genome}.rpgc.bw" "$( [ "$genome" = hg38 ] && echo hek293 || echo mesc )/${name}.rpgc.bw"
done <<EOF
GSM10264512 HEK293T_CxxC-CnT_lowsalt_rep1  hg38
GSM10264513 HEK293T_CxxC-CnT_lowsalt_rep2  hg38
GSM10264514 HEK293T_CxxC-CnT_highsalt_rep1 hg38
GSM10264515 HEK293T_CxxC-CnT_highsalt_rep2 hg38
GSM10264516 HEK293T_MBD-CnT_highsalt_rep1  hg38
GSM10264517 mESC_CxxC-CnT                  mm39
GSM10264518 mESC_H3K4me3-CnT               mm39
GSM10264519 mESC_H3K27ac-CnT               mm39
GSM10264520 mESC_KDM2A-CnT                 mm39
GSM10264521 mESC-4d-LIF2i_CxxC-CnT         mm39
EOF

# --- derived tracks (Zenodo) ------------------------------------------------
get "$ZENODO/mESC_CxxC-CnT_corrected.bw"            mesc/tobias/mESC_CxxC-CnT_corrected.bw
get "$ZENODO/mESC-4d-LIF2i_CxxC-CnT_corrected.bw"   mesc/tobias/mESC-4d-LIF2i_CxxC-CnT_corrected.bw
get "$ZENODO/GSM4766183_ESC_ATAC.bs5.mm39.bw"       external/GSM4766183_ESC_ATAC.bs5.mm39.bw
get "$ZENODO/GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw" external/GSM1127953_DNA_CpG_E14_serum_rep.bedGraph.mm39.bw
get "$ZENODO/CpG_density.100bp.mm39.bw"             genome/CpG_density.100bp.mm39.bw

md5sum -c md5sums.txt
