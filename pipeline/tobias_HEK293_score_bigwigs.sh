#needs BINDetect folder as $dir

#module load bioinfo-tools
#module load kent

dir=$1
mask=$2
dir="HsChIP"

mkdir $dir/beds

for i in $dir/*$mask/beds/*_all.bed
do
  name=$(head -n 1 $i | cut -f4 | sed 's/_//g')
  echo $name
  cut -f1,2,3,13 $i > $dir/beds/$name"_MBD_score.bedgraph"
  cut -f1,2,3,14 $i > $dir/beds/$name"_CxxC_Aza_lo_score.bedgraph"
  cut -f1,2,3,15 $i > $dir/beds/$name"_CxxC_Aza_hi_score.bedgraph"
  cut -f1,2,3,16 $i > $dir/beds/$name"_CxxC_ctrl_lo_score.bedgraph"
  cut -f1,2,3,17 $i > $dir/beds/$name"_CxxC_ctrl_hi_score.bedgraph"

  bedGraphToBigWig $dir/beds/$name"_MBD_score.bedgraph" hg38.chrom.sizes $dir/beds/$name"_MBD_score.bw"
  bedGraphToBigWig $dir/beds/$name"_CxxC_Aza_lo_score.bedgraph" hg38.chrom.sizes $dir/beds/$name"_CxxC_Aza_lo_score.bw"
  bedGraphToBigWig $dir/beds/$name"_CxxC_Aza_hi_score.bedgraph" hg38.chrom.sizes $dir/beds/$name"_CxxC_Aza_hi_score.bw"
  bedGraphToBigWig $dir/beds/$name"_CxxC_ctrl_lo_score.bedgraph" hg38.chrom.sizes $dir/beds/$name"_CxxC_ctrl_lo_score.bw"
  bedGraphToBigWig $dir/beds/$name"_CxxC_ctrl_hi_score.bedgraph" hg38.chrom.sizes  $dir/beds/$name"_CxxC_ctrl_hi_score.bw"
done
