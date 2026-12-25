rm -f b2u.bed;
rm -f u2b.bed;
echo -e "motif\tb2u\tu2b" > stats_b2u.txt

ls -d * | while read i
do
  bedtools intersect -a $i/beds/"$i"_mESC_CxxC_CnT.footprint_bound.bed -b $i/beds/"$i"_DIFF_CxxC_CnT.footprint_unbound.bed -wa -wb | awk -v OFS='\t' 'sqrt(($13 - $26)^2) >= 0.5 {print $1, $2, $3, $4, $26-$13, $6}' >> b2u.bed
  bedtools intersect -a $i/beds/"$i"_mESC_CxxC_CnT.footprint_unbound.bed -b $i/beds/"$i"_DIFF_CxxC_CnT.footprint_bound.bed -wa -wb | awk -v OFS='\t' 'sqrt(($13 - $26)^2) >= 0.5 {print $1, $2, $3, $4, $26-$13, $6}' >> u2b.bed
  echo -e $i "\t" $( grep -c $i b2u.bed ) "\t" $( grep -c $i u2b.bed ) >> stats_b2u.txt
  echo -e $i "\t" $( grep -c $i b2u.bed ) "\t" $( grep -c $i u2b.bed )
done

 b2u.bed
