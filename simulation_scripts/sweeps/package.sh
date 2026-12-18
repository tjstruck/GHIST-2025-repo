
while read INPUT OUTPUT CHROM; do

mkdir -p $OUTPUT

# recode contig ID to chromosome, remove SNP ids (as these will indicate where
# fixed (swept) sites were filtered)
zcat $INPUT/vcf.gz \
  | awk -vchr=$CHROM 'BEGIN{OFS="\t"} /^#/ {sub(/ID=1/, "ID="chr, $0); print} !/^#/ {$1=chr; $3="."; print}' \
  >$OUTPUT/$CHROM.vcf

# accessibility mask
if [ $CHROM == "21" ]; then
  echo -e "21\t10326675\t46709983" >$OUTPUT/$CHROM.accessible.bed
elif [ $CHROM == "15" ]; then
  echo -e "15\t19809728\t101991189" >$OUTPUT/$CHROM.accessible.bed
fi

# recode contig ID to chromosome
# also, tskit doesn't output 1-based coordinates in VCFs, so adjust here
cat $INPUT/bed \
  | awk -vchr=$CHROM 'BEGIN{OFS="\t"} {$1=chr; $2=$2-1; $3=$3-1; print}' \
  >$OUTPUT/$CHROM.sweeps.bed

# get fixed variants
python sanity-check.py $OUTPUT/$CHROM.vcf $OUTPUT/$CHROM.accessible.bed >$OUTPUT/$CHROM.filter.bed

# and filter them out
bedtools subtract -header -a $OUTPUT/$CHROM.vcf -b $OUTPUT/$CHROM.filter.bed \
  | bgzip -c >$OUTPUT/$CHROM.vcf.gz

rm $OUTPUT/$CHROM.vcf
rm $OUTPUT/$CHROM.filter.bed

# output file should be empty
python sanity-check.py $OUTPUT/$CHROM.vcf.gz $OUTPUT/$CHROM.accessible.bed &>$OUTPUT/$CHROM.done

done <package.txt
