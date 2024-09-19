## Genotype likelihood and SNP estimation
```
full_path="/full/path/"
find $paleomix_output/*.bam \
| sed 's(^("$full_path"(' > $(basename $paleomix_output).bamfilelist
```
With this overview, remove samples with low mapping rate (9 from Pomac dataset).

## Relatedness inference
```
threads=30
reference="/path/to/reference"

angsd -b $(basename $paleomix_output).bamfilelist -GL 2 -doMajorMinor 1 -doGlf 3 -doPlink 2 -doPost 1 -doCounts 1 -nThreads $threads -out angsd_output1 -SNP_pval 1e-6 -doGeno -1 -doMaf 3 -minMapQ 30 -minQ 20 -minMaf 0.05 -geno_minDepth 2 - setMinDepthInd 2 -minInd 44 -remove_bads 1 -uniqueOnly 1 -postCutoff 0.95 -baq 1 -C 50 -ref $reference
zcat angsd_output1.mafs.gz \
| cut -f6 \
| sed 1d > freq
ngsRelate -g angsd_output1.glf.gz -n 87 -f freq -O newres
```
Using a cutoff for coefficient of kinship of 0.125, for second-degree relationship, remove one of the samples in closely-related pairs (1 from Pomac dataset).

![2024-09-11_NGSrelate](https://github.com/user-attachments/assets/3c68f892-0f16-4ad5-abd8-90cbf5d5614d)

## Genotype likelihood and SNP estimation
### Callable Loci
Merge all alignment files into one. If it takes long, take a subsample at random or 1 - 2 individuals (e.g. with the highest coverage)
```
samtools merge -b $(basename $paleomix_output).bamfilelist ${output_prefix}_merged.bam
samtools sort -m 3G -@ $threads ${output_prefix}_merged.bam > ${output_prefix}_merged_sorted.bam
samtools index -@ $threads ${output_prefix}_merged_sorted.bam ${output_prefix}_merged_sorted.bai
rm ${output_prefix}_merged.bam &
```
Calculate the average sequencing depth.
```
samtools depth -q 20 -Q 30 ${output_prefix}_merged_sorted.bam \
| awk '{sum+=$3} END { print "Average = ",sum/403920388/83}' > ${output_prefix}_merged_sorted.cov &
```
Average X=11.725  
Determine min and max depth for CallableLoci based on the average (min = X/4 ~ 3, max = 2X ~ 24).
```
mindepth=""
maxdepth=""
reference="/path/to/reference"

java -jar /data/vanessa/jar_root/GenomeAnalysisTK.jar -T CallableLoci -mmq 30 -mbq 20 -minDepth $mindepth -maxDepth $maxdepth -R $reference -summary ${output_prefix}_merged_sorted.summary -format BED -I ${output_prefix}_merged_sorted.bam -o ${output_prefix}_merged_sorted.bed
grep -Pv "\tCALLABLE" ${output_prefix}_merged_sorted.bed | grep -v "scf" > ${output_prefix}_nocallable_Chrs.bed
```
### Select sites for angsd run
```
grep -P "\tconfig\t" $gff_file | sortBed | gff2bed | cut -f1,3 | grep -P "^Chr" > Genome_Chrs.genome
cut -f1 Genome_Chrs.txt > Genome_Chrs.txt
cut -f1-3 All_Repeat.bed | cat - ${output_prefix}_nocallable.bed | sortBed | bedtools complement -i - -g Genome_Chrs.txt | awk '{print $1"\t"$2+1"\t"$3}' > filter_file.txt
angsd sites index filter_file.txt
```
Angsd run
```
output_prefix=""

angsd -b $(basename $paleomix_output).bamfilelist \
 -GL 2 -doMajorMinor 1 -doGlf 2 \
 -doPlink 2 -doPost 1 -doCounts 1  \
 -SNP_pval 1e-6 -doGeno 20 -doMaf 3 \
 -minMaf 0.01 -minMapQ 30 -minQ 20 \
 -geno_minDepth 2 -setMinDepthInd 2 -minInd 42 \
 -remove_bads 1 -uniqueOnly 1 -postCutoff 0.95 \
 -doBcf 1 -baq 1 -C 50 \
 -nThreads $threads -ref $reference -anc $reference \
 -rf Chrs.txt -sites filter_file.txt \
 -out $output_prefix
```
**minInd** = half of the total, if below the value sites are not considered (after depth filter)  
**GL** = genotype likelihood method, 2 is GATK  
**doMajorMinor** = Infer major and minor alleles, 1 is based on GLs  
**doGlf** = output log genotype likelihoods, 2 is beagle GL format  
**SNP_pval** = test polymorphic sites and output the ones with LRT of minimum 24 (pvalue < 1e-6)  
**doMaf** = estimate allele frequencies, 3 = 1 + 2, known major and minor, and known major and unknown minor. Based on GLs  
**minQ** = remove bases with qscore < minQ  
**geno_minDepth** = call genotypes if the depth is at least 2 for a given individual  
**setMinDepthInd** = discard individual if sequencing depth is below 2 for a site  
**remove_bads** = remove reads with a flag above 255  
**uniqueOnly** = remove reads that have multiple best hits  
**postCutoff** = retain genotypes if their posterior prob is above 0.95  
**baq** = perform baq computation  
**C** = adjust mapQ for excessive mismatches
## SNP filtering for PCA
**Number of sites:** 10,325,134
### Minimum allele frequency (0.05)
```
zcat $output_prefix.mafs.gz \
| awk '$7 >= 0.05' \
| gzip > ${output_prefix}_0.05.mafs.gz
zcat ${output_prefix}_0.05.mafs.gz \
| sed '1d' \
| cut -f1,2 \
| sed 's/\t/_/' > Sites_0.05.txt
awk 'NR==FNR{SNPs[$1]=$1; next} $2 in SNPs' Sites_0.05.txt $output_prefix.tped >> ${output_prefix}_0.05.tped
```
**Number of sites remaining:** 3,303,296
### LD filter
```
mkdir LD_filter_MAF0.05
for window in 50 100; do
  for step in 3 5; do
    for threshold in 0.5 0.3; do
      /data/vanessa/programs/plink1.9_64bit/plink -tfile ${output_prefix}_0.05 -indep-pairwise $window $step $threshold -allow-extra-chr -out LD_filter_MAF0.05/${output_prefix}_filt_"$window"_"$step"_"$threshold"
      cat LD_filter_MAF0.05/${output_prefix}_filt_"$window"_"$step"_"$threshold".log \
      | grep "indep-pairwise" >> LD_filter_summary.txt
      cat LD_filter_MAF0.05/${output_prefix}_filt_"$window"_"$step"_"$threshold".log \
      | grep "Pruning complete" >> LD_filter_summary.txt
    done
  done
done
```
| Window size | Step size | Threshold | Variants removed | Variants left |
|-------------|-----------|-----------|------------------|---------------|
|50|3|0.5|2,423,965|879,331|
|50|3|0.3|2,716,441|586,855|
|50|5|0.5|2,422,205|881,091|
|50|5|0.3|2,715,338|587,958|
|100|3|0.5|2,530,481|772,815|
|100|3|0.3|2,821,782|481,514|
|100|5|0.5|2,531,568|771,728|
|100|5|0.3|2,823,432|479,864|

Choose a right combination based on the number of variants removed (in this case, w=50, s=3, t=0.5).
```
window=""
step=""
threshold=""

zcat $output_prefix.beagle.gz \
| head -n1 > ${output_prefix}_0.05_LDpruned.beagle
gzip -d $output_prefix.beagle.gz
awk 'NR=FNR{SNPs[$1]=$1; next} $1 in SNPs' LD_filter_MAF0.05/${output_prefix}_filt_"$window"_"$step"_"$threshold".prune.in $output_prefix.beagle >> ${output_prefix}_0.05_LDpruned.beagle
gzip ${output_prefix}_0.05_LDpruned.beagle
```
**Number of sites remaining:** 879,332

### Repetitive regions
```
repeat_bed="/path/to/repeats/bed"
gzip -d ${output_prefix}_0.05_LDpruned_Callable.beagle.gz
cat ${output_prefix}_0.05_LDpruned_Callable.beagle \
| cut -f1 \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| awk '{print $1 "\t" $2-1 "\t" $2}' \
| sed 's/scf/scf_/' > ${output_prefix}_0.05_LDpruned_Callable.bed
bedtools intersect -v -a ${output_prefix}_0.05_LDpruned_Callable.bed -b $repeat_bed \
| awk '{print $1 "_" $3}' > ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.in
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.in ${output_prefix}_0.05_LDpruned_Callable.beagle >> ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.beagle
gzip ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.beagle
```
**Number of sites remaining:** 295,656








Filter sites using CallableLoci output.
```
zcat ${output_prefix}_0.05_LDpruned.beagle.gz \
| cut -f1 \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed '1d' \
| awk '{print $1 "\t" $2-1 "\t" $2}' \
| sed 's/scf/scf_/' > ${output_prefix}_0.05_LDpruned.beagle.bed
bedtools intersect -a ${output_prefix}_0.05_LDpruned.beagle.bed -b ${output_prefix}_merged_sorted_callable.bed | awk '{print $1 "_" $3}' > ${output_prefix}_callable.in
gzip -d ${output_prefix}_0.05_LDpruned.beagle.gz
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_callable.in ${output_prefix}_0.05_LDpruned.beagle >> ${output_prefix}_0.05_LDpruned_Callable.beagle
gzip ${output_prefix}_0.05_LDpruned_Callable.beagle
```
**Number of sites remaining:** 823,311
