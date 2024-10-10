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
Using a cutoff for coefficient of kinship of 0.125, for second-degree relationship, remove one of the samples in closely-related pairs (1 from Pomac dataset). Removed samples not from Pomac (3 samples).

![2024-10-03_NGSrelate](https://github.com/user-attachments/assets/d98b36ba-076f-4d62-947c-d3d568d40723)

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
Determine min and max depth for CallableLoci based on the average (min = X/4 ~ 3, max = 2X ~ 24). Use a single sample bam file, preferably closest to average (in this case Alg10).
```
mindepth=""
maxdepth=""
reference="/path/to/reference"
sample_file="/path/to/sample"

java -jar /data/vanessa/jar_root/GenomeAnalysisTK.jar -T CallableLoci -mmq 30 -mbq 20 -minDepth $mindepth -maxDepth $maxdepth -R $reference -summary ${output_prefix}_callableloci.summary -format BED -I $sample_file -o ${output_prefix}_callableloci.bed
grep -Pv "\tCALLABLE" ${output_prefix}_callableloci.bed \
| grep -v "scf" > ${output_prefix}_nocallable_Chrs.bed
```
### Select sites for angsd run (remove repeats)
```
grep -P "\tconfig\t" $gff_file \
| sortBed \
| gff2bed \
| cut -f1,3 \
| grep -P "^Chr" > Genome_Chrs.genome
cut -f1 Genome_Chrs.txt > Genome_Chrs.txt
cut -f1-3 All_Repeat.bed \
| cat - ${output_prefix}_nocallable.bed \
| sortBed \
| bedtools complement -i - -g Genome_Chrs.txt \
| awk '{print $1"\t"$2+1"\t"$3}' > filter_file.txt
angsd sites index filter_file.txt
```
### Angsd run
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