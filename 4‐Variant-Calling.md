1. ## Variant calling
### Chloroplast genomes
#### Get a g.vcf file for each sample
```
reference_cp="/path/to/genome"
bamcp_list="/path/to/list"

mkdir -p gvcf
while read sampleBam; do
  outputfile=$(basename $sampleBam)
  gatk HaplotypeCaller -R $reference_cp \
   --min-base-quality-score 20 --minimum-mapping-quality 30 \
   --stand-call-conf 30 -ERC GCVF -ploidy 1 \
   -I $sampleBam \
   -O gvcf/${outputfile%bam}out.g.vcf
done < $bamcp_list
```
#### Generate a GenomicsDB
```
ls gvcf/*.g.vcf > NPalCP_gvcf_input.list
gatk GenomicsDBImport -V NPalCP_gvcf_input.list \
 --genomicsdb-workspace-path NPalCP_GATK_genomicsDB \
 --intervals NC_084206.1
```
#### Do a joined SNP call
```
output_vcf=""
gatk GenotypeGVCFs -R $reference_cp \
 -V gendb://NPalCP_GATK_genomicsDB \
 -stand-call-conf 30 \
 -O $output_vcf
gatk SelectVariants -V $output_vcf \
 -select-type SNP \
 -O ${output_vcf%vcf}snps.vcf.gz
```
#### Filter variants
```
gatk VariantFiltration -V ${output_vcf%vcf}snps.vcf.gz \
 -filter "QD < 2.0" --filter-name "QD2" \
 -filter "QUAL < 30.0" --filter-name "QUAL30" \
 -filter "SOR > 3.0" --filter-name "SOR3" \
 -filter "FS > 60.0" --filter-name "FS60" \
 -filter "MQ < 40.0" --filter-name "MQ40" \
 -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
 -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
 -O ${output_vcf%vcf}snps_filtered.vcf.gz
vcftools --gzvcf ${output_vcf%vcf}snps_filtered.vcf.gz \
 --remove-filtered-all \
 --recode \
 --out ${output_vcf%vcf}snps_filtered_PASS_only

# Filter by minDP and minGQ
vcftools --gzvcf ${output_vcf%vcf}snps_filtered_PASS_only.recode.vcf \
 --minDP 4 --minGQ 30 \
 --recode --recode-INFO-all \
 --out ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30
```
#### Remove individuals with missing data (50%)
Number of sites= 2,194
```
nsites=2194
let miss_thresh=nsites/2

vcftools --gzvcf ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30.recode.vcf \
 --missing-indv \
 --out ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30.recode
miss=$(cat ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30.recode.imiss | awk -v T=$miss_thresh '$4 > T' | cut -f1 | sed '1d' | sed 's/^/--remove-indv /' | tr '\n' ' ' | sed '$s/ $/\n/')
vcftools --gzvcf ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30.recode.vcf \
 $miss --recode \
 --out ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30_nomiss
bgzip ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30_nomiss.recode.vcf
tabix -p vcf ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30_nomiss.recode.vcf.gz
```
#### Generate fasta files
```
cut -f1 ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30.recode.imiss \
| awk -v T=$miss_thresh '$4 <= T' | cut -f1 > sample_list.txt
mkdir fasta_files
while read sample; do
  bcftools consensus -f $reference_cp \
   -s $sample -M "N" \
   ${output_vcf%vcf}snps_filtered_PASS_only_minDP4_minGQ30_nomiss.recode.vcf.gz \
   -o fasta_files/${sample}.NpalCP.fasta
done < sample_list.txt
for fasta in fasta_files/*NpalCP.fasta; do
  sampleID=$(basename $fasta .NpalCP.fasta)
  echo $sampleID
  sed "s/>NC_084206.1/>$sampleID/g" $fasta \
  | sed 's/*/-/g' > fasta_files/"$sampleID".NpalCP_renamed.fasta
done
cat fasta_files/*_renamed.fasta \
| seqkit fx2tab \
| sed 's/ /\t/g' \
| cut -f1,3 \
| seqkit tab2fx > fasta_files/allsamples.fasta
```
#### Build a ML phylogenetic tree
```
/data/vanessa/programs/RAxML/raxml-ng --model GTR+G --all --tree rand{20},pars{20} --bs-trees 100 --msa fasta_files/allsamples.fasta --threads $threads --prefix fasta_files/allsamples.fasta
```
![2024-10-03_TreeUnrooted_circle](https://github.com/user-attachments/assets/930bd62e-1778-4e75-9f0a-560ac393287c)

#### Geographical distribution
![2024-10-03_MapSamplesProgress](https://github.com/user-attachments/assets/c36c030b-edcc-4582-aa87-645ee39ec311)

### Nuclear genomes
#### Get a g.vcf file for each sample
```
reference_genome="/path/to/genome"
bam_list="/path/to/list"

mkdir -p gvcf
while read sampleBam; do
  outputfile=$(basename $sampleBam)
  gatk HaplotypeCaller -R $reference_genome \
   --min-base-quality-score 20 --minimum-mapping-quality 30 \
   --stand-call-conf 30 -ERC GCVF -ploidy 2 \
   -I $sampleBam \
   -O gvcf/${outputfile%bam}nucl.g.vcf \
   --intervals $region
done < $bamcp_list
```
## Software
**Gatk:** v4.3.0.0  
**HTSJDK:** 3.0.1  
**Picard:** 2.27.5  
**bcftools:** 1.21  
**VCFtools:** 0.1.17  
**tabix:** 1.21  
**RAxML-NG:** 1.1.0