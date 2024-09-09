## Principal Component Analysis
```
threads=30

pcangsd -b ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.beagle.gz -t $threads -o ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt
```
![2024-09-09_2_PCA](https://github.com/user-attachments/assets/09965e8b-b42b-4245-a6fe-0beb8f967ab4)

## Site Frequency Spectrum
### SNP filtering for SFS
**Number of sites remaining:** 10,325,134
#### Callable Loci
```
gzip -d ${output_prefix}.beagle.gz
sed '1d' ${output_prefix}.beagle \
| cut -f1 \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' \
| awk '{print $1 "\t" $2-1 "\t" $2}'> ${output_prefix}.bed
bedtools intersect -a ${output_prefix}.bed -b ${output_prefix}_merged_sorted_callable.bed | awk '{print $1 "_" $3}' > ${output_prefix}_full_callable.in
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_full_callable.in ${output_prefix}.beagle >> ${output_prefix}_Callable.beagle
```
**Number of sites remaining:** 9,868,800
#### Repetitive regions
```
cut -f1 ${output_prefix}_Callable.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' \
| awk '{print $1 "\t" $2-1 "\t" $2}'> ${output_prefix}_Callable.bed
bedtools intersect -v -a ${output_prefix}_Callable.bed -b All_repeats.bed \
| awk '{print $1 "_" $3}' > ${output_prefix}_Callable_RepeatFilt.in 
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_Callable_RepeatlFilt.in ${output_prefix}_Callable.beagle >> ${output_prefix}_Callable_RepeatFilt.beagle
```
**Number of sites remaining:** 3,403,082
```
cut -f1 ${output_prefix}_Callable_RepeatFilt.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' > ${output_prefix}_Callable_RepeatFilt.sites
angsd sites index ${output_prefix}_Callable_RepeatFilt.sites
realSFS ${output_prefix}.saf.idx -sites ${output_prefix}_Callable_RepeatFilt.sites -P $threads -fold 1 -seed 1 > ${output_prefix}_Callable_RepeatFilt.sfs
```
![2024-09-09_Filters_SFS](https://github.com/user-attachments/assets/767b3a4f-a769-4679-9e4d-d5f5d4a57ecd)

