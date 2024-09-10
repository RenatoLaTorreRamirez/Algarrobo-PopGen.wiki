## Principal Component Analysis
```
threads=30

pcangsd -b ${output_prefix}_0.05_LDpruned_Callable.beagle.gz -t $threads -o ${output_prefix}_0.05_LDpruned_Callable
pcangsd -b ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.beagle.gz -t $threads -o ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt
```
![2024-09-10_PCA_Variance](https://github.com/user-attachments/assets/a2d69ee4-6307-4825-a66e-839294cf84c2)
Plot in R using first three axes.
![2024-09-10_PCA_PC1vPC2](https://github.com/user-attachments/assets/5d3f4501-85c9-42ae-88fa-fe41c2219f70)
![2024-09-10_PCA_PC2vPC3](https://github.com/user-attachments/assets/806a1ad8-5e89-40e6-98b5-fc18caa7e653)

![2024-09-10_PCA_Map](https://github.com/user-attachments/assets/ef444075-a70d-48cd-99c6-a49485d7a2c7)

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

### Genome-wide and windowed statistics
```
realSFS saf2theta ${output_prefix}.saf.idx -sites ${output_prefix}_Callable_RepeatFilt.sites -outname ${output_prefix}_Callable_RepeatFilt_saf2theta -sfs ${output_prefix}_Callable_RepeatFilt.sfs -fold 1 -P $threads -seed 1
```
#### Statistics by site (no use for this yet)
```
thetaStat print ${output_prefix}_Callable_RepeatFilt_saf2theta.thetas.idx > ${output_prefix}_Callable_RepeatFilt_saf2theta.thetas.print
```
#### Statistics by segments
```
thetaStat do_stat ${output_prefix}_Callable_RepeatFilt_saf2theta.thetas.idx
```
![2024-09-10_SFS_statistics_Segment](https://github.com/user-attachments/assets/5990fd60-32c2-4de2-bcfc-1cca7c424f8c)

#### Statistics by windows within segments
```
thetaStat do_stat ${output_prefix}_Callable_RepeatFilt_saf2theta.thetas.idx -win 100000 -step 10000 -outnames ${output_prefix}_Callable_RepeatFilt_saf2theta.thetas.idx.w100k_s10k # Statistics by window
```
![2024-09-10_SFS_statistics_Windows](https://github.com/user-attachments/assets/e9d41ecc-47e5-42e5-b812-4324679b54d4)

![2024-09-10_SFS_statistics_WindowsChr1-2](https://github.com/user-attachments/assets/43ba68da-cd27-46a9-bd55-9d5df6d1d420)
![2024-09-10_SFS_statistics_WindowsChr3-4](https://github.com/user-attachments/assets/f64880d8-509c-47de-94ea-3ce
![2024-09-10_SFS_statistics_WindowsChr5-6](https://github.com/user-attachments/assets/f5f1ce21-fcb2-488a-b33d-2a5f9e1e664d)
70208e1cb)
![2024-09-10_SFS_statistics_WindowsChr7-8](https://github.com/user-attachments/assets/ee00eb51-
![2024-09-10_SFS_statistics_WindowsChr9-11](https://github.com/user-attachments/assets/965482bb-ee4e-48d8-b4a1-7c7fd6f3450c)
349f-41ce-960f-e7d1cfd78fb3)
![2024-09-10_SFS_statistics_WindowsChr12-14](https://github.com/user-attachments/assets/b3825671-9674-44f6-9534-95bc774c9d8d)
