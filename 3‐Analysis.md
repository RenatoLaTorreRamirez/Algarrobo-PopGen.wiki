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
#### HWE deviating sites
```
/data/vanessa/programs/plink1.9_64bit/plink -tfile ${output_prefix} --hardy --allow-extra-chr -out ${output_prefix}
awk '$9 < 0.05' ${output_prefix}.hwe \
| tr -s ' ' \
| sed 's/^ //' \
| cut -d' ' -f2 \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' \
| awk '{print $1 "\t" $2-1 "\t" $2}' > HWE_deviating.bed
cut -f1 ${output_prefix}_Callable_RepeatFilt.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' \
| awk '{print $1 "\t" $2-1 "\t" $2}' > ${output_prefix}_Callable_RepeatFilt.bed
bedtools intersect -v -a ${output_prefix}_Callable_RepeatFilt.bed -b HWE_deviating.bed \
| awk '{print $1 "_" $3}' > ${output_prefix}_Callable_RepeatFilt_HWE.in
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_Callable_RepeatFilt_HWE.in ${output_prefix}_Callable_RepeatFilt.beagle >> ${output_prefix}_Callable_RepeatFilt_HWE.beagle
```
**Number of sites remaining:** 3,333,163
#### Likely monomorphic sites
```
zcat ../2024-06-29_Algarrobo_genolike.mafs.gz | awk '$9 > 0.01' | sed '1d' | awk '{print $1 "\t" $2-1 "\t" $
2}' > 2024-06-29_Algarrobo_genolike_SNP_pKEMgt1e-2.bed
cut -f1 ../2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE.beagle | sed 's/scf_/scf/' | sed 's/_/\t/' | sed 's/scf/scf_/' | awk '{print $1 "\t" $2-1 "\t" $2}' > 2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE.bed
bedtools intersect -v -a 2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE.bed -b 2024-06-29_Algarrobo_genolike_SNP_pKEMgt1e-2.bed | awk '{print $1 "_" $3}' > 2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE_pkEM.in
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' 2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE_pkEM.in ../2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE.beagle >> ../2024-09-09_Algarrobo_genolike_Callable_RepeatFilt_HWE_pkEM.beagle
```
**Number of sites remaining:** 2,694,337
```
cut -f1 ${output_prefix}_Callable_RepeatFilt.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' > ${output_prefix}_Callable_RepeatFilt.sites
angsd sites index ${output_prefix}_Callable_RepeatFilt.sites
realSFS ${output_prefix}.saf.idx -sites ${output_prefix}_Callable_RepeatFilt.sites -P $threads -fold 1 -seed 1 > ${output_prefix}_Callable_RepeatFilt.sfs
```
![2024-09-09_Filters2_SFS](https://github.com/user-attachments/assets/a4d3782b-538f-43a1-b8f4-d986a724ca6b)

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

![2024-09-10_SFS_statistics_WindowsChr1-2](https://github.com/user-attachments/assets/70703838-b71b-4e96-b882-90798d5a1be1)
![2024-09-10_SFS_statistics_WindowsChr3-4](https://github.com/user-attachments/assets/437d84e0-4d6c-40a9-be4b-31f3bf8b2712)
![2024-09-10_SFS_statistics_WindowsChr5-6](https://github.com/user-attachments/assets/5b4d49c5-9794-4dd2-8390-d5beea24f537)
![2024-09-10_SFS_statistics_WindowsChr7-8](https://github.com/user-attachments/assets/b61a96b8-68bb-451d-9c30-b25f99080333)
![2024-09-10_SFS_statistics_WindowsChr9-11](https://github.com/user-attachments/assets/fd68db9c-2467-4f88-b15a-3b0b6d7d5bd7)
![2024-09-10_SFS_statistics_WindowsChr12-14](https://github.com/user-attachments/assets/51516ace-24eb-4bfe-ae02-d6260bdedae4)

Compare these results with the genome of N. pallida
![Figure 2](https://github.com/user-attachments/assets/0070d6f8-c584-4cf9-8170-39553fb81d4e)
