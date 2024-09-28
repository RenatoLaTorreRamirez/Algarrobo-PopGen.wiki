## Principal Component Analysis
### Remove sites in LD
**Number of sites:** 2,063,010
```
mkdir 03-LD_filter
for window in 50 100; do
  for step in 3 5; do
    for threshold in 0.5 0.3; do
      /data/vanessa/programs/plink1.9_64bit/plink -tfile ${output_prefix} -indep-pairwise $window $step $threshold -allow-extra-chr -out 03-LD_filter/${output_prefix}_filt_"$window"_"$step"_"$threshold"
      cat 03-LD_filter/${output_prefix}_filt_"$window"_"$step"_"$threshold".log \
      | grep "indep-pairwise" >> LD_filter_summary.txt
      cat 03-LD_filter/${output_prefix}_filt_"$window"_"$step"_"$threshold".log \
      | grep "Pruning complete" >> LD_filter_summary.txt
    done
  done
done
```
| Window size | Step size | Threshold | Variants removed | Variants left |
|-------------|-----------|-----------|------------------|---------------|
|50|3|0.5|1,222,850|840,159|
|50|3|0.3|1,451,245|611,764|
|50|5|0.5|1,220,514|842,495|
|50|5|0.3|1,448,456|614,553|
|100|3|0.5|1,326,349|736,660|
|100|3|0.3|1,581,804|481,205|
|100|5|0.5|1,326,008|737,001|
|100|5|0.3|1,581,640|481,369|

Choose a right combination based on the number of variants removed (in this case, w=50, s=3, t=0.5).
```
window=50
step=3
threshold=0.5

gzip -d $output_prefix.beagle.gz
head -n1 $output_prefix.beagle.gz > ${output_prefix}_LDpruned.beagle
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' 03-LD_filter/${output_prefix}_filt_"$window"_"$step"_"$threshold".prune.in $output_prefix.beagle >> ${output_prefix}_LDpruned.beagle
gzip *.beagle
```
**Number of sites remaining:** 840,159

### Run PCAngsd
```
threads=30

pcangsd --maf 0.01 --beagle ${output_prefix}_LDpruned.beagle.gz --threads $threads --out ${output_prefix}_LDpruned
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
/data/vanessa/programs/plink1.9_64bit/plink -tfile ${output_prefix} --hardy --allow-extra-chr -out ${output_prefix}_hwe
awk '$9 < 0.05' ${output_prefix}_hwe.hwe \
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
zcat ${output_prefix}.mafs.gz \
| awk '$9 > 0.01' \
| sed '1d' \
| awk '{print $1 "\t" $2-1 "\t" $2}' > ${output_prefix}_SNP_pKEMgt1e-2.bed
cut -f1 ${output_prefix}_Callable_RepeatFilt_HWE.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' \
| awk '{print $1 "\t" $2-1 "\t" $2}' > ${output_prefix}_Callable_RepeatFilt_HWE.bed
bedtools intersect -v -a ${output_prefix}_Callable_RepeatFilt_HWE.bed -b ${output_prefix}_SNP_pKEMgt1e-2.bed \
| awk '{print $1 "_" $3}' > ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.in
awk 'NR==FNR{SNPs[$1]=$1; next} $1 in SNPs' ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.in .${output_prefix}_Callable_RepeatFilt_HWE.beagle >> ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.beagle
```
**Number of sites remaining:** 2,694,337
```
cut -f1 ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.beagle \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' > ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.sites
angsd sites index ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.sites
realSFS ${output_prefix}.saf.idx -sites ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.sites -P $threads -fold 1 -seed 1 > ${output_prefix}_Callable_RepeatFilt_HWE_pkEM.sfs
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
