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

pcangsd --maf 0.01 --beagle ${output_prefix}_LDpruned.beagle.gz --threads $threads --out ${output_prefix}_LDpruned_0.01
paste Sample_list.txt ${output_prefix}_LDpruned_0.01.cov > ${output_prefix}_LDpruned_0.01.names.cov
```

<img alt="2024-09-27_PCAVariance" src="https://github.com/user-attachments/assets/e7159853-690a-44c4-9776-20ceae98406c">


![2024-10-03_PCA123](https://github.com/user-attachments/assets/6862f33f-a74b-4dc3-89c4-c1f4e270a6b0)

Plot in R using first three axes.

![2024-10-03_PCA123](https://github.com/user-attachments/assets/2f00b864-5a72-40ea-958f-54b7466e016f)

<img alt="2024-09-10_PCA_map" src="https://github.com/user-attachments/assets/23e9cbd7-a142-414a-9d97-70c59726e481">

## Site Frequency Spectrum
### Angsd run for SFS
```
angsd -GL 2 -doMajorMinor 1 -doGlf 2 -doSaf 1 \
 -doCounts 1 -nThreads $threads -P 30 \
 -minMapQ 30 -minQ 20 \
 -setMinDepthInd 2 -minInd 42 -remove_bads 1 \
 -uniqueOnly 1 -baq 1 -C 50 \
 -ref $genome_path -anc $genome_path -b $bam_path \
 -rf chrs.txt -sites filter_file.txt \
 -out ${output_prefix}_SFS
```
**Number of sites:** 185,950,436
```
realSFS ${output_prefix}_SFS.saf.idx -P $threads -fold 1 -seed 1 > ${output_prefix}_SFS.sfs
```
![2024-10-03_SFS](https://github.com/user-attachments/assets/eac8a8a6-2650-46c5-8e93-ef7966c7ac66)

### Genome-wide and windowed statistics
```
realSFS saf2theta ${output_prefix}_SFS.saf.idx -outname ${output_prefix}_SFS_saf2theta -sfs ${output_prefix}_SFS.sfs -fold 1 -P $threads -seed 1
```
#### Statistics by site (no use for this yet)
```
thetaStat print ${output_prefix}_SFS_saf2theta.thetas.idx > ${output_prefix}_SFS_saf2theta.thetas.print
```
#### Statistics by segments
```
thetaStat do_stat ${output_prefix}_SFS_saf2theta.thetas.idx -outnames ${output_prefix}_SFS_saf2theta.thetas.idx.chrs
```
![2024-10-03_SFS_Chrs_statistics](https://github.com/user-attachments/assets/40c7bbb0-e4f0-43b3-88c8-8f8f67301b2d)


#### Statistics by windows within segments
```
thetaStat do_stat ${output_prefix}_SFS_saf2theta.thetas.idx -win 100000 -step 10000 -outnames ${output_prefix}_SFS_saf2theta.thetas.idx.w100k_s10k # Statistics by window
```
![2024-10-03_SFS_Chrs_win](https://github.com/user-attachments/assets/59b48617-5a3d-48d6-86d4-61c8597a1197)

![2024-10-03_SFS_Chrs_12](https://github.com/user-attachments/assets/68987906-845e-4d9b-8794-e1b7b9019736)
![2024-10-03_SFS_Chrs_34](https://github.com/user-attachments/assets/fc290978-153c-4e34-8249-5c490fe2cb78)
![2024-10-03_SFS_Chrs_56](https://github.com/user-attachments/assets/f4c29fca-a1f4-4aca-b87a-8977dd8bacda)
![2024-10-03_SFS_Chrs_78](https://github.com/user-attachments/assets/9a37358f-03a7-4ee2-88ea-2e331eeec5f0)
![2024-10-03_SFS_Chrs_91011](https://github.com/user-attachments/assets/86c79bf9-10dc-44b2-9988-f8749d7aecba)
![2024-10-03_SFS_Chrs_121314](https://github.com/user-attachments/assets/f3e7c70b-f283-4dd3-a0b7-bf6749c03ef9)

Compare these results with the genome of N. pallida
![Figure 2](https://github.com/user-attachments/assets/0070d6f8-c584-4cf9-8170-39553fb81d4e)

## Heterozygosity
### Individual angsd runs
```
mkdir -p Heterozygosity
while read sample; do
  angsd -GL 2 -doMajorMinor 1 -doGlf 2 -doSaf 1 \
   -doCounts 1 -nThreads $threads -P 30 \
   -minMapQ 30 -minQ 20 -setminDepthInd 2 \
   -remove_bads 1 -uniqueOnly 1 -baq 1 -C 50 \
   -ref $genome_path -anc $genome_path -i $bam_path/${sample}.bam \
   -rf chrs.txt -sites filter_file.txt -out Heterozygosity/${output_prefix}_${sample}_SFS
done; < Sample_list.txt

for i in Heterozygosity/*.saf.idx; do
  echo realSFS $i -fold 1 > Heterozygosity/$(basename $i .saf.idx).est.ml
done
```
![2024-10-03_SFS_Het](https://github.com/user-attachments/assets/6beb0405-0a50-4152-a72d-89228c0d2224)

