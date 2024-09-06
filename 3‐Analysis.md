## Principal Component Analysis
```
threads=30

pcangsd -b ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt.beagle.gz -t $threads -o ${output_prefix}_0.05_LDpruned_Callable_RepeatFilt
```
![2024-09-09_PCA](https://github.com/user-attachments/assets/c67900b4-c3ff-49f8-aabf-30c846c0fc4b)

## Site Frequency Spectrum
```
zcat ${output_prefix}.beagle.gz \
| sed '1d' \
| cut -f1 \
| sed 's/scf_/scf/' \
| sed 's/_/\t/' \
| sed 's/scf/scf_/' > ${output_prefix}.sites
angsd sites index ${output_prefix}.sites
realSFS ${output_prefix}.saf.idx -sites ${output_prefix}.sites -P $threads -fold 1 -seed 1 > ${output_prefix}.sfs
```
Plot in R
```
s <- scan('${output_prefix}.sfs')
s <- s[-c(1,length(s))]
s <- s/sum(s)
pdf("${output_prefix}_SFS-plot.pdf")
barplot(s,names=1:length(s), main = "SFS")
dev.off()
```

