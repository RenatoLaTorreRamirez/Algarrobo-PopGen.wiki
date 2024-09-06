## Genotype likelihood and SNP estimation
```
full_path="/full/path/"
find $paleomix_output/*.bam | sed 's(^("$full_path"(' > $(basename $paleomix_output).bamfilelist
```
With this overview, remove samples with low mapping rate (9 from Pomac dataset). Closely related samples based on a later analysis also removed (2 from Pomac dataset).
```
threads=30
reference="/path/to/reference"

angsd -b $(basename $paleomix_output).bamfilelist -GL 2 -doMajorMinor 1 -doGlf 2 -doPlink 2 -doPost 1 -doCounts 1 -nThreads $threads -out angsd_output -SNP_pval 1e-6 -doGeno 20 -doSaf 1 -doMaf 3 -minMapQ 30 -minQ 20 -geno_minDepth 2 -setMinDepthInd 2 -minInd 42 -remove_bads 1 -uniqueOnly 1 -postCutoff 0.95 -baq 1 -C 50 -ref $reference -anc $reference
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
