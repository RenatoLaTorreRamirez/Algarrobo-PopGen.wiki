## Read preprocess and mapping
### Create yaml configuration file
Paleomix needs a yaml file with the options and the names/paths of each sample at the bottom. Since the last part can be difficult to input manually, prepare a text file with the paths (paths.txt) and other with the names (names.txt).  
For samples with more than a pair of sequencing files, this won't help much.
```
while read line; do
  printf "# $line\n$line:\n  $line:\n    23014Arb_$(echo "$line" | sed "s/Alg//"):\n      HKYLJDSX7_4: $(echo "$line" | sed "s/Alg/23014Arb_/" \
  | sed 's/$/_/' \
  | grep -Ff - paths.txt)\n\n" \
  | sed "s/R1/R{Pair}/";
done < names.txt > InputSamples.txt
```
Add paths and configuration to makefile.yaml
### Check the adapter sequences
Pick a random sample to check that the adapters sequences for input in AdapterRemoval within Paleomix are correct.
```
reads1="/path/to/reads1"
reads2="/path/to/reads2"

AdapterRemoval --identify-adapters --file1 $reads1 --file2 $reads2 --adapter1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG --adapter2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTNNNNNNNNGTGTAGATCTCGGTGGTCGCCGTATCATT
```
Modify the sequence based on the output. Pay attention to the number of "Ns" corresponding to the barcode. Rerun and check that it looks right for both reads.  
### Paleomix run
```
threads1=80 #Modify based on system availability
threads2=12
picard_path="/path/to/Picard"

conda activate /data/bigdata/vanessab/paleomix #Latest version

mkdir paleomix_output
cd paleomix_output
paleomix bam_pipeline run --max-threads $threads1 --bwa-max-threads $threads2--adapterremoval-max-threads $threads2 --validation partial --jar-root $picard_path makefile.yaml
```
### Get an overview of the alignment
```
paleomix_output="/path/to/paleomix_output"
cat $paleomix_output/*.summary | awk '$2 == "*" && $3 == "*"' > temp
c=1
while read sample; do
  if [ "$c" == 1 ]; then
    printf "Sample\t";
    grep -w $sample temp | cut -f4 | tr '\n' '\t' | sed '$s/\t$/\n/';
    let c=c+1;
  fi;
  printf "$sample\t";
  grep -w $sample temp | cut -f5 | tr '\n' '\t' | sed '$s/\t$/\n/';
done < <(cut -f1 temp | sort | uniq) > Overview_$(basename $paleomix_output).tsv
```
### Genotype likelihood and SNP estimation
```
full_path="/full/path/"
find $paleomix_output/*.bam | sed 's(^("$full_path"(' > $(basename $paleomix_output).bamfilelist
```
With this overview, remove samples with low mapping rate (9 from Pomac dataset). Closely related samples based on a later analysis also removed (2 from Pomac dataset).
```
threads=30
reference="/path/to/reference"

angsd -b $(basename $paleomix_output).bamfilelist -GL 2 -doMajorMinor 1 -doGlf 2 -doPlink 2 -doPost 1 -doCounts 1 -nThreads $threads -out angsd_output -SNP_pval 1e-6 -doGeno 20 -doSaf 1 -doMaf 3 -minMapQ 30 -minQ 20 -geno_minDepth 2 -setMinDepthInd 2 -minInd 42 -remove_bads 1 -uniqueOnly 1 -postCutoff 0.95 -baq 1 -C 50 -ref $reference -anc $reference
# minInd = half of the total, if below the value sites are not considered (after depth filter)
# GL = genotype likelihood method, 2 is GATK
# doMajorMinor = Infer major and minor alleles, 1 is based on GLs
# doGlf = output log genotype likelihoods, 2 is beagle GL format
# SNP_pval = test polymorphic sites and output the ones with LRT of minimum 24 (pvalue < 1e-6)
# doMaf = estimate allele frequencies, 3 = 1 + 2, known major and minor, and known major and unknown minor. Based on GLs
# minQ = remove bases with qscore < minQ
# geno_minDepth = call genotypes if the depth is at least 2 for a given individual
# setMinDepthInd = discard individual if sequencing depth is below 2 for a site
# remove_bads = remove reads with a flag above 255
# uniqueOnly = remove reads that have multiple best hits
# postCutoff = retain genotypes if their posterior prob is above 0.95
# baq = perform baq computation
# C = adjust mapQ for excessive mismatches
```

