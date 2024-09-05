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
reference_name="Neltuma_pallida"
paleomix_output="/path/to/paleomix_output"

printf "Code\tseq_reads_pairs\tseq_collapsed\tseq_retained_reads\tseq_retained_nts\tseq_retained_length\thits_raw_$reference_name\thits_clonality_$reference_name\thits_unique_$reference_name\thits_coverage_$reference_name\thits_length_$reference_name\n" > Mapping_overview_$reference_name.tsv
cat $paleomix_output/*.summary | awk '$2 == "*" && $3 == "*"' > temp_$reference_name

grep "seq_reads_pairs" temp_$reference_name | awk '{print $1 "\t" $5}' >> Mapping_overview_$reference_name.tsv

cat GPAO_temp/summaries | grep -P "seq_collapsed\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/2-seq_collapsed.txt
cat GPAO_temp/summaries | grep -P "seq_retained_reads\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/3-seq_retained_reads.txt
cat GPAO_temp/summaries | grep -P "seq_retained_nts\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/3-seq_retained_nts.txt
cat GPAO_temp/summaries | grep -P "seq_retained_length\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/3-seq_retained_length.txt
cat GPAO_temp/summaries | grep -P "hits_raw\(Neltuma_pallida\)\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/4-hits_raw_NP.txt
cat GPAO_temp/summaries | grep -P "hits_clonality\(Neltuma_pallida\)\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/5-hits_clonality_NP.txt
cat GPAO_temp/summaries | grep -P "hits_unique\(Neltuma_pallida\)\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/6-hits_unique_NP.txt
cat GPAO_temp/summaries | grep -P "hits_coverage\(Neltuma_pallida\)\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/7-hits_coverage_NP.txt
cat GPAO_temp/summaries | grep -P "hits_length\(Neltuma_pallida\)\t" | awk '{print $1 "\t" $5}' | cut -f2 > GPAO_temp/8-hits_length_NP.txt

cat temp | cut -f1 | sort | uniq
```
