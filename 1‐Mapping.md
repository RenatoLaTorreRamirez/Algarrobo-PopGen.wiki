## Samples
![2024-10-03_MapSamples](https://github.com/user-attachments/assets/34efcd96-ac04-4e08-8bcf-67f93c14a8bf)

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
cat $paleomix_output/*.summary \
| awk '$2 == "*" && $3 == "*"' > temp
c=1
while read sample; do
  if [ "$c" == 1 ]; then
    printf "Sample\t";
    grep -w $sample temp \
    | cut -f4 | tr '\n' '\t' \
    | sed '$s/\t$/\n/';
    let c=c+1;
  fi;
  printf "$sample\t";
  grep -w $sample temp \
  | cut -f5 \
  | tr '\n' '\t' \
  | sed '$s/\t$/\n/';
done < <(cut -f1 temp | sort | uniq) > Overview_$(basename $paleomix_output).tsv
```
![2024-09-11_MappingOverview](https://github.com/user-attachments/assets/715d5bf7-9d99-4ebc-8712-dbddf038fef8)

