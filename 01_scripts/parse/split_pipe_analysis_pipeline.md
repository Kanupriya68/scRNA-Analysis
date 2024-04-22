# Pipeline for running Parse Biosciences kit
* There were 2 sequencing runs, the first run inlcuded sublibrary 1-4, the second included 5-8
* Note each sublibrary must run separately
* Each sublibrary fastq (e.g. for S1_..) consists of ALL samples multiplexed in that given sublibrary

```
# Testing the output for run 1, sublibrary 1
cd /efs/multiomics/parse_pipeline
sudo mkdir test_run_1
sudo mkdir test_run_1/s1_raw
sudo mkdir test_run_1/s1_cat
chmod 777 -R ../parse_pipeline

sudo cp ../parse_run_1/S941R/processed/A1*_R* ./test_run_1/s1_raw
cat s1_raw/A1_S1_L001_R1_001.fastq.gz s1_raw/A1_S1_L002_R1_001.fastq.gz > s1_cat/S1_R1_cat.fastq.gz
cat s1_raw/A1_S1_L001_R2_001.fastq.gz s1_raw/A1_S1_L002_R2_001.fastq.gz > s1_cat/S1_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_1/s1_cat/S1_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_1/s1_cat/S1_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_1/output_s1/ | tee s1_test.log &

```
```
# Sublibrary 2
cd /efs/multiomics/parse_pipeline
sudo mkdir test_run_2
sudo mkdir test_run_2/s2_raw
sudo mkdir test_run_2/s2_cat
sudo chmod 777 -R /efs/parse_pipeline/test_run_2/

sudo cp ../parse_run_1/S941R/processed/B1*_R* ./test_run_2/s2_raw
cat s2_raw/B1_S2_L001_R1_001.fastq.gz s2_raw/B1_S2_L002_R1_001.fastq.gz > s2_cat/S2_R1_cat.fastq.gz
cat s2_raw/B1_S2_L001_R2_001.fastq.gz s2_raw/B1_S2_L002_R2_001.fastq.gz > s2_cat/S2_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_2/s2_cat/S2_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_2/s2_cat/S2_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_2/output_s2/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s2_test_split_samples.log &
```
````
# Sublibrary 3
cd /efs/multiomics/parse_pipeline
sudo mkdir test_run_3
sudo mkdir test_run_3/s3_raw
sudo mkdir test_run_3/s3_cat
sudo chmod 777 -R /efs/parse_pipeline/test_run_3/

sudo cp ../parse_run_1/S941R/processed/C1*_R* ./test_run_3/s3_raw
cat s3_raw/C1_S3_L001_R1_001.fastq.gz s3_raw/C1_S3_L002_R1_001.fastq.gz > s3_cat/S3_R1_cat.fastq.gz
cat s3_raw/C1_S3_L001_R2_001.fastq.gz s3_raw/C1_S3_L002_R2_001.fastq.gz > s3_cat/S3_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_3/s3_cat/S3_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_3/s3_cat/S3_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_3/output_s3/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s3_test_split_samples.log &
````
```
# Sublibrary 4
cd /efs/multiomics/parse_pipeline/
sudo mkdir test_run_4
sudo mkdir test_run_4/s4_raw
sudo mkdir test_run_4/s4_cat
sudo chmod 777 -R test_run_4

sudo cp ../parse_run_1/S941R/processed/D1*_R* ./test_run_4/s4_raw
cat s4_raw/D1_S4_L001_R1_001.fastq.gz s4_raw/D1_S4_L002_R1_001.fastq.gz > s4_cat/S4_R1_cat.fastq.gz
cat s4_raw/D1_S4_L001_R2_001.fastq.gz s4_raw/D1_S4_L002_R2_001.fastq.gz > s4_cat/S4_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_4/s4_cat/S4_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_4/s4_cat/S4_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_4/output_s4/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s4_test_split_samples.log &
````

```
# Sublibrary 5

cd /efs/multiomics/parse_pipeline/
sudo mkdir test_run_5
sudo mkdir test_run_5/s5_raw
sudo mkdir test_run_5/s5_cat
sudo chmod 777 -R test_run_5

sudo cp ../parse_run_2/S943/processed/E1*_R* ./test_run_5/s5_raw
cat s5_raw/E1_S1_L001_R1_001.fastq.gz s5_raw/E1_S1_L002_R1_001.fastq.gz > s5_cat/S5_R1_cat.fastq.gz
cat s5_raw/E1_S1_L001_R2_001.fastq.gz s5_raw/E1_S1_L002_R2_001.fastq.gz > s5_cat/S5_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_5/s5_cat/S5_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_5/s5_cat/S5_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_5/output_s5/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s5_test_split_samples.log &

```

```
# Sublibrary 6
cd /efs/multiomics/parse_pipeline/
sudo mkdir test_run_6
sudo mkdir test_run_6/s6_raw
sudo mkdir test_run_6/s6_cat
sudo chmod 777 -R test_run_6

sudo cp ../parse_run_2/S943/processed/F1*_R* ./test_run_6/s6_raw
cat s6_raw/F1_S2_L001_R1_001.fastq.gz s6_raw/F1_S2_L002_R1_001.fastq.gz > s6_cat/S6_R1_cat.fastq.gz
cat s6_raw/F1_S2_L001_R2_001.fastq.gz s6_raw/F1_S2_L002_R2_001.fastq.gz > s6_cat/S6_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_6/s6_cat/S6_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_6/s6_cat/S6_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_6/output_s6/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s6_test_split_samples.log &
```


```
# Sublibrary 7
cd /efs/multiomics/parse_pipeline/
sudo mkdir test_run_7
sudo mkdir test_run_7/s7_raw
sudo mkdir test_run_7/s7_cat
sudo chmod 777 -R test_run_7

sudo cp ../parse_run_2/S943/processed/G1*_R* ./test_run_7/s7_raw
cat s7_raw/G1_S3_L001_R1_001.fastq.gz s7_raw/G1_S3_L002_R1_001.fastq.gz > s7_cat/S7_R1_cat.fastq.gz
cat s7_raw/G1_S3_L001_R2_001.fastq.gz s7_raw/G1_S3_L002_R2_001.fastq.gz > s7_cat/S7_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_7/s7_cat/S7_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_7/s7_cat/S7_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_7/output_s7/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s7_test_split_samples.log &
```


```
# Sublibrary 8

cd /efs/multiomics/parse_pipeline/
sudo mkdir test_run_8
sudo mkdir test_run_8/s8_raw
sudo mkdir test_run_8/s8_cat
sudo chmod 777 -R test_run_8

sudo cp ../parse_run_2/S943/processed/H1*_R* ./test_run_8/s8_raw
cat s8_raw/H1_S4_L001_R1_001.fastq.gz s8_raw/H1_S4_L002_R1_001.fastq.gz > s8_cat/S8_R1_cat.fastq.gz
cat s8_raw/H1_S4_L001_R2_001.fastq.gz s8_raw/H1_S4_L002_R2_001.fastq.gz > s8_cat/S8_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_8/s8_cat/S8_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_8/s8_cat/S8_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_8/output_s8/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s8_test_split_samples.log &

````
### Combining the sublibraries
```
nohup split-pipe --mode comb --sublibraries test_run_1/output_s1 test_run_2/output_s2 test_run_3/output_s3 test_run_4/output_s4 test_run_5/output_s5 test_run_6/output_s6 test_run_7/output_s7 test_run_8/output_s8 --output_dir /efs/multiomics/parse_pipeline/combined >> combined_log.log &
```
### Transferring to S3
```
sudo aws s3 sync /efs/multiomics/parse_pipeline s3://multiomics-raw/scRNA_pilot_evaluation/parse_passed/split-pipe-outputs/
```
### Syncing Seurat outputs to S3 (10/04/2024)
```
sudo aws s3 sync /efs/multiomics/git/multiomics_scRNA_parse_evaluation/00_data/parse/seurat_processing s3://multiomics-raw/scRNA_pilot_evaluation/parse_passed/seurat/
```


# Novogene pipeline

## Sublibrary 1 - run on 12/04/2024. Re-run 22/04/2024
````
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s1
sudo mkdir s1/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s1/

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID1/PARSEVALID1_EKDL240001993-1A_222V7CLT4_L1_1.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID1/PARSEVALID1_EKDL240001993-1A_222V7CLT4_L2_1.fq.gz > combined/S1_R1_cat.fastq.gz

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID1/PARSEVALID1_EKDL240001993-1A_222V7CLT4_L1_2.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID1/PARSEVALID1_EKDL240001993-1A_222V7CLT4_L2_2.fq.gz > combined/S1_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s1/combined/S1_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s1/combined/S1_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s1/output_s1/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s1_output.log &

````

## Sublibrary 2 - run on 15/04/2024. Re-run 22/04/2024
````
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s2
sudo mkdir s2/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s2/

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID2/PARSEVALID2_EKDL240001993-1A_222V7CLT4_L1_1.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID2/PARSEVALID2_EKDL240001993-1A_222V7CLT4_L2_1.fq.gz > combined/S2_R1_cat.fastq.gz

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID2/PARSEVALID2_EKDL240001993-1A_222V7CLT4_L1_2.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID2/PARSEVALID2_EKDL240001993-1A_222V7CLT4_L2_2.fq.gz > combined/S2_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s2/combined/S2_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s2/combined/S2_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s2/output_s2/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12  >> s2_output.log &

````

## Sublibrary 3 - run on 15/04/2024. Re-run 22/04/2024
````
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s3
sudo mkdir s3/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s3/

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID3/PARSEVALID3_EKDL240001993-1A_222V7CLT4_L1_1.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID3/PARSEVALID3_EKDL240001993-1A_222V7CLT4_L2_1.fq.gz > combined/S3_R1_cat.fastq.gz

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID3/PARSEVALID3_EKDL240001993-1A_222V7CLT4_L1_2.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID3/PARSEVALID3_EKDL240001993-1A_222V7CLT4_L2_2.fq.gz > combined/S3_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s3/combined/S3_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s3/combined/S3_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s3/output_s3/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s3_output.log &

````

## Sublibrary 4 - run on 16/04/2024. Not yet re-run
```
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s4
sudo mkdir s4/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s4/

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID4/PARSEVALID4_EKDL240001993-1A_222V7CLT4_L1_1.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID4/PARSEVALID4_EKDL240001993-1A_222V7CLT4_L2_1.fq.gz > combined/S4_R1_cat.fastq.gz

cat /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID4/PARSEVALID4_EKDL240001993-1A_222V7CLT4_L1_2.fq.gz /efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID4/PARSEVALID4_EKDL240001993-1A_222V7CLT4_L2_2.fq.gz > combined/S4_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s4/combined/S4_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s4/combined/S4_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s4/output_s4/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s4_output.log &
```

## Sublibrary 5 - run on 16/04/2024. Not yet re-run
```
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s5
sudo mkdir s5/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s5/

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L2_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_222V7CLT4_L3_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_222V7CLT4_L4_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L6_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L7_1.fq.gz > combined/S5_R1_cat.fastq.gz

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L2_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_222V7CLT4_L3_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_222V7CLT4_L4_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L6_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID5/PARSEVALID5_EKDL240001994-1A_22375FLT4_L7_2.fq.gz > combined/S5_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s5/combined/S5_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s5/combined/S5_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s5/output_s5/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s5_output.log &

```

## Sublibrary 6 - run on 16/04/2024. Not yet re-run
```
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s6
sudo mkdir s6/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s6/

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L2_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_222V7CLT4_L3_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_222V7CLT4_L4_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L6_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L7_1.fq.gz > combined/S6_R1_cat.fastq.gz

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L2_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_222V7CLT4_L3_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_222V7CLT4_L4_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L6_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID6/PARSEVALID6_EKDL240001994-1A_22375FLT4_L7_2.fq.gz > combined/S6_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s6/combined/S6_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s6/combined/S6_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s6/output_s6/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s6_output.log &

```

## Sublibrary 7 - run on 19/04/2024. Not yet re-run
```
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s7
sudo mkdir s7/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s7/

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L2_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_222V7CLT4_L3_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_222V7CLT4_L4_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L6_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L7_1.fq.gz > combined/S7_R1_cat.fastq.gz

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L2_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_222V7CLT4_L3_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_222V7CLT4_L4_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L6_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_02/01.RawData/PARSEVALID7/PARSEVALID7_EKDL240001994-1A_22375FLT4_L7_2.fq.gz > combined/S7_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s7/combined/S7_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s7/combined/S7_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s7/output_s7/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s7_output.log &

```

## Sublibrary 8 - run on 19/04/2024. Not yet re-run
```
cd /efs/multiomics/parse_pipeline/novogene
sudo mkdir s8
sudo mkdir s8/combined
sudo chmod 777 -R /efs/multiomics/parse_pipeline/novogene
cd /efs/multiomics/parse_pipeline/novogene/s8/

at \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L2_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_222V7CLT4_L3_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_222V7CLT4_L4_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L6_1.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L7_1.fq.gz > combined/S8_R1_cat.fastq.gz

cat \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L2_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_222V7CLT4_L3_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_222V7CLT4_L4_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L6_2.fq.gz \
/efs/multiomics/parse_novogene/raw/X204SC24021331-Z01-F001_01/01.RawData/PARSEVALID8/PARSEVALID8_EKDL240001994-1A_22375FLT4_L7_2.fq.gz > combined/S8_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/novogene/s8/combined/S8_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/novogene/s8/combined/S8_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/novogene/s8/output_s8/ --sample 1b A1-A5 --sample 2b A6-A10 --sample 3b A11-B3 --sample 3c B4-B8 --sample 3d B9-B12 --sample 4b C1-C4 --sample 4c C5-C8 --sample 4d C9-C12 --sample 5b D1-D4 --sample 5c D5-D8 --sample 5d D9-D12 >> s8_output.log &
````

## Combined - run on 22/04/2024. Not yet re-run

```
nohup split-pipe --mode comb --sublibraries s1/output_s1 s2/output_s2 s3/output_s3 s4/output_s4 s5/output_s5 s6/output_s6 s7/output_s7 s8/output_s8 --output_dir /efs/multiomics/parse_pipeline/novogene/combined >> combined_log.log &
```




