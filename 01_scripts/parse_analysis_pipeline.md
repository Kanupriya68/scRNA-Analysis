## This is where the pipeline for processing the sequences obtained using the parse biosciences kit will go
* There were 2 sequencing runs, the first run inlcuded sublibrary 1-4, the second included 5-8
* Note each sublibrary must run separately
* Each sublibrary fastq (e.g. for S1_..) consists of ALL samples multiplexed in that given sublibrary

```
# Testing the output for sublibrary 1
cd /efs/multiomics/parse_pipeline
sudo mkdir test_run_1
sudo mkdir test_run_1/s1_raw
sudo mkdir test_run_1/s1_cat
chmod 777 -R ../parse_pipeline


sudo cp ../parse_run_1/S941R/processed/A1*_R* ./test_run_1/s1_raw
cat s1_raw/A1_S1_L001_R1_001.fastq.gz s1_raw/A1_S1_L002_R1_001.fastq.gz > s1_cat/S1_R1_cat.fastq.gz
cat s1_raw/A1_S1_L001_R2_001.fastq.gz s1_raw/A1_S1_L002_R2_001.fastq.gz > s1_cat/S1_R2_cat.fastq.gz

nohup /efs/share/parse/1.1.2/ParseBiosciences-Pipeline.1.1.2/split-pipe --mode all --chemistry v2 --genome_dir /efs/share/referenceData/parse/processed/hg38/ --fq1 /efs/multiomics/parse_pipeline/test_run_1/s1_cat/S1_R1_cat.fastq.gz --fq2 /efs/multiomics/parse_pipeline/test_run_1/s1_cat/S1_R2_cat.fastq.gz --output_dir /efs/multiomics/parse_pipeline/test_run_1/output_s1/ | tee s1_test.log &
