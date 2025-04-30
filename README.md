# Multiomics scRNA Parse evaluation
Analysis of scRNA sequencing data obtained using the Parse Biosciences index kit.


---
## Data transfer: 10X data - 55G (25/01/2024)
* Data download code for 10X data
* Note this required a temporary password, and was transferred to the AWS s3 bucket (multiomics-raw) on the 25/01/2024
* This was performed at the KCL facility
```
sudo mkdir /efs/multiomics
sudo chmod 777 -R /efs/multiomics/

cd /efs/multiomics

sftp -o port=51515 brc01481@sheba-ext.genetics.kcl.ac.uk

get -r *

sudo aws s3 cp --recursive /efs/multiomics/S935 s3://multiomics-raw/scRNA_pilot_evaluation/10x
```
---
## Data transfer: Parse data
* Initial Parse data was run in the King's genomics facility, however they stated that Q30 scores were low (base-calling confidence level) due to a suspected over-clustering during sequencing
* This data is being re-run with Novogene (as of 30/01/2024), using a different flow-cell technology that will likely not cause over-clustering due to a well-based technology flow cell
* Low quality run is being run again by KCL on another chip. Data from the previous run is still going to be transferred.
* Second sequencing run (130G, gained data on 08/02/2024), passed QC from the sequencing facility
* Run 2 data was recieved on 21/02/2024

## Parse data, failed run 1: Size 116G (02/02/2024)
```
sudo mkdir /efs/multiomics/parse_failed_run
sudo chmod 777 -R /efs/multiomics/parse_failed_run

cd /efs/multiomics/parse_failed_run

sftp -o port=51515 brc01487@sheba-ext.genetics.kcl.ac.uk

get -r *

sudo aws s3 cp --recursive /efs/multiomics/parse_failed_run/S941 s3://multiomics-raw/scRNA_pilot_evaluation/parse_failed

```

## Parse data, successful run 1: Size 130G (08/02/2024)
```
sudo mkdir /efs/multiomics/parse_run_1
sudo chmod 777 -R /efs/multiomics/parse_run_1

cd /efs/multiomics/parse_run_1

sftp -o port=51515 brc01491@sheba-ext.genetics.kcl.ac.uk

get -r *

sudo aws s3 cp --recursive /efs/multiomics/parse_run_1 s3://multiomics-raw/scRNA_pilot_evaluation/parse_passed

```

## Parse data, successful run 2: Size: 135G (21/02/2024)
```
sudo mkdir /efs/multiomics/parse_run_2
sudo chmod 777 -R /efs/multiomics/parse_run_2

cd /efs/multiomics/parse_run_2

sftp -o port=51515 brc01495@sheba-ext.genetics.kcl.ac.uk

get -r *

sudo aws s3 cp --recursive /efs/multiomics/parse_run_2 s3://multiomics-raw/scRNA_pilot_evaluation/parse_passed

```
## Parse data, Novogene supplier: Size: 300G (28/02/2024)
```
sudo mkdir /efs/multiomics/parse_novogene
sudo mkdir /efs/multiomics/parse_novogene/raw
sudo chmod 777 -R /efs/multiomics/parse_novogene

cd /efs/multiomics/parse_novogene/raw

wget https://objectstorage.uk-london-1.oraclecloud.com/p/bgGHyK0LqvSH2_N0uKz_A-jutKBpz87W1THPxoFw4dpqDNwjgweNtZEFwgR_-yTI/n/cnyr09qj8zbo/b/england-data/o/out/CP2024020700011/X204SC24021331-Z01-F001/MD5.txt
wget https://objectstorage.uk-london-1.oraclecloud.com/p/bgGHyK0LqvSH2_N0uKz_A-jutKBpz87W1THPxoFw4dpqDNwjgweNtZEFwgR_-yTI/n/cnyr09qj8zbo/b/england-data/o/out/CP2024020700011/X204SC24021331-Z01-F001/Readme.html
wget https://objectstorage.uk-london-1.oraclecloud.com/p/bgGHyK0LqvSH2_N0uKz_A-jutKBpz87W1THPxoFw4dpqDNwjgweNtZEFwgR_-yTI/n/cnyr09qj8zbo/b/england-data/o/out/CP2024020700011/X204SC24021331-Z01-F001/X204SC24021331-Z01-F001_01.tar
wget https://objectstorage.uk-london-1.oraclecloud.com/p/bgGHyK0LqvSH2_N0uKz_A-jutKBpz87W1THPxoFw4dpqDNwjgweNtZEFwgR_-yTI/n/cnyr09qj8zbo/b/england-data/o/out/CP2024020700011/X204SC24021331-Z01-F001/X204SC24021331-Z01-F001_02.tar
wget https://objectstorage.uk-london-1.oraclecloud.com/p/bgGHyK0LqvSH2_N0uKz_A-jutKBpz87W1THPxoFw4dpqDNwjgweNtZEFwgR_-yTI/n/cnyr09qj8zbo/b/england-data/o/out/CP2024020700011/X204SC24021331-Z01-F001/checkSize.xls

sudo aws s3 cp --recursive /efs/multiomics/parse_novogene/raw s3://multiomics-raw/scRNA_pilot_evaluation/parse_novogene

```

## Sync Seurat outputs with S3 - Last done 29/04/2024
```
sudo aws s3 sync /efs/multiomics/git/multiomics_scRNA_parse_evaluation/00_data s3://multiomics-raw/scRNA_pilot_evaluation/seurat_outputs --delete

```

---
## Notes:
* This is performed on the multi-omics project to assess the performance of the Parse biosciences indexing kit
* There is a DAP, but is not yet signed off
* Parse data was additionally run using NovoGene as a supplier
