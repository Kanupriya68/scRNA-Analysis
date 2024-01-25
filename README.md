# Multiomics scRNA Parse evaluation
Analysis of scRNA sequencing data obtained using the Parse Biosciences index kit.


---
## Data transfer: Size: 55G

```
sudo mkdir /efs/multiomics
sudo chmod 777 -R /efs/multiomics/

cd /efs/multiomics

sftp -o port=51515 brc01481@sheba-ext.genetics.kcl.ac.uk

sudo aws s3 cp --recursive /efs/multiomics/S935 s3://multiomics-raw


`
