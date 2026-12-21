# Biological input data

The study identifies [NCBI BioProject PRJNA1445062](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1445062) as the source of the zebrafish ventricular sequencing data. DPI means days post injury.

The entry point reads existing Alevin quantification directories. It does not download or quantify reads. Copy each complete Alevin directory, preserving its barcode, feature and matrix files. The required paths relative to the repository root are listed below.

- data/raw/zebrafish/7DPI/alevin/quants_mat.gz
- data/raw/zebrafish/13DPI/alevin/quants_mat.gz
- data/raw/zebrafish/21DPI/alevin/quants_mat.gz

Confirm sample identities from the original metadata before assigning folders. FASTQ files alone cannot be used as these inputs. The mapping from accessions to directories, reference build, quantification commands and access to the exact processed matrices remain to be documented.

Script 01 labels cells by time point, merges samples, computes mitochondrial percentages using the ^mt- pattern, retains cells with more than 50 detected genes and applies CLR normalization with margin 1.
