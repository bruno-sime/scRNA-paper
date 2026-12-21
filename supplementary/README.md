# Supplementary analyses

The three original R scripts are separate from RUN_ALL.R. Use a dedicated working directory. The primary workflow writes different objects under the same filenames. Running these scripts on the primary results would change the reference partition and the meaning of cluster numbers.

## Required inputs

Place the historical objects in outputs/rds/ in an isolated copy of this repository. They are not included in this update. Verify their SHA-256 digests from the repository root with `shasum -a 256 -c supplementary/inputs.sha256`.

| Object | Cells | Clusters | Use |
|---|---:|---:|---|
| baseline.rds | 9,710 | 27 | All three scripts |
| loose.rds | 411 | 6 | Diagnostics and matched reclustering |

The archived diagnostic table matches all 411 loose barcodes and their historical baseline labels. The matched analysis reclusters these 411 cells into four groups. The historical loose partition has six groups. Both baseline runs used resolution 0.8. The primary code reconstructs a count-based branch, whereas the earlier code uses the preprocessed object directly. The exact cause of the 27 versus 28 difference has not been established.

QC v2 additionally needs the three original Alevin directories in [the documented layout](../data/README.md). The processed Seurat objects cannot replace these unfiltered inputs. Check the corresponding session records for package versions, including Seurat, SeuratObject, Matrix, cluster, mclust, DropletUtils and S4Vectors. The QC script now explicitly calls SeuratWrappers::ReadAlevin. Install tximport and fishpond for import.

## Commands

Run from the root of the isolated copy after checking the inputs. Existing outputs at the following destinations can be overwritten.

~~~sh
Rscript supplementary/review_diagnostics.R
Rscript supplementary/12_reclustering_comparison.R
Rscript supplementary/13_qc_sensitivity_cellcalling_v2.R
~~~

- outputs/reviewer_diagnostics corresponds to diagnostics/.
- outputs/reviewer_reclustering corresponds to the files without the qc_v2_ prefix in qc_sensitivity/.
- outputs/reviewer_qc_cellcalling_v2 corresponds to the qc_v2_ files in qc_sensitivity/. The archived classification CSV is gzip-compressed and the session file has been renamed qc_v2_session_info.txt.

The archived outputs were compared with the server copies. The scripts were syntax-checked without rerunning the analyses.
