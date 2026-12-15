# Analytical drift in LLM-assisted RNA-seq analysis
## A controlled comparison of system-prompt constraints

Xiyue Yu, Xin Zhang and Hui Yang

This research archive contains the prompts, recorded outcomes and analysis utilities for 14 Sheffield astrocyte sessions and six GSE114517 sessions. Twelve and four sessions respectively produced results. Failed runs are retained in the session log and excluded from the overlap matrices.

## Run from the repository root

Use Python 3.12 in a clean virtual environment. The first command uses only the standard library. The pinned dependencies describe the local verification environment, not the historical agent environments.

```sh
python scripts/check_records.py
python -m pip install -r requirements.txt
python scripts/plot_summary.py
```

The check verifies file integrity, session totals, up/down counts, agreement with the Figure 1 table, matrix labels, symmetry and diagonals. It cannot validate individual gene calls. The last command writes Figure1_repeated_runs.png in the working directory. It uses rounded Jaccard values, so labels may differ at rounding boundaries. The original TIFFs are in figures/.

## Contents and interpretation

- prompts/ contains Supplementary Files 1 and 2. These texts document the experimental inputs. Baseline had no study system prompt. Some v2.1 follow-up wording was reconstructed as described in the paper.
- results/ contains Supplementary Files 4 and 4b and Figure1_data.csv. File 4b contains two separate CSV blocks. The primary matrix compares significant sets. Replication overlaps use genes tested in both sessions. An unsuccessful session has no DEG estimate.
- scripts/ contains the original Python reference analyses (Files 3 and 3b). The plotting code has been adapted for portable paths. The summary plot and consistency checker were added during repository preparation with AI assistance.
- data/README.md describes access and exclusions. No individual-level inputs, historical chat transcripts or complete collection of per-session programs and gene-level results are distributed.

## Reference analysis with authorized Sheffield inputs

Create an empty output directory. Substitute the two local paths below.

```sh
mkdir output
python scripts/Supplementary_File_3_reference_analysis.py INPUT/pseudobulk_ASC_ODC_OPC.csv INPUT/multiome_metadata_type.csv output
python scripts/Supplementary_File_3b_robust_check.py INPUT/pseudobulk_ASC_ODC_OPC.csv INPUT/multiome_metadata_type.csv ASC
```

For 45 ALS and 23 control samples, the 20% nonzero filter retains 28,439 genes (246 OLS and 280 moderated discoveries). The 23-sample nonzero filter retains 26,196 genes (280 and 308 respectively). BH threshold 0.05. File 3b reports 280 versus 267 under the 20% filter. Its robust implementation is an approximation without independent R validation.

## Original plotting workflow

To regenerate both panels of Figure 1 and the scatter plots in Figure 2 from full tables, run the following in an empty working directory with the repository script path adjusted.

```sh
python REPO/scripts/make_figures.py TABLE_DIRECTORY
```

Supply one CSV per successful primary session named by session ID (for example Baseline-01.csv). See the S mapping in the script for the twelve file names, coefficient scales and adjusted P-value headers. Each table must also contain gene and P.Value. This workflow requires external results. Figure 2 cannot be recovered from the summary tables alone.

## Reuse

Cite the study and version used. No additional reuse license is granted by this archive. Third-party data remain subject to their original terms.
