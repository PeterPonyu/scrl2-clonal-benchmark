# Storm et al. (GSE200610): eligibility against protocol section 2.3

Checked December 2 against the public GEO expression archive and the journal’s supplementary PDF and tables. The screen preceded all entrant scoring.

## What GEO deposits

`GSE200610_RAW.tar` is 81,960,960 bytes and contains 14 `csv.gz` files, matching the series file list. Each file is a gene-by-cell count matrix. The first column is a GRCh38 gene name (`premRNAGRCH38-…`). The remaining columns are cell identifiers. There is no second table.

Cell counts, from the number of commas on the header line:

| File | Cells |
|---|---:|
| GSM6038985 Vmcells G1 | 4,378 |
| GSM6038986 Vmcells G1 | 3,788 |
| GSM6038987 rat SD15 Nuc G1 | 636 |
| GSM6038988 rat SD8 Nuc G2 | 114 |
| GSM6038989 SD no12 G1 | 446 |
| GSM6038990 SD no13 G1 | 1,235 |
| GSM6038991 SD no4 G2 | 636 |
| GSM6038992 SD no6 G2 | 1,601 |
| GSM6038993 Nude no12 Gr1 | 1,641 |
| GSM6038994 Nude no15 Gr1 | 1,598 |
| GSM6038995 Nude no6 Gr1 | 2,083 |
| GSM6038996 Nude no1 Gr2 | 1,272 |
| GSM6038997 Nude no3 Gr2 | 844 |
| GSM6038998 Nude no4 Gr2 | 2,308 |

Sample names mark a barcode library (`BC`), a group (`G1`/`G2` or `Gr1`/`Gr2`), and a host (rat or nude mouse). Those labels are in the file name, not in a per-cell annotation.

## Section 2.3

1. A public expression matrix exists. Clone labels and a cell annotation do not. The supplement has no column or companion file for clone, lineage barcode, cell type, or time.
2. End states are not named, so two end states cannot be established.
3. Early-to-late clones cannot be counted. The requirement of at least 50 qualifying clones is not met by this deposit.

GSE200610, as deposited, is not an eligible tier-1 dataset. This does not say the study lacks clones in some other file. It says this archive does not contain the links the protocol requires, so no method is scored on it.

## Journal supplementary materials

The BioStudies record for PMC11488568 lists a seven-page figure supplement and a 202,713-byte archive of Tables S1–S3. The PDF gives barcode-detection and clone statistics in Fig. S3. The tables contain transcription-factor/target associations (S1), gene-set enrichment (S2) and summary frequencies of clone potency by sample (S3). Inspection of the CSV headers and workbook gives no table joining the expression cell identifiers to clone labels and terminal states. The 14 GEO matrices and these journal materials leave eligibility unresolved at the per-cell linkage step. The 506 matched progenitors reported by the authors cannot be counted as protocol-eligible clones from those files. [BioStudies inventory](https://www.ebi.ac.uk/biostudies/studies/S-EPMC11488568) · [Published tables](https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/568/S-EPMC11488568/Files/sciadv.adn3057_tables_s1_to_s3.zip) · [Published supplement](https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/568/S-EPMC11488568/Files/sciadv.adn3057_sm.pdf)

The table archive has SHA-256 `449e8e4ecf70206ef6941a62e2c1fab4b43470a8f8d622ef30f891740e2624fb`. The PDF has SHA-256 `e8ada59e60fb15c768bf98158fe983057d9f4ee3a1ca8d41ee1bb4919d5f94c8`.
