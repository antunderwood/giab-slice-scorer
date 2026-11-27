# GLOSSARY

Project glossary. Agents and humans use these words with exactly these meanings. When a term is ambiguous in conversation, resolve it here first; add new terms as they are agreed (`bio-scope` and `bio-explore` maintain this file). Keep the groups that apply to this project and delete the rest.

## Project

- **Project goal:** Compare a query call set to the HG002 GRCh38 v4.2.1 truth with hap.py and report SNV and INDEL precision, recall and F1
- **Reference:** _see .bio-skills.yaml_

## Samples and design (any data type)

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| Subject | The individual organism or donor | Sample |
| Sample | A biological specimen taken from a subject at one time and site | Library |
| Condition | The factor or treatment being compared | Batch |
| Batch | A technical grouping (date, lane, plate, operator, kit lot) | Condition |
| Replicate (biological) | Independent samples under one condition | Technical replicate |
| Replicate (technical) | Repeated measurement of one sample | Biological replicate |
| Unit of replication | The independent unit tests are made at (donor, animal, culture) | Cell, read |
| Feature | One measured thing (gene, peak, protein, taxon) | Sample |

## Coordinates and genomics (if applicable)

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| Position | 1-based, as in VCF POS; internally converted to 0-based by pysam | 0-based offset |
| Interval | 0-based half-open `[start, end)`, non-empty, as `truth_compare.region.Interval` (BED convention) | Raw tuples |
| Depth | Reads covering one base | Coverage |
| Coverage | Fraction of target bases at or above a depth threshold | Depth |
| Gene | Annotation gene ID (stable ID with version) | Transcript, gene symbol |
| Transcript | Annotation transcript ID | Gene |
| Variant | A difference from the reference at a locus | Allele, genotype |
| Allele | One version of a locus (REF or one ALT) | Variant |
| Genotype | Alleles carried by one sample at one locus | Variant |

## Analysis

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| Count | Raw integer counts assigned to a feature (reads, UMIs, spectral counts) | Normalised value |
| Normalised value | _state method, e.g. size-factor normalised counts_ | Count, TPM |
| Significant | _state test, correction and threshold, e.g. BH adjusted p < 0.05_ | Nominal p < 0.05 |

## Benchmarking

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| Truth set | GIAB HG002 v4.2.1 benchmark VCF (here a chr20 slice) | Query |
| Query | The caller VCF being evaluated | Truth set |
| Confident region | Benchmark BED intervals where the truth set is considered complete | Truth window |
| Truth window | [min POS - 1, max(POS + len(REF) - 1)) (0-based half-open) over PASS or unfiltered (FILTER '.') truth records per contig, derived from the file | Confident region |
| Evaluation region | Truth window intersected with the confident region; all metrics are for this | Whole chromosome |
| TP / FP / FN | hap.py outcomes within the evaluation region | Raw record counts |
| Query unknown (query_unk) | Query calls not assessed by hap.py, chiefly those outside the evaluation region (hap.py QUERY.UNK) | False positive |
| fp_gt | False positives with the same alleles as a truth record but another genotype (hap.py FP.gt, BK am); a subset of query_fp, and the same record is also a truth FN. A partial match of a 1/2 truth record is a plain FP, not fp_gt | Allele-level FP |
| F1 | Harmonic mean of precision and recall; 0 when exactly one of them is NA, NA when both are | Accuracy |
| Recall | TP / (TP + FN) in the evaluation region; NA when truth has no variants of the type | Precision |
| Precision | TP / (TP + FP) in the evaluation region, TP counted on the query side; NA when the query has no assessed calls of the type | Recall |
