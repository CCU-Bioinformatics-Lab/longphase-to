# Benchmark results

We evaluated LongPhase-TO on 75 dilution mixtures from seven cancer cell lines (HG008, COLO829, H1437, H2009, HCC1395, HCC1937 and HCC1954), with nine Oxford Nanopore and six PacBio HiFi datasets. Figures and numbers are from the latest version of the manuscript ([Citation](../README.md#citation)), where the Supplementary Tables give the results for each dataset.

- [Phasing and LOH detection](#phasing-and-loh-detection)
- [Somatic variant recalibration](#somatic-variant-recalibration)
- [Tumor DNA fraction, ploidy and copy number](#tumor-dna-fraction-ploidy-and-copy-number)

## Phasing and LOH detection

![Phasing accuracy, phase block length and LOH calls](../images/benchmark/figure2.png)

**(a)** Switch error rate and phase-correct N50 for HapCUT2, WhatsHap, LongPhase and LongPhase-TO in five HG008 nanopore mixtures, scored against germline SNVs phased from the GIAB HG008-N assembly. Phase-correct N50 splits blocks at every switch error. **(b)** Raw phase block N50 in eight datasets from six cell lines; numbers give the ratio of the LongPhase-TO N50 to the highest N50 among the other three tools. **(c)** LOH segment N50 for ASCAT in tumor-normal (T+N) and tumor-only (TO) modes and for LongPhase-TO with ClairS-TO or DeepSomatic-TO input. **(d)** Fraction of the autosomal genome called as LOH. **(e)** HCC1395 LOH from the CytoScan HD microarray (purple) and LongPhase-TO (blue).

| Metric | LongPhase-TO | Comparison |
| --- | --- | --- |
| Switch error rate, HG008 | 0.06–0.10% | 0.21–0.48% (WhatsHap, HapCUT2) |
| Phase-correct N50, HG008 pure tumor | 2.6 Mb | 1.1 Mb (LongPhase), 0.7 Mb (WhatsHap, HapCUT2) |
| Raw block N50, eight cell-line datasets | 1.1–48 times the best germline phaser (median 2.9 times) | |
| LOH segment N50, median of eight datasets | 33 Mb | 19.6 Mb (ASCAT TO), 5.0 Mb (ASCAT T+N) |
| LOH burden between replicate datasets of one cell line | within 2 percentage points | up to 7 (ASCAT TO) and 6 (ASCAT T+N) |

## Somatic variant recalibration

![Effect of recalibration on somatic SNV and indel calls](../images/benchmark/figure3.png)

**(a)** F1 scores for SNVs (top) and indels (bottom) across tumor DNA fractions in nine nanopore datasets from seven cell lines. **(b)** F1 scores in six PacBio HiFi datasets. Solid colored lines show calls after LongPhase-TO recalibration; dashed gray lines show the original calls from ClairS-TO (open circles) and DeepSomatic-TO (open squares). The triplet-graph coefficients and thresholds were fitted on nanopore data and applied unchanged to PacBio HiFi data.

| Data | ClairS-TO: original → recalibrated | DeepSomatic-TO: original → recalibrated |
| --- | --- | --- |
| HG008 (NIST benchmark), SNV F1 gain at DNA fractions 0.2–0.8 | +0.15 to +0.21 | +0.17 to +0.24 |
| Eight nanopore datasets, mean SNV F1 | 0.55 → 0.63 | 0.55 → 0.64 |
| Eight nanopore datasets, mean indel F1 | 0.19 → 0.23 | 0.19 → 0.21 |
| Six PacBio HiFi datasets, mean SNV F1 | 0.58 → 0.67 | 0.60 → 0.70 |
| Six PacBio HiFi datasets, mean indel F1 | 0.24 → 0.27 | 0.28 → 0.33 |

## Tumor DNA fraction, ploidy and copy number

![Estimates of tumor DNA fraction, ploidy and copy number](../images/benchmark/figure4.png)

**(a)** Absolute error in tumor DNA fraction at each target fraction for PURPLE (TO) and LongPhase-TO. Filled symbols mark nanopore mixtures (including HG008) and open symbols PacBio HiFi mixtures; bars mark medians. **(b)** Estimated ploidy minus reference ploidy; the band marks differences within ±0.2. **(c)** Total copy number of the pure HG008 tumor on chromosomes 1–22, from PURPLE (TO, top) and LongPhase-TO (bottom), over the NIST v0.6 benchmark (gray), which excludes chromosome 10. Triangles mark segments with copy number above 4.5. **(d)** Percentage of the evaluated HG008 genome within each copy-number tolerance of the NIST benchmark, for the pure tumor (thick lines) and four mixtures (thin lines). LongPhase-TO used ClairS-TO input in all panels.

| Metric | LongPhase-TO | PURPLE (TO) |
| --- | --- | --- |
| Mean absolute error in tumor DNA fraction, 45 nanopore mixtures | 0.014 | 0.083 |
| Mean absolute error in tumor DNA fraction, 30 PacBio HiFi mixtures | 0.009 | 0.065 |
| Ploidy within 0.2 of the reference, 75 runs | 69 | 47 |
| HG008 pure tumor genome within 0.25 copies of the NIST benchmark | 99.6% | 39.7% |
| HG008 LOH precision by genomic length, five mixtures | 0.996–1.000 | 0.982–0.997 |

ASCAT, evaluated on the 40 nanopore mixtures outside HG008, had a mean absolute error of 0.128 in tumor-normal mode and 0.322 in tumor-only mode.
