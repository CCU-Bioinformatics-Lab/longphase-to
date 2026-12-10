# LongPhase-TO

**Somatic haplotype reconstruction, variant recalibration and phase-informed copy-number estimation from tumor-only long-read sequencing**

[![Release](https://img.shields.io/github/v/release/CCU-Bioinformatics-Lab/longphase-to)](https://github.com/CCU-Bioinformatics-Lab/longphase-to/releases/latest)
[![License: GPL-3.0](https://img.shields.io/badge/license-GPL--3.0-blue.svg)](./LICENSE)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-2026.09.14.751225-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.09.14.751225)

LongPhase-TO reconstructs the parental haplotypes of a tumor and their somatic descendants from tumor reads alone, without a matched normal sample. It extends [LongPhase](https://github.com/twolinin/longphase) to tumor-only Oxford Nanopore and PacBio HiFi data.

![LongPhase-TO overview](./images/overview.png)

## Contents

- [What LongPhase-TO does](#what-longphase-to-does)
- [Benchmark results](#benchmark-results)
- [Supported data](#supported-data)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Output files](#output-files)
- [Optional features](#optional-features)
- [Documentation](#documentation)
- [Citation](#citation)
- [License and acknowledgements](#license-and-acknowledgements)
- [Contact](#contact)

## What LongPhase-TO does

LongPhase-TO takes the somatic calls of a tumor-only caller and the tumor alignments, and runs four steps in one pass over the reads. The step numbers match the overview figure.

| Step | Method | Result |
| --- | --- | --- |
| 1. Somatic recalibration | Separates somatic variants from sequencing artifacts by their read linkage to neighboring variants (triplet graph). It also uses the germline and panel-of-normals labels of the input caller. | Recalibrated `FILTER` field |
| 2. Arm-level LOH detection | Finds loss of heterozygosity (LOH) from the depletion of heterozygous sites, after excluding short copy-number and breakage–fusion–bridge intervals marked by clipped reads. | LOH segments |
| 3. LOH-aware phasing | Phases germline and somatic alleles together. Reads at LOH boundaries carry the retained haplotype across each LOH segment. | Parental haplotypes (HP1, HP2) and somatic haplotypes (HP1-1, HP2-1) |
| 4. Tumor DNA fraction and ploidy | Fits tumor DNA fraction and ploidy from haplotype-resolved B-allele frequencies and the LOH map. The estimate decides whether a second phasing round is run. | Tumor DNA fraction, ploidy and allele-specific copy numbers |

## Benchmark results

We benchmarked LongPhase-TO on 75 dilution mixtures from seven cancer cell lines (nanopore and PacBio HiFi) for phasing, LOH detection, somatic recalibration, tumor DNA fraction, ploidy and copy number. See [Benchmark results](./docs/benchmark.md) for figures and key numbers.

## Supported data

| Input | Supported |
| --- | --- |
| Sequencing platform | Oxford Nanopore, PacBio HiFi |
| Somatic calls (VCF) | [ClairS-TO](https://github.com/HKU-BAL/ClairS-TO) (`clairs_to_ss`, `clairs_to_ssrs`) or [DeepSomatic](https://github.com/google/deepsomatic) in tumor-only mode (`deepsomatic_to`) |
| Alignments | One or more indexed BAM files of the same tumor sample |
| Reference | Indexed FASTA. Tumor DNA fraction and ploidy estimation requires GRCh38. |

## Installation

**Binary (recommended).** The release archive contains a statically linked Linux x86-64 executable and the `resources/` directory it reads by default. Keep both in the same directory.

```bash
wget https://github.com/CCU-Bioinformatics-Lab/longphase-to/releases/download/v1.2.0/longphase-to_linux-x64.tar.xz
tar -xJf longphase-to_linux-x64.tar.xz
cd longphase-to_linux-x64
./longphase-to_linux-x64 --version
```

**From source.** Requires a C++17 compiler, zlib and autotools.

```bash
git clone https://github.com/CCU-Bioinformatics-Lab/longphase-to.git
cd longphase-to
autoreconf -i
./configure
make -j 4
```

**Docker.**

```bash
git clone https://github.com/CCU-Bioinformatics-Lab/longphase-to.git
cd longphase-to
docker build -t longphase-to:latest .
```

## Quick start

**1. Call somatic variants** with ClairS-TO or DeepSomatic in tumor-only mode. See [Input preparation](./docs/input_preparation.md) for alignment and caller commands.

**2. Recalibrate, detect LOH, phase and estimate tumor DNA fraction.**

```bash
longphase-to phase \
  -s somatic_calls.vcf \
  -b tumor.bam \
  -r GRCh38.fasta \
  -c deepsomatic_to \
  -t 8 \
  -o sample \
  --indels \
  --loh
```

Use `-c clairs_to_ssrs` or `-c clairs_to_ss` for ClairS-TO calls. Give `-b` more than once to combine several BAM files of the same tumor.

**3. Tag reads by haplotype.**

```bash
longphase-to haplotag \
  -s sample.vcf \
  -b tumor.bam \
  -r GRCh38.fasta \
  -t 8 \
  -o sample_haplotagged
```

With Docker, mount the input and output directories and run the same commands, for example `docker run -v /data:/data -u $(id -u):$(id -g) longphase-to:latest phase -s /data/somatic_calls.vcf ...`.

## Output files

| File | Content |
| --- | --- |
| `<prefix>.vcf` | Recalibrated and phased variants. `FILTER` is `PASS` for somatic variants, `LP_nonSomatic` or `LP_PON` otherwise. `GT`, `GT2` and `GT3` give the parental and somatic haplotypes, and `PS` the phase block. The header records the tumor DNA fraction (`##tumor_purity`). |
| `<prefix>_LOH.bed` | LOH segments (with `--loh`). |
| `<prefix>.bam` | Reads from `haplotag`, tagged `HP:Z:1` or `HP:Z:2` (parental), `HP:Z:1-1` or `HP:Z:2-1` (somatic) and `PS` (phase block). |

See [Phased genotype output format](./docs/phase.md#phased-genotype-output-format) for the `GT`, `GT2` and `GT3` encoding.

## Optional features

| Feature | Option |
| --- | --- |
| Methylation-aware recalibration (off by default). Needs a single BAM with `MM`/`ML` tags; applied when the tumor DNA fraction is 0.7 or less. | `--methyl-xgb` ([details](./docs/phase.md#methylxgb-somatic-refinement)) |
| Set the tumor DNA fraction instead of estimating it | `--purity` |
| Write the copy-number tables | `--purple-output-dir` |
| Mark germline variants with extra panel-of-normals VCFs (not needed for ClairS-TO or DeepSomatic calls, whose `FILTER` labels are read by default) | `--pon-file`, `--strict-pon-file` |

## Documentation

- [Input preparation](./docs/input_preparation.md): reference index, alignment, somatic calling and panel-of-normals files
- [Phase command](./docs/phase.md): all options and output formats
- [Haplotag command](./docs/haplotag.md): all options

## Citation

If you use LongPhase-TO, please cite:

> Chen Z.-Y., Zheng Z., Luo R., Fu H.-F., Yang Y.-J., Huang Y.-T. Somatic haplotype reconstruction and variant recalibration from tumor-only long-read sequencing. *bioRxiv* (2026). [https://www.biorxiv.org/content/10.64898/2026.09.14.751225](https://www.biorxiv.org/content/10.64898/2026.09.14.751225)

## License and acknowledgements

LongPhase-TO is released under the [GPL-3.0 license](./LICENSE) and is rebuilt from [LongPhase](https://github.com/twolinin/longphase). The phase-informed purity, ploidy and copy-number estimation extends PURPLE ([hmftools](https://github.com/hartwigmedical/hmftools), GPL-3.0).

## Contact

Yao-Ting Huang, ythuang at cs.ccu.edu.tw. Please report bugs and questions as [GitHub issues](https://github.com/CCU-Bioinformatics-Lab/longphase-to/issues).
