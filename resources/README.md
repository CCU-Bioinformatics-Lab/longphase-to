# Resource files for tumor purity estimation

LongPhase-TO estimates tumor purity with built-in C++ ports of the tumor-only paths of AMBER 4.3, COBALT 3.0 and PURPLE 4.4 from [hmftools](https://github.com/hartwigmedical/hmftools) (Hartwig Medical Foundation). These are the GRCh38 resource files they read. `longphase-to phase` finds them in `resources/` next to the binary, or in `../share/longphase-to/resources` relative to it; `--hmf-resource-dir` points to another copy.

| File | Used by | Source |
|---|---|---|
| `AmberGermlineSites.38.tsv.gz` | AMBER | HMF pipeline resources, GRCh38 v2.3.0 (`dna/copy_number/`), unchanged |
| `tumorOnlyExcludedSnp.38.bed` | AMBER | extracted from the AMBER 4.3 jar (`amber_v4.3.jar`) of hmftools, unchanged |
| `GC_profile.1000bp.38.cnp.gz` | COBALT | HMF pipeline resources, GRCh38 v2.3.0, `GC_profile.1000bp.38.cnp` compressed with `gzip -9 -n` |
| `excluded_regions.38.tsv` | COBALT | extracted from the COBALT 3.0 jar of hmftools, unchanged |
| `DiploidRegions.38.bed.gz` | COBALT | HMF pipeline resources, GRCh38 v2.3.0, unchanged |

The uncompressed `GC_profile.1000bp.38.cnp` has SHA-256 `f1c25f219876476cc9a4c473f9d6945894e0786384a698a3a1c4a672469b6532`.

The Ensembl data cache that PURPLE uses only to count deleted genes in its QC file is not included; pass it with `--ensembl_data_dir` if needed.

The hmftools code is licensed under GPL-3.0. See [hmftools](https://github.com/hartwigmedical/hmftools) and its [resource file documentation](https://github.com/hartwigmedical/hmftools/blob/master/pipeline/README_RESOURCES.md) for a description of each file.

## SHA-256

```
cda14c10008b25b9c86ce0888d15bdf1bf3ee88b506e324f4224fcb2d7be63e1  AmberGermlineSites.38.tsv.gz
5755695795d4e34d862a28835bb6a2f3b9c8d1cca49443efc11d0f3b37daf511  DiploidRegions.38.bed.gz
64c99411a21bcab86f29dc507c17f2fde9b8626b498bab791765d218fe6ed49d  GC_profile.1000bp.38.cnp.gz
14bc1ee1093ada315e8488356c19cc373f7a97b80d05b60c93e1dfbcb1c9f01c  excluded_regions.38.tsv
a8e3a359f9c5a23d746f2427fedf6bf8117c83cff8a910d5389ced2b8c66113f  tumorOnlyExcludedSnp.38.bed
```
