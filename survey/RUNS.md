# The survey's runs

Made by `scripts/make_survey_runs.py` v0.3 from Phase 0's locked inventory (phase0/ at commit `0d6a641`). Rules: PROTOCOL.md sections 2.1, 2.5, 3 and 6.

## Inputs

| File | md5 |
|---|---|
| `phase0/inventory/runs_tagged.tsv` | `bbeac5d2b97dc7f1ec67a50d3a0e2867` |
| `phase0/inventory/SraRunTable_A.csv` | `692e123e686b5dfd93816f61fb65569e` |
| `phase0/inventory/SraRunTable_B.csv` | `ffb10e8bb8d880308a354a9dbb6e01d0` |
| `phase0/inventory/SraRunTable_C.csv` | `bdcd8b16cf1b4d15e6756b479a6ebb9d` |
| `phase0/t1/runs.tsv` | `7117924486a967272f4c1817e6942769` |
| `phase0/t2/runs.tsv` | `f7ba6b8d0a42741d8b55e3cda0409836` |
| `phase0/t3/runs.tsv` | `df66d9520740c3d1be9e6f53e4feff56` |
| `phase0/t5/runs.tsv` | `3f711e2d78339ba64d6db890fb5855d8` |

## Groups

| Group | Runs | BioProjects | In the survey | Why |
|---|---|---|---|---|
| shotgun DNA, short reads | 79 | 19 | yes | what Phase 0 tested |
| HiFi | 9 | 2 | yes | mapped lineages only (PROTOCOL.md 4.1) |
| RNA, short reads | 616 | 51 | yes | presence only (PROTOCOL.md 2.3) |
| RAD | 605 | 3 | no | deferred: no RAD run is known to come from a positive isolate (PROTOCOL.md 2.4) |
| long reads not stated as HiFi | 96 | 7 | no | the caller takes long reads only as HiFi (Phase 0 entry 13) |
| single nucleus or WGA | 697 | 7 | no | uninformative (Phase 0 section 2): sorting nuclei strips cytoplasmic bacteria |
| small RNA | 26 | 3 | no | uninformative (Phase 0 section 2) |
| RNA, not short reads | 2 | 1 (and 1 run with none) | no | neither short reads nor HiFi |
| amplicon | 2,674 | 53 (and 48 runs with none) | no | the caller never runs on amplicons (Phase 0 entry 13) |
| amplicon filed as WGS or RNA-Seq | 99 | 18 (and 22 runs with none) | no | amplicons filed as WGS or RNA-Seq (PROTOCOL.md 2.1) |
| not AMF material | 4 | 1 | no | the sample is not the fungus (PROTOCOL.md 2.1, stage 1c) |
| **Total** | **4,907** | | **704** | |

Amplicons filed as WGS or RNA-Seq, by reason:

- 76: PCR or RT-PCR selection and at most 100 Mbp: community amplicons filed as RNA-Seq or WGS (PROTOCOL.md 2.1)
- 23: PCR amplicons of four fungal genes (Phase 0 entry 13, choice 3)

Moved to another group by `survey/regroup.tsv` (stage 1c):

- 29 to **single nucleus or WGA**: ENA project record PRJEB11767 (University of Tartu), its own description: DNA from three spores per replicate, "subjected to whole genome amplification with the REPLI-g Mini kit (Qiagen)", then sequenced on a HiSeq2000. The 29 runs are filed as RNA-Seq but their library source is GENOMIC, so the inventory read them as RNA. Checked on ENA 2026-12-16 (stage 1c)
- 1 to **not AMF material**: The run's library is named H2_PE400. Jin et al. 2024, Microbiome 12:83, doi:10.1186/s40168-024-01811-2, the paper of PRJNA943439, sequenced the genomes of two hyphosphere bacteria, Pseudomonas sp. H2 and Streptomyces sp. D1: this is a bacterial culture, not the fungus. Its BioSample carries the project's one organism name, Rhizophagus irregularis (stage 1c)
- 1 to **not AMF material**: The Sequel run of the same Pseudomonas sp. H2 genome (library H2), one of the three PacBio runs stage 1c had to check. Nothing in the record or the paper says HiFi (stage 1c)
- 1 to **not AMF material**: The run's library is named D1_PE400: the genome of Streptomyces sp. D1, the other bacterium of Jin et al. 2024, Microbiome 12:83. A bacterial culture, not the fungus (stage 1c)
- 1 to **not AMF material**: The Sequel run of the same Streptomyces sp. D1 genome (library D1). Nothing in the record or the paper says HiFi (stage 1c)

## Phase 0's outputs and what to fetch

| Group | Runs | Reused in full | Mapped only in Phase 0 | To fetch | Gbp to fetch | TB as SRA stores it |
|---|---|---|---|---|---|---|
| shotgun DNA, short reads | 79 | 45 | 0 | 34 | 109.0 | 0.05 |
| HiFi | 9 | 1 | 0 | 8 | 84.7 | 0.06 |
| RNA, short reads | 616 | 97 | 10 | 519 | 1,638.9 | 0.78 |
| **Total** | **704** | **143** | **10** | **561** | **1,832.6** | **0.89** |

Short-read runs are fetched as their first 20,000,000 spots, HiFi runs as their first 1,000,000 reads. Runs that Phase 0 mapped only (route none) are fetched again for the route. RAD, if it were fetched, would add 295.4 Gbp.

## Order (section 6)

1 to 88: shotgun DNA, then HiFi, by BioProject and run.

89 to 704: RNA, BioProject by BioProject in this order (Python's `random.Random(1).shuffle` of the 51 sorted BioProjects):

PRJDB3195, PRJNA1279835, PRJNA792808, PRJDB6444, PRJNA274445, PRJNA368422, PRJNA922099, PRJDB4945, PRJNA747641, PRJNA1203428, PRJEB39188, PRJNA420619, PRJNA445058, PRJNA368395, PRJNA943439, PRJNA209330, PRJNA535322, PRJNA535319, PRJEB52540, PRJNA281451, PRJNA509102, PRJNA267628, PRJNA604881, PRJNA445059, PRJNA445057, PRJEB2696, PRJDB4082, PRJNA209039, PRJNA722386, PRJNA281454, PRJNA281452, PRJNA209037, PRJNA610605, PRJDB15348, PRJNA368420, PRJNA535324, PRJDB2721, PRJNA722321, PRJDB6134, PRJNA1097788, PRJNA281453, PRJNA575690, PRJNA376430, PRJNA368421, PRJNA389248, PRJDB6135, PRJNA1301529, PRJDB4730, PRJNA885267, PRJNA486540, PRJDB6136.
