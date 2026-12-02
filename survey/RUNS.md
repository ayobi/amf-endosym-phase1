# The survey's runs

Made by `scripts/make_survey_runs.py` v0.2 from Phase 0's locked inventory (phase0/ at commit `0d6a641`). Rules: PROTOCOL.md sections 2.1, 2.5, 3 and 6.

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
| shotgun DNA, short reads | 81 | 20 | yes | what Phase 0 tested |
| HiFi | 9 | 2 | yes | mapped lineages only (PROTOCOL.md 4.1) |
| RNA, short reads | 645 | 52 | yes | presence only (PROTOCOL.md 2.3) |
| RAD | 605 | 3 | no | deferred: no RAD run is known to come from a positive isolate (PROTOCOL.md 2.4) |
| long reads not stated as HiFi | 98 | 8 | no | the caller takes long reads only as HiFi (Phase 0 entry 13) |
| single nucleus or WGA | 668 | 6 | no | uninformative (Phase 0 section 2): sorting nuclei strips cytoplasmic bacteria |
| small RNA | 26 | 3 | no | uninformative (Phase 0 section 2) |
| RNA, not short reads | 2 | 1 (and 1 run with none) | no | neither short reads nor HiFi |
| amplicon | 2,674 | 53 (and 48 runs with none) | no | the caller never runs on amplicons (Phase 0 entry 13) |
| amplicon filed as WGS or RNA-Seq | 99 | 18 (and 22 runs with none) | no | amplicons filed as WGS or RNA-Seq (PROTOCOL.md 2.1) |
| **Total** | **4,907** | | **735** | |

Amplicons filed as WGS or RNA-Seq, by reason:

- 76: PCR or RT-PCR selection and at most 100 Mbp: community amplicons filed as RNA-Seq or WGS (PROTOCOL.md 2.1)
- 23: PCR amplicons of four fungal genes (Phase 0 entry 13, choice 3)

## Phase 0's outputs and what to fetch

| Group | Runs | Reused in full | Mapped only in Phase 0 | To fetch | Gbp to fetch | TB as SRA stores it |
|---|---|---|---|---|---|---|
| shotgun DNA, short reads | 81 | 47 | 0 | 34 | 109.0 | 0.05 |
| HiFi | 9 | 1 | 0 | 8 | 84.7 | 0.06 |
| RNA, short reads | 645 | 97 | 10 | 548 | 1,662.0 | 0.80 |
| **Total** | **735** | **145** | **10** | **590** | **1,855.8** | **0.91** |

Short-read runs are fetched as their first 20,000,000 spots, HiFi runs as their first 1,000,000 reads. Runs that Phase 0 mapped only (route none) are fetched again for the route. RAD, if it were fetched, would add 295.4 Gbp.

## Order (section 6)

1 to 90: shotgun DNA, then HiFi, by BioProject and run.

91 to 735: RNA, BioProject by BioProject in this order (Python's `random.Random(1).shuffle` of the 52 sorted BioProjects):

PRJNA885267, PRJDB6444, PRJNA486540, PRJNA274445, PRJDB3195, PRJNA509102, PRJNA209039, PRJEB2696, PRJNA445058, PRJDB4945, PRJNA368421, PRJNA943439, PRJNA604881, PRJNA1203428, PRJNA281451, PRJNA722386, PRJNA747641, PRJNA267628, PRJNA535322, PRJNA535319, PRJEB39188, PRJNA922099, PRJNA389248, PRJNA209330, PRJNA281453, PRJNA281454, PRJNA445057, PRJEB11767, PRJNA420619, PRJDB4082, PRJNA209037, PRJNA1097788, PRJNA1301529, PRJNA610605, PRJDB15348, PRJNA368395, PRJNA575690, PRJDB2721, PRJNA722321, PRJDB6134, PRJEB52540, PRJNA281452, PRJNA535324, PRJNA368422, PRJNA368420, PRJNA376430, PRJDB6135, PRJNA1279835, PRJDB4730, PRJNA792808, PRJNA445059, PRJDB6136.
