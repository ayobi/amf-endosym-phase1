# The survey's runs

Made by `scripts/make_survey_runs.py` v0.1 from Phase 0's locked inventory (phase0/ at commit `0d6a641`). Rules: PROTOCOL.md sections 2.1, 2.5, 3 and 6.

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
| shotgun DNA, short reads | 103 | 20 (and 22 runs with none) | yes | what Phase 0 tested |
| HiFi | 9 | 2 | yes | mapped lineages only (PROTOCOL.md 4.1) |
| RNA, short reads | 699 | 69 | yes | presence only (PROTOCOL.md 2.3) |
| RAD | 605 | 3 | no | deferred: no RAD run is known to come from a positive isolate (PROTOCOL.md 2.4) |
| long reads not stated as HiFi | 98 | 8 | no | the caller takes long reads only as HiFi (Phase 0 entry 13) |
| single nucleus or WGA | 668 | 6 | no | uninformative (Phase 0 section 2): sorting nuclei strips cytoplasmic bacteria |
| small RNA | 26 | 3 | no | uninformative (Phase 0 section 2) |
| RNA, not short reads | 2 | 1 (and 1 run with none) | no | neither short reads nor HiFi |
| amplicon | 2,674 | 53 (and 48 runs with none) | no | the caller never runs on amplicons (Phase 0 entry 13) |
| amplicon filed as WGS | 23 | 1 | no | PCR amplicons of four fungal genes (Phase 0 entry 13, choice 3) |
| **Total** | **4,907** | | **811** | |

## Phase 0's outputs and what to fetch

| Group | Runs | Reused in full | Mapped only in Phase 0 | To fetch | Gbp to fetch | TB as SRA stores it |
|---|---|---|---|---|---|---|
| shotgun DNA, short reads | 103 | 47 | 0 | 56 | 109.2 | 0.05 |
| HiFi | 9 | 1 | 0 | 8 | 84.7 | 0.06 |
| RNA, short reads | 699 | 97 | 10 | 602 | 1,663.2 | 0.80 |
| **Total** | **811** | **145** | **10** | **666** | **1,857.1** | **0.91** |

Short-read runs are fetched as their first 20,000,000 spots, HiFi runs as their first 1,000,000 reads. Runs that Phase 0 mapped only (route none) are fetched again for the route. RAD, if it were fetched, would add 295.4 Gbp.

## Order (section 6)

1 to 112: shotgun DNA, then HiFi, by BioProject and run.

113 to 811: RNA, BioProject by BioProject in this order (Python's `random.Random(1).shuffle` of the 69 sorted BioProjects):

PRJNA1188538, PRJNA1124420, PRJNA1211016, PRJNA1203428, PRJEB39188, PRJNA866692, PRJDB3195, PRJNA1064665, PRJNA420619, PRJNA925432, PRJNA486540, PRJNA922099, PRJDB4730, PRJNA1301529, PRJEB11767, PRJDB4945, PRJDB4082, PRJNA281452, PRJNA445057, PRJNA368395, PRJDB6444, PRJNA209330, PRJNA868111, PRJNA1202063, PRJNA1357039, PRJEB2696, PRJDB6135, PRJNA445059, PRJNA885267, PRJNA722386, PRJNA281454, PRJNA509102, PRJNA575690, PRJNA604881, PRJNA792808, PRJNA719773, PRJNA796745, PRJNA281453, PRJNA368422, PRJNA376430, PRJNA722321, PRJNA1200139, PRJNA881817, PRJNA368420, PRJNA1026303, PRJNA943439, PRJNA209039, PRJNA445058, PRJDB15348, PRJNA535322, PRJNA535319, PRJNA368421, PRJNA209037, PRJNA830279, PRJNA610605, PRJDB2721, PRJNA274445, PRJDB6134, PRJEB52540, PRJNA535324, PRJNA1279835, PRJNA389248, PRJNA267628, PRJNA747641, PRJNA869430, PRJNA1045847, PRJNA281451, PRJDB6136, PRJNA1097788.
