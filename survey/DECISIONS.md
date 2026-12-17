# Stage 1c: the units, settled

Stage 1c (PROTOCOL.md section 7) had to settle every item `survey/UNITS.md` listed, and check the three
PacBio Sequel runs that are not filed as HiFi. This is the record: what was asked, what was decided, the
source, and what the decision changes. Each decision also sits in the hand table that carries it, so the
scripts and this file cannot drift apart.

Checked on 2026-12-16, against the ENA and SRA records of each project and the papers behind them.

The survey goes from 735 runs to **704**, in **74 units**. Nothing on the list is still open.

## 1. Isolates seen in more than one lab

**Asked.** 396 runs carried an isolate name used by more than one lab. The caller treats runs of one isolate
as one unit, and E5 asks whether a lineage is present at a similar level in *other* isolates of the same lab,
so a name shared by two different cultures would merge two units, and a name wrongly split would put a
culture in its own background.

**Decided.** Five names are one culture, sent from one collection or lab to the others, so they stay one
isolate: *Rhizophagus* DAOM 197198 (13 labs), MUCL 43194 (2), C2 (2), C3 (2) and *Gigaspora* BEG34 (3).
Sources are in `survey/isolates.tsv`, one line each: DAOM is the Canadian National Mycological Herbarium's
accession and NCBI holds DAOM 181602 and DAOM 197198 as one strain; MUCL 43194 came to both labs from GINCO
in Belgium, as the China Agricultural University paper says; Wageningen's C3 culture "was provided by Prof.
Ian Sanders (University of Lausanne)", as its own paper says; Ottawa's C2 is one of the five isolates its own
paper took from the Swiss field population that Lausanne keeps; BEG34 is the Bonfante lab's accession of the
International Bank for the Glomeromycota, the isolate of Phase 0's T1 pair.

**Changes.** No unit splits or merges: the units table already had each of these as one isolate. The flag on
those runs now reads "one isolate shared between labs (isolates.tsv)" rather than asking for a check.

**Worth knowing.** One isolate in 13 labs is one culture by descent, not one culture in fact: the subcultures
have been apart for years and could differ in what they carry. The survey treats them as one isolate, which
is what the caller needs for E1 and E5, and the report gives each unit's labs so a reader can see it.

## 2. Sc2a, Sc2d and Sc2e

**Asked.** Were they lines of Sc2, or isolates of their own? 18 runs of PRJEB52540, and a further 108 of
PRJEB39188 whose lines were only BioSample accessions.

**Decided.** They are single-spore lines of the parental strain Sc2, from the Sanders lab in Lausanne.
PRJEB39188's own ENA record says it is "RNA-sequencing on the R. irregularis dikaryon strain Sc2 and five of
its single spore lines (SSLs)", which "were produced from the culturing of a unique spore of the parental
strain (Sc2)", and its six BioSamples are Sc2 and Sc2a to Sc2e. So the isolate is Sc2 and the line is the
letter: `survey/lines.tsv` holds Sc2a to Sc2e, and `survey/overrides.tsv` names the line of each of
PRJEB39188's BioSamples, because the SRA run tables carry only their accessions.

**Changes.** The Sc2 isolate now holds 132 runs in six units, one per line (Sc2 itself, and a, b, c, d, e).
Each line is still called on its own, as Phase 0 calls B+ and B− apart. What changes is E5: the lines no
longer count as unrelated isolates in each other's lab background, so a lineage shared by all six is no
longer read as a sign of a lab contaminant. That is the point of the check.

## 3. DAOM197198w

**Asked.** Is it DAOM 197198, or another isolate? 56 runs: 29 in PRJEB11767 (Tartu) and 27 in PRJNA389248
(Wageningen).

**Decided.** It is a line of DAOM 197198. Lin et al. 2014 (PLoS Genetics 10:e1004078) sequenced single nuclei
of "an R. irregularis line isolated from the reference strain DAOM197198 (designated DAOM197198w)".
PRJNA389248's BioSamples give their strain as DAOM197198w, so those 27 runs are isolate DAOM 197198, line w
(`survey/lines.tsv`). PRJEB11767's runs carried the name only through the NCBI organism name; its own project
record says the spores were DAOM197198, with no w. Those runs leave the survey for another reason (item 4).

**Changes.** Wageningen's 27 runs join the DAOM 197198 isolate as the unit "R. irregularis DAOM 197198 w",
called on its own but no longer part of its own E5 background. DAOM 197198 now covers 13 labs.

## 4. PRJEB11767: whole-genome amplified DNA filed as RNA-Seq

**Found while checking item 3.** The 29 runs are filed as RNA-Seq, so the inventory read them as RNA, but
their SRA library source is GENOMIC and the project's own ENA record describes the material: DNA from three
spores per replicate, "subjected to whole genome amplification with the REPLI-g Mini kit (Qiagen)", then
sequenced on a HiSeq2000.

**Decided.** They are whole-genome amplified DNA, which the survey leaves out with the other 668 single
nucleus and WGA runs (PROTOCOL.md 2.1): amplification changes how much of each genome is there, so a read
fraction means nothing. `survey/regroup.tsv` moves them, with the record as its source.

**Changes.** The survey loses 29 RNA runs. The group "single nucleus or WGA" goes from 668 runs to 697.

Two more projects have the same mismatch, RNA-Seq with a GENOMIC source, and both stay in: PRJNA1203428's 16
runs are RT-PCR libraries of 3 to 5.6 Gbp, far too large to be amplicons and plainly transcriptomes, and
PRJNA1045847 and PRJNA1202063 are out already as amplicons.

## 5. The three PacBio Sequel runs not filed as HiFi

**Asked.** PROTOCOL.md 2.1 keeps long reads only where a record or paper says HiFi; three Sequel runs had to
be checked.

**Decided.** None joins the survey, and two of them should not be in it at all:

- **SRR15179500** (PRJNA747641, C3, Sequel II). Its paper, van Creij et al. 2023 (BMC Genomics 24:53), says
  "PacBio SMRT Sequel2 subreads were generated at GenomeScan B.V." and assembles them with Flye's
  `--pacbio-raw`. Subreads, not HiFi, so the run stays out under the rule as written.
- **SRR23819455** and **SRR23819565** (PRJNA943439, libraries H2 and D1). Not AMF at all: the paper of that
  project, Jin et al. 2024, Microbiome 12:83, sequenced the genomes of two hyphosphere bacteria, *Pseudomonas* sp. H2
  and *Streptomyces* sp. D1. Neither record nor paper says HiFi either.

## 6. PRJNA943439: two bacterial genomes filed under the fungus

**Found while checking item 5.** The same project holds the Illumina halves of those two bacterial genomes,
**SRR23819454** (H2_PE400) and **SRR23819564** (D1_PE400), and the survey had them as shotgun DNA runs of
*Rhizophagus* MUCL 43194, because every BioSample of the project carries the one organism name
*Rhizophagus irregularis*. They are cultures of *Pseudomonas* sp. H2 and *Streptomyces* sp. D1.

**Decided.** All four runs go to a new group, "not AMF material" (`survey/regroup.tsv`), and leave the survey.

**Changes.** The survey loses 2 shotgun DNA runs. The unit "MUCL 43194 hyphosphere" keeps its 18 RNA runs and
now has no DNA run, so it cannot reach E1 or E2 and cannot be called resident — which is right for a set
whose samples are the fungus grown with bacteria beside it.

**Worth knowing, twice over.** First, the host check of section 5 would not have caught these: it fails a run
only when at least 100 eukaryotic SSU pieces are placed and few are AMF, and a pure bacterial culture has
almost no eukaryotic SSU, so the run would come out "unchecked" and stay in its unit. A run with no
eukaryotic SSU at all is worth reporting on its own; see the note in PROTOCOL.md 5. Second, Phase 0's T3 used
both runs as part of its "hyphosphere set", described there as the fungus mixed with bacteria grown beside
it. That is accurate for the 18 RNA runs and not for these two. T3's result does not turn on it — the set was
there to show that real bacteria in a sample are not called resident, and they were not — but Phase 0's
record says more than the data support, so it needs a line in Phase 0's deviations log and a look at the
sentence in the manuscript.

## 7. Runs with no isolate name

**Asked.** 25 runs name no culture: their isolate field holds a sample word ("fungi", "multiple set 1"), or
there is no field at all.

**Decided.** Keep the rule already in PROTOCOL.md 2.2: the run's BioSample is its unit and its isolate is
"none", so it is never used as another unit's E5 background. The 25 runs make 20 units, most of them single
runs, and none can reach E1, so none can be called resident. No change; the list is settled, not open.

## 8. Collection years

**Asked.** The lock checklist said every survey run must have a unit, a lab and a year.

**Decided.** 410 of the 704 runs have no collection date in their BioSample, which is not something the
survey can supply. Phase 0's rule already covers it (entry 9): a missing date counts as the same year, so
two runs can only be independent for E1 if they are in different BioProjects. The checklist item now reads
"a unit, a lab, and the year where its BioSample has one", and the report gives the count.
