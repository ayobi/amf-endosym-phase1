# Phase 1 protocol: a survey of bacterial endosymbionts in public AMF sequencing data

**Status:** DRAFT v0.3 (2026-12-01). Not locked. No survey reads have been fetched.
**Changes in v0.3:** `survey/runs.tsv` and `survey/RUNS.md` made by `scripts/make_survey_runs.py` v0.1, checked with `tests/check_survey_runs.py` (2.1, section 6). Sections 2.5, 3 and 8 corrected: T1 only mapped the 10 JGI metatranscriptomes, so the survey runs their route too, and 666 runs are to be fetched, not 656.
**Changes in v0.2:** the six choices v0.1 left open are settled (section 14). One differs from v0.1's pick: the known clades skip E5's lab part (4.3).
**Builds on:** Phase 0 (github.com/ayobi/amf-endosym-phase0), locked as `protocol-v1-lock.3` (Zenodo concept DOI 10.5281/zenodo.24406915), with its deviations log, entries 1 to 19, as of commit 0d6a641. Phase 0 tested the caller on known cases: K1, K2 and K3 passed, and T4 sent the survey to raw reads.
**After locking:** as in Phase 0, any change goes in the deviations log (section 12), with the date and the reason, before the step it affects runs.

Section 14 records the choices settled before the lock, and the options not taken.

## 1. Question

Across the public AMF sequencing data in Phase 0's locked inventory, which isolates and lines carry bacterial endosymbionts? For each isolate or line and each bacterial lineage, the caller gives resident, contaminant, unresolved or absent, or no call, by Phase 0's rule.

The survey reports four things (section 9):
1. **The known clades** (CaGg, CaMg/MRE, *Mycoavidus*): which isolates and lines are resident, absent or unresolved, by host family and genus.
2. **Other lineages called resident**, novel ones included.
3. **Contaminant calls**: which genera, and in which labs.
4. **What could not be called**, and why.

The survey describes; it does not test ideas about host specificity or ecology (Phase 0, section 7). Public data sample a few isolates heavily and most not at all, so counts by host group describe the archive, not the fungi.

**Discovery power is limited, and known in advance.** A lineage outside the known clades needs E1 to be resident: runs from two BioProjects, or from two years. About 8 isolates in the inventory have such runs (Phase 0, section 11). Everywhere else, a new lineage can reach "unresolved" at most.

**Expected from earlier work**, written before any survey data are seen. None of these changes a call; a call against one is reported as it is, with its evidence (section 9).
- CaGg is resident only in Gigasporaceae (Bianciotto et al. 2003).
- CaMg/MRE is resident in hosts across Glomeromycota (Naumann et al. 2010; Desirò et al. 2014).
- *Mycoavidus* is not resident in any AMF; it lives in Mortierellaceae (Ohshima et al. 2016; Uehling et al. 2017).
- In *R. irregularis*, CaMg/MRE is resident only in A2 and LPA8 (Phase 0's `controls.tsv`, RIRR_DDRAD_PANEL, after Savary et al. 2021).
- No kit-contaminant genus is resident anywhere.

## 2. What is surveyed

**2.1 Runs.** The 4,907 runs with role "screen" in Phase 0's locked inventory (`inventory/runs_tagged.tsv`, 2026-11-20), and only those. The run set stays fixed as SRA grows; runs released later could be added by a later protocol. The groups come from the inventory's labels:

| Group | Runs | In the survey | Why |
|---|---|---|---|
| Shotgun DNA, short reads (genome, Hi-C, DNA metagenome) | 103 | yes | what Phase 0 tested |
| HiFi long reads | 9 | yes, mapped lineages only (4.1) | the caller's long-read mode (`-x map-hifi`, entry 4) |
| RNA, short reads (not small RNA) | 699 | yes, presence only (2.3) | RNA can show presence, and for the known clades it counts toward "resident" |
| RAD (reduced representation) | 605 | no: deferred | 2.4 |
| Long reads not stated as HiFi (PacBio RS, RS II, Sequel and Sequel II; Oxford Nanopore) | 98 | no, unless the paper says HiFi (stage 1c) | the caller takes long reads only as HiFi (entry 13): read assignment needs 95% identity over 80% of the read (4.1), and no other long-read test exists (Phase 0, section 7) |
| Single nucleus or whole-genome amplified | 668 | no | uninformative (Phase 0, section 2): sorting nuclei strips cytoplasmic bacteria |
| Small RNA | 26 | no | uninformative (Phase 0, section 2) |
| RNA, not short reads (one capillary run, one Nanopore run) | 2 | no | |
| Amplicons | 2,674 | no | the caller never runs on amplicons (entry 13) |
| Amplicons filed as WGS (PRJNA277029) | 23 | no | PCR amplicons of four fungal genes (entry 13, choice 3) |
| **Total** | **4,907** | | |

So the survey calls from 811 runs. A long-read run counts as HiFi if its record or paper says so: the 9 HiFi runs say so in their library names. Grouping is done by a script, `scripts/make_survey_runs.py`, which writes `survey/runs.tsv` with each run's group and reason; it is committed before any survey reads are fetched.

**2.2 Units.** Calls are per isolate or line, as in Phase 0 (section 2; B+ and B− are different lines). The survey has to name the unit of every run from metadata, so a script writes `survey/units.tsv` from the inventory and the SRA run tables, with hand corrections in `survey/overrides.tsv`, each with a reason (as Phase 0, 3.2). For every run it gives the unit, the isolate (for E5), the lab (for E5), the year (for E1) and the RNA prep, with the source of each value. It is committed before any survey reads are fetched, because the calls depend on which runs share a unit.
- *Isolate names* come from the isolate or strain fields, then from the sample or library name where the paper's naming is clear. Names match after removing spaces, hyphens and case, so "DAOM-197198" and "DAOM197198" are one isolate, but only within one genus: *Geosiphon pyriformis* "uo1" and *Paraglomus occultum* "Uo1" are two isolates. Matching within a genus, not a species, keeps renamed species together: the run filed as *Rhizophagus intraradices* C2 (PRJNA209037) joins *R. irregularis* C2. Old genus names are first mapped to current ones from NCBI Taxonomy's synonyms. Any other synonym needs a source (NCBI's own organism name, such as "DAOM 181602=DAOM 197198", a culture collection record or a paper) and goes in `survey/synonyms.tsv`.
- *Lines.* Differently named lines of one isolate are separate units, and related isolates for E5: B+ and B−, or lines such as A1ssp1 and A1ssp2. A run whose line is not stated is its own unit ("BEG34, line not stated"), not pooled with a named line.
- *No isolate name.* The run's BioSample is its unit (field roots, spore metagenomes, "fungus metagenome" records). Its calls mean "in the AMF of this sample", and the report says so.
- *Lab.* The SRA center name, mapped to one lab per research group in `survey/labs.tsv` (for example, "UNIVERSITY OF OTTAWA" and "OTTAWA UNIVERSITY" are one lab). For GEO submissions, the lab comes from the GEO series or the paper.
- *Year.* The BioSample collection year; a missing date counts as the same year (entry 9).
- *RNA prep.* As entry 9: an RNA run is total RNA only if its paper or SRA record says the library was made without poly-A selection. Any other RNA run counts as poly-A.

**2.3 RNA runs.** As in Phase 0 (entries 7 and 9): the SSU route only; never informative for "absent"; not used for E1 or E2; activity evidence (E3) only from total RNA. They count toward the known-clade rule (present in 2 or more runs of the line, 4.1 step 3).

**2.4 RAD runs.** A RAD library samples DNA at restriction sites, so a lineage's read fraction depends on how many sites its genome has as well as on its titer, and t was set on shotgun DNA. Phase 0 deferred its RAD test (`controls.tsv`, RIRR_DDRAD_PANEL), whose positives are A2 and LPA8. The inventory's RAD runs name 54 isolates, and neither A2 nor LPA8 is among them; 30 runs (PRJEB39082) name none. With no RAD positive, nothing can check a RAD call. So RAD is deferred: its runs are not fetched (section 14, choice 2).

**2.5 Phase 0's runs.** 155 survey runs were processed in Phase 0 with the full index under entry 10: 47 shotgun, 1 HiFi and 107 RNA (T1 after entry 10, T2's kept-in arm, and T3 without spikes). For 145 of them, Phase 0's per-run outputs are reused, not made again: the reads, the index and the rules are the same. The other 10 are the JGI metatranscriptomes, which T1 only mapped (they were reported, not scored), so the survey processes them in full. The calls are made again for every unit, since units now pool runs from across the survey. `survey/runs.tsv` gives each run's Phase 0 tests and what is reused.

## 3. Reads

- **Raw reads**, as T4 decided (`t4/T4.md`: Logan missed 2 of 19 positive runs, over the 10% limit).
- **Short reads:** the first 20,000,000 spots of each run, fetched as in entry 5 (`fastq-dump --split-files --skip-technical --gzip -X 20000000`, sra-tools 3.4.1). **HiFi:** the first 1,000,000 reads (entry 9).
- **To fetch:** 666 runs, the 656 that Phase 0 did not process and the 10 it only mapped: about 1.9 Tbp, or 0.9 TB as SRA stores it (`survey/RUNS.md`). RNA is most of it (602 runs, about 1.7 Tbp). RAD would add 295 Gbp.
- **Storage.** A run's reads are deleted once its outputs are written and checked. Only the outputs are kept.

## 4. Per-run steps and calls

**4.1 Per run.** Phase 0's steps, as T1 and T3 ran them under entry 10, unchanged:
1. Read assignment against the full index (entries 4 and 10).
2. The route, on reads with no passing alignment: SingleM in DNA runs, keeping reads it places in Bacteria; SSUplex, keeping bacterial SSU (entries 7 and 9). Organelle reads leave the route, and split reads are reported with their lineage (entries 9 and 10). SSU pieces are placed against SILVA 144 with VSEARCH (entries 7, 8 and 10); pieces that tie across genera, and novel pieces under 60 bp, are unplaced.
3. The spread check, in DNA runs (entry 10, rule 6).
4. sylph, reported only (4.2).
5. Levels with Phase 0's t = 0.0009396 and m = 0.001403 (stage 0a under entry 10): N, n, present, low or absent, and whether the run is informative. Cross-talk is judged within a BioProject, over the survey's runs of that BioProject.

HiFi runs are mapped only, as T1 mapped its HiFi run (entry 9): steps 1 and 3 to 5, with the `-x map-hifi` index, and no route, since m was measured on short reads. Their units get route lineages from their short-read runs, if they have any.

SSUplex runs in parts of 50 million reads (entry 18), and placements are held as entry 19 holds them. The references, the index, the databases and their releases are Phase 0's.

**4.2 References.** Phase 0's references, exactly (section 14, choice 3), so the survey runs the method that was tested. Two additions were weighed:
- *The four MRE genomes that GTDB holds* (entry 16, "left open"). Not added: with the survey's list of clades (entry 16), an MRE that SingleM names CGIF01 is already a known clade. Adding genomes would change the index, and so t and m, which were measured with it.
- *Host assemblies for more AMF genera.* Not added: an AMF assembly made from spores can carry symbiont contigs (three of Phase 0's five did, 3.4), and reference cleaning only finds symbionts that have a reference.

What this costs: the fungal reads of hosts with no assembly are not counted as fungal. E2 compares one isolate's runs with each other, so the shortfall is much the same in each. Those fungal reads also go into the route, where SingleM's Bacteria rule and SSUplex's sorting drop them (entry 7).

**4.3 Calls.** Phase 0's rule (4.1, with entries 9 and 10), the survey's list of known clades (entry 16: GTDB's CGIF01 counts as CaMg/MRE), and one change to E5, below. The survey's caller uses Phase 0's `call_lineages.py` v0.3 with `SURVEY_CLADE_GENERA`; the E5 change lives in the survey's own code, and Phase 0's files stay unchanged. Per unit, pooling those of its runs that pass the host check (section 5). E5 is judged over all the survey's units of the same lab; as in entry 9, only named fungal isolates count as unrelated isolates.

**E5 and the known clades** (section 14, choice 4). E5's lab part does not apply to the known clades (E6: CaGg, CaMg/MRE and *Mycoavidus*). Its organelle and cross-talk parts still do. Kit-contaminant genera, other known genera and novel lineages keep the whole of E5.
- *Why.* Under Phase 0's rule, a lineage present at a similar level in 2 or more unrelated isolates of the same lab fails E5 and is called contaminant, before the known-clade step. E5's lab part is there to catch contamination from kits and labs. But MRE are expected in many AMF, and CaGg in Gigasporaceae (section 1), so a lab that cultures several carrying isolates would see a known clade called contaminant because it is common. In the survey, the Ottawa lab's runs alone name 24 isolates in 13 genera.
- *What it changes in Phase 0.* Nothing. No known-clade call in T1 to T5 is "contaminant" (`entry16/both_ways.tsv`), so E5 never failed for a known clade there, and T3's lab kit spike (*Ralstonia*, a kit genus) keeps the whole of E5. Stage 1b checks this: the survey's caller must give entry 16's survey-list calls exactly.
- *Both ways.* The report also gives every known-clade call under Phase 0's whole E5, side by side, as entry 16 did for its two lists.

## 5. Host identity check (new in Phase 1)

**Why.** Labels can be wrong. Phase 0 removed three projects by hand that were filed under AMF names: fecal samples, a patient sample and a spider gut (`overrides.tsv`). A run whose sample is not AMF would give calls for a fungus that is not there.

**Rule, per run.**
1. *Pieces.* The eukaryotic SSU pieces that SSUplex cuts from the run's reads. SSUplex already runs on every read of a run, as in Phase 0 (`run_t1.py`; entry 9), so this needs no extra pass; for Phase 0's own runs, SSUplex's output is used again where it was kept, and run again on the same reads where it was not. Pieces under 60 bp are dropped, as in entry 10, rule 5.
2. *Placement.* VSEARCH against the same SILVA 144 file, with entry 8's command (`--iddef 0`, `--strand both`, every equally best hit, hits at 75% identity or more). A piece is **AMF** if every top hit has Glomeromycota, Glomeromycotina or Glomeromycetes in its taxonomy. It is **fungal** if every top hit is in Fungi.
3. *Result,* with a the AMF pieces, f the fungal pieces and e all placed eukaryotic pieces:
   - **pass**: a ≥ 10 and a ≥ f/10;
   - **fail**: e ≥ 100, and a < 10 or a < f/10;
   - **unchecked**: anything else (too little eukaryotic SSU to tell).
   The 10 is the power rule's (N ≥ 10); the tenth is E2's and E5's 10-fold.
4. *Effect on calls.* A run that fails leaves its unit and is reported on its own ("host check failed"), with its levels. An unchecked run stays in its unit and is flagged in the report. A unit whose runs all fail gets no call.
5. *Reported, never used for calls:* the most common AMF genus among pieces whose top hits share one, next to the labelled genus.

**ITS and long reads.** Phase 0 named ITSxRust (ITS) and AMFsplit (long reads that span the rRNA operon) for this check, besides SSUplex. The rule uses SSU alone (section 14, choice 5), because SSU is enough to tell AMF from not-AMF, so ITSxRust and AMFsplit are not run. They could be added later to report genus or species, never to change a call.

## 6. Order of work

So that a survey stopped early is not a chosen subset, the order is fixed now:
1. Shotgun DNA, then HiFi, by BioProject and then run accession (a run with no BioProject goes by its SRA Study).
2. RNA runs, BioProject by BioProject, in a random order of BioProjects (Python's `random.Random(1).shuffle` on the sorted list), and by run accession within one.

`survey/runs.tsv` numbers the 811 runs in this order.

A unit is called once all its survey runs are processed. If the survey stops early, the report gives the units that were called and lists the rest as not processed.

## 7. Before the lock: three checks

- **Stage 1a, the host check on known hosts.** Run on every Phase 0 run whose host is known. Expected to pass: the shotgun and RNA runs of *G. margarita* BEG34 (B+ and B−, the *Lotus* roots they colonized included), *D. epigaea*, A2, LPA8 and the Ottawa set. Expected to fail: the 3 non-mycorrhizal *Lotus* root runs (plant only); SRR25463646 (patient sample filed as *Oehlia diaphana*); SRR34318875 (spider gut filed as *R. irregularis*); and *L. elongata* AD073's DNA run from T5 (Mortierellomycota, not AMF). Not scored: T3's two outside sets (PRJNA943439 and PRJNA1203428), whose samples mix the fungus with bacteria grown beside it. It also counts the SILVA 144 records the three names match, and checks that they hold *Gigaspora*, *Rhizophagus* and *Diversispora*, the genera of Phase 0's AMF hosts. **Passes if** every expected-pass run passes or is unchecked, and no expected-fail run passes. If it does not pass, the rule in section 5 is revised before the lock.
- **Stage 1b, the same numbers as Phase 0.** The survey script runs, from scratch, on three Phase 0 runs (one shotgun, one RNA and the HiFi run). It must give exactly the per-run counts and levels in Phase 0's committed tables (`t1/levels_entry10.tsv`, `t3/levels.tsv`). Then the caller, given Phase 0's per-run outputs and its unit tables, must give exactly the survey-list calls in `entry16/both_ways.tsv`. This checks that the survey runs Phase 0's method and nothing else. It also times each step, which shows how long the survey will take.
- **Stage 1c, the units.** `survey/runs.tsv`, `survey/units.tsv`, `survey/synonyms.tsv`, `survey/labs.tsv` and `survey/overrides.tsv` are committed. Every survey run has a unit, a lab and a year, and every flagged run has a decision. The papers of the 3 PacBio Sequel and Sequel II runs not stated as HiFi are checked; a run whose paper says HiFi joins the survey.

## 8. What would change the plan

The survey has no kill criteria: Phase 0's tests were its gate. These change the plan:
- Stage 1a or 1b fails: revise and repeat before the lock.
- Stage 1b shows the 602 RNA runs to fetch would take too long: RNA runs use the first 5,000,000 spots instead (section 14, choice 6). RNA runs show presence only, and "present" is a read fraction (n ≥ N = t × total reads), so a smaller sample loses little. Otherwise they keep 20,000,000, as in Phase 0. If the fallback is used, it is chosen before any new RNA run is fetched, and recorded in the deviations log.

## 9. Reporting

- Per unit and lineage: the call and the evidence behind it, as Phase 0's calls tables give them, with the host label, the host check, the lab and the BioProjects.
- Per run: N, n, the level, whether the run is informative, the spread, and the host check (a, f, e, the result and the most common AMF genus).
- Summaries: each known clade by host family and genus (units resident, absent, unresolved, no call); other resident lineages; contaminant calls by genus and lab; runs and units not called, by reason.
- Calls against the expectations of section 1, flagged, with genome traits (E4) where the reads assemble (metaSPAdes or metaFlye, then CheckM2 and GTDB-Tk; Phase 0, 4.2).
- Every known-clade call next to the call Phase 0's whole E5 would give, with the isolates behind any difference (4.3).
- Phase 0's units: their survey calls next to entry 16's.
- Every deviation.

## 10. Out of scope

Viruses (a later module; Phase 0, section 7). RAD runs (deferred, 2.4). Long reads other than HiFi. Single-nucleus and whole-genome-amplified runs. Amplicons, including the 311 bacterial 16S amplicon runs, which could later give a separate check of the known clades, never a call. Runs released after 2026-11-20. Tests of host specificity or ecology.

## 11. Lock checklist

- [x] The choices v0.1 left open settled (section 14), 2026-12-01
- [x] `survey/runs.tsv` made by `scripts/make_survey_runs.py` v0.1 and committed with v0.3 (2026-12-01)
- [ ] Stage 1c: the unit tables committed
- [ ] Stage 1a passed; its report committed
- [ ] Stage 1b passed; its report committed
- [ ] Phase 0 added as the git submodule `phase0/`, pinned at commit 0d6a641; its scripts, `env/*.lock.yml` and `references/DATABASES.md` used unchanged
- [ ] Tag and Zenodo release

## 12. Deviations log

(Empty until the lock.)

## 13. Fixed numbers

| Where | Value |
|---|---|
| Reference titer t | 0.0009396 (Phase 0, stage 0a under entry 10) |
| Marker share m | 0.001403 (Phase 0, stage 0a under entry 10) |
| Power | A run is informative for "absent" if N ≥ 10. With 40 million reads, N is about 37,600 for a mapped lineage and about 53 for a route lineage; a route lineage needs about 7.6 million reads for N ≥ 10 |
| Reads | First 20,000,000 spots (short reads); first 1,000,000 reads (HiFi) |
| Known clades | CaGg, CaMg/MRE (*Moeniiplasma*, and GTDB's CGIF01), *Mycoavidus* (entry 16); they skip E5's lab part (4.3) |
| Host check | Pieces of 60 bp or more; pass: a ≥ 10 and a ≥ f/10; fail: e ≥ 100 and not pass; otherwise unchecked (section 5) |
| Order | Shotgun DNA and HiFi, then RNA by BioProject in a random order, seed 1 (section 6) |

## 14. Choices settled before the lock

Settled by Aaron O'Brien on 2026-12-01, taking the options recommended after v0.1. No survey data had been fetched.

| # | Choice | Settled | Not taken |
|---|---|---|---|
| 1 | Where Phase 1 lives | A new repository, `amf-endosym-phase1`, with Phase 0 as the git submodule `phase0/`, pinned at commit 0d6a641. Phase 0 keeps its own lock and Zenodo record | A folder in Phase 0's repository |
| 2 | RAD runs (2.4) | Deferred: not fetched, since no RAD run is known to come from a positive isolate | Fetched, with levels reported and no calls |
| 3 | References (4.2) | Phase 0's, unchanged | Add GTDB's four MRE genomes, or more AMF hosts; t and m would be measured again |
| 4 | E5 and the known clades (4.3) | Known clades skip E5's lab part; Phase 0's whole E5 reported side by side | Phase 0's whole E5 (v0.1's pick) |
| 5 | ITS and long reads in the host check (5) | SSU alone | Add ITSxRust and AMFsplit, for genus or species reports |
| 6 | RNA read depth (8) | 20,000,000 spots, falling back to 5,000,000 if stage 1b shows it is too slow | 5,000,000 from the start |

## References

- Bianciotto, V., Lumini, E., Bonfante, P., Vandamme, P. (2003). '*Candidatus* Glomeribacter gigasporarum' gen. nov., sp. nov., an endosymbiont of arbuscular mycorrhizal fungi. *IJSEM* 53, 121–124.
- Desirò, A., et al. (2014). Detection of a novel intracellular microbiome hosted in arbuscular mycorrhizal fungi. *ISME J* 8, 257–270.
- Naumann, M., Schüßler, A., Bonfante, P. (2010). The obligate endobacteria of arbuscular mycorrhizal fungi are ancient heritable components related to the Mollicutes. *ISME J* 4, 862–871.
- Ohshima, S., et al. (2016). *Mycoavidus cysteinexigens* gen. nov., sp. nov., an endohyphal bacterium isolated from a soil isolate of the fungus *Mortierella elongata*. *IJSEM* 66, 2052–2057.
- Savary, R., Masclaux, F., Sanders, I.R. (2021). The model arbuscular mycorrhizal fungus *Rhizophagus irregularis* harbours endosymbiotic bacteria with a highly reduced genome. *bioRxiv* 2021.09.13.460061.
- Uehling, J., et al. (2017). Comparative genomics of *Mortierella elongata* and its bacterial endosymbiont *Mycoavidus cysteinexigens*. *Environmental Microbiology* 19, 2964–2983.
