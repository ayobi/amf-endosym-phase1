# Phase 1 protocol: a survey of bacterial endosymbionts in public AMF sequencing data

**Status:** LOCKED v1.0 (2026-12-29), as `protocol-v1-lock`. No survey reads were fetched before the lock. Phase 0 is pinned as the submodule `phase0/` at e188a24, its head at the lock.
**Changes in v1.0 (the lock):** stages 1a and 1b passed and their reports are committed (section 11); Phase 0 is pinned as the submodule `phase0/` at e188a24. Nothing else changed: no rule, threshold, run set or reference moved at the lock. From here any change goes in the deviations log (section 12), with the date and the reason, before the step it affects runs.
**Changes in v0.20:** the runner (`scripts/run_survey.py`) does the runs one at a time and deletes each fetched run's reads once it is routed and profiled, since 0.89 Tbytes will not fit on the disk at once (4.1); the pooled placement waits for the pieces, which are small. Stage 1b's numbers check compares the lineages either table carries rather than the union of both, because `build` writes a zero row for every lineage of every run it is given and the union is a function of the run set, not of the method (section 7). t and m are written out in full in 4.1, not rounded.
**Changes in v0.19:** the survey enters Phase 0's code through a runs table of Phase 0's own shape, `survey/phase0_runs.tsv`, joined from `survey/units.tsv` by `scripts/make_phase0_runs.py` and accepted by Phase 0's `read_runs` (2.6). Where each reused run's Phase 0 outputs come from is resolved and committed before any fetch, in `survey/reuse_sources.tsv` by `scripts/make_reuse_sources.py` (2.5): 143 of 143, from `t3` (106), `stage0a_entry10` (28) and `t1_entry10` (9). T4 assigned the same runs from Logan unitigs, which stand for all of a run's reads and not the first 20,000,000 spots, so its assign and route directories are not sources, and neither are T5's; the test is the files themselves, not the directory's name. The reads those assigns were made from have since been deleted, so the survey has its own `assigned()` (`scripts/survey_assign.py`), which checks for them only when something will open them, and the cached sylph profiles are reused too, with the 13 runs that have none keeping an empty sylph_ani as T4 does (2.5).
**Changes in v0.18:** stage 1a has run: 133 of 133, 120 pass, 5 fail, 8 unchecked, and it passes its criterion (no expected-pass run called fail, no expected-fail run called pass). Six of the eight abstentions turned out to be read length, not weak evidence, so section 5 gains the floor explicitly and every unchecked run now reports which of the two it was. The reason is worked out from counts the row already holds, so the existing 133 rows gain it without placing anything again.
**Changes in v0.17:** `scripts/keep_going.sh` runs stage 1a until it finishes, starting it again whenever it stops, detached from any terminal or tmux session. Two stoppages have each cost about two days of idle time: one an accession NCBI would not serve, one the tmux session itself vanishing, which left no error in the log. A restart costs only the run that was in flight, because every finished run has its row on disk. The log also no longer prints "placing" for a run that already has a row from an earlier pass.
**Changes in v0.16:** `scripts/progress.sh` reports where a pass has got to: whether it is running, rows written of the expected total, errors so far, the pace over the ten most recent runs with a finish time, a note when nothing has been written for more than twice the usual gap, and free disk. It reads only the log and the rows, so it can be run at any time.
**Changes in v0.15:** the runs that failed are tried again, in up to two more passes with a wait that doubles each time (--retry-passes, --retry-wait). SRR9002096 failed with "Failed to call external services" on all three of Phase 0 fetch's attempts, which is NCBI being briefly unreachable, not a bad accession; without a later pass one short outage costs a run.
**Changes in v0.14:** a run that cannot be fetched or placed no longer ends the pass. It is reported as an error and the loop goes on, and because no row is written for it the next pass tries it again; the report is still refused while any run is missing, so a partial pass cannot be read as stage 1a passing. Found when one accession (SRR9002096) killed a job 40 runs in.
**Changes in v0.13:** stage 1a fetches one run ahead (section 7), which should take the survey from about 27 days to about 16, bounded by the download. The loop still waits for its own run's fetch before touching it, a fetch that fails ahead of time is refetched by the loop as before, and a run whose pieces are already written is never fetched; `tests/check_host_check.py` part 4 checks all three by timing a run of four runs with the fetch and the work faked.
**Changes in v0.12:** stage 1a's trial finished on five Phase 0 runs and the host check agreed with the expected list on every one, pass branch and fail branch both (section 7). Section 5 gains what placement costs, measured: a HiFi piece takes 310 times a short-read piece, so sampling does nothing for HiFi or for shotgun DNA and everything for RNA.
**Changes in v0.11:** the host check places a sample of 3,000 pieces, not all of them (section 5, item 6), because placing SRR15311779's 33,691 took 8,500 s and the survey's RNA runs would have taken about 72 days. A run whose estimate is not decisive is still placed in full, so no verdict changes. Measured on the way: the batch files are 1.2 GB each, so 82 GB for a run placed in full, not the 20 GB estimated in v0.10.
**Changes in v0.10:** entry 19's problem met again, in the host check: placing a run's pieces held every tied top hit of the whole run at once, and the kernel killed it at batch 11 of 68 on SRR15311779's 33,691 pieces. The pieces are now placed batch by batch, each batch labelled and dropped, so only each piece's group and genus is kept; the labels are exactly what the hits gave, checked batch for batch in `tests/check_host_check.py`. A run's batch files are deleted once its row is written, since they are about 20 GB a run and 616 RNA runs of them would fill the disk; `--keep-batches` keeps them.
**Changes in v0.9:** stage 1a's trial on SRR15311779 found that both mates of a spot carry the same first word, so the two mates' SSUplex pieces went into one file under the same name and the host check refused it; each piece is now named for its mate, and `--repair-pieces` gives an already-written file unique names so nothing has to be fetched again. The trial also gave the first timings: 2.04 GB fetched in 2035 s (~1.0 MB/s) and 20 million reads through SSUplex in 472 s on 16 threads, which puts the survey's 561 fetches at roughly ten days of downloading and four of compute.
**Changes in v0.8:** the Phase 0 pin moves off 0d6a641: its deviations log now runs to entry 20, which came out of Phase 1's own stage 1c, so the submodule is pinned at Phase 0's head at the lock (e188a24 today) rather than at a commit that contradicts `survey/regroup.tsv`.
**Changes in v0.7:** the calls half of stage 1b is done (section 7): the survey's caller is `scripts/survey_caller.py`, and `scripts/run_stage1b.py` rebuilds every one of entry 16's 679 calls with signal from the per-run levels and gets the same category, call and basis. Mutating the caller showed that stage 1b cannot see the change to E5 at all, because E5's lab part decided no call in Phase 0; 4.3 now says so, and the change is tested on made-up records in `tests/check_stage1b.py`. `run_stage1a.py` checks that fastq-dump, SSUplex and VSEARCH are on PATH before it starts, and no longer deletes a run's reads when a step fails: both after a run died at the SSUplex step half an hour into a fetch, and the deletion in a `finally` threw the 1.7 GB away.
**Changes in v0.6:** the host check of section 5 is written, as `scripts/host_check.py` with `tests/check_host_check.py`; `scripts/run_stage1a.py` runs it end to end, fetching each run, cutting its pieces with SSUplex and deleting its reads; and the runs it scores are listed in `survey/expected_hosts.tsv` (133 of them, with the spot cap each one takes). Two points section 5 left open are settled in writing it: a fungal piece count includes the AMF pieces, which is how `a >= f / 10` was meant; and the check reports the commonest genus of any kind beside the commonest AMF genus, because for a run that fails the useful thing is what the sample actually is. Stage 1a also scores the two bacterial runs stage 1c found, which it expects to come out unchecked with few placed pieces.
**Changes in v0.5:** stage 1c is done (section 7, `survey/DECISIONS.md`). Every item on `survey/UNITS.md`'s list is settled, with its source in a hand table. Checking them found 31 runs that are not what their SRA labels say: PRJEB11767's 29 are whole-genome amplified DNA filed as RNA-Seq, and 2 of PRJNA943439's are bacterial cultures filed under the fungus. With those out the survey has 704 runs in 74 units (2.1, 2.2). Sc2a to Sc2e are lines of Sc2 and DAOM197198w is a line of DAOM 197198 (`survey/lines.tsv`); five isolates are confirmed as one culture shared between labs (`survey/isolates.tsv`).
**Changes in v0.4:** a rule for community amplicons filed as RNA-Seq or WGS takes 76 runs out (2.1), so 735 runs are in the survey (`scripts/make_survey_runs.py` v0.2). `survey/units.tsv` made by `scripts/make_units.py` v0.1, with the hand tables `survey/labs.tsv`, `survey/synonyms.tsv` and `survey/overrides.tsv`, checked with `tests/check_units.py` (2.2). 2.3 corrected to Phase 0's rule: a total RNA run can be informative for "absent".
**Changes in v0.3:** `survey/runs.tsv` and `survey/RUNS.md` made by `scripts/make_survey_runs.py` v0.1, checked with `tests/check_survey_runs.py` (2.1, section 6). Sections 2.5, 3 and 8 corrected: T1 only mapped the 10 JGI metatranscriptomes, so the survey runs their route too, and 666 runs are to be fetched, not 656.
**Changes in v0.2:** the six choices v0.1 left open are settled (section 14). One differs from v0.1's pick: the known clades skip E5's lab part (4.3).
**Builds on:** Phase 0 (github.com/ayobi/amf-endosym-phase0), locked as `protocol-v1-lock.3` (Zenodo concept DOI 10.5281/zenodo.24406915), with its deviations log, entries 1 to 20, as of commit e188a24 (entry 20 came out of Phase 1's stage 1c: two T3 hyphosphere runs are bacterial cultures, 2.1). Phase 0 tested the caller on known cases: K1, K2 and K3 passed, and T4 sent the survey to raw reads.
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
| Shotgun DNA, short reads (genome, Hi-C, DNA metagenome) | 79 | yes | what Phase 0 tested |
| HiFi long reads | 9 | yes, mapped lineages only (4.1) | the caller's long-read mode (`-x map-hifi`, entry 4) |
| RNA, short reads (not small RNA) | 616 | yes, presence only (2.3) | RNA can show presence, and for the known clades it counts toward "resident" |
| RAD (reduced representation) | 605 | no: deferred | 2.4 |
| Long reads not stated as HiFi (PacBio RS, RS II, Sequel and Sequel II; Oxford Nanopore) | 96 | no |  the caller takes long reads only as HiFi (entry 13): read assignment needs 95% identity over 80% of the read (4.1), and no other long-read test exists (Phase 0, section 7) |
| Single nucleus or whole-genome amplified | 697 | no | uninformative (Phase 0, section 2): sorting nuclei strips cytoplasmic bacteria |
| Small RNA | 26 | no | uninformative (Phase 0, section 2) |
| RNA, not short reads (one capillary run, one Nanopore run) | 2 | no | |
| Amplicons | 2,674 | no | the caller never runs on amplicons (entry 13) |
| Amplicons filed as WGS or RNA-Seq | 99 | no | 23 runs of PRJNA277029, PCR amplicons of four fungal genes (entry 13, choice 3); 76 community amplicons, by the rule below |
| Not AMF material | 4 | no | the sample is a bacterial culture, not the fungus (stage 1c) |
| **Total** | **4,907** | | |

**Amplicons filed as other data.** A run that would be shotgun DNA, HiFi or RNA on short reads is an amplicon run if its SRA LibrarySelection is PCR or RT-PCR and it holds 100 Mbp or less. This takes out 76 runs in 18 projects, all of them community surveys: the 22 runs of SRP007004 (454 GS FLX, "Mycorrhizal legacies of plant invasion", MPG Operations), the 32 of PRJNA1202063 (AM fungal communities in the rhizosphere soil of sugarcane), and 22 runs of 10 to 53 Mbp in 16 small projects whose isolate fields say "soil fungi", "phyllosphere fungi" and the like (PRJNA796745, for one, is the phyllosphere fungi of *Reaumuria songarica*). Checked on NCBI on 2026-12-01. Larger runs with PCR selection, such as T3's Ottawa RNA runs, are real RNA-seq or shotgun libraries and stay.

**Runs whose labels are wrong.** A few runs are not what their SRA labels say, and stage 1c read their records and papers (`survey/DECISIONS.md`). `survey/regroup.tsv` moves those runs, each with its source, and the script reads it before every other rule. It holds two findings. PRJEB11767's 29 runs are filed as RNA-Seq, but their library source is GENOMIC and the project's own record says the DNA was whole-genome amplified with REPLI-g, so they join the single nucleus and WGA group. Four runs of PRJNA943439 are cultures of *Pseudomonas* sp. H2 and *Streptomyces* sp. D1, two hyphosphere bacteria its paper sequenced; every BioSample of that project carries the one organism name *Rhizophagus irregularis*, so 2 of them were in the survey as shotgun DNA of MUCL 43194. They go to a group of their own, "not AMF material".

So the survey calls from 704 runs. A long-read run counts as HiFi if its record or paper says so: the 9 HiFi runs say so in their library names, and stage 1c checked the three Sequel runs that do not (none is HiFi; two are the bacterial genomes above). Grouping is done by a script, `scripts/make_survey_runs.py`, which writes `survey/runs.tsv` with each run's group and reason; it is committed before any survey reads are fetched.

**2.2 Units.** Calls are per isolate or line, as in Phase 0 (section 2; B+ and B− are different lines). The survey has to name the unit of every run from metadata, so `scripts/make_units.py` writes `survey/units.tsv` from the inventory and the SRA run tables, with hand corrections in `survey/overrides.tsv`, each with a reason (as Phase 0, 3.2). For every run it gives the unit, the isolate (for E5), the lab (for E5), the year (for E1) and the RNA prep, with the source of each value. It is committed before any survey reads are fetched, because the calls depend on which runs share a unit.
- *Phase 0's runs* keep Phase 0's unit, isolate, lab and RNA prep. Survey runs of the same isolate and line join a Phase 0 unit, except the units that are not one line of a culture: the BEG34 runs whose line is not stated (HiFi, JGI), and T3's two outside sets.
- *Isolate names* come from an override, else the isolate or strain fields (the inventory's isolate_hint), else the strain part of the organism name ("Glomus sp. acp3"). The organism's own words and a leading "isolate" come off. A name that describes a sample rather than a culture ("soil fungi", "multiple set 1", "peptide treated") means no isolate. Names match after removing spaces, hyphens and case, so "DAOM-197198" and "DAOM197198" are one isolate, but only within one genus: *Geosiphon pyriformis* "uo1" and *Paraglomus occultum* "Uo1" are two isolates. Matching within a genus, not a species, keeps renamed species together: the run filed as *Rhizophagus intraradices* C2 (PRJNA209037) joins *R. irregularis* C2. Old genus names are first mapped to current ones from NCBI Taxonomy's synonyms. Any other synonym needs a source (NCBI's own organism name, such as "DAOM 181602=DAOM 197198", a culture collection record or a paper) and goes in `survey/synonyms.tsv`.
- *Lines.* Differently named lines of one isolate are separate units, and related isolates for E5: B+ and B−, from an override or the inventory's pair hint. A name that a source shows to be a line of another isolate (Sc2a is a single-spore line of Sc2) is written as that isolate and line, in `survey/lines.tsv` with its source: the two are then one isolate for E5 but keep their own units and their own calls. A run whose line is not stated is not pooled with a named line.
- *No isolate name.* The run's BioSample is its unit (field roots, spore metagenomes, "fungus metagenome" records). Its calls mean "in the AMF of this sample", and the report says so.
- *Lab.* The SRA center name, mapped to one lab per research group in `survey/labs.tsv` (for example, "UNIVERSITY OF OTTAWA" and "OTTAWA UNIVERSITY" are one lab). For GEO submissions, the lab comes from the GEO series or the paper; until it is looked up, each GEO BioProject is a lab of its own and is flagged.
- *Year.* The BioSample collection year; a missing date counts as the same year (entry 9).
- *RNA prep.* As entry 9: an RNA run is total RNA only if its paper or SRA record says the library was made without poly-A selection. From the SRA record: LibrarySelection PolyA or Oligo-dT is poly-A; Inverse rRNA (rRNA removed) is total RNA; anything else states no prep and counts as poly-A.
- *Result* (`survey/UNITS.md`): 704 runs in 74 units, 54 of a named isolate or line (43 isolates) and 20 of one BioSample. The labs of the 8 GEO submissions were looked up on 2026-12-01, in their GEO and SRA records and papers (`survey/overrides.tsv`): 5 are the Roux lab at LRSV Toulouse, as is the "UNIVERSITY TOULOUSE III" submission (`survey/labs.tsv`). Stage 1c settled the rest on 2026-12-16 and nothing is left open (`survey/DECISIONS.md`): five isolates are one culture shared between labs (`survey/isolates.tsv`; DAOM 197198 is in 13 of them), Sc2a to Sc2e are lines of Sc2, and DAOM197198w is a line of DAOM 197198 (`survey/lines.tsv`). 410 runs have no collection year, which no source can supply; a missing year counts as the same year (entry 9).

**2.3 RNA runs.** As in Phase 0 (entries 7 and 9): the SSU route only, and never used for E1 or E2. A poly-A run (and a run that states no prep) is never informative for "absent" and is not activity evidence (E3). A total RNA run follows the power rule like a DNA run, so it can be informative for "absent" (Phase 0 4.1; `call_lineages.py`), and it is activity evidence. RNA runs count toward the known-clade rule (present in 2 or more runs of the line, 4.1 step 3). Of the survey's 616 RNA runs, 2 are total RNA by their SRA records, 178 are poly-A by their GEO or SRA records or by Phase 0's reading of their papers (entry 9), and 436 state no prep.

**2.4 RAD runs.** A RAD library samples DNA at restriction sites, so a lineage's read fraction depends on how many sites its genome has as well as on its titer, and t was set on shotgun DNA. Phase 0 deferred its RAD test (`controls.tsv`, RIRR_DDRAD_PANEL), whose positives are A2 and LPA8. The inventory's RAD runs name 54 isolates, and neither A2 nor LPA8 is among them; 30 runs (PRJEB39082) name none. With no RAD positive, nothing can check a RAD call. So RAD is deferred: its runs are not fetched (section 14, choice 2).

**2.5 Phase 0's runs.** 153 survey runs were processed in Phase 0 with the full index under entry 10: 45 shotgun, 1 HiFi and 107 RNA (T1 after entry 10, T2's kept-in arm, and T3 without spikes). Two more of Phase 0's shotgun runs are out of the survey as bacterial cultures (2.1). For 143 of them, Phase 0's per-run outputs are reused, not made again: the reads, the index and the rules are the same. The other 10 are the JGI metatranscriptomes, which T1 only mapped (they were reported, not scored), so the survey processes them in full. The calls are made again for every unit, since units now pool runs from across the survey. `survey/runs.tsv` gives each run's Phase 0 tests and what is reused.

**The read files of a reused run.** Phase 0's `assigned()` checks that every file an assign directory records is still on disk, at the same path and the same size, before it reuses that directory's counts. The 143 reused runs were assigned in November and their reads were deleted afterwards to make room, so the check fails for all of them. The survey therefore uses its own `assigned()` (`scripts/survey_assign.py`), which makes that one check conditional and leaves Phase 0's others as they are. It is conditional on whether anything will open a read: on the reuse path `route_view` links the source's tool outputs into the view, and `route_new` then skips `mate_fasta` for a mate whose `{stem}.ssuplex.json` is there (for DNA also `{stem}.singlem_names.txt`), takes its rows from `collect_found`, which returns from `{stem}.found.tsv` without reading the FASTQ, and aligns the linked `{stem}.found.fastq.gz`. The survey's `assigned()` tests for those files, one mate at a time, and applies Phase 0's check unchanged whenever one is missing. A run whose route is "none" has no tool reading a read file at all.

**The sylph profile of a reused run.** `sylph()` is the third and last thing that would open a read file: it profiles the run's reads against the index's `bacteria.syldb` unless its tsv is already there. 130 of the 143 have one, in `t3` (107) and `t1_entry10` (24, which covers the runs whose assign comes from `stage0a_entry10`, since stage 0a does not run sylph); `survey/reuse_sources.tsv` records which, in `sylph_dir`. Unlike an assign, a sylph tsv does not record the database it was profiled against, and the syldb path did not change between index versions, so there is nothing in the file itself to check: only a directory that qualified for an assign is used, and that is a weaker guarantee than the one on the assign, stated here as weaker. The remaining 13 keep an empty `sylph_ani`, as T4's runs already do (`run_t4.py`), and no call changes: section 10 lists sylph as reported as a cross-check that does not change calls, and `call_lineages.py` never reads it. So no run is fetched for sylph's sake.

What this gives up is stated here rather than left implied: the original check tied a cached assign to the bytes it was made from, and with the files gone that tie cannot be made good. What still holds is that assign.json records the platform, the minimap2 version, the index's `refs_md5` and `overlaps.tsv`'s md5, and the survey checks all four; that `survey/reuse_sources.tsv` has already established that the index is entry 10's and that the assign was made from the run's own reads and not from unitigs; and that an SRA accession is immutable, so any run can be fetched again and the check made good if it is ever doubted. Each row of `survey/reuse_sources.tsv` carries `inputs_present`, so which runs were reused without that verification is on the record. The alternative, fetching the 143 again, is about 1.7 Tbytes on top of the survey's own 0.89, and 35 of them would need their Logan unitigs built again rather than a fetch.

**2.6 The runs table.** The survey runs Phase 0's method by running Phase 0's code, and that code starts from a runs table of its own shape (`run_t1.RUN_COLS`). `scripts/make_phase0_runs.py` writes it as `survey/phase0_runs.tsv`, joined from `survey/units.tsv`, which already settled every value it needs (2.2). It decides nothing itself; two columns are not in units.tsv and are fixed here. `scored` is "yes" for every survey run, since the survey scores every unit it calls and Phase 0's reader requires a unit's runs to agree. `reuse` is empty for every survey run, because in Phase 0 it means that run's stage 0a outputs, which is not what 2.5 means by reuse; the survey's own value is carried in `note` so nothing is lost. The table is checked by Phase 0's `read_runs`, which accepts all 704 rows in 74 units, and by `tests/check_phase0_runs.py`.

## 3. Reads

- **Raw reads**, as T4 decided (`t4/T4.md`: Logan missed 2 of 19 positive runs, over the 10% limit).
- **Short reads:** the first 20,000,000 spots of each run, fetched as in entry 5 (`fastq-dump --split-files --skip-technical --gzip -X 20000000`, sra-tools 3.4.1). **HiFi:** the first 1,000,000 reads (entry 9).
- **To fetch:** 561 runs, the 551 that Phase 0 did not process and the 10 it only mapped: about 1.8 Tbp, or 0.9 TB as SRA stores it (`survey/RUNS.md`). RNA is most of it (519 runs, about 1.6 Tbp). RAD would add 295 Gbp.
- **Storage.** A run's reads are deleted once its outputs are written and checked. Only the outputs are kept.

## 4. Per-run steps and calls

**4.1 Per run.** Phase 0's steps, as T1 and T3 ran them under entry 10, unchanged:
1. Read assignment against the full index (entries 4 and 10).
2. The route, on reads with no passing alignment: SingleM in DNA runs, keeping reads it places in Bacteria; SSUplex, keeping bacterial SSU (entries 7 and 9). Organelle reads leave the route, and split reads are reported with their lineage (entries 9 and 10). SSU pieces are placed against SILVA 144 with VSEARCH (entries 7, 8 and 10); pieces that tie across genera, and novel pieces under 60 bp, are unplaced.
3. The spread check, in DNA runs (entry 10, rule 6).
4. sylph, reported only (4.2).
5. Levels with Phase 0's t = 0.0009395525 and m = 0.001403233296 (stage 0a under entry 10; read every run from its committed `stage0a/fractions_entry10.tsv` and `stage0a/marker_share_entry10.tsv` and checked against those values, not rounded ones): N, n, present, low or absent, and whether the run is informative. Cross-talk is judged within a BioProject, over the survey's runs of that BioProject.

HiFi runs are mapped only, as T1 mapped its HiFi run (entry 9): steps 1 and 3 to 5, with the `-x map-hifi` index, and no route, since m was measured on short reads. Their units get route lineages from their short-read runs, if they have any.

SSUplex runs in parts of 50 million reads (entry 18), and placements are held as entry 19 holds them.

The runs are done one at a time, not fetched and then processed: 561 runs are fetched (2.4), about 0.89 Tbytes of them, which is more than the disk holds. Each run is fetched, assigned, routed and profiled with sylph, its SSU pieces are kept, and its reads are deleted before the next run is fetched, which is what stage 1a did and for the same reason. The next run is fetched while the current one is processed. Step 3's placement is pooled over every run, so it waits until all of them are done; it needs the pieces, which are small, and not the reads. The organelle and split checks after it read the route directory, so they need no reads either. A reused run (2.5) is never fetched, and nothing of Phase 0's is deleted. The references, the index, the databases and their releases are Phase 0's.

**4.2 References.** Phase 0's references, exactly (section 14, choice 3), so the survey runs the method that was tested. Two additions were weighed:
- *The four MRE genomes that GTDB holds* (entry 16, "left open"). Not added: with the survey's list of clades (entry 16), an MRE that SingleM names CGIF01 is already a known clade. Adding genomes would change the index, and so t and m, which were measured with it.
- *Host assemblies for more AMF genera.* Not added: an AMF assembly made from spores can carry symbiont contigs (three of Phase 0's five did, 3.4), and reference cleaning only finds symbionts that have a reference.

What this costs: the fungal reads of hosts with no assembly are not counted as fungal. E2 compares one isolate's runs with each other, so the shortfall is much the same in each. Those fungal reads also go into the route, where SingleM's Bacteria rule and SSUplex's sorting drop them (entry 7).

**4.3 Calls.** Phase 0's rule (4.1, with entries 9 and 10), the survey's list of known clades (entry 16: GTDB's CGIF01 counts as CaMg/MRE), and one change to E5, below. The survey's caller uses Phase 0's `call_lineages.py` v0.3 with `SURVEY_CLADE_GENERA`; the E5 change lives in the survey's own code, and Phase 0's files stay unchanged. Per unit, pooling those of its runs that pass the host check (section 5). E5 is judged over all the survey's units of the same lab; as in entry 9, only named fungal isolates count as unrelated isolates.

**E5 and the known clades** (section 14, choice 4). E5's lab part does not apply to the known clades (E6: CaGg, CaMg/MRE and *Mycoavidus*). Its organelle and cross-talk parts still do. Kit-contaminant genera, other known genera and novel lineages keep the whole of E5.
- *Why.* Under Phase 0's rule, a lineage present at a similar level in 2 or more unrelated isolates of the same lab fails E5 and is called contaminant, before the known-clade step. E5's lab part is there to catch contamination from kits and labs. But MRE are expected in many AMF, and CaGg in Gigasporaceae (section 1), so a lab that cultures several carrying isolates would see a known clade called contaminant because it is common. In the survey, the Ottawa lab's runs alone name 23 isolates in 13 genera (`survey/units.tsv`).
- *What it changes in Phase 0.* Nothing. No known-clade call in T1 to T5 is "contaminant" (`entry16/both_ways.tsv`), so E5 never failed for a known clade there, and T3's lab kit spike (*Ralstonia*, a kit genus) keeps the whole of E5. Stage 1b checks this: the survey's caller must give entry 16's survey-list calls exactly, and it does (section 7).
- *What stage 1b cannot show.* It gives no evidence either way about the change itself. E5's lab part decided no call in T1 to T5 in any category, so keeping it, dropping it for the known clades, or dropping it for every category all reproduce entry 16's calls exactly (checked by mutating the caller). The change is therefore tested on made-up records, where E5's lab part does fire: `tests/check_stage1b.py` part 1 shows a known clade present at a similar level in 3 isolates of one lab escaping it while a kit genus, another known genus and a novel lineage do not.
- *Both ways.* The report also gives every known-clade call under Phase 0's whole E5, side by side, as entry 16 did for its two lists.

## 5. Host identity check (new in Phase 1)

**Why.** Labels can be wrong. Phase 0 removed three projects by hand that were filed under AMF names: fecal samples, a patient sample and a spider gut (`overrides.tsv`). A run whose sample is not AMF would give calls for a fungus that is not there.

**Rule, per run.**
1. *Pieces.* The eukaryotic SSU pieces that SSUplex cuts from the run's reads. SSUplex already runs on every read of a run, as in Phase 0 (`run_t1.py`; entry 9), so this needs no extra pass; for Phase 0's own runs, SSUplex's output is used again where it was kept, and run again on the same reads where it was not. Pieces under 60 bp are dropped, as in entry 10, rule 5.
2. *Placement.* VSEARCH against the same SILVA 144 file, with entry 8's command (`--iddef 0`, `--strand both`, every equally best hit, hits at 75% identity or more), in batches of 500. Entry 19's problem is here too: a short SSU piece ties with thousands of SILVA sequences, so each batch is labelled and dropped, and only each piece's group and genus is kept. A batch's output is kept while the run is placed, so an interrupted placement resumes, and deleted once the run's row is written. A piece is **AMF** if every top hit has Glomeromycota, Glomeromycotina or Glomeromycetes in its taxonomy. It is **fungal** if every top hit is in Fungi.
3. *Result,* with a the AMF pieces, f the fungal pieces (the AMF ones among them: every AMF piece is a fungal piece, which is what `a >= f / 10` weighs) and e all placed eukaryotic pieces:
   - **pass**: a ≥ 10 and a ≥ f/10;
   - **fail**: e ≥ 100, and a < 10 or a < f/10;
   - **unchecked**: anything else (too little eukaryotic SSU to tell).
   The 10 is the power rule's (N ≥ 10); the tenth is E2's and E5's 10-fold.
4. *Effect on calls.* A run that fails leaves its unit and is reported on its own ("host check failed"), with its levels. An unchecked run stays in its unit and is flagged in the report. A unit whose runs all fail gets no call.
5. *Reported, never used for calls:* the most common AMF genus among pieces whose top hits share one, next to the labelled genus, and beside it the most common genus of any kind, which is what says what a failing run really holds. A genus is read only where every top hit shares it at 94.5% identity or more and the organism's own name begins with it; otherwise the piece has none, rather than a guess. A run with fewer than 100 placed eukaryotic pieces is reported with that count, because "unchecked" covers two very different runs: one with little SSU, and one whose sample holds no eukaryote at all. Stage 1c found two runs of the second kind, bacterial cultures filed under the fungus (2.1), and took them out by hand; the check cannot fail such a run.
6. *How many pieces are placed.* A sample of 3,000, drawn at random with the run's own accession as the seed, so a rerun places the same pieces. The sample's counts are scaled to the run, and the verdict is taken from that estimate only where the estimate is decisive: the same verdict when it is doubled and when it is halved. Where it is not, the run is placed in full and the full counts decide. Sampling therefore changes how long an easy run takes, never a verdict. The table's count columns are what was measured; `sampled` and `of_pieces` say how many pieces that was. Why: placing SRR15311779's 33,691 pieces took 8,500 s (VSEARCH keeps every tied top hit, entry 19), which over the survey's 616 RNA runs would be about 72 days of placement against 10 of fetching; a sample makes it about 5. `--sample 0` places every run in full.
7. *The read-length floor, and what it means.* A piece under 60 bp is never placed, and SSUplex cuts only
the part of a read that matches SSU, so a piece is shorter than the read it came from. A run whose reads
are shorter than 60 bp therefore has no placeable piece at all and cannot be checked, whatever its content.
Stage 1a met this on five runs of Phase 0's T3 Ottawa set (50 bp reads: 625, 430, 570, 530 and 383 pieces,
longest 50 bp, none placed) and on SRR25463646 (longest 43 bp). The floor bites above 60 bp too: the
shotgun run SRR36098601 passes, but its pieces average 47 bp and only 240 of its 1,361 clear the floor. The
survey holds 5 runs whose reads are under 60 bp, 7 under 75 and 94 under 100, so read length alone does not
say which runs will be checkable; the report says for each unchecked run whether its pieces were all too
short or merely too few. This makes the host check stricter than Phase 0's own method, which also maps
reads and so still had evidence on the Ottawa runs.
8. *What it costs, measured* (stage 1a's trial, five Phase 0 runs, 16 threads). A short-read piece takes 0.25 to 0.44 s to place, a HiFi piece 86 s: 310 times more, because a HiFi piece is a whole SSU gene rather than a 150 bp fragment and entry 8's search aligns against every candidate. Sampling therefore does nothing for HiFi (177 pieces in the run tried, far under 3,000) or for shotgun DNA (1,518), and everything for RNA (31,148 to 40,306). Over the survey: RNA about 6.0 days, DNA 0.6, HiFi 1.6, so about 8 days of placement against 11 of fetching and 8 of SSUplex.
9. *The scripts.* `scripts/host_check.py`, with `tests/check_host_check.py`, and `scripts/run_stage1a.py` around it for stage 1a. It places the pieces, applies the rule and writes `survey/host_check.tsv` and `survey/HOST_CHECK.md`; it never changes a level, a count or a call, so applying rule 4 is the caller's work.

**ITS and long reads.** Phase 0 named ITSxRust (ITS) and AMFsplit (long reads that span the rRNA operon) for this check, besides SSUplex. The rule uses SSU alone (section 14, choice 5), because SSU is enough to tell AMF from not-AMF, so ITSxRust and AMFsplit are not run. They could be added later to report genus or species, never to change a call.

## 6. Order of work

So that a survey stopped early is not a chosen subset, the order is fixed now:
1. Shotgun DNA, then HiFi, by BioProject and then run accession (a run with no BioProject goes by its SRA Study).
2. RNA runs, BioProject by BioProject, in a random order of BioProjects (Python's `random.Random(1).shuffle` on the sorted list), and by run accession within one.

`survey/runs.tsv` numbers the 704 runs in this order.

A unit is called once all its survey runs are processed. If the survey stops early, the report gives the units that were called and lists the rest as not processed.

## 7. Before the lock: three checks

- **Stage 1a, the host check on known hosts.** Run on every Phase 0 run whose host is known. The list is `survey/expected_hosts.tsv`, 133 runs, each with what is expected of it and why; `scripts/run_stage1a.py` fetches them, cuts their pieces and scores them, and writes `survey/host_check.tsv` and `survey/HOST_CHECK.md`. Phase 0 kept no eukaryotic SSU output (`run_stage0a_m.py` deletes it), so the reads are fetched again; each run's reads are deleted once its pieces and its SSUplex counts are written, and not before, so a run that fails keeps its reads for the retry. The next run's reads come down while this one is turned into pieces and placed, one run ahead, because the fetch uses the network and nothing else and the rest uses the CPU and nothing else: measured over the survey, about 11 days of fetching beside 16 of compute, which would otherwise run one after the other. At most two runs' reads are on disk at once, and a run already placed is never fetched, so a restart costs no download. `--no-fetch-ahead` turns it off. Expected to pass: the shotgun and RNA runs of *G. margarita* BEG34 (B+ and B−, the *Lotus* roots they colonized included), *D. epigaea*, A2, LPA8 and the Ottawa set. Expected to fail: the 3 non-mycorrhizal *Lotus* root runs (plant only); SRR25463646 (patient sample filed as *Oehlia diaphana*); SRR34318875 (spider gut filed as *R. irregularis*); and *L. elongata* AD073's DNA run from T5 (Mortierellomycota, not AMF). Expected to be unchecked, with fewer than 100 placed pieces: SRR23819454 and SRR23819564, the two bacterial cultures of stage 1c (2.1), which the check cannot fail and which are there to show that it cannot. Not scored: the rest of T3's two outside sets (PRJNA943439 and PRJNA1203428), whose samples mix the fungus with bacteria grown beside it. It also counts the SILVA 144 records the three names match, and checks that they hold *Gigaspora*, *Rhizophagus* and *Diversispora*, the genera of Phase 0's AMF hosts. **Passes if** every expected-pass run passes or is unchecked, no expected-fail run passes, and the two bacterial runs come out unchecked. If it does not pass, the rule in section 5 is revised before the lock.
- **Stage 1b, the same numbers as Phase 0.** Two halves, which run separately; `scripts/run_stage1b.py` runs both and writes `survey/stage1b_calls.tsv` and `survey/STAGE1B.md`.
  - *The calls.* **Done, 2026-12-17.** The caller, given Phase 0's per-run outputs and its unit tables, must give exactly the survey-list calls in `entry16/both_ways.tsv`. All 679 calls with signal match, category, call and basis. Entry 16 derived those by a shortcut from the calls tables (a route lineage in CGIF01 changes category, and in 4.1's order that changes one step only); the check rebuilds them the long way, from the per-run levels, so the shortcut and the survey's caller (`scripts/survey_caller.py`) are checked against each other. It needs only the committed tables, so it can run at any time.
  - *The rule, on Phase 0's runs.* **Done, 2026-12-19.** Five runs placed and scored, and all five agree
    with `survey/expected_hosts.tsv`: SRR15311777, SRR15311778 and SRR15311779 fail (0 to 2 AMF pieces
    against 2,690 to 3,331 placed), SRR10215377 passes (321 AMF of 329 fungal) and SRR36031820, the HiFi
    run, passes (166 of 166). Both branches of the rule have now decided a real run.
  - *The numbers.* The survey's per-run runner runs, from scratch, on three Phase 0 runs: a shotgun DNA run, an RNA run and the HiFi run (SRR36098601, SRR1659836, SRR36031820; T1 has no total-RNA run, so the RNA one is poly-A). It must give exactly the per-run counts and levels in Phase 0's committed tables (`t1/levels_entry10.tsv`, `t3/levels.tsv`). It also times each step, which shows how long the survey will take. Waiting on the runner, which is the next thing to write.

  Together these check that the survey runs Phase 0's method and nothing else.
- **Stage 1c, the units. Done, 2026-12-16** (`survey/DECISIONS.md`). `survey/runs.tsv`, `survey/units.tsv`, `survey/regroup.tsv`, `survey/synonyms.tsv`, `survey/lines.tsv`, `survey/isolates.tsv`, `survey/labs.tsv` and `survey/overrides.tsv` are committed. Every survey run has a unit, a lab, and the year where its BioSample has one (410 of 704 have none). Every item in `survey/UNITS.md`'s list has a decision, with its source in the hand table that carries it. The papers of the 3 PacBio Sequel and Sequel II runs not stated as HiFi were read: none is HiFi, so none joins the survey, and two of them are bacterial cultures (2.1).

## 8. What would change the plan

The survey has no kill criteria: Phase 0's tests were its gate. These change the plan:
- Stage 1a or 1b fails: revise and repeat before the lock.
- Stage 1b shows the 519 RNA runs to fetch would take too long: RNA runs use the first 5,000,000 spots instead (section 14, choice 6). RNA runs show presence only, and "present" is a read fraction (n ≥ N = t × total reads), so a smaller sample loses little. Otherwise they keep 20,000,000, as in Phase 0. If the fallback is used, it is chosen before any new RNA run is fetched, and recorded in the deviations log.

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
- [x] `survey/runs.tsv` made by `scripts/make_survey_runs.py` v0.3 and committed with v0.5 (2026-12-16)
- [x] Stage 1c: the unit tables committed (`survey/units.tsv` v0.2 made 2026-12-16), and `UNITS.md`'s list settled, 2026-12-16 (`survey/DECISIONS.md`)
- [x] Stage 1a passed on all 133 runs; `survey/HOST_CHECK.md` committed 2026-12-28 (2f0f6f9). 120 pass, 5 fail, 8 unchecked; the 8 are runs whose reads are too short to place, which section 5 did not foresee and `survey/expected_hosts.tsv` now records.
- [x] Stage 1b passed, both halves; `survey/STAGE1B.md` committed 2026-12-29 (3431dfe). All 679 calls with signal match entry 16, and all 105 lineages compared of SRR36098601, SRR1659836 and SRR36031820 have Phase 0's counts, levels and per-run totals.
- [x] Phase 0 added as the git submodule `phase0/`, pinned at e188a24, its head at the lock. e188a24 changes only Phase 0's `PROTOCOL.md` and a description field of `controls.tsv` against 0d6a641, which the stages ran against; no script and no output Phase 1 reads differs, so the stages were not run again. Entry 20's four runs had already left the survey (2.1, `survey/regroup.tsv`).
- [ ] Tag and Zenodo release

## 12. Deviations log

(No deviations yet.)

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
| Amplicons filed as other data | SRA LibrarySelection PCR or RT-PCR, and at most 100 Mbp (2.1) |
| Runs in the survey | 704, in 74 units (2.1, 2.2); 561 to fetch (section 3) |

## 14. Choices settled before the lock

Settled by Aaron O'Brien on 2026-12-01, taking the options recommended after v0.1. No survey data had been fetched.

| # | Choice | Settled | Not taken |
|---|---|---|---|
| 1 | Where Phase 1 lives | A new repository, `amf-endosym-phase1`, with Phase 0 as the git submodule `phase0/`, pinned at Phase 0's head at the lock. Phase 0 keeps its own lock and Zenodo record | A folder in Phase 0's repository |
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
