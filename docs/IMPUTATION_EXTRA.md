# The imputation extra

`just-vcf[imputation]` (RM365, RM366; D10, D12, D15). **Being built on the branch `imputation-extra`; nothing here is public yet**, and nothing of it is in
`just_vcf.__all__`. It does two things with a reference panel of phased people, on the user's own machine and without network:

- **phase** a sequenced person's heterozygous places, each join between neighbours with a measured confidence;
- **impute** a chip file: what the chip read stays as read, the panel's other places get a probability for each genotype, and a place neither can answer says why.

It calls no variants. An engine does the modelling and is a separate program the user installs: Beagle 5.5 (GPL, a jar) and GLIMPSE2 (MIT, static binaries).
Neither is in this package. `docs/TRUST.md` allows both on public data only.

## Modules

The core imports `just_vcf.imputation` for `state_imputed_from` alone. Every other module of the package is imported by name, and one that needs numpy or
pysam raises an `ImportError` naming the extra. Shared types are in `just_vcf.imputation.contract`; requirement ids are its docstring's.

| Module | Holds |
|---|---|
| `contract` | vocabularies, frame schemas, `Panel`, `EngineJob`, `EngineResult`, `Engine`, `RunRecord`, `EngineError` |
| `panel` | `fetch_contig`, `build_panel`, `open_panel`, `subset_panel(panel, folder, *, exclude=None, keep=None, relatives=True, contigs=None, allow_lost=False, threads=1)`, `scramble_panel` (the control: each place's haplotypes shuffled among people), `upgrade_panel` (an older layout, without a rebuild), `panel_manifest`. Kin: `read_people`, `pedigree_of(panel)` (everybody the source lists, held or not), `families(pedigree, samples=None)`, `relatives_of(pedigree, samples)`. A source phased only within sets is refused. A subset that would need a record the build dropped is refused unless `allow_lost` |
| `genetic_map` | `GeneticMap.from_plink(path)`, `.from_glimpse(path)`, `.cm(chrom, positions)`, `.length_cm(chrom)`, `.write(path, chrom, map_format, contig_name)`; `x_region(pos)`; `test_chromosomes(map, *, seed, share=0.25)` |
| `runner` | `job_folder(root=None)` (context manager: a private folder of its own under `root`, removed on success and on failure); `offline_prefix() -> list[str]`; `run_program(argv, *, folder, env=None, timeout_s=None) -> ProgramRun` (adds the prefix itself; raises `EngineError`; leaves the program's own words in `run-<n>.stderr` and `.stdout` in the folder, for an adapter to read and never to repeat); `program_digest(path) -> str` |
| `engine_io` | `write_target(target, path, *, contig_name, likelihoods=False) -> Path` (BGZF and `.tbi`, sample `sample`); `check_target(target, sites) -> None`; `read_engine_rows(path, target, *, chrom) -> tuple[DataFrame, int \| None]`; `check_engine_rows(rows, sites, decimals, *, need_haplotypes) -> None` |
| `beagle` | `Beagle(jar=None, java="java")`, an `Engine` |
| `glimpse` | `Glimpse2(folder=None)`, an `Engine` that phases |
| `phase` | takes one facet that went through `resolve_ref` and `normalize`; FILTER is not read, so the caller passes the calls that count. `phase_from_panel(loaded, panel, engine, *, genetic_map, seed, repeats=12, contigs=None, silence_as_reference=False, calibration=None, reads=None, threads=1, memory_gb=8.0, folder=None) -> Phased` (`loaded`, `sites`, `joins`, `record`); `cut_weak_joins(phased, min_quality) -> Phased`; `fit_join_calibration(joins, ...)` (`JOINS` with a boolean `right`, and the whole protocol by keyword); `join_cells(joins, calibration)`; `panel_label(panel)`. A calibration is applied only to a run of its own protocol |
| `markers` | `fit_markers(loaded, sites, *, tested=None, one_copy=None, reference=None) -> MarkerFit` (`report`, `target`, `places`, `counts` per contig, `totals()`); `tested_alleles(loaded)` (`source_row`, `alt`); `allele_keys(frame, reference=None, *, collection=None)`: two rows are one change where contig and key agree, left-aligned with a reference, only trimmed without; `panel_contig()` (PLINK's `XY` is X) |
| `view` | `impute_chip(loaded, panel, engine, *, genetic_map, seed, reference=None, contigs=None, threads=1, memory_gb=8.0, folder=None) -> Imputed`; `joined_view(imputed, sites, *, asked=None, passed=None) -> DataFrame` (`passed`: the frequency bands each chip's test allows a chance to be stated for; none by default); `imputed_facet(imputed, chip) -> Loaded`. `chance_reference` is null where another alternate could stand at the place: no copy of one alternate is not the reference |
| `quality` | `phred(p0, p1, p2, decimals)` (value, at-least flag), never above one unit of the last printed decimal: Q20 at two decimals, Q30 at three; `chance_of(p0, p1, p2)`; `frequency_band(ac, an)` |
| `marks` | the honesty gap, information and their intervals over people |

An engine sees the panel's own contig name and allele spelling. A frame of this package holds just-vcf's canonical `chrom`.

## Rules every module keeps

- No genotype in a log, an exception, a program argument, or a file outside the job folder. No network in any run.
- The person's facet is never changed; a phased or imputed result is a facet of its own, linked to it.
- What a file does not say is unknown: silence is sent to an engine as reference only where the caller asked.
- A marker report names a marker by its row in the facet and its id and position, not by a line of the vendor's file: just-vcf's `calls` hold no line number, and a column in the core schema
  for it is not added for this extra alone.
- An engine's probabilities are kept as printed. A Q is computed from them, capped by the printed decimals.

## What the engines were seen to do

Measured on 2026-12-25 on public data (HG002, 1000 Genomes, chr22).

| | Beagle 5.5 (27Feb25.75f) | GLIMPSE2 2.1.0 |
|---|---|---|
| Takes | called genotypes (`GT`); likelihoods are ignored | likelihoods only (`PL`): a called genotype goes in as 0 for itself and 255 for the others |
| 7,627 genotypes sent, returned as another | 0 | 4 (1 base change, 3 indels), with or without `--use-gl-indels` |
| Places sent but not in the panel | dropped from the output | not sent |
| Panel places not sent, phasing | absent with `impute=false` | absent without `--impute-reference-only-variants` |
| Panel places not sent, imputing | present, INFO flag `IMP`; a sent place has no flag | present, with nothing marking them |
| Phasing output | `GT` alone, every genotype written with `\|` | `GT:DS:GP`, every genotype written with `\|` |
| Probabilities | `GP`, `AP1`, `AP2`, `DS` with `gp=true ap=true`; at most 2 decimals, trailing zeros dropped | `GP`, `DS`; at most 3 decimals; no per-haplotype ones |
| Site quality | INFO `DR2` | INFO `INFO` |
| Order | the panel's | moves records of one position about when it fills in the panel's other places (1,279 of 130,036) |
| Regions | `chrom=` | the phased file covers the whole `--input-region`; `--output-region` does not trim it |
| Linking two windows | its own | `GLIMPSE2_ligate` joins them whatever the shared places say, and does not tell when it guessed: the adapter checks each border |
| Rounding | to the nearest, over 130,036 records | the third probability is what is left of 1 |
| Header | declares no contig; the file has no index | contig declared, `.csi` beside it |
| 5 million bases, 130,036 panel places, 2 threads, machine at load 90 to 180 | phasing 113 s; imputing from 650 places 65 s | 2 to 3 min |

Cutting those 5 million bases out of the publisher's chr22 file with pysam's bcftools (filters, allele count recomputed) took 331 s, once; a BCF copy is what later steps read.

## Outside sources consulted

| Date | Source | Taken from it | Terms |
|---|---|---|---|
| 2026-12-25 | Beagle 5.5 manual, https://faculty.washington.edu/browning/beagle/beagle_5.5_17Dec24.pdf, its page and release notes, and the program's own usage text | arguments, input rules, output fields; no source read | the program is GPL-3.0 or later; run, never copied |
| 2026-12-25 | GRCh38 genetic maps, https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip (sha256 `521549889b9c…`) | the map | no terms stated in the archive's README; fetched by the user, not shipped |
| 2026-12-25 | GLIMPSE2 documentation, https://odelaneau.github.io/GLIMPSE/, its changelog, the program's `--help`, and `maps/genetic_maps.b38` of https://github.com/odelaneau/GLIMPSE | arguments, map format | MIT |
| 2026-12-25 | 1000 Genomes 30x phased panel, release of 2022-04-22, https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/, with its README, manifest, change log and the two sample tables | panel, digests, how one-copy men are written on X, families | public; reuse terms to confirm before release |
| 2026-12-25 | Zenodo record 18156285 (HGDP and 1000 Genomes, phased) | file list and contents only; not downloaded | CC BY 4.0 |
| 2026-12-25 | GIAB v4.2.1 README and file lists, https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/ | which phased keys exist | public |
| 2026-12-25 | Human Pangenome Reference Consortium, https://github.com/human-pangenomics/hpp_pangenome_resources and hprc_intermediate_assembly | that multi-sample GRCh38 VCFs and a sample table exist; not used | not used |

| 2026-12-25 | GRCh38.p14 assembly regions, https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.29_GRCh38.p14/GCA_000001405.29_GRCh38.p14_assembly_regions.txt | X's pseudo-autosomal boundaries | NCBI, public |
| 2026-12-25 | GLIMPSE v2.1.0 source archive, https://github.com/odelaneau/GLIMPSE: changelog, documentation, the phase and ligate source | behaviour, defaults, error conditions; no code copied | MIT |
| 2026-12-25 | Byrska-Bishop et al. 2022, https://pmc.ncbi.nlm.nih.gov/articles/PMC9439720/ | that it sets no upper length for its indels | open access |
| 2026-12-25 | UCSC hg19 and hg38 chr20 to 22 and hg19ToHg38 chain, https://hgdownload.soe.ucsc.edu/goldenPath/ | a trial of the go/no-go's preparation; deleted since | terms not checked |

For whoever does the independence check: three workers printed too much of docs/DECISIONS.md and so read D11 (it names GenoPred, on ancestry, with nothing on imputation) or its title; two searched `docs/` without
leaving the excluded files out and saw nothing from them. No worker reported having read an imputation service's or pipeline's source or notes.

Seen in passing, 2026-12-25: a listing of running programs showed another session's engine command lines (file names, seeds, threads). Nothing here rests on it.
