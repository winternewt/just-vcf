# Input formats and how they are recognised

`just_vcf.sniff(path)` recognises a file from its content. Labels, extensions and upload types are
never trusted: PGP-HMS shows them wrong in both directions (PGP_HMS.md).

This file is the design note. The per-format spec, every declared format with its detection rules,
columns, coordinates, genotype encoding, build statements and a synthetic example, plus the broken
shapes met in real files, is [FORMAT_REGISTRY.md](FORMAT_REGISTRY.md), generated from the specs by
`scripts/format_registry.py`. Regenerate it after changing a spec; a test fails until you do.

## How sniffing works

1. **Layers.** Compression and archives are peeled by magic bytes: gzip and BGZF (told apart by the
   `BC` extra subfield), bz2, xz, zip and tar, nested up to four deep. zstd is reported unreadable.
   Zip members under `__MACOSX/`, AppleDouble `._*` forks and `.DS_Store` are skipped. A zip is first
   checked for being an office document (OOXML, ODF, iWork).
2. **Archives with several members** are sniffed member by member, largest first (ties by name). The
   answer leads with the largest detected member and carries every member's result in `members`; a
   warning says when members hold different formats.
3. **Head.** At most `HEAD_BYTE_CAP` (1 MiB) of decompressed payload is read, stopping early after 50
   lines that do not start with `#`. Text is decoded BOM-aware (UTF-16, UTF-8), falling back to
   latin-1. A NUL in the first 8 KiB makes it binary.
4. **Match.** Binary magic first (`BCF\2` and a PLINK 2 `.pgen`'s `6c 1b` with a PLINK 2 storage mode are the
   binary *formats*; BAM, CRAM, indexes, PDF, images, OLE2 and friends are `not_variant_data` with a `kind`; a
   PLINK 1 `.bed`, `6c 1b 01`, is not declared and stays `unknown`). Then the registry, in order; the first spec
   whose detection matches wins, and later matches are listed in `also_matched`. Last, text kinds that
   hold no variant data (FASTA, FASTQ, SAM, HTML, XML, GEDCOM).
5. **Build.** Only what the header states, through the winning spec's `build_hints`. No hint means
   `build=None`; hints naming different builds also mean `None`, with a warning. Contig-length voting
   belongs to the loader, not the sniffer.

`open_payload(result)` reopens a detected result's payload for a loader, replaying the same layers
and members.

**A directory** is checked for one format only, before any of the above: a VCF Zarr store (`vcf_zarr`,
RM359) is a directory whose root attributes (`.zattrs` in Zarr format 2, `zarr.json`'s `attributes` in
format 3) hold a string `vcf_zarr_version`, whatever the directory is called; a `.vcz` name is not
evidence. Any other directory is `unreadable` (`not a file`), as before. A zipped store (RM362) is recognised the
same way inside the zip, its root at the zip's root (Zarr's ZipStore) or in the one folder every member sits in, and
detected as `vcf_zarr` with the `zip` layer; its loader refuses it (`VcfZarrStoreError`, reason `zipped`), since
polars-bio 0.37.0 reads a store only as a directory ("VCF Zarr path is not a directory store"). It is not extracted
for it. A store deeper in a zip, or beside another top-level member, leaves the zip an archive of members. A store has no payload for
`open_payload`; its loader reads the directory. Its spec has no text `example`: the example is
`assets/vcf_zarr/example.vcz`, the `vcf` example written by `write_vcf_zarr`
(`scripts/vcf_zarr_example.py`), which the facet guard loads.

`Sniffed` is truthy only for `detected`. The other outcomes are different negatives: `unknown`
(readable, nothing matched, or empty, or binary), `unreadable` (the container could not be opened,
with `reason`) and `not_variant_data` (recognised, holds no calls, with `kind`).

## Declaring a format

A format is a `FormatSpec` (`src/just_vcf/formats/spec.py`) in a family module under
`src/just_vcf/formats/`. The spec holds everything the sniffer and the loader need: detection
patterns and a data-line shape, comment prefix, delimiter, where the column names are, columns with
dtypes and alias spellings, coordinate convention, genotype encoding and no-call spellings, build
hints, loader notes, and a synthetic `example` head.

Format ids are a `frozenset[str]` (`just_vcf.formats.FORMATS`) that grows additively; `validate_format`
checks one. `Family` (what the content is) is a closed enum.

## Detection order

Each family module exports `SPECS` (a vendor signature) and `FALLBACKS` (data shape alone, such as a
headerless rsid table). The registry is every module's `SPECS` in module order, then every module's
`FALLBACKS`, so a signature always beats a shape. Inside a module the more specific spec comes first.

The ordering test (`tests/formats/test_registry.py`) sniffs every spec's `example` and requires it to
come back as that spec, so no earlier entry may capture a later one's example. A new spec that breaks
it is registered too late or detects too loosely.

## Which formats load

`just_vcf.LOADABLE_FORMATS` lists them. `load` refuses any other format with `UnsupportedFormatError`.

| Loader | Formats |
|---|---|
| `loaders.vcf` | `vcf`, `vcf_cgi`, `vcf_freebayes_varscan2`, `vcf_no_meta`, `bcf` |
| `loaders.rsid_table` | `23andme`, `23andme_csv`, `living_dna`, `selfdecode`, `plink_23`, `genes_for_good`, `genes_for_good_imputed`, `wegene`, `23mofang`, `dna_land`, `adntro`, `tellmegen`, `rsid_table`, `rsid_table_headerless` |
| `loaders.table` | `ancestrydna`, `ftdna`, `ftdna_space`, `myheritage`, `23andme_alleles`, `ftdna_famfinder`, `circledna`, `mapmygenome`, `diagnomics`, `named_genotype_table`, `rsid_result_csv`, `color_genotypes`, `decodeme`, `genos`, `illumina_final_report`, `genomestudio_table` |
| `loaders.keyvalue` | `freebayes_varscan2_keyvalue`: one facet per caller (SCHEMA Decision 8) |
| `loaders.cgi` | `cgi_var`, `cgi_master_var`: Complete Genomics loci into calls and blocks |
| `loaders.site_tables` | `casava_snp_table`, `casava_indel_table`, `soapsnp_cns`, `ftdna_bigy`, `color_variant_set`, `get_evidence_gff`: tables that state REF at each site |
| `loaders.nirvana` | `nirvana_json`: the VCF records Illumina's Annotation Engine annotated, one facet per sample |
| `loaders.pgen` | `pgen`: a PLINK 2 fileset (`.pgen`, `.pvar`, `.psam`) through polars-bio, one facet per sample |
| `loaders.vcf_zarr` | `vcf_zarr`: a VCF Zarr 0.4 store, read by polars-bio and made rows by the VCF loader's rules |

**A vendor is claimed only where the file names one** (RM325). WeGene, 23Mofang, DNA.Land, ADNTRO and tellmeGen
write the 23andMe layout under a vendor line; each has its own id, read by `loaders.rsid_table`, so the facet's
`vendor` is that vendor, and WeGene's and ADNTRO's stated build 37 is read. The same rows under no vendor line stay
`rsid_table`, vendor null. These were specified from the synthetic samples of the `snps` package (apriha/snps at
e5f50eb7, read and never run; docs/PROVENANCE.md), whose headers are shortened, so each signature is the vendor line
the sample opens with, anchored to line 1; none was checked on a real file, since PGP-HMS holds none in these layouts.
tellmeGen's ids are mostly GSA probe names (`1:752566`), kept as written, and `.` is no id. A DNA.Land file's callset
type is unknown: DNA.Land imputed what it was given, and the file does not say which it holds.

**A column line that is not a comment** (RM325): `named_genotype_table` is the fallback for a table whose first
line that is neither blank nor a `#` comment names an id, a chromosome, a position, and a genotype or two allele
columns, in that order and in any case (`rsid\tChromosome\tposition\tgenotype`, `rsID\tCHROM\tPOS\tGENOTYPE`,
`rsid chromosome position allele_1 allele_2`). It covers tellmeGen's export without a preamble, the table `snps`
calls PLINK text, Sano's export and hand-made tables; Mapmygenome's current export (build 37 stated) and Diagnomics'
have their own ids where line 1 names the vendor. `loaders.table` reads the delimiter off the column line (tab, else
comma, else runs of blanks) and the genotype from the one field or the two allele columns the file names; `--` and
`.` in the genotype field, and `-`, `0` or `.` in an allele column, are no-calls. A wider column line (a fifth
column) or names in another order are not matched. The vendor is unclaimed and the callset type unknown, except
Mapmygenome's, an array.

**A commented column line over one allele per column** (RM325): 23andMe's export written as
`# rsid\tchromosome\tposition\tallele1\tallele2` (`23andme_alleles`, detected by 23andMe's own first line, its build
read as for `23andme`) and FamilyTreeDNA Family Finder's `# name,chromosome,position,allele1,allele2` under a line naming it
(`ftdna_famfinder`). `loaders.table` reads a `HeaderMode.COMMENTED` column line as the last comment line before the
data, matched by name as a `LINE` one is; `source_gt` is the two letters joined and `-` is a missing allele. `snps`'
sample of the first opens with a shortened `# 23andMe`, which is not taken as 23andMe's.

**CircleDNA** (`circledna`, RM325) writes sequencing genotypes as `# MARKERNAME\tCHROM\tPOS\tGT`, `chr`-prefixed
contigs and alleles joined by `/` (`A/G`), under a line naming Circle. One base per allele is read and `.` is a
missing allele; an indel's `AT/A` keeps its text with `gt_alleles` null, since no REF is written to give its span.
`snps` reads the file as an exome; the file says neither exome nor genome, so `callset_type` is null (never `wgs`,
never `array`) and an absent site is unknown. Its contigs are named as a pipeline names them, so PLINK's 23 to 26
are not read (`table.SEQUENCED`). Rows without an rsid keep their `chrom:pos:allele` name as id.

**A GenomeStudio table with R's column names** (`genomestudio_table`, RM325): `SNP Name` or `SNP.Name`,
`Allele1...Plus`, `Chr`, `Position`, `Sample.ID` and the other columns of a Full Data Table, with no `[Header]` or
`[Data]` section, as `snps` reads Mapmygenome's older export. The file names no vendor, so the facet claims
GenomeStudio's (`Illumina`), as a Final Report's does. It is read as a Final Report with one plus-strand allele per
column is: only the Plus columns, refused (`TableLayoutError`) where the export has only Top, Forward or Design;
the id is `rsID` where the export has that column, else `SNP Name`; the sample comes from `Sample.ID`; the chip is
inferred by marker overlap; no build is stated.

**Doubled tabs are read past in one place only.** `loaders.rsid_table` reads a row whose one extra field is an
empty one right after the id as if it were not there (F2); any other row of the wrong width, in either array
loader, is dropped and counted. `snps` removes one empty field wherever it sits. Measured on the PGP-HMS exports
(2026-12-25, RM325): 2 of 479 23andMe exports have such rows (49), all after the id; none of 41 AncestryDNA, 11
Genes for Good, 1 Living DNA and 5 preamble-less exports does, apart from F3's one stray row. With no real file
showing an empty field elsewhere, the rule is not widened.

Both array loaders, `loaders.rsid_table` (an appended export included) and `loaders.table`, drop a row
on chromosome `0` and count it in one warning: it is a probe the manifest leaves unplaced (PLINK,
Illumina's GSA exports), with no position to be a `calls` row at (`loaders.text.drop_unplaced`, RM333).

`loaders.table` reads each file through its spec: the column names from the file (matched against the
spec's names and aliases, case-insensitively), the delimiter, the coordinate convention and the no-call
spellings. Columns the frames do not carry are listed by their file names in `facets.dropped_fields`
(deCODEme's `Variation`, a Final Report's GenCall score and intensities). A file whose columns lack what
its format needs is refused with `TableLayoutError`. A Final Report's plus-strand alleles are read from
one field (`Alleles - Plus`) or from one column per allele (`Allele1 - Plus`, `Allele2 - Plus`, RM333),
as the file states them; a report with only Forward, Design or Top alleles is refused, since putting
those on the plus strand needs the manifest. A MyHeritage export whose preamble names MyHeritage loads as
`myheritage` (RM325); the same table without that line is `rsid_result_csv`, its vendor unclaimed (the `ftdna`
spec excludes both). No real MyHeritage file was available to check either against. A table with a sample column (a Final Report of several samples, Color) loads one
sample at a time: `load(path, sample=…)`, with `just_vcf.table_samples(path)` listing the ids in the
order they first appear, as `vcf_samples` does for a VCF.

`loaders.cgi` reads both CGI callsets into one per-haplotype shape (a `var` locus's sub-rows joined
in `begin` order, a `masterVarBeta` row's two allele columns) and makes the rows from there, so the
two files of one assembly give the same sites, blocks and allele sets; the haplotype slots can differ,
since neither file's slot order is a phase. Phase comes from `hapLink`, an id per haplotype that is a
phase set of kind `cgi_haplink`, so the two files give the same sets too. The facet's caller is
`CGAPipeline` at the file's `#SOFTWARE_VERSION`, as CGI's own VCF names it, its `callset_type` is
`wgs` where `#TITLE` says whole-genome sequencing (28 of 250 PGP-HMS files have no `#TITLE`), and its
blocks make `absence_means = blocks`. The rows are read one locus range of about
`cgi.CHUNK_ROWS` rows at a time, since every step from a row to a frame row works within one locus: a
whole PGP-HMS `var` (18.9M rows, bz2) loads in about two minutes with a peak of 3.3 GB (2026-10-26).

`loaders.site_tables` reads the tables that write a reference base beside each genotype, as a VCF
does: `source_ref` is the stated base, `alts` the called alleles other than it (sorted by string, since
none of these formats orders them), and `gt` indexes `[source_ref] + alts` at load time; `ref` still
waits for `resolve_ref`. `gt_alleles` has one entry per allele the file names, so a one-letter call
(CASAVA's `Diff`, a plain SOAPsnp base, a GET-Evidence `alleles G`, every Big Y row) is one entry: the
list length is what the file wrote, not a ploidy (SCHEMA Decision 2). Per format:

- CASAVA SNP tables: `ad` from the four base counts over `[source_ref] + alts`, `dp` from `Total Bases`;
  `Call Type` is checked against `Call` and `Ref Base`, not carried. `Sample Name` (free text, a
  person's name in real files) is never read into a frame. The rows hold SNVs only, so the facet's
  `content_filter` is `snv_only` from the rows.
- CASAVA indel tables: `ref/indel` is the reference span over the called allele with `-` padding; the
  dashes are dropped, so a deletion's ALT or an insertion's REF is the empty allele `""`. `pos` is the
  span's first base, or for an insertion the base after the insertion point, which therefore sits at
  `pos - 1` with `end_pos` null (the Genos and CGI rule). Measured on the one PGP-HMS table against
  NCBI36: `ref_upstream` ends before `pos`, and the deleted bases and `ref_downstream` follow, on every
  sampled row. `max_gtype` gives `gt`, `Q(max_gtype)` `gq`, `Q(indel)` `qual`, `ref_reads` and
  `indel_reads` `ad`.
- SOAPsnp: the IUPAC consensus is the base or the pair it names (sorted); the consensus quality is `gq`,
  depth `dp`. Three-base codes stay unread. A depth-0 row keeps `dp = 0`.
- Big Y: every row is chrY (the file names no chromosome, so `contig_map` is `[]`); Known SNP rows have
  no position and are dropped with a count; `?` is `[null]`.
- Color's variant set: `Zygosity` gives `gt` (`[0, 1]` or `[1, 1]` over `[Ref, Alt]`); the table ends at
  its disclaimer; the build comes from `ReferenceVersion` (`GRCh37.p12` reads `GRCh37`).
- GET-Evidence GFF: a `REF` row is a one-site `ref` block, so the facet's `absence_means` is `blocks`
  (reference only where a block says so). A row with `ref_allele` is indexed as above; the build-36
  layout states no REF, so its rows are array-shaped (`gt_alleles` only) until `resolve_ref`.

None of these states a build except GET-Evidence and Color, and `resolve_ref` reads no REF for a facet
that has `source_ref` and no build (a VCF without lengths or a build hint is refused the same way:
inferring the build from the rows would make `ref_check` confirm the comparison that chose it). Nor
does any name its caller; `caller` stays null.

`loaders.nirvana` reads a Nirvana JSON's position objects (the lines between the header line, which
opens `"positions":[`, and the first line starting with `]`; an OMIM or gene section after them holds
no calls) through an NDJSON working copy, as VCF rows: `refAllele` and `altAlleles` are `source_ref` and
`alts` (`[]` where a reference record has none), the chosen sample's `genotype` is the GT text, with
`genotypeQuality`, `totalDepth` and `alleleDepths` as `gq`, `dp` and `ad` (only with one depth per
allele). The trimmed `variants[]` and every annotation key are listed in `dropped_fields`. A schema-v4
header names no assembly and no contig lengths, so the build stays unknown. A file of several samples
loads one at a time (`load(path, sample=…)`).

`loaders.pgen` reads a PLINK 2 fileset from its `.pgen`, with the `.pvar` (or `.pvar.zst`) and `.psam` found
beside it by that name, as polars-bio finds them; a `.pgen` inside an archive or a compression layer is refused
(`PgenFilesetError`), since the three files are read by their paths. One sample loads at a time
(`load(path, sample=…)`, `just_vcf.pgen_samples(path)` listing the IIDs in `.psam` order). The `.pvar`'s REF is
the row's `source_ref` only where the `.pgen` header states that REF is the reference's; a provisional REF (a
PLINK 1 import's A2, every REF of a header that does not say) makes the row one of observed letters, read by
`resolve_ref` as an array's. The build comes from the `.pvar` header (`##reference`, `##contig`), by the VCF's
rules, else stays unknown; PLINK's codes 23 to 26 are X, Y, XY and MT unless the `.pvar` has a `##chrSet`
line. A `.pvar` with an ALT of `.` (PLINK 2's missing allele) is refused whole by polars-bio 0.37.0, an upstream
gap. docs/SCHEMA.md, "PLINK 2 filesets", has the rule in full. PLINK 1 filesets (`.bed`, `.bim`, `.fam`) are not
read, since polars-bio does not read them; convert one losslessly first:

```bash
plink2 --bfile <prefix> --make-pgen --out <prefix>
```

A PLINK 1 fileset's alleles are A1/A2, so the converted REF is provisional unless plink2 is given the reference
(`--ref-from-fa`), and the loader then reads those rows as observed letters, whose REF `resolve_ref` reads from
the reference.

`loaders.vcf_zarr` reads a VCF Zarr store (Zarr format 2, `vcf_zarr_version` 0.4, the one polars-bio
reads) through polars-bio, then turns its records into the ones the VCF loader reads: a header written
from the store's arrays and `vcf_meta_information`, the spec's missing and padding sentinels read as
nulls, ALTs and filters joined as the VCF reader joins them, `variant_length` read as INFO END where it
is not REF's own extent. From there `calls`, `blocks` and the facet are a VCF's. What a store cannot
say is unknown: `source_gt` (the genotypes are integers), the header lines `vcf_meta_information` does
not hold (`sample_meta`, `ploidy_statements`, `method_steps` null), and, where `write_vcf_zarr`
left blocks out, what absence means. FILTER `PASS` is read only where the store's flags settle it,
since polars-bio renders a row with no flag as `PASS` too. Contig lengths are read by the standard
library where the codec allows (none, gzip, zlib); a Blosc store's contigs are unknown. SCHEMA.md,
"Loading a VCF Zarr store", has the full list of what a round trip keeps and loses.

Not loadable yet, each for a reason the file gives:

- Geno 2.0 (`genographic_geno2`, its headerless variant) and the headerless Final Report name markers
  without positions, so their rows cannot be `calls` rows until a chip manifest places them.
- `promethease_tab_genotype` is a report on the sites SNPedia knows: no chromosome, no position, and
  genotypes oriented as SNPedia orients the site, which may be the minus strand.
- `oxford_gen` (Gencove) states no chromosome in any field defined to hold one: the member name says
  it, and typed rows repeat it in a column the Oxford format defines as the input's SNP id. The person's
  desk question on it (#93) ended on its default, 2026-11-22: `load` refuses it.

Not facets: `cgi_summary` and `decodeme_info` hold no calls. A CGI summary's coverage fractions and
called sex are genome-wide figures about the `var` file beside it (provenance of that facet, layer 2),
not positions a facet could hold; deCODEme's info member states its sibling's build, which the
deCODEme loader already reads.

## Contract gaps the loader step starts from

Found while declaring formats; none changes what `sniff` reports. Where a loader has closed one, the
entry says how.

- **Columns differ by format version.** A spec declares one layout (CGI declares 2.5). Earlier
  versions drop, add or rename columns; CGI 1.x has `totalScore` where 2.x has three score columns.
  The loader should read names from the file's header and look dtypes up by name. *Closed for CGI:*
  the loader reads the `>` line and takes columns by name. The PGP-HMS census (2026-10-23) holds
  `var` in formats 1.6 and 1.7 (one each, CGA 1.11 and 1.12: twelve columns, `totalScore`, no filter
  column), 2.0 (199), 2.2 (1) and 2.5 (178, one with `intervalId`/`intervalAllele`), and
  `masterVarBeta` in 2.0 (2) and 2.5 (123). Loaded whole: a 1.6 `var` and a 2.5 `var` and
  `masterVarBeta`; synthetic files of 1.6, 1.7, 2.0 and 2.5 are tested; 2.2 and the `intervalId`
  variant read by the same by-name rule, not loaded here. A 1.x row has `sample_filters` null.
- **An alias can hide a vocabulary change.** CGI `varQuality` (VQHIGH/VQLOW, ≤2.2) is aliased to
  `varFilter` (PASS/VQLOW/AMBIGUOUS, 2.5); the values need mapping, not just the name. *Kept, not
  mapped:* `sample_filters` holds VQHIGH as written; no CGI document read here equates it with PASS.
- **0-based conversion is more than `+1`.** CGI insertions have `begin == end` and need an anchor base
  from the reference; `reference` is `=` on ref and no-call blocks, so REF comes from the FASTA.
  *Closed in the loader without a FASTA:* a span is `pos = begin + 1`, `end_pos = end`; an insertion
  point sits at `pos = begin` with `end_pos` null and `source_ref = ""`; alleles stay unpadded, `""`
  for an empty one, until RM3 adds the anchor (SCHEMA Decision 2).
- **`no_call` is a flat tuple of spellings.** It cannot express a partial no-call inside an allele
  (CGI `GC?`), `half` zygosity, or 1.x `no-call-rc`. These live in `genotype_encoding` and `notes`.
  *Closed for CGI:* a haplotype written `?` is a null in `gt_alleles`, a `?` inside a sequence is kept
  verbatim, and every no-call varType (`no-call`, `no-call-rc`, `no-call-ri`, `no-ref`,
  `PAR-called-in-X`) reads as no call.
- **Column names outside the table.** Genos names its columns in a `##Columns=` meta line; the spec
  uses `HeaderMode.NONE` with the columns in order. *Closed:* the loader reads the names from that line
  when it is there (the spec's aliases match them) and falls back to the spec's order when it is not.
- **One delimiter per spec.** 2010-era FTDNA Affymetrix exports have a comma header, space-separated
  rows, and quoted comma rows at the end. Quoting has no field either. *Closed in the loader:* an
  `ftdna_space` row is read by its own shape, and every field is stripped of surrounding double quotes.
  Seven PGP-HMS FTDNA uploads are two exports joined, the column line repeated inside; the repeat is
  skipped and counted.
- **Two layouts in one file.** One headerless upload is a 23andMe-shaped export followed by an
  export with one allele per column, the AncestryDNA data layout without its preamble (F3). *Closed in
  the loader, with no new format id:* `rsid_table` reads a run of at least 1,000 rows of one other
  width that ends the file, when its first five rows are in the two-allele layout, as a second facet
  (`relation = appended_export`, SCHEMA.md Decision 8). A run in any other layout is warned about and
  not read.
- **0-based single positions.** Color positions sit one below GRCh37; `Coordinates` has only 1-based
  and 0-based half-open, so the spec says half-open and a note explains. *Closed:* the loader adds 1
  for every 0-based spec. Genos insertion sites (`begin == end`) go to the base before them, where VCF
  places them, with `end_pos` null until RM3 reads the anchor base. Genos's `-` is read as the empty
  allele `""` (SCHEMA Decision 2), `source_gt` keeping the `-`.
- **Build stated elsewhere.** Color states it in a data column; deCODEme states it in a sibling file
  inside the zip, which the archive result does not carry over to the genotype member. *Closed:* Color's
  build is the one every row states (rows that disagree leave it unknown, with a warning), and a
  deCODEme facet takes the build its zip's `decodeme_info` member states, from `Sniffed.members`.
- **Optional columns.** `ColumnSpec` cannot say a column appears only in some versions (Promethease
  `Repute`).
- **A section line before the columns.** Illumina Final Reports put `[Data]` on its own line, and the
  Geno 2.0 export has no column line after it. *Closed for the Final Report:* `HeaderMode.SECTION` with
  `FormatSpec.section = "Data"`. The headerless export keeps `HeaderMode.NONE`.
- **Tab or comma.** Final Reports use either, by export; the spec says `delimiter=None` and the loader
  reads it off the line after `[Data]`. *Closed* that way.
- **Chromosome outside the row.** Oxford `.gen` imputed rows carry it only in the zip member name; Big Y
  is always chrY.
- **Text kinds look at one line.** A headerless BED cannot be named `not_variant_data` without a
  multi-line shape check, so it stays `unknown`.
- **Array or imputed content inside a VCF.** Illumina GenotypingToVCF, 23andMe conversions, Genes for
  Good and Gencove VCFs parse as `vcf`, but an absent site means unknown. `Family` has no axis for it.
  Closed by the loader, not by `sniff`: the `source` detector (`just_vcf/source.py`) reads the full
  header and sets the facet's `callset_type` to `array` or `imputed` where the header says so.
- **Half-calls** (`1|.`, `0/.`) are not expressible in `no_call`. In the array tables a half-call
  is a `-` (FTDNA `-A`) or a `0` (AncestryDNA) beside a letter, and the loader keeps the called allele
  in its slot: `[null, "A"]`. A whole no-call spelling (`spec.no_call`) is a token: in formats that
  write two letters on every called row (FTDNA's `---`, a Final Report's single `-`) it gives two
  nulls.
- **A column line with two `#`.** Two Veritas SV and CNV uploads write `##CHROM` and a third `#` on
  most meta lines (`###contig`, `###FORMAT`). *Closed in the loader:* where no `#CHROM` line exists, a
  meta line that is VCF's fixed column line with one `#` too many is read as the column line, and the
  file is read through a rewritten copy. A `###` line stays what VCF makes of it, a meta line whose key
  starts with `#`: no contig or FORMAT is declared from it. The build hints still read the text of
  `###reference=` and `###contig`, and so does `facets.reference` (RM340): the reference, else the one
  `assembly=` every contig line states, whichever of `##` or `###` it is written with.
- **A VCF re-saved by a spreadsheet.** CSV quoting on a tab file (quoted fields, doubled quotes),
  meta lines padded with tabs, bare-CR line ends. *Closed in the loader, under the `vcf` id:* a payload
  whose first 64 KiB has a line starting `"##`, or CRs and no LF, is read through `csv` with universal
  newlines and polars-bio reads the rewritten copy. A separate format id was rejected: the delimiter is
  still a tab, and the quoting is a container's mangling, like CRLF.
- **Variable-width rows.** The key=value table has 12 fixed fields and an annotation tail of any length.
  *Closed in the loader:* only the twelve fixed fields are read, each checked for its key; the tail's
  keys, read from the first 1,000 rows, are listed in `facets.dropped_fields`.
