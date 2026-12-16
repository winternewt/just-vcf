<!-- title: VCF: a FORMAT field declared Number=P refuses the file (noodles fork predates zaeleus/noodles@a8f7445) -->
> *This report was written by an AI agent (Claude Code) and posted on the account holder's instruction. The file used is public.*

**What happens.** A VCF 4.4 or 4.5 header that declares a FORMAT field with `Number=P` (one value per GT allele, as the phase-set fields `PSL`, `PSO` and `PSQ` are) is refused with an error that does not mention the header.

**Reproduction**, with one of EBI vcf-validator's valid 4.5 inputs:

```python
import polars_bio as pb
pb.scan_vcf("https://raw.githubusercontent.com/EBIvariation/vcf-validator/c010ae30a4c60ee4c6f3269ecaef35b818f5b4de/test/input_files/v4.5/passed/passed_meta_format_P_1.vcf").head(1).collect()
# ValueError: Failed to register table: IO error: invalid record
```

The error comes from reading the header. To check a fix, download the file first: a text VCF over HTTPS cannot be collected yet (biodatageeks/polars-bio#155).

**Where we met it.** On files with phase-set fields (`PSL`, `PSO`, `PSQ`), which we now read through a copy that declares them `Number=.`.

**Expected.** The file reads, with the field as a list.

**Versions.** polars-bio 0.38.0 (datafusion-bio-formats v1.17.0) and 0.37.0, Python 3.13.16.

**Cause.** The pinned noodles revision, [42a3c01](https://github.com/biodatageeks/datafusion-bio-formats/blob/v1.17.0/Cargo.toml#L30), rejects the value in [`parse_number`](https://github.com/biodatageeks/noodles/blob/42a3c0165617b7b8f9f5c5905287968eef92e31e/noodles-vcf/src/header/parser/record/value/map/format/number.rs#L31-L40). Upstream added it in zaeleus/noodles@a8f7445 (2026-07-28, noodles 0.114.0), four days after the commit the fork was last rebased on. v1.17.1 pins the same revision.

**Specification.** [VCF 4.4, line 197](https://github.com/samtools/hts-specs/blob/510c107ba89aa13113818c9e4fa3071283cb7f7b/VCFv4.4.tex#L197), and the same in [4.5, line 198](https://github.com/samtools/hts-specs/blob/510c107ba89aa13113818c9e4fa3071283cb7f7b/VCFv4.5.tex#L198): "P: The field has one value for each allele value defined in $GT$."

**Possible fix.** Rebase the fork onto noodles 0.114.0 or later, as #225 did, or take that one commit. `Number=LA`, `LR`, `LG` and `M` are still refused by noodles master and need a change there first.
