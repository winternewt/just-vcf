"""PLINK 2 filesets written byte by byte, for the `pgen` loader's tests and its committed example (RM358).

A test helper, not library API. No `plink2` here, and pgenlib is not a dependency, so the `.pgen` bytes
follow PLINK 2's layout (pgenlib_misc.h, read 2026-12-24), checked by reading them back through polars-bio:

- the magic `6c 1b`, the storage mode, then the variant and sample counts (u32 LE) and the control byte,
  whose bits 6-7 say which REF alleles are provisional (00 not stored, 01 none, 10 all, 11 one flag each);
- mode 0x02: with flags `11`, a bitarray of one flag per variant (least significant bit first), then one
  record of `ceil(N / 4)` bytes per variant, two bits per sample from the low bits up: 0 hom REF, 1 het,
  2 hom ALT, 3 missing;
- mode 0x10 (`variable`): control bits 0-3 = 4 (one byte per record type and per record length), the
  offset of the one variant block (u64), the record types, the record lengths, then the records. A record
  is the hardcalls as in mode 0x02, then for type 0x10 the phase of each het (a leading 0 bit, all hets
  phased, then one bit per het, 1 where the ALT is on the first haplotype), and for type 0x60 a bitarray
  of the samples with a stored dosage and one u16 per such sample, the ALT dosage times 16384;
- a multi-allelic record (type bit 3, mode 0x10, three alleles: two ALTs) writes each call's category in the
  hardcall track (0 REF/REF, 1 REF/ALTx, 2 ALTx/ALTy, 3 missing; unpatched 1 and 2 are REF/ALT1 and ALT1/ALT1),
  then the "multiallelic hardcalls" track: a format byte (low nibble the REF/ALTx patch set, high nibble the
  ALTx/ALTy one; 0 a bitarray over that category's samples, 15 empty), each bitarray followed by its values,
  none for REF/ALTx at two ALTs (every set bit is REF/ALT2) and one bit per ALTx/ALTy patch (clear ALT1/ALT2,
  set ALT2/ALT2). As pgenlib_misc.h's comments state it (read 2026-12-25: "All set bits in the first bitarray
  correspond to ref/alt2"; "Set bits correspond to alt2/alt2, clear = alt1/alt2"), and as polars-bio's reader
  decodes it (datafusion-bio-formats `bio-format-pgen/src/decode.rs`, `apply_multiallelic_patches`).

The sites of `example_fileset` are real GRCh37 sites with their reference bases (rs3094315 G>A at
1:752566, rs3131972 A>G at 1:752721, and A>G at 1:776546, the sites the VCF specs' examples use), under
`##contig` lines with GRCh37's lengths. The genotypes are made up: no person's.
"""

import struct
from dataclasses import dataclass, field
from pathlib import Path

import pyarrow as pa

HOM_REF, HET, HOM_ALT, MISSING = 0, 1, 2, 3
"""PGEN's two-bit hardcall codes."""

GRCH37_CONTIGS = ("##contig=<ID=1,length=249250621>", "##contig=<ID=2,length=243199373>", "##contig=<ID=3,length=198022430>")
"""GRCh37's lengths for chromosomes 1 to 3 (`just_vcf.assembly.ASSEMBLY_LENGTHS`): three primary lengths, so
the assembly is inferred from them."""


@dataclass
class Variant:
    chrom: str
    pos: int
    id: str
    ref: str
    alt: str
    codes: list[int]
    """One hardcall code per sample."""
    alt_first: list[bool] = field(default_factory=list)
    """Mode 0x10: per het, in sample order, whether the ALT is on the first haplotype (a phased record)."""
    dosages: dict[int, float] = field(default_factory=dict)
    """Mode 0x10: sample index → stored ALT dosage (a dosage record)."""
    info: str = "."
    """The `.pvar` INFO field, where `pvar_columns` has one."""
    pairs: list[tuple[int, int] | None] = field(default_factory=list)
    """Mode 0x10, a site of two ALTs: one allele-index pair per sample (lower index first, None missing), written as
    a multi-allelic record; `codes` is then derived from it and not read."""
    written: tuple[int, bytes] | None = None
    """Mode 0x10: the record's type and bytes as `difflist_record`, `one_bit_record` or `ld_record` made them,
    in place of the dense hardcalls `codes` would be written as. `codes` still says what the record means."""


def _hardcalls(codes: list[int]) -> bytes:
    record = bytearray((len(codes) + 3) // 4)
    for index, code in enumerate(codes):
        record[index // 4] |= code << (2 * (index % 4))
    return bytes(record)


def _bitarray(flags: list[bool]) -> bytes:
    data = bytearray((len(flags) + 7) // 8)
    for index, flag in enumerate(flags):
        if flag:
            data[index // 8] |= 1 << (index % 8)
    return bytes(data)


def _multiallelic(pairs: list[tuple[int, int] | None]) -> tuple[list[int], bytes]:
    """The categories and the multiallelic hardcalls track of a site with two ALTs (module docstring)."""
    codes = [MISSING if p is None else HOM_REF if p == (0, 0) else HET if p[0] == 0 else HOM_ALT for p in pairs]
    ones = [p for p, code in zip(pairs, codes) if code == HET]
    twos = [p for p, code in zip(pairs, codes) if code == HOM_ALT]
    if any(p[1] > 2 for p in ones + twos):
        raise ValueError("the writer covers sites of two ALTs")
    patched_one = [p[1] == 2 for p in ones]
    patched_two = [p != (1, 1) for p in twos]
    track = bytes([(0 if any(patched_one) else 15) | ((0 if any(patched_two) else 15) << 4)])
    if any(patched_one):
        track += _bitarray(patched_one)
    if any(patched_two):
        track += _bitarray(patched_two) + _bitarray([p == (2, 2) for p, patched in zip(twos, patched_two) if patched])
    return codes, track


def _varint(value: int) -> bytes:
    out = bytearray()
    while True:
        byte = value & 0x7F
        value >>= 7
        out.append(byte | (0x80 if value else 0))
        if not value:
            return bytes(out)


def _packed(values: list[int], width: int) -> bytes:
    data = bytearray((len(values) * width + 7) // 8)
    for index, value in enumerate(values):
        data[index * width // 8] |= value << (index * width % 8)
    return bytes(data)


def _difflist(entries: list[tuple[int, int]], samples: int) -> bytes:
    """A PGEN difflist over `entries`, sample index and category, rising: its length, one starting index per
    group of 64, each group's delta-byte count but the last's, the categories two bits each, then the deltas."""
    if entries != sorted(entries) or len({index for index, _ in entries}) != len(entries):
        raise ValueError("a difflist's sample indices rise, each once")
    if not entries:
        return _varint(0)
    width = 1 if samples <= 1 << 8 else 2 if samples <= 1 << 16 else 3 if samples <= 1 << 24 else 4
    groups = [entries[start : start + 64] for start in range(0, len(entries), 64)]
    starts = b"".join(group[0][0].to_bytes(width, "little") for group in groups)
    deltas = [b"".join(_varint(group[i][0] - group[i - 1][0]) for i in range(1, len(group))) for group in groups]
    sizes = bytes(len(part) - 63 for part in deltas[:-1])
    values = _packed([category for _, category in entries], 2)
    return _varint(len(entries)) + starts + sizes + values + b"".join(deltas)


def difflist_record(codes: list[int], common: int) -> tuple[int, bytes]:
    """A mode 0x10 record holding one common category and a difflist of the samples that depart from it.

    `common` is 0, 2 or 3, which PGEN writes as record types 4, 6 and 7 (`common + 4`); 1 is reserved.
    """
    if common not in (0, 2, 3):
        raise ValueError("a common-category record holds category 0, 2 or 3")
    return common + 4, _difflist([(i, code) for i, code in enumerate(codes) if code != common], len(codes))


def one_bit_record(codes: list[int], lower: int, higher: int) -> tuple[int, bytes]:
    """A mode 0x10 one-bit record: a byte naming two categories, a bit per sample choosing between them, then a
    difflist of whoever is neither."""
    if not 0 <= lower < higher <= 3:
        raise ValueError("the two categories rise and lie in 0 to 3")
    bits = [code == higher for code in codes]
    body = bytes([lower * 4 + (higher - lower)]) + _bitarray(bits)
    return 1, body + _difflist([(i, code) for i, code in enumerate(codes) if code not in (lower, higher)], len(codes))


def ld_record(codes: list[int], previous: list[int], *, inverted: bool = False) -> tuple[int, bytes]:
    """A mode 0x10 record holding a difflist against `previous`, the codes of the nearest earlier record that is not
    LD-compressed (type 2). `inverted` is type 3: hom-ref and hom-alt change places after the difflist is applied, so
    the values stored are the ones before it."""
    if inverted:
        swapped = [{0: 2, 2: 0}.get(code, code) for code in codes]
        return 3, _difflist([(i, code) for i, (code, was) in enumerate(zip(swapped, previous)) if code != was], len(codes))
    return 2, _difflist([(i, code) for i, (code, was) in enumerate(zip(codes, previous)) if code != was], len(codes))


def _record(variant: Variant) -> tuple[int, bytes]:
    """A mode 0x10 record and its type."""
    if variant.written is not None:
        return variant.written
    if variant.pairs:
        codes, track = _multiallelic(variant.pairs)
        return 0x08, _hardcalls(codes) + track
    body = _hardcalls(variant.codes)
    if variant.alt_first:
        return 0x10, body + _bitarray([False, *variant.alt_first])
    if variant.dosages:
        present = [index in variant.dosages for index in range(len(variant.codes))]
        values = b"".join(struct.pack("<H", round(variant.dosages[index] * 16384)) for index in sorted(variant.dosages))
        return 0x60, body + _bitarray(present) + values
    return 0x00, body


def pgen_bytes(variants: list[Variant], samples: int, *, provisional: int = 1, flags: list[bool] | None = None, variable: bool = False) -> bytes:
    """A `.pgen`: mode 0x02, or mode 0x10 where `variable`. `provisional` is control bits 6-7; `flags` the
    per-variant bitarray that `provisional=3` needs."""
    counts = struct.pack("<II", len(variants), samples)
    nonref = _bitarray(flags) if provisional == 3 else b""
    if provisional == 3 and (flags is None or len(flags) != len(variants)):
        raise ValueError("provisional=3 needs one flag per variant")
    if not variable:
        return b"\x6c\x1b\x02" + counts + bytes([provisional << 6]) + nonref + b"".join(_hardcalls(v.codes) for v in variants)
    records = [_record(variant) for variant in variants]
    first = 12 + 8 + 2 * len(variants) + len(nonref)
    header = b"\x6c\x1b\x10" + counts + bytes([(provisional << 6) | 4]) + struct.pack("<Q", first)
    header += bytes(kind for kind, _ in records) + bytes(len(body) for _, body in records) + nonref
    return header + b"".join(body for _, body in records)


def write_fileset(
    directory: Path,
    name: str,
    variants: list[Variant],
    samples: list[str],
    *,
    meta: tuple[str, ...] = (),
    pvar_columns: tuple[str, ...] = ("CHROM", "POS", "ID", "REF", "ALT"),
    psam: str | None = None,
    **pgen: object,
) -> Path:
    """`<name>.pgen`, `.pvar` and `.psam` under `directory`; returns the `.pgen`. `pvar_columns` beyond the five
    are written as `.`, but INFO, written from each variant's `info`; `pvar_columns=()` writes a headerless `.pvar` in BIM order (CHROM ID CM POS ALT REF)."""
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{name}.pgen"
    path.write_bytes(pgen_bytes(variants, len(samples), **pgen))
    if pvar_columns:
        fields = {"CHROM": "chrom", "POS": "pos", "ID": "id", "REF": "ref", "ALT": "alt", "INFO": "info"}
        lines = [*meta, "#" + "\t".join(pvar_columns)]
        lines += ["\t".join(str(getattr(v, fields[c])) if c in fields else "." for c in pvar_columns) for v in variants]
    else:
        lines = [f"{v.chrom}\t{v.id}\t0\t{v.pos}\t{v.alt}\t{v.ref}" for v in variants]
    (directory / f"{name}.pvar").write_text("\n".join(lines) + "\n")
    text = psam if psam is not None else "#IID\tSEX\n" + "".join(f"{sample}\t2\n" for sample in samples)
    (directory / f"{name}.psam").write_text(text)
    return path


def zstd_pvar(pgen: Path) -> Path:
    """The fileset's `.pvar` replaced by a `.pvar.zst` of the same text, as the PGS Catalog ships its own (RM380); returns
    the `.pvar.zst`. Compressed through pyarrow's zstd codec (polars-bio's dependency, not one of ours) into a
    standard zstd frame, which polars and polars-bio both read."""
    plain = pgen.with_suffix(".pvar")
    compressed = pgen.with_suffix(".pvar.zst")
    compressed.write_bytes(pa.compress(plain.read_bytes(), codec="zstd", asbytes=True))
    plain.unlink()
    return compressed


EXAMPLE_VARIANTS = [
    Variant("1", 752566, "rs3094315", "G", "A", [HET]),
    Variant("1", 752721, "rs3131972", "A", "G", [HOM_ALT]),
    Variant("1", 776546, ".", "A", "G", [HOM_REF]),
]


def example_fileset(directory: Path) -> Path:
    """The committed example (`assets/pgen/example.*`): one sample, every REF known, GRCh37's lengths."""
    return write_fileset(directory, "example", EXAMPLE_VARIANTS, ["SAMPLE1"], meta=GRCH37_CONTIGS)
