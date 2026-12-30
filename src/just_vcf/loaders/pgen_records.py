"""Read many people's genotypes at chosen variants of a PLINK 2 `.pgen`, in one pass (RM402).

`just_vcf.loaders.pgen` reads one sample's whole fileset through polars-bio, which is right for a load and
wrong for a reference panel: polars-bio parses the whole `.pvar` at every `register_pgen` (472 s and 5.1 GB on
the 84.3M-variant HGDP+1kGP fileset, measured 2026-12-28) and then walks every variant. A panel needs a few
hundred thousand chosen sites for every person in the file, so this module goes the other way: it reads the
`.pgen`'s own record index, seeks to the records it was asked for, and decodes each one for everybody.

Only the hardcall main track is decoded, and only where a record carries it on its own. A PGEN record's type
(`PgenIndex.types`, its low three bits) is one of:

| Low bits | What the record holds | Read here |
|---|---|---|
| 0 | every sample's two bits | yes |
| 1 | a one-bit array over two categories, plus a difflist of the rest | yes |
| 2, 3 | a difflist against the nearest earlier record of its block that is not one itself (3 inverts the result) | with `follow_ld=True`; else `LD_COMPRESSED` |
| 4, 6, 7 | one common category and a difflist of the rest | yes |
| 5 | reserved | no |

An LD-compressed record needs one other record, its base: never another LD-compressed one, so the walk back is over
the index's types alone and costs one more decode (RM401; until then this module said the chain was unbounded and
refused them all). `self_contained()` marks the records that need none, and a panel free to choose its sites
chooses among those: on the HGDP+1kGP fileset 6.9 % of records are LD-compressed (5,776,977 of 84,325,213). Reading
the sites of a panel somebody else chose needs the rest too: `read_alt_copies(..., follow_ld=True)`. Without it an
LD-compressed variant is refused rather than guessed.

A record whose type has bit 3 set carries a multiallelic patch track and is refused too (`MULTIALLELIC`): this
reader counts copies of the one ALT the `.pvar` names.

The record layout is PLINK 2's, read from the specification as the pinned `datafusion-bio-format-pgen` mirror
implements it (`data/interim/datafusion-bio-formats/datafusion/bio-format-pgen/src/decode.rs`); no code was
taken from it, and `tests/test_pgen_records.py` checks every decode against `just_vcf.loaders.pgen`, which
reads the same bytes through polars-bio.
"""

import struct
from dataclasses import dataclass
from pathlib import Path

import numpy as np

VBLOCK = 1 << 16
"""Variants per block: the record index gives one file offset per block."""

MISSING = -1
"""What a genotype nobody read is in the copies this module gives back."""

SELF_CONTAINED_TYPES = frozenset({0, 1, 4, 6, 7})
"""The main-track representations a record carries on its own (the low three bits of its type)."""

LD_COMPRESSED = "ld_compressed"
MULTIALLELIC = "multiallelic"
RESERVED = "reserved_representation"


class PgenRecordError(ValueError):
    """A `.pgen` record cannot be read as it stands. Carries the reason and the variant's index, no path."""

    def __init__(self, reason: str, variant: int, detail: str) -> None:
        super().__init__(f"variant {variant}: {detail}")
        self.reason = reason
        self.variant = variant


@dataclass(frozen=True)
class PgenIndex:
    """Where every record of a `.pgen` sits, and what kind it is.

    `offsets[i]` is the first byte of variant `i`'s record and `lengths[i]` its length; `types[i]` is the
    record's type byte as the header stores it. Built once from the header alone; the genotypes are not read.
    """

    path: Path
    variants: int
    samples: int
    mode: int
    types: np.ndarray
    offsets: np.ndarray
    lengths: np.ndarray

    def representation(self, variant: int) -> int:
        return int(self.types[variant]) & 7


def read_index(path: Path) -> PgenIndex:
    """The record index of a `.pgen` in storage mode 0x10 or 0x11 (the index sits in the file itself).

    The header is the magic `6c 1b`, the mode, the variant and sample counts, and a control byte: its low four
    bits say how record types and lengths are stored, bits 4-5 how many bytes an allele count takes, bits 6-7
    what it says about provisional REF (`just_vcf.loaders.pgen.read_pgen_header` reads that). One 8-byte file
    offset per block of 65,536 variants follows, then each block's types, lengths, allele counts and, where bits 6-7
    are 3, one provisional-REF flag a variant. A block whose records do not end where the next one's begin was
    not read as it was written, and is refused (`index_inconsistent`).
    """
    with path.open("rb") as handle:
        head = handle.read(12)
        if head[:2] != b"\x6c\x1b":
            raise PgenRecordError("not_a_pgen", 0, "the file does not begin with a PGEN magic number")
        mode = head[2]
        if mode not in (0x10, 0x11):
            raise PgenRecordError("storage_mode", 0, f"storage mode 0x{mode:02x} keeps no per-record index in the .pgen")
        variants, samples = struct.unpack_from("<II", head, 3)
        control = head[11]
        type_storage = control & 0x0F
        length_width = 1 + (type_storage & 3)
        allele_width = (control >> 4) & 3
        if type_storage >= 8:
            raise PgenRecordError("type_storage", 0, f"record types stored as 0x{type_storage:x}, which this does not read")
        blocks = (variants + VBLOCK - 1) // VBLOCK
        block_offsets = np.frombuffer(handle.read(8 * blocks), dtype="<u8")
        types = np.empty(variants, dtype=np.uint8)
        lengths = np.empty(variants, dtype=np.int64)
        offsets = np.empty(variants, dtype=np.int64)
        for block in range(blocks):
            first = block * VBLOCK
            count = min(VBLOCK, variants - first)
            if type_storage < 4:  # four bits a record type, two to a byte; 4 and up give each one a byte
                packed = np.frombuffer(handle.read((count + 1) // 2), dtype=np.uint8)
                nibbles = np.empty(packed.size * 2, dtype=np.uint8)
                nibbles[0::2] = packed & 0x0F
                nibbles[1::2] = packed >> 4
                types[first : first + count] = nibbles[:count]
            else:
                types[first : first + count] = np.frombuffer(handle.read(count), dtype=np.uint8)
            raw = np.frombuffer(handle.read(count * length_width), dtype=f"<u{length_width}").astype(np.int64)
            lengths[first : first + count] = raw
            offsets[first : first + count] = int(block_offsets[block]) + np.concatenate(([0], np.cumsum(raw[:-1])))
            handle.read(count * allele_width)
            if control >> 6 == 3:
                handle.read((count + 7) // 8)
    ends = offsets[VBLOCK - 1 :: VBLOCK][: blocks - 1] + lengths[VBLOCK - 1 :: VBLOCK][: blocks - 1]
    if (ends != block_offsets[1:].astype(np.int64)).any():
        raise PgenRecordError("index_inconsistent", 0, "a block's records do not end where the next block's begin")
    return PgenIndex(path=path, variants=variants, samples=samples, mode=mode, types=types, offsets=offsets, lengths=lengths)


def self_contained(index: PgenIndex) -> np.ndarray:
    """A mask over the variants: True where the record can be decoded without the variant before it."""
    low = index.types & 7
    return np.isin(low, sorted(SELF_CONTAINED_TYPES)) & ((index.types & 8) == 0)


def read_alt_copies(index: PgenIndex, variants: np.ndarray, samples: np.ndarray | None = None, *, follow_ld: bool = False) -> np.ndarray:
    """Copies of each variant's ALT for every sample: variants by samples, int8, `MISSING` where nobody read it.

    `variants` are indices into the `.pvar`, in the order the rows come back; `samples` picks columns by index
    in the `.psam`'s order (all of them by default). Every variant must be `self_contained`; one that is not is
    refused with `PgenRecordError`, never guessed at. With `follow_ld` an LD-compressed one is read too, through its
    base record (module docstring).
    """
    order = np.asarray(variants, dtype=np.int64)
    chosen = None if samples is None else np.asarray(samples, dtype=np.int64)
    width = index.samples if chosen is None else chosen.size
    out = np.full((order.size, width), MISSING, dtype=np.int8)
    reading = np.argsort(order, kind="stable")  # one forward pass over the file, however the caller asked
    with index.path.open("rb") as handle:
        for row in reading:
            variant = int(order[row])
            categories = _decode(handle, index, variant, follow_ld)
            copies = np.where(categories == 3, np.int8(MISSING), categories.astype(np.int8))
            out[row] = copies if chosen is None else copies[chosen]
    return out


def _ld_base(index: PgenIndex, variant: int) -> int:
    """The record an LD-compressed one is written against: the nearest earlier one of its block that is not
    LD-compressed. A block's first record never is, so one that finds none is a broken file."""
    first = variant - variant % VBLOCK
    for candidate in range(variant - 1, first - 1, -1):
        if int(index.types[candidate]) & 7 not in (2, 3):
            return candidate
    raise PgenRecordError("ld_base", variant, "an LD-compressed record has no base in its block")


def _decode(handle, index: PgenIndex, variant: int, follow_ld: bool = False, as_base: bool = False) -> np.ndarray:
    """One record's categories, one per sample: 0, 1, 2 copies of ALT or 3 for a genotype nobody read.

    `as_base`: the record another one is written against. Only its main track counts there, so a multiallelic patch
    track, which follows the main track, is no reason to refuse it."""
    if not (0 <= variant < index.variants):
        raise PgenRecordError("variant_unknown", variant, f"the fileset has {index.variants} variants")
    kind = int(index.types[variant])
    if kind & 8 and not as_base:
        raise PgenRecordError(MULTIALLELIC, variant, "the record carries a multiallelic patch track")
    low = kind & 7
    if low in (2, 3) and not follow_ld:
        raise PgenRecordError(LD_COMPRESSED, variant, "the record is a difflist against an earlier variant")
    if low == 5:
        raise PgenRecordError(RESERVED, variant, "main-track representation 5 is reserved")
    base = _decode(handle, index, _ld_base(index, variant), as_base=True) if low in (2, 3) else None
    handle.seek(int(index.offsets[variant]))
    record = handle.read(int(index.lengths[variant]))
    cursor = _Cursor(record, variant)
    if low == 0:
        # A dense record is the whole main track; the others name a base and a difflist of what departs from it.
        return _unpack(np.frombuffer(cursor.take(-(-index.samples // 4)), dtype=np.uint8), 2, index.samples)
    if base is not None:
        categories = base
    else:
        categories = _one_bit(cursor, index.samples) if low == 1 else np.full(index.samples, low & 3, dtype=np.uint8)
    where, values = _difflist(cursor, index.samples)
    if where.size:
        categories[where] = values
    if low == 3:  # inverted after the difflist is applied: its values are stored before the inversion
        categories = np.array([2, 1, 0, 3], dtype=np.uint8)[categories]
    return categories


def _one_bit(cursor: "_Cursor", samples: int) -> np.ndarray:
    """A one-bit main track: a byte naming two categories, then one bit a sample choosing between them."""
    code = cursor.take(1)[0]
    lower, delta = code // 4, code & 3
    if delta == 0 or lower + delta > 3:
        raise PgenRecordError("one_bit_code", cursor.variant, f"the one-bit category code 0x{code:02x} names no two categories")
    bits = np.unpackbits(np.frombuffer(cursor.take(-(-samples // 8)), dtype=np.uint8), bitorder="little")[:samples]
    return (lower + bits * delta).astype(np.uint8)


def _difflist(cursor: "_Cursor", samples: int) -> tuple[np.ndarray, np.ndarray]:
    """The record's difflist: which samples depart from the main track, and what they are.

    The length comes first as a varint, then one starting sample index per group of 64 (two bytes here, as many
    as the sample count needs), one byte per group but the last saying how many bytes its deltas take, the
    departing genotypes two bits each, and finally every group's deltas as varints, 63 to a group.
    """
    length = cursor.varint()
    if length == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.uint8)
    if length > samples:
        raise PgenRecordError("difflist_length", cursor.variant, f"a difflist of {length} over {samples} samples")
    groups = -(-length // 64)
    width = 1 if samples <= 1 << 8 else 2 if samples <= 1 << 16 else 3 if samples <= 1 << 24 else 4
    starts = np.frombuffer(cursor.take(groups * width), dtype=np.uint8).reshape(groups, width).astype(np.int64)
    starts = (starts * (256 ** np.arange(width, dtype=np.int64))).sum(axis=1)
    cursor.take(max(groups - 1, 0))  # each group's delta-byte count, which the deltas themselves repeat
    values = _unpack(np.frombuffer(cursor.take(-(-length // 4)), dtype=np.uint8), 2, length)
    sizes = np.minimum(length - np.arange(groups) * 64, 64)
    deltas = _varints(cursor.rest(), int(length - groups))
    where = np.empty(length, dtype=np.int64)
    at = 0
    read = 0
    for group in range(groups):
        size = int(sizes[group])
        where[at] = starts[group]
        if size > 1:
            where[at + 1 : at + size] = starts[group] + np.cumsum(deltas[read : read + size - 1])
            read += size - 1
        at += size
    if where.size > 1 and not bool(np.all(np.diff(where) > 0)):
        raise PgenRecordError("difflist_order", cursor.variant, "a difflist's sample indices do not rise")
    if int(where[-1]) >= samples:
        raise PgenRecordError("difflist_sample", cursor.variant, f"a difflist names sample {int(where[-1])} of {samples}")
    return where, values


def _varints(data: bytes, count: int) -> np.ndarray:
    """The first `count` LEB128 values of `data`, all at once: a byte under 0x80 ends a value."""
    if count == 0:
        return np.empty(0, dtype=np.int64)
    raw = np.frombuffer(data, dtype=np.uint8)
    ends = np.flatnonzero(raw < 0x80)
    if ends.size < count:
        raise ValueError(f"{ends.size} varints where {count} were to be read")
    ends = ends[:count]
    starts = np.concatenate(([0], ends[:-1] + 1))
    widths = ends - starts + 1
    out = np.zeros(count, dtype=np.int64)
    for byte in range(int(widths.max())):
        here = widths > byte
        out[here] += (raw[starts[here] + byte] & 0x7F).astype(np.int64) << (7 * byte)
    return out


def _unpack(data: np.ndarray, bits: int, count: int) -> np.ndarray:
    """`count` values of `bits` bits each, least significant first, as PLINK packs them."""
    per_byte = 8 // bits
    spread = np.empty(data.size * per_byte, dtype=np.uint8)
    for slot in range(per_byte):
        spread[slot::per_byte] = (data >> (bits * slot)) & ((1 << bits) - 1)
    return spread[:count]


class _Cursor:
    """A record's bytes, read forward. Refuses to read past the end rather than give short data."""

    def __init__(self, record: bytes, variant: int) -> None:
        self.record = record
        self.variant = variant
        self.at = 0

    def take(self, length: int) -> bytes:
        end = self.at + length
        if end > len(self.record):
            raise PgenRecordError("record_short", self.variant, f"the record ends after {len(self.record)} bytes")
        piece = self.record[self.at : end]
        self.at = end
        return piece

    def rest(self) -> bytes:
        return self.record[self.at :]

    def varint(self) -> int:
        value, shift = 0, 0
        while True:
            byte = self.take(1)[0]
            value |= (byte & 0x7F) << shift
            if byte < 0x80:
                return value
            shift += 7
            if shift > 63:
                raise PgenRecordError("varint_long", self.variant, "a varint runs past 64 bits")
