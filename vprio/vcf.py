"""Dependency-free VCF reading: header, records, genotypes, and CSQ-style annotation fields."""

from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from typing import Iterable, Iterator
from urllib.parse import unquote

Key = tuple[str, int, str, str]

_ID_RE = re.compile(r"ID=([^,>]+)")
_DESC_RE = re.compile(r'Description="((?:[^"\\]|\\.)*)"')
_FORMAT_RE = re.compile(r"Format:\s*(.+)$")
_GT_SPLIT = re.compile(r"[/|]")


def chrom_norm(chrom: str) -> str:
    """'chr1' and '1' name the same contig; 'chrM', 'M' and 'MT' all name the mitochondrion."""
    c = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    return "MT" if c.upper() in ("M", "MT") else c


def match_contigs(vcf_contigs: list[str], ref_contigs: list[str]) -> tuple[dict[str, str], list[str]]:
    """How to rename the VCF's contigs to the reference's, and which VCF contigs the reference lacks.

    'chr1' becomes '1' (or the reverse) and 'M', 'chrM' or 'MT' becomes the reference's mitochondrion.
    """
    ref = set(ref_contigs)
    by_norm: dict[str, list[str]] = {}
    for r in ref_contigs:
        by_norm.setdefault(chrom_norm(r), []).append(r)
    rename: dict[str, str] = {}
    dropped: list[str] = []
    for v in vcf_contigs:
        if v in ref:
            continue
        hits = by_norm.get(chrom_norm(v), [])
        if len(hits) == 1:
            rename[v] = hits[0]
        else:
            dropped.append(v)
    return rename, dropped


def minimal_key(chrom: str, pos: int, ref: str, alt: str) -> Key:
    """A join key that survives differences in how tools pad alleles.

    Trims a shared suffix, then a shared prefix (moving POS), keeping one base on each side,
    so 'CTT>CT' and 'CT>C' at the same position give the same key.
    """
    ref, alt = ref.upper(), alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return (chrom_norm(chrom), pos, ref, alt)


def key_str(key: Key) -> str:
    return f"{key[0]}:{key[1]}:{key[2]}:{key[3]}"


@dataclass
class VcfHeader:
    meta: list[str]
    columns: list[str]
    info: dict[str, str] = field(default_factory=dict)  # INFO ID -> Description

    @property
    def samples(self) -> list[str]:
        return self.columns[9:]

    @property
    def contigs(self) -> list[str]:
        """Contig names from the ##contig lines, in header order."""
        out = []
        for m in self.meta:
            if m.startswith("##contig=<"):
                idm = _ID_RE.search(m)
                if idm:
                    out.append(idm.group(1))
        return out

    def format_fields(self, info_id: str) -> list[str] | None:
        """Field names an INFO description declares as 'Format: A|B|C' (CSQ, FV_*, SpliceAI)."""
        desc = self.info.get(info_id)
        if not desc:
            return None
        m = _FORMAT_RE.search(desc)
        return [f.strip() for f in m.group(1).split("|")] if m else None


def parse_header(lines: Iterator[str]) -> VcfHeader:
    """Consume header lines, leaving the iterator positioned at the first record."""
    meta: list[str] = []
    for raw in lines:
        line = raw.rstrip("\r\n")
        if line.startswith("##"):
            meta.append(line)
        elif line.startswith("#CHROM"):
            header = VcfHeader(meta=meta, columns=line[1:].split("\t"))
            for m in meta:
                if m.startswith("##INFO=<"):
                    idm, dm = _ID_RE.search(m), _DESC_RE.search(m)
                    if idm:
                        header.info[idm.group(1)] = dm.group(1) if dm else ""
            return header
        elif line:
            raise ValueError("VCF data line found before the #CHROM header line")
    raise ValueError("no #CHROM header line: not a VCF, or an empty file")


def _int(value: str | None) -> int | None:
    if value is None or value in ("", "."):
        return None
    try:
        return int(value)
    except ValueError:
        return None


@dataclass(frozen=True)
class Genotype:
    """Allele indexes of one sample at one record; None is a missing allele, -1 another ALT."""

    alleles: tuple[int | None, ...]
    phased: bool = False
    ps: str | None = None
    dp: int | None = None
    gq: int | None = None

    @property
    def called(self) -> bool:
        return bool(self.alleles) and all(a is not None for a in self.alleles)

    def alt_copies(self) -> int:
        return sum(1 for a in self.alleles if a == 1)

    def for_alt(self, alt_index: int) -> Genotype:
        """Recode so the given ALT is allele 1 and any other ALT is -1 (for multi-allelic records)."""
        if alt_index == 1 and all(a is None or a in (0, 1) for a in self.alleles):
            return self
        recoded = tuple(
            None if a is None else 1 if a == alt_index else 0 if a == 0 else -1 for a in self.alleles
        )
        return replace(self, alleles=recoded)

    def display(self) -> str:
        if not self.alleles:
            return "."
        sep = "|" if self.phased else "/"
        return sep.join("." if a is None else ("x" if a < 0 else str(a)) for a in self.alleles)


def parse_genotype(fields: dict[str, str]) -> Genotype:
    gt = fields.get("GT", "")
    if not gt or gt == ".":
        return Genotype(alleles=(None,))
    alleles: list[int | None] = []
    for part in _GT_SPLIT.split(gt):
        alleles.append(_int(part))
    ps = fields.get("PS")
    return Genotype(
        alleles=tuple(alleles),
        phased="|" in gt,
        ps=None if ps in (None, "", ".") else ps,
        dp=_int(fields.get("DP")),
        gq=_int(fields.get("GQ")),
    )


@dataclass
class Record:
    chrom: str
    pos: int
    vid: str
    ref: str
    alts: list[str]
    qual: str
    filter: str
    info_raw: str
    format_keys: list[str]
    sample_raw: list[str]
    _info: dict[str, str] | None = field(default=None, repr=False)

    @property
    def info(self) -> dict[str, str]:
        if self._info is None:
            parsed: dict[str, str] = {}
            if self.info_raw and self.info_raw != ".":
                for item in self.info_raw.split(";"):
                    k, eq, v = item.partition("=")
                    parsed[k] = v if eq else ""
            self._info = parsed
        return self._info

    @property
    def passed(self) -> bool:
        return self.filter in ("PASS", ".", "")

    def sample_fields(self, index: int) -> dict[str, str]:
        if index >= len(self.sample_raw):
            return {}
        return dict(zip(self.format_keys, self.sample_raw[index].split(":")))

    def genotype(self, index: int) -> Genotype:
        return parse_genotype(self.sample_fields(index))


def iter_records(lines: Iterable[str]) -> Iterator[Record]:
    for raw in lines:
        line = raw.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 8:
            raise ValueError(f"malformed VCF line (fewer than 8 columns): {line[:80]}")
        yield Record(
            chrom=f[0],
            pos=int(f[1]),
            vid=f[2],
            ref=f[3],
            alts=f[4].split(","),
            qual=f[5],
            filter=f[6],
            info_raw=f[7],
            format_keys=f[8].split(":") if len(f) > 8 else [],
            sample_raw=f[9:],
        )


def split_entries(value: str, fields: list[str]) -> list[dict[str, str]]:
    """Split a CSQ-style INFO value into entries (',') of fields ('|'). Values stay percent-encoded."""
    out: list[dict[str, str]] = []
    if not value:
        return out
    n = len(fields)
    for entry in value.split(","):
        vals = entry.split("|")
        if len(vals) < n:
            vals.extend([""] * (n - len(vals)))
        out.append(dict(zip(fields, vals)))
    return out


def decode(value: str) -> str:
    """fastVEP percent-encodes spaces, ',', ';', ':' and '=' inside INFO values."""
    return unquote(value) if "%" in value else value


def vep_alleles(ref: str, alts: list[str]) -> list[str]:
    """The allele each ALT is written as in a CSQ 'Allele' field.

    VEP drops the shared first base of an indel's alleles and writes an empty allele as '-'.
    Only needed to match CSQ entries to ALTs of a record that was not split.
    """
    plain = [a for a in alts if a and not a.startswith("<") and a != "*"]
    if not plain:
        return list(alts)
    firsts = {a[0] for a in [ref, *plain]}
    if len(firsts) == 1 and any(len(a) != len(ref) for a in plain):
        return [a[1:] or "-" if a in plain else a for a in alts]
    return list(alts)
