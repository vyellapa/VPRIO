"""Genotype-level inheritance logic for a proband with up to two genotyped parents.

Modes of inheritance use one vocabulary throughout: AD, AR, XLD, XLR and MT.
"""

from __future__ import annotations

import re

from .vcf import Genotype

# Pseudo-autosomal regions of chrX, where males are diploid.
PAR = {
    "GRCh38": ((10_001, 2_781_479), (155_701_383, 156_030_895)),
    "GRCh37": ((60_001, 2_699_520), (154_931_044, 155_260_560)),
}

_CODES = {
    "AD": {"AD"},
    "AR": {"AR"},
    "XD": {"XLD"},
    "XLD": {"XLD"},
    "XR": {"XLR"},
    "XLR": {"XLR"},
    "XL": {"XLD", "XLR"},
    "SD": {"AD", "AR"},  # semidominant: either reading can apply
    "MT": {"MT"},
    "MITOCHONDRIAL": {"MT"},
}
_CLINGEN_MOI = re.compile(r"/(AD|AR|XLD|XLR|XL|SD|MT|UD)\b")
# ClinGen gene-disease validity too weak to set a gene's mode of inheritance.
_WEAK_VALIDITY = re.compile(r"ClinGen (Limited|Disputed|Refuted|No Known Disease Relationship)\b", re.IGNORECASE)


def weak_validity(text: str) -> bool:
    """Whether a disease entry is a ClinGen Limited, Disputed, Refuted or No Known Disease Relationship curation:
    its mode is used only when nothing better names the gene's mode."""
    return bool(_WEAK_VALIDITY.search(text))


def norm_moi(code: str) -> set[str]:
    """Exomiser (AD, AR, XD, XR, MT) and ClinGen (AD, AR, XL, SD, MT, UD) codes in one vocabulary."""
    return set(_CODES.get(code.strip().upper(), set()))


def mois_from_text(text: str) -> set[str]:
    """Modes named in OMIM/ClinGen disease text ('.../AR, MONDO:...') or PanelApp inheritance text."""
    out: set[str] = set()
    for m in _CLINGEN_MOI.finditer(text):
        out |= norm_moi(m.group(1))
    t = text.lower()
    xlinked = "x-linked" in t
    if "autosomal dominant" in t:
        out.add("AD")
    if "autosomal recessive" in t:
        out.add("AR")
    if "x-linked dominant" in t:
        out.add("XLD")
    if "x-linked recessive" in t:
        out.add("XLR")
    if "mitochondrial" in t:
        out.add("MT")
    if xlinked and "biallelic mutations in females" in t:
        out.add("XLR")
    if xlinked and "monoallelic mutations in females" in t:
        out |= {"XLD", "XLR"}
    if xlinked and not out & {"XLD", "XLR"}:
        out |= {"XLD", "XLR"}
    if not xlinked and "biallelic" in t:
        out.add("AR")
    if not xlinked and "monoallelic" in t:
        out.add("AD")
    return out


def chrom_mois(chrom: str) -> set[str]:
    """The modes a variant on this contig can follow."""
    if chrom == "MT":
        return {"MT"}
    if chrom == "X":
        return {"XLD", "XLR"}
    if chrom == "Y":
        return {"AD"}  # Y-linked: one copy, read as a dominant call in a male
    return {"AD", "AR"}


def in_par(chrom: str, pos: int, assembly: str) -> bool:
    return chrom == "X" and any(lo <= pos <= hi for lo, hi in PAR.get(assembly, ()))


def zygosity(gt: Genotype, chrom: str, pos: int, sex: str, assembly: str) -> str:
    """'het', 'hom', 'hemi', 'mito' or 'none' for the proband's genotype at one ALT."""
    n = gt.alt_copies()
    if n == 0:
        return "none"
    if chrom == "MT":
        return "mito"
    called = [a for a in gt.alleles if a is not None]
    if chrom in ("X", "Y") and sex == "male" and not in_par(chrom, pos, assembly):
        return "hemi"
    if len(called) == 1:
        return "hemi"
    return "hom" if n == len(called) else "het"


def parent_carries(gt: Genotype | None) -> bool | None:
    """True or False when the parent's genotype is fully called; None when absent or partly missing."""
    if gt is None or not gt.called:
        return None
    return gt.alt_copies() > 0


def transmission(proband: Genotype | None, mother: Genotype | None, father: Genotype | None) -> str:
    """'de_novo', 'maternal', 'paternal', 'both_parents', 'unknown' or 'none' (proband lacks the ALT)."""
    if proband is None or proband.alt_copies() == 0:
        return "none"
    m, f = parent_carries(mother), parent_carries(father)
    if m is None and f is None:
        return "unknown"
    if m is False and f is False:
        return "de_novo"
    if m and f:
        return "both_parents"
    if m:
        return "maternal"
    if f:
        return "paternal"
    return "unknown"  # one parent is reference and the other was not genotyped


def parent_depth_low(mother: Genotype | None, father: Genotype | None, min_depth: int) -> bool:
    return any(g is not None and g.dp is not None and g.dp < min_depth for g in (mother, father))


def phase_of(t1: str, t2: str, g1: Genotype, g2: Genotype) -> tuple[str, str]:
    """Whether two heterozygous variants are on different alleles: 'trans', 'cis' or 'unknown'."""
    if {t1, t2} == {"maternal", "paternal"}:
        return "trans", "one from each parent"
    if t1 == t2 and t1 in ("maternal", "paternal"):
        return "cis", f"both {t1}"
    # Phased genotypes in the same phase set (or both without one, as trio phasing writes them).
    if g1.phased and g2.phased and g1.ps == g2.ps:
        h1 = next((i for i, a in enumerate(g1.alleles) if a == 1), None)
        h2 = next((i for i, a in enumerate(g2.alleles) if a == 1), None)
        if h1 is not None and h2 is not None:
            if h1 != h2:
                return "trans", "phased on opposite haplotypes"
            return "cis", "phased on the same haplotype"
    if "de_novo" in (t1, t2):
        return "unknown", "one variant is de novo; phase unknown"
    return "unknown", "phase unknown"
