"""OMIM gene-disease links and their modes of inheritance, from the HPO project's annotation files.

genes_to_disease.txt links genes to OMIM diseases (from NCBI's mim2gene_medgen); phenotype.hpoa gives each
disease its inheritance as HPO terms. Only MENDELIAN links are read: OMIM's susceptibility entries ('{...}')
come as POLYGENIC, and Orphanet's links say nothing of how they were made. A disease annotated only as
somatic, polygenic, non-Mendelian or sporadic (OMIM's 'somatic' cancers, mostly) is left out: it is not a
constitutional disease of the gene. `vprio-data hpo` downloads both files.

ClinGen remains the first source of a gene's disease and modes; these fill in the genes it has not curated,
which would otherwise look disease-free (about 2,000 of OMIM's genes).
"""

from __future__ import annotations

import csv
from pathlib import Path

from .fastvep import GeneInfo
from .util import PipelineError

FILES = ("genes_to_disease.txt", "phenotype.hpoa")
# HPO inheritance terms -> vprio's modes. Semidominant is either; plain X-linked is either X-linked mode.
INHERITANCE = {
    "HP:0000006": {"AD"},
    "HP:0000007": {"AR"},
    "HP:0032113": {"AD", "AR"},
    "HP:0001417": {"XLD", "XLR"},
    "HP:0001419": {"XLR"},
    "HP:0001423": {"XLD"},
    "HP:0001427": {"MT"},
}
# Somatic mosaicism, polygenic, non-Mendelian, sporadic: with no mode beside them, not a constitutional disease.
NOT_CONSTITUTIONAL = {"HP:0001442", "HP:0010982", "HP:0001426", "HP:0003745"}


def load(directory: str | Path) -> dict[str, list[tuple[str, frozenset[str]]]]:
    """{GENE SYMBOL: [(disease text 'Name (OMIM:123456, AD)', modes), ...]} for Mendelian OMIM links."""
    d = Path(directory)
    missing = [f for f in FILES if not (d / f).is_file()]
    if missing:
        raise PipelineError(f"hpo_annotations {d} lacks {', '.join(missing)}: build it with `vprio-data hpo`")
    names: dict[str, str] = {}
    modes: dict[str, set[str]] = {}
    other: set[str] = set()  # diseases with a non-constitutional inheritance term
    with open(d / "phenotype.hpoa", newline="") as fh:
        rows = csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t")
        if not rows.fieldnames or not {"database_id", "disease_name", "hpo_id", "aspect"} <= set(rows.fieldnames):
            raise PipelineError(f"{d / 'phenotype.hpoa'} does not look like HPO's phenotype.hpoa")
        for r in rows:
            did = r["database_id"]
            names.setdefault(did, r["disease_name"])
            if r["aspect"] != "I" or r.get("qualifier") == "NOT":
                continue
            if r["hpo_id"] in INHERITANCE:
                modes.setdefault(did, set()).update(INHERITANCE[r["hpo_id"]])
            elif r["hpo_id"] in NOT_CONSTITUTIONAL:
                other.add(did)
    out: dict[str, list[tuple[str, frozenset[str]]]] = {}
    with open(d / "genes_to_disease.txt", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        if not rows.fieldnames or not {"gene_symbol", "association_type", "disease_id"} <= set(rows.fieldnames):
            raise PipelineError(f"{d / 'genes_to_disease.txt'} does not look like HPO's genes_to_disease.txt")
        for r in rows:
            if r["association_type"] != "MENDELIAN":
                continue
            did = r["disease_id"]
            m = frozenset(modes.get(did, ()))
            if not m and did in other:
                continue
            label = f"{names.get(did, did)} ({did}" + (f", {'/'.join(sorted(m))})" if m else ")")
            entries = out.setdefault(r["gene_symbol"].upper(), [])
            if all(label != e[0] for e in entries):
                entries.append((label, m))
    return out


def version(directory: str | Path) -> str:
    """The release in phenotype.hpoa's '#version:' header line, or ''."""
    with open(Path(directory) / "phenotype.hpoa") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if line.startswith("#version:"):
                return line.split(":", 1)[1].strip()
    return ""


def annotate(gene_info: dict[str, GeneInfo], symbols: set[str], links: dict[str, list[tuple[str, frozenset[str]]]]) -> int:
    """Add OMIM diseases and modes to the GeneInfo of each gene in `symbols`; returns how many genes got any."""
    n = 0
    for symbol in symbols:
        entries = links.get(symbol.upper())
        if not entries:
            continue
        gi = gene_info.setdefault(symbol, GeneInfo(symbol))
        gi.omim_diseases = [label for label, _ in entries]
        gi.omim_mois = set().union(*(m for _, m in entries))
        n += 1
    return n
