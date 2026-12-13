"""Case inputs: who the proband and parents are, the HPO terms, and the gene lists."""

from __future__ import annotations

import csv
import io
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from .util import PipelineError, log, open_text

HPO_RE = re.compile(r"^HP:\d{7}$")
_HPO_TOKEN = re.compile(r"\bHP[:_]\d{7}\b")


# --- phenotype ---------------------------------------------------------------------------


@dataclass
class Phenotype:
    hpo_ids: list[str] = field(default_factory=list)
    labels: dict[str, str] = field(default_factory=dict)
    excluded: list[str] = field(default_factory=list)  # read from a phenopacket; reported, not used


def load_hpo(terms: list[str], files: list[Path], phenopacket: Path | None) -> Phenotype:
    """HPO terms from the command line, from text files, or from a phenopacket JSON.

    A text file has one term per line, optionally followed by its label ('HP:0001250  Seizure'), or
    several IDs on one line; '#' starts a comment line. A line with no valid ID stops the run rather
    than being skipped, because a phenotype term lost in silence changes Exomiser's ranking.
    """
    ph = Phenotype()

    def add(term: str, label: str | None = None) -> None:
        term = term.strip()
        if re.fullmatch(r"HP_\d{7}", term):  # the ontology's URL form, as in http://purl.obolibrary.org/obo/HP_0001250
            term = term.replace("_", ":")
        if not HPO_RE.match(term):
            raise PipelineError(f"not an HPO term ID (expected HP:0000000): {term!r}")
        if term not in ph.hpo_ids:
            ph.hpo_ids.append(term)
        if label:
            ph.labels.setdefault(term, label.strip())

    for t in terms:
        for part in re.split(r"[,;\s]+", t):
            if part:
                add(part)
    for f in files:
        with open_text(f) as fh:
            for n, raw in enumerate(fh, 1):
                line = raw.strip()
                if not line or line.startswith("#"):
                    continue
                ids = _HPO_TOKEN.findall(line)
                if not ids:
                    raise PipelineError(f"{f}, line {n}: no HPO term ID (HP:0000000) in {line[:80]!r}")
                if len(ids) == 1:
                    label = _HPO_TOKEN.sub("", line, count=1)
                    label = re.sub(r"\(\s*\)", "", label).strip(" \t,;:-|")
                    add(ids[0], label or None)
                else:
                    for t in ids:
                        add(t)
    if phenopacket is not None:
        try:
            data = json.loads(Path(phenopacket).read_text())
        except json.JSONDecodeError as exc:
            raise PipelineError(f"{phenopacket} is not JSON; give phenopackets as JSON ({exc})") from exc
        features = data.get("phenotypicFeatures") or data.get("proband", {}).get("phenotypicFeatures", [])
        for feat in features:
            term = feat.get("type", {})
            tid = term.get("id", "")
            if feat.get("excluded") or feat.get("negated"):
                if HPO_RE.match(tid):
                    ph.excluded.append(tid)
                continue
            add(tid, term.get("label"))
    return ph


# --- pedigree ----------------------------------------------------------------------------


@dataclass
class Person:
    family: str
    id: str
    father: str | None
    mother: str | None
    sex: str  # "male", "female" or "unknown"
    affected: bool | None


def load_ped(path: Path) -> dict[str, Person]:
    people: dict[str, Person] = {}
    with open_text(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) < 6:
                raise PipelineError(f"{path}:{n}: a PED line needs 6 columns (family, id, father, mother, sex, phenotype)")
            fam, iid, father, mother, sex, aff = cols[:6]
            people[iid] = Person(
                family=fam,
                id=iid,
                father=None if father in ("0", ".", "") else father,
                mother=None if mother in ("0", ".", "") else mother,
                sex={"1": "male", "2": "female"}.get(sex, "unknown"),
                affected={"2": True, "1": False}.get(aff),
            )
    if not people:
        raise PipelineError(f"{path}: no individuals in the PED file")
    return people


def normalise_sex(value: str | None) -> str | None:
    if not value:
        return None
    v = value.strip().lower()
    return {"m": "male", "male": "male", "1": "male", "f": "female", "female": "female", "2": "female"}.get(v, "unknown")


@dataclass
class Case:
    proband: str
    sex: str
    mother: str | None
    father: str | None
    members: dict[str, Person]  # family members genotyped in the VCF, proband included
    vcf_samples: list[str]

    @property
    def affected(self) -> dict[str, bool | None]:
        return {sid: p.affected for sid, p in self.members.items()}

    @property
    def trio(self) -> list[str]:
        return [s for s in (self.proband, self.mother, self.father) if s]

    @property
    def family_samples(self) -> list[str]:
        """Proband first, then every other genotyped family member."""
        return [self.proband] + [s for s in self.members if s != self.proband]


def resolve_case(
    vcf_samples: list[str],
    ped: dict[str, Person] | None,
    proband: str | None = None,
    mother: str | None = None,
    father: str | None = None,
    sex: str | None = None,
) -> Case:
    if not vcf_samples:
        raise PipelineError("the VCF has no genotype columns; vprio needs a genotyped VCF")
    if proband is None:
        if ped:
            affected = [p for p in ped.values() if p.affected and p.id in vcf_samples]
            with_parents = [p for p in affected if p.mother in vcf_samples and p.father in vcf_samples]
            pick = with_parents or affected
            if len(pick) != 1:
                raise PipelineError("cannot tell which affected individual is the proband: use --proband")
            proband = pick[0].id
        elif len(vcf_samples) == 1:
            proband = vcf_samples[0]
        else:
            raise PipelineError(
                f"the VCF has {len(vcf_samples)} samples ({', '.join(vcf_samples[:5])}...): "
                "name the proband with --proband or give a PED file"
            )
    if proband not in vcf_samples:
        raise PipelineError(f"proband {proband!r} is not a sample in the VCF (samples: {', '.join(vcf_samples)})")
    person = ped.get(proband) if ped else None
    if ped is not None and person is None:
        raise PipelineError(f"proband {proband!r} is not in the PED file")

    mother = mother or (person.mother if person else None)
    father = father or (person.father if person else None)
    for role, sid in (("mother", mother), ("father", father)):
        if sid and sid not in vcf_samples:
            log.warning("%s %s is not in the VCF; analysing without that parent", role, sid)
    mother = mother if mother in vcf_samples else None
    father = father if father in vcf_samples else None
    psex = normalise_sex(sex) or (person.sex if person else "unknown")

    family = person.family if person else "FAM1"
    members: dict[str, Person] = {}
    if ped:
        for p in ped.values():
            if p.family == family and p.id in vcf_samples:
                members[p.id] = p
    if person is not None and person.affected is False:
        log.warning("the PED file marks proband %s as unaffected; analysing as affected", proband)
    members[proband] = Person(family, proband, father, mother, psex, True)
    # Parents named only on the command line are assumed unaffected, as in an ordinary trio.
    if mother and mother not in members:
        members[mother] = Person(family, mother, None, None, "female", False)
    if father and father not in members:
        members[father] = Person(family, father, None, None, "male", False)
    return Case(proband=proband, sex=psex, mother=mother, father=father, members=members, vcf_samples=vcf_samples)


# --- gene lists --------------------------------------------------------------------------

_SYMBOL_COLUMNS = ("gene", "gene_symbol", "symbol", "hgnc_symbol", "gene symbol", "entity_name", "entity name")
_MOI_COLUMNS = ("mode_of_inheritance", "inheritance", "moi", "model_of_inheritance", "mode of inheritance")
_CONFIDENCE_COLUMNS = ("confidence_level", "confidence", "gel_status")
_CONFIDENCE_WORDS = {"green": 3, "amber": 2, "red": 1}


def _confidence(value: str | None) -> int | None:
    """PanelApp's confidence as a number: 3 or 4 green, 2 amber, 1 red, 0 none; words are read too."""
    v = (value or "").strip().lower()
    if v.isdigit():
        return int(v)
    for word, level in _CONFIDENCE_WORDS.items():
        if word in v.split():
            return level
    return None  # blank or unreadable: the gene is kept


@dataclass
class GeneList:
    name: str
    genes: set[str] = field(default_factory=set)  # upper-case HGNC symbols
    gene_ids: set[str] = field(default_factory=set)  # Ensembl gene IDs
    moi: dict[str, str] = field(default_factory=dict)  # symbol -> inheritance text, when given

    def contains(self, symbol: str, gene_ids: set[str] | None = None) -> bool:
        return symbol.upper() in self.genes or bool(gene_ids and gene_ids & self.gene_ids)

    def add(self, token: str, moi: str | None = None) -> None:
        token = token.strip()
        if not token:
            return
        if token.upper().startswith("ENSG"):
            self.gene_ids.add(token.split(".")[0].upper())
        else:
            self.genes.add(token.upper())
            if moi:
                self.moi[token.upper()] = moi


def load_gene_list(spec: str, min_confidence: int = 3) -> GeneList:
    """A gene list from 'PATH' or 'NAME=PATH'.

    Accepts one symbol (or Ensembl gene ID) per line, a TSV/CSV with a gene-symbol column, a BED whose
    name column holds the symbol (any column holding an Ensembl gene ID is read too), or a PanelApp-style JSON ({"genes": [{"entity_name", "confidence_level", "mode_of_inheritance"}]}).
    Genes below min_confidence (3 = green) are left out, in a JSON list or in a table with a
    confidence column (confidence_level, confidence or PanelApp's GEL_Status; numbers or green/amber/red).
    """
    name, sep, path = spec.partition("=")
    if not sep:
        path, name = spec, Path(spec).stem
    p = Path(path)
    try:
        text = p.read_text()
    except OSError as exc:
        raise PipelineError(f"cannot read gene list {p}: {exc}") from exc
    gl = GeneList(name=name)
    if text.lstrip().startswith(("{", "[")):
        _load_json_list(gl, json.loads(text), min_confidence)
    else:
        _load_table_list(gl, text, min_confidence)
    if not gl.genes and not gl.gene_ids:
        raise PipelineError(f"gene list {p} contains no genes")
    log.info("gene list %s: %d genes", gl.name, len(gl.genes) + len(gl.gene_ids))
    return gl


def _load_json_list(gl: GeneList, data: object, min_confidence: int) -> None:
    items = data.get("genes", []) if isinstance(data, dict) else data
    if not isinstance(items, list):
        raise PipelineError(f"gene list {gl.name}: JSON needs a 'genes' array")
    for it in items:
        if isinstance(it, str):
            gl.add(it)
            continue
        if not isinstance(it, dict):
            continue
        gene_data = it.get("gene_data") or {}
        symbol = it.get("entity_name") or gene_data.get("gene_symbol") or it.get("gene_symbol") or it.get("symbol")
        conf = it.get("confidence_level")
        if conf is not None and str(conf).isdigit() and int(conf) < min_confidence:
            continue
        if symbol:
            gl.add(symbol, it.get("mode_of_inheritance"))


def _load_table_list(gl: GeneList, text: str, min_confidence: int) -> None:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    if delim is None:
        for ln in lines:
            gl.add(ln.split()[0])
        return
    rows = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim))
    header = [h.strip().lower() for h in rows[0]]
    sym_col = next((header.index(c) for c in _SYMBOL_COLUMNS if c in header), None)
    if sym_col is None and all(len(r) >= 4 and r[1].strip().isdigit() and r[2].strip().isdigit() for r in rows):
        for r in rows:  # a BED: chrom, start, end, name (the symbol), and perhaps an Ensembl gene ID
            gl.add(r[3])
            for extra in r[4:]:
                if extra.strip().upper().startswith("ENSG"):
                    gl.add(extra)
        return
    if sym_col is None:  # no header: the first column holds the genes
        for r in rows:
            if r:
                gl.add(r[0])
        return
    moi_col = next((header.index(c) for c in _MOI_COLUMNS if c in header), None)
    conf_col = next((header.index(c) for c in _CONFIDENCE_COLUMNS if c in header), None)
    dropped = 0
    for r in rows[1:]:
        if len(r) <= sym_col:
            continue
        if conf_col is not None and len(r) > conf_col:
            conf = _confidence(r[conf_col])
            if conf is not None and conf < min_confidence:
                dropped += 1
                continue
        gl.add(r[sym_col], r[moi_col] if moi_col is not None and len(r) > moi_col else None)
    if dropped:
        log.info("gene list %s: %d genes below confidence %d left out", gl.name, dropped, min_confidence)
