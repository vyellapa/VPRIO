"""Turn annotated variants, Exomiser ranks and gene lists into tiered findings.

A finding is one gene, one mode of inheritance, and the variant(s) whose genotypes fit it:
one variant for a dominant, hemizygous, mitochondrial or homozygous call, two for a compound
heterozygote. Every tier is printed with its reason, so a reviewer can see why a line is where it is.

Tiers (fastVEP's class is the classification of record):
  1  every variant P/LP, genotype fits, and supported by phenotype (Exomiser) or a gene list
  2  P/LP that fits but lacks that support; P/LP + VUS compound het with support; a trusted
     de novo VUS in a dominant gene with a predicted effect (HIGH/MODERATE impact, a canonical or
     5th-base splice change, or PP3), with support or >= vus_points_min points; VUS with
     >= vus_points_min points and support
  3  other genotype-compatible candidates in Exomiser's top N; P/LP + VUS compound het without
     support; protein-altering or splice VUS in a gene-list gene
A single P/LP heterozygous variant in a recessive gene with support is listed separately as a
possible missed second hit (CNV/SV, deep intronic, low coverage).

A P/LP call that ClinVar classifies as benign with clinvar_benign_stars_min review stars or more is
held at tier 3 and flagged. A P/LP call Exomiser ran on but removed (allele balance, frequency, quality)
is held at tier 2 (exomiser_removed_max_tier) unless ClinVar calls it P/LP with
exomiser_removed_clinvar_stars review stars or more. fastVEP does not use ClinVar's benign classifications (ClinGen retired
BP6), so a variant several laboratories call benign can still come out LP: typically because no
population frequency was found for it, which turns its absence from gnomAD into PM2.

Points are fastVEP's criteria, less two kinds that are not evidence here:
  PM2     outside the regions gnomAD's frequencies were built for (exons +/- a few bp): there a missing
          frequency means nothing was looked up, not that gnomAD lacks the variant
  PS2/PM6 for a de novo call in doubt (a parent's read depth below min_parent_depth, or a VCF annotated
          by GATK's PossibleDeNovo that does not call it high confidence for the proband), and for a
          variant with no predicted effect (see has_effect)
A genome has about 70 true de novo variants and tens of thousands of apparent ones (genotyping errors,
mostly where a parent is thinly covered), so neither kind may lift a VUS into a tier on its own.
A missing frequency or a de novo call says nothing about an intronic variant with no predicted effect.
"""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field

from .acmg import CLASS_RANK, total_points
from .case import Case, GeneList
from .exomiser import ExomiserRow
from .fastvep import AnnotatedVariant, GeneAnnot, GeneInfo
from .inheritance import (
    chrom_mois,
    mois_from_text,
    norm_moi,
    parent_carries,
    parent_depth_low,
    phase_of,
    transmission,
    weak_validity,
    zygosity,
)
from .vcf import Genotype, Key, key_str

PROTEIN_IMPACTS = frozenset({"HIGH", "MODERATE"})
# Consequences that change the protein, for annotations without an IMPACT (Exomiser's, when fastVEP did not run).
PROTEIN_CONSEQUENCES = (
    "missense", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe", "protein_altering",
    "transcript_ablation", "transcript_amplification", "initiator_codon",
)


@dataclass
class Settings:
    top_n: int = 10  # Exomiser gene ranks that reach tier 3 on rank alone
    pheno_score_min: float = 0.6  # Exomiser gene phenotype score that counts as support
    max_af_dominant: float = 0.001  # gnomAD popmax, dominant and de novo calls
    max_af_recessive: float = 0.01  # gnomAD popmax, recessive, X-linked and mitochondrial calls
    vus_points_min: int = 3  # ACMG points for a VUS to count as pathogenic-leaning
    require_pass: bool = True
    gene_list_mode: str = "boost"  # "boost": lists add support; "filter": report listed genes only
    panel_min_confidence: int = 3  # PanelApp confidence level kept from JSON gene lists (3 = green)
    min_parent_depth: int = 10  # parental read depth below which a de novo call is flagged
    clinvar_benign_stars_min: int = 2  # ClinVar benign at this many review stars holds P/LP at tier 3 (0: off)
    exomiser_removed_max_tier: int = 2  # best tier for a P/LP call Exomiser ran on but removed (1: no cap)
    exomiser_removed_clinvar_stars: int = 2  # ...unless ClinVar calls it P/LP with this many review stars (0: never)


def changes_protein(g: GeneAnnot) -> bool:
    """Protein-changing or splice. Annotations without an IMPACT (Exomiser's) are read from the consequence."""
    if _non_coding(g):
        return False
    if g.impact:
        return g.impact in PROTEIN_IMPACTS or "splice" in g.consequence
    c = g.consequence.lower()
    return "splice" in c or any(term in c for term in PROTEIN_CONSEQUENCES)


def _non_coding(g: GeneAnnot) -> bool:
    """An annotation on a non-coding transcript: there is no protein for it to change."""
    return "non_coding_transcript" in g.consequence.lower()


# Splice consequences strong enough on their own; splice_region and polypyrimidine-tract changes (VEP: LOW) need PP3.
STRONG_SPLICE = ("splice_acceptor", "splice_donor_variant", "splice_donor_5th_base")


def has_effect(g: GeneAnnot) -> bool:
    """A predicted effect: HIGH/MODERATE impact, a canonical or 5th-base splice change, or PP3 (e.g. SpliceAI).

    Stricter than changes_protein: apparent de novo calls in splice regions and polypyrimidine tracts are
    mostly genotyping noise, so they count only with in-silico support.
    """
    if any(c.strip().upper().startswith("PP3") for c in g.acmg_criteria):
        return True
    if _non_coding(g):
        return False
    c = g.consequence.lower()
    if any(term in c for term in STRONG_SPLICE):
        return True
    if g.impact:
        return g.impact in PROTEIN_IMPACTS
    return any(term in c for term in PROTEIN_CONSEQUENCES)


def counted_criteria(g: GeneAnnot, v: AnnotatedVariant | None = None, de_novo_doubted: bool = False) -> list[str]:
    """fastVEP's criteria less those that are not evidence for this call (see the module docstring)."""
    out = []
    drop_de_novo = de_novo_doubted or not has_effect(g)
    for c in g.acmg_criteria:
        code = c.strip().upper()
        if code.startswith("PM2") and v is not None and v.gnomad_covered is False:
            continue
        if drop_de_novo and code.startswith(("PS2", "PM6")):
            continue
        if code.startswith("PVS1") and _non_coding(g):
            continue  # a null variant needs a protein-coding transcript
        out.append(c)
    return out


def tiering_class(g: GeneAnnot, v: AnnotatedVariant | None = None, de_novo_doubted: bool = False) -> str | None:
    """fastVEP's class, unless a P/LP call rests on criteria not counted here: then the class its counted
    points give (P at 10 or more, LP at 6 or more, else VUS; Tavtigian et al.). fastVEP's class stays the class of record."""
    cls = g.acmg_class
    if cls not in ("P", "LP"):
        return cls
    counted = counted_criteria(g, v, de_novo_doubted)
    if len(counted) == len(g.acmg_criteria):
        return cls
    pts = total_points(counted)
    if pts >= 10:
        return cls
    return "LP" if pts >= 6 else "VUS"


def is_qualifying(g: GeneAnnot, v: AnnotatedVariant | None = None, de_novo_doubted: bool = False) -> bool:
    """Whether a variant's effect on a gene is worth testing against the gene's inheritance."""
    if g.source == "exomiser":
        return True  # Exomiser has already filtered on frequency, effect and pathogenicity
    if tiering_class(g, v, de_novo_doubted) in ("P", "LP"):
        return True
    if g.acmg_class in ("B", "LB"):
        return False
    if changes_protein(g):
        return True
    return total_points(counted_criteria(g, v, de_novo_doubted)) >= 2


# Transmissions that rule out PS2/PM6, whatever fastVEP's own genotype reading gave.
INHERITED = frozenset({"maternal", "paternal", "both_parents"})


def de_novo_doubt(v: AnnotatedVariant, case: Case, s: Settings, assembly: str = "GRCh38") -> str | None:
    """Why an apparent de novo call is not trusted, or None. Only meaningful when transmission is de_novo."""
    why = []
    mother = v.genotypes.get(case.mother) if case.mother else None
    father = v.genotypes.get(case.father) if case.father else None
    pgt = v.genotypes.get(case.proband)
    if pgt is not None and zygosity(pgt, v.key[0], v.key[1], case.sex, assembly) == "hom":
        why.append("homozygous in the proband but carried by neither parent")
    if parent_depth_low(mother, father, s.min_parent_depth):
        why.append(f"a parent has read depth below {s.min_parent_depth}")
    if v.de_novo_call == "low":
        why.append("GATK's PossibleDeNovo calls it low confidence")
    elif v.de_novo_call == "none":
        why.append("GATK's PossibleDeNovo does not call it")
    return "; ".join(why) or None


def pm2_not_counted(fv: "FindingVariant") -> str | None:
    """A flag when PM2 was met but not counted, because gnomAD was not built for the variant's region."""
    if fv.variant.gnomad_covered is not False or not any(c.strip().upper().startswith("PM2") for c in fv.gene.acmg_criteria):
        return None
    return "outside the regions gnomAD's frequencies were built for: PM2 not counted"


def class_not_counted(fv: "FindingVariant") -> str | None:
    """A flag when fastVEP's P/LP rests on criteria not counted here, so the call is tiered as a lower class."""
    tc = fv.tier_class
    if tc == fv.gene.acmg_class:
        return None
    dropped = [c for c in fv.gene.acmg_criteria if c not in fv.criteria]
    return (
        f"fastVEP's {fv.gene.acmg_class} rests on criteria not counted here ({', '.join(dropped)}): "
        f"tiered as {tc}, {fv.points} points"
    )


# ClinVar review status to stars, as ClinVar's own documentation scores them.
_CLINVAR_STARS = (
    ("practice guideline", 4),
    ("reviewed by expert panel", 3),
    ("criteria provided, multiple submitters, no conflicts", 2),
    ("criteria provided, single submitter", 1),
    ("criteria provided, conflicting", 1),
)
# ClinVar's aggregate classification is read by how it starts: 'Pathogenic/Likely pathogenic/Pathogenic, low
# penetrance' and 'Pathogenic&risk factor' are pathogenic, 'Benign&risk factor' benign. 'Conflicting ...' is neither.
_BENIGN = ("benign", "likely benign")
_PATHOGENIC = ("pathogenic", "likely pathogenic")


def _clinvar_stars(clinvar: str, classes: tuple[str, ...]) -> int:
    if not clinvar:
        return 0
    sig, _, review = clinvar.partition(" (")
    primary = re.split(r"[|;&]", sig.lower(), maxsplit=1)[0].replace("_", " ").strip()
    if not primary.startswith(classes):
        return 0
    review = review.rstrip(")").strip().lower()
    return next((stars for text, stars in _CLINVAR_STARS if review.startswith(text)), 0)


def clinvar_benign_stars(clinvar: str) -> int:
    """Review stars of a ClinVar Benign / Likely benign classification; 0 when ClinVar does not call it benign.

    Reads the 'significance (review status)' text fastVEP's ClinVar annotation becomes in vprio. Only the
    primary significance counts: 'Benign/Likely benign|other' is benign, 'Conflicting ...' is not.
    """
    return _clinvar_stars(clinvar, _BENIGN)


def clinvar_pathogenic_stars(clinvar: str) -> int:
    """Review stars of a ClinVar Pathogenic / Likely pathogenic classification; 0 otherwise ('Conflicting ...' included)."""
    return _clinvar_stars(clinvar, _PATHOGENIC)


def clinvar_disagreement(fv: "FindingVariant", s: "Settings") -> str | None:
    """A flag when ClinVar classifies the variant benign with enough review stars, else None."""
    if s.clinvar_benign_stars_min <= 0:
        return None
    stars = clinvar_benign_stars(fv.variant.clinvar)
    if stars < s.clinvar_benign_stars_min:
        return None
    sig = fv.variant.clinvar.partition(" (")[0]
    cls = fv.gene.acmg_class or "unclassified"
    return (
        f"ClinVar {sig} ({stars} stars) disagrees with fastVEP's {cls} for {fv.gene.symbol} {key_str(fv.variant.key)}: "
        f"check its population frequency"
    )


def exomiser_dropped(fv: "FindingVariant", exomiser_ran: bool) -> str | None:
    """A flag when Exomiser ran but did not report a P/LP variant: its filters removed it (frequency,
    quality, effect or inheritance), which for a P/LP call most often means Exomiser found it common."""
    if not exomiser_ran or fv.exomiser is not None or fv.gene.source == "exomiser" or fv.gene.acmg_class not in ("P", "LP"):
        return None
    return (
        f"Exomiser ran but did not report {fv.gene.symbol} {key_str(fv.variant.key)}: its filters removed it "
        f"(frequency, quality, effect or inheritance)"
    )


@dataclass
class FindingVariant:
    variant: AnnotatedVariant
    gene: GeneAnnot
    proband_gt: Genotype
    zygosity: str
    transmission: str
    exomiser: ExomiserRow | None = None
    de_novo_doubt: str | None = None  # why an apparent de novo call is not trusted

    @property
    def de_novo_not_counted(self) -> bool:
        """PS2/PM6 do not count: the de novo call is in doubt, or the proband inherited the variant."""
        return self.de_novo_doubt is not None or self.transmission in INHERITED

    @property
    def criteria(self) -> list[str]:
        """The criteria that count: fastVEP's, less PM2 where gnomAD has no data and PS2/PM6 unless a trusted de novo call."""
        return counted_criteria(self.gene, self.variant, self.de_novo_not_counted)

    @property
    def points(self) -> int:
        return total_points(self.criteria)

    @property
    def tier_class(self) -> str | None:
        """The class used for tiering: fastVEP's, unless it rests on criteria not counted here (tiering_class)."""
        return tiering_class(self.gene, self.variant, self.de_novo_not_counted)

    @property
    def strength(self) -> tuple[int, int, float]:
        vs = self.exomiser.variant_score if self.exomiser and self.exomiser.variant_score is not None else 0.0
        return (CLASS_RANK.get(self.gene.acmg_class or "", 3), self.points, vs)


@dataclass
class Finding:
    gene: str
    moi: str
    variants: list[FindingVariant]
    evidence: str
    flags: list[str] = field(default_factory=list)
    pheno_score: float | None = None
    exomiser_rank: int | None = None
    exomiser_gene_score: float | None = None
    gene_lists: list[str] = field(default_factory=list)
    disease: str = ""
    tier: int | None = None
    reason: str = ""
    rank: int | None = None

    @property
    def max_points(self) -> int:
        return max((fv.points for fv in self.variants), default=0)


@dataclass
class SecondHit:
    gene: str
    variant: FindingVariant
    pheno_score: float | None
    gene_lists: list[str]
    note: str


@dataclass
class AnnotatedRow:
    """One candidate variant in one gene, annotated, whether or not it reached a tier."""

    fv: FindingVariant
    gene_inheritance: str
    pheno_score: float | None
    exomiser_rank: int | None
    gene_lists: list[str]
    disease: str
    finding: Finding | None  # the highest-ranked finding the variant belongs to, tiered or not
    no_fit: list[str]  # why no mode of inheritance fits, when none does
    second_hit: bool
    variant_flags: list[str] = field(default_factory=list)  # ClinVar or Exomiser disagreements on this variant


@dataclass
class Result:
    findings: list[Finding]
    second_hits: list[SecondHit]
    stats: dict[str, int]
    annotated: list[AnnotatedRow] = field(default_factory=list)
    exomiser_ran: bool = False  # Exomiser's output was read, so a variant missing from it was filtered out


def prioritise(
    variants: list[AnnotatedVariant],
    gene_info: dict[str, GeneInfo],
    exomiser_rows: list[ExomiserRow] | None,
    case: Case,
    gene_lists: list[GeneList],
    *,
    phenotype_given: bool,
    settings: Settings,
    assembly: str,
) -> Result:
    stats: Counter[str] = Counter()
    exomiser_ran = exomiser_rows is not None
    rows = exomiser_rows or []
    ex_by_key: dict[Key, list[ExomiserRow]] = defaultdict(list)
    ex_by_gene: dict[str, list[ExomiserRow]] = defaultdict(list)
    for r in rows:
        ex_by_key[r.key].append(r)
        ex_by_gene[r.gene].append(r)
    stats["exomiser_rows"] = len(rows)
    stats["exomiser_variants_not_annotated"] = len({r.key for r in rows} - {v.key for v in variants})

    per_gene: dict[str, list[FindingVariant]] = defaultdict(list)
    for v in variants:
        pgt = v.genotypes.get(case.proband)
        if pgt is None or pgt.alt_copies() == 0:
            stats["variants_not_in_proband"] += 1
            continue
        stats["variants_considered"] += 1
        z = zygosity(pgt, v.key[0], v.key[1], case.sex, assembly)
        t = transmission(
            pgt,
            v.genotypes.get(case.mother) if case.mother else None,
            v.genotypes.get(case.father) if case.father else None,
        )
        doubt = de_novo_doubt(v, case, settings, assembly) if t == "de_novo" else None
        if t == "de_novo":
            stats["de_novo_calls"] += 1
            stats["de_novo_calls_in_doubt"] += doubt is not None
        if v.gnomad_covered is False:
            stats["variants_outside_gnomad_regions"] += 1
        for g in v.genes:
            if not is_qualifying(g, v, doubt is not None or t in INHERITED):
                continue
            ex = next((r for r in sorted(ex_by_key.get(v.key, []), key=lambda r: r.rank) if r.gene == g.symbol), None)
            per_gene[g.symbol].append(FindingVariant(v, g, pgt, z, t, ex, doubt))
    stats["genes_with_qualifying_variants"] = len(per_gene)

    findings: list[Finding] = []
    every_finding: list[Finding] = []
    second_hits: list[SecondHit] = []
    no_fit: dict[tuple[str, Key], list[str]] = defaultdict(list)
    inheritance_text: dict[str, str] = {}
    for symbol in sorted(per_gene):
        fvs = per_gene[symbol]
        allowed = chrom_mois(fvs[0].variant.key[0])
        mois = _gene_mois(symbol, gene_info, gene_lists) & allowed
        gene_flags: list[str] = []
        if not mois:
            mois = allowed
            gene_flags.append("gene inheritance not annotated: every mode was tried")
        inheritance_text[symbol] = "/".join(sorted(mois)) + (" (not annotated; all tried)" if gene_flags else "")
        gene_findings: list[Finding] = []
        for moi in sorted(mois):
            gene_findings.extend(_findings_for_moi(symbol, moi, fvs, case, settings, gene_flags, stats, no_fit))
        gene_findings = _merge_same_variants(gene_findings)
        for f in gene_findings:
            _annotate(f, ex_by_gene, gene_lists, gene_info)
            _assign_tier(f, settings, phenotype_given)
            _check_disagreements(f, settings, exomiser_ran, stats)
        stats["findings_below_tier_3"] += sum(1 for f in gene_findings if f.tier is None)
        every_finding.extend(gene_findings)
        findings.extend(f for f in gene_findings if f.tier is not None)
        second_hits.extend(_second_hits(symbol, mois, fvs, gene_findings, case, settings, ex_by_gene, gene_lists))

    if settings.gene_list_mode == "filter" and gene_lists:
        findings = [f for f in findings if f.gene_lists]
        second_hits = [h for h in second_hits if h.gene_lists]
    findings.sort(key=_sort_key)
    for i, f in enumerate(findings, 1):
        f.rank = i
    annotated = _annotated_rows(per_gene, every_finding, second_hits, no_fit, inheritance_text, ex_by_gene, gene_lists, gene_info)
    for r in annotated:
        r.variant_flags = [
            x
            for x in (
                clinvar_disagreement(r.fv, settings), exomiser_dropped(r.fv, exomiser_ran), pm2_not_counted(r.fv),
                class_not_counted(r.fv),
            )
            if x
        ]
    if settings.gene_list_mode == "filter" and gene_lists:
        annotated = [r for r in annotated if r.gene_lists]
    for tier in (1, 2, 3):
        stats[f"tier_{tier}"] = sum(1 for f in findings if f.tier == tier)
    stats["second_hit_flags"] = len(second_hits)
    stats["annotated_variant_rows"] = len(annotated)
    return Result(findings=findings, second_hits=second_hits, stats=dict(stats), annotated=annotated, exomiser_ran=exomiser_ran)


def _annotated_rows(
    per_gene: dict[str, list[FindingVariant]],
    every_finding: list[Finding],
    second_hits: list[SecondHit],
    no_fit: dict[tuple[str, Key], list[str]],
    inheritance_text: dict[str, str],
    ex_by_gene: dict[str, list[ExomiserRow]],
    gene_lists: list[GeneList],
    gene_info: dict[str, GeneInfo],
) -> list[AnnotatedRow]:
    """Every candidate variant in every gene, sorted: tiered findings in rank order first, then the rest."""
    member: dict[tuple[str, Key], list[Finding]] = defaultdict(list)
    for f in every_finding:
        for fv in f.variants:
            member[(f.gene, fv.variant.key)].append(f)
    flagged = {(h.gene, h.variant.variant.key) for h in second_hits}
    rows: list[AnnotatedRow] = []
    for symbol, fvs in per_gene.items():
        ex = ex_by_gene.get(symbol, [])
        best = min(ex, key=lambda r: r.rank) if ex else None
        disease = (best.disease_name if best and best.disease_name else "") or gene_disease(symbol, gene_info)
        ids = {fv.gene.gene_id for fv in fvs if fv.gene.gene_id}
        lists = [gl.name for gl in gene_lists if gl.contains(symbol, ids)]
        pheno = max((r.gene_pheno for r in ex if r.gene_pheno is not None), default=None)
        for fv in fvs:
            key = (symbol, fv.variant.key)
            fs = member.get(key, [])
            chosen = min(fs, key=lambda f: (f.tier is None, f.rank or 10**9, f.tier or 9)) if fs else None
            rows.append(
                AnnotatedRow(
                    fv=fv,
                    gene_inheritance=inheritance_text.get(symbol, ""),
                    pheno_score=pheno,
                    exomiser_rank=best.rank if best else None,
                    gene_lists=lists,
                    disease=disease,
                    finding=chosen,
                    no_fit=[] if fs else no_fit.get(key, []),
                    second_hit=key in flagged,
                )
            )

    def order(r: AnnotatedRow) -> tuple:
        f = r.finding
        tiered = f is not None and f.rank is not None
        return (
            0 if tiered else 1,
            f.rank if tiered else 0,
            -CLASS_RANK.get(r.fv.gene.acmg_class or "", 0),
            -r.fv.gene.acmg_points,
            -(r.pheno_score or 0.0),
            r.exomiser_rank if r.exomiser_rank is not None else 10**9,
            r.fv.gene.symbol,
            r.fv.variant.key,
        )

    return sorted(rows, key=order)


def _gene_mois(symbol: str, gene_info: dict[str, GeneInfo], gene_lists: list[GeneList]) -> set[str]:
    """The gene's modes of inheritance: from ClinGen (Definitive to Moderate, or not graded) and gene lists;
    when those name none, OMIM's (from HPO's annotations); then ClinGen's weaker curations. With none, every
    mode is tried. The modes Exomiser and fastVEP tested a variant under are never the gene's: Exomiser tests
    every mode, and read as the gene's, its mode made a carrier of a recessive allele a dominant finding."""
    mois: set[str] = set()
    gi = gene_info.get(symbol)
    if gi is not None:
        mois |= gi.mois
    for gl in gene_lists:
        if symbol.upper() in gl.moi:
            mois |= mois_from_text(gl.moi[symbol.upper()])
    if mois or gi is None:
        return mois
    return set(gi.omim_mois or gi.weak_mois)


def gene_disease(symbol: str, gene_info: dict[str, GeneInfo]) -> str:
    """The gene's diseases when Exomiser named none, in the order its modes are taken: ClinGen's curations
    (Moderate or stronger), else OMIM's, else ClinGen's weaker ones (Limited, Disputed, Refuted)."""
    gi = gene_info.get(symbol)
    if gi is None:
        return ""
    strong = [p for p in gi.omim if not weak_validity(p)]
    weak = [p for p in gi.omim if weak_validity(p)]
    return "; ".join((strong or gi.omim_diseases or weak)[:3])


def _rare(fv: FindingVariant, max_af: float) -> bool:
    af = fv.variant.gnomad_af
    return af is None or af <= max_af


def _findings_for_moi(
    symbol: str,
    moi: str,
    fvs: list[FindingVariant],
    case: Case,
    s: Settings,
    gene_flags: list[str],
    stats: Counter,
    no_fit: dict[tuple[str, Key], list[str]],
) -> list[Finding]:
    """Findings for one mode; for a variant that fits no mode, `no_fit` collects why, for the annotated list."""
    out: list[Finding] = []
    if moi in ("AD", "XLD", "MT", "XLR"):
        max_af = s.max_af_dominant if moi in ("AD", "XLD") else s.max_af_recessive
        for fv in fvs:
            if moi == "XLR" and fv.zygosity != "hemi":
                continue  # heterozygous and homozygous X calls go through the recessive branch below
            if not _rare(fv, max_af):
                stats["too_common_for_mode"] += 1
                no_fit[(symbol, fv.variant.key)].append(f"{moi}: gnomAD popmax above {max_af:g}")
                continue
            ok, why, extra = _single_fit(moi, fv, case, s)
            if ok:
                out.append(Finding(symbol, moi, [fv], why, gene_flags + extra))
            else:
                stats["inheritance_mismatch"] += 1
                no_fit[(symbol, fv.variant.key)].append(f"{moi}: {why}")
    if moi in ("AR", "XLR"):
        rare = [fv for fv in fvs if fv.zygosity in ("het", "hom") and _rare(fv, s.max_af_recessive)]
        for fv in fvs:
            if fv.zygosity in ("het", "hom") and fv not in rare:
                no_fit[(symbol, fv.variant.key)].append(f"{moi}: gnomAD popmax above {s.max_af_recessive:g}")
        for fv in rare:
            if fv.zygosity == "hom":
                ok, why, extra = _hom_fit(fv, case)
                if ok:
                    out.append(Finding(symbol, moi, [fv], why, gene_flags + extra))
                else:
                    stats["inheritance_mismatch"] += 1
                    no_fit[(symbol, fv.variant.key)].append(f"{moi}: {why}")
        hets = sorted((fv for fv in rare if fv.zygosity == "het"), key=lambda fv: fv.strength, reverse=True)
        pair = _best_pair(hets)
        if pair is not None:
            a, b, why, extra = pair
            out.append(Finding(symbol, moi, [a, b], why, gene_flags + extra))
        else:
            for fv in hets:
                no_fit[(symbol, fv.variant.key)].append(f"{moi}: no second variant on the other allele")
    return out


def _single_fit(moi: str, fv: FindingVariant, case: Case, s: Settings) -> tuple[bool, str, list[str]]:
    z, t, v = fv.zygosity, fv.transmission, fv.variant
    extra: list[str] = []
    mother = v.genotypes.get(case.mother) if case.mother else None
    father = v.genotypes.get(case.father) if case.father else None
    if t == "de_novo" and fv.de_novo_doubt:
        extra.append(f"de novo call in doubt ({fv.de_novo_doubt}): PS2/PM6 not counted")
    if moi == "MT":
        maternal = parent_carries(mother)
        why = {True: "mitochondrial; also detected in mother", False: "mitochondrial; not detected in mother"}
        return True, why.get(maternal, "mitochondrial"), extra + ["heteroplasmy level not assessed"]
    if moi == "XLR":
        if t == "paternal":
            return False, "hemizygous allele seen only in the father", []
        why = {"de_novo": "hemizygous; de novo", "maternal": "hemizygous; inherited from mother"}
        return True, why.get(t, "hemizygous"), extra
    if z not in ("het", "hom", "hemi"):
        return False, "no ALT allele", []
    if t == "de_novo":
        return True, "de novo", extra
    roles = {"maternal": ["mother"], "paternal": ["father"], "both_parents": ["mother", "father"]}.get(t)
    if roles:
        ids = [case.mother if r == "mother" else case.father for r in roles]
        status = [case.affected.get(i) for i in ids]
        names = " and ".join(roles)
        if any(st is True for st in status):
            return True, f"inherited from affected {names}", extra
        if all(st is False for st in status):
            return False, f"inherited from unaffected {names}", []
        return True, f"inherited from {names}", extra + ["parent's affected status unknown"]
    return True, "inheritance unknown (parents not fully genotyped)", extra


def _hom_fit(fv: FindingVariant, case: Case) -> tuple[bool, str, list[str]]:
    v = fv.variant
    mother = v.genotypes.get(case.mother) if case.mother else None
    father = v.genotypes.get(case.father) if case.father else None
    for role, sid, g in (("mother", case.mother, mother), ("father", case.father, father)):
        if g is not None and g.called and g.alt_copies() == len(g.alleles) and case.affected.get(sid) is False:
            return False, f"unaffected {role} is homozygous", []
    doubt = [f"de novo call in doubt ({fv.de_novo_doubt}): PS2/PM6 not counted"] if fv.de_novo_doubt else []
    pm, pf = parent_carries(mother), parent_carries(father)
    if pm is False and pf is False:
        return True, "homozygous; neither parent is a carrier", doubt + ["check for a deletion of the other allele or uniparental disomy"]
    if pm and pf:
        return True, "homozygous; both parents carriers", []
    if pm is False or pf is False:
        return True, "homozygous; a parent is not a carrier", ["check for a deletion of the other allele or uniparental disomy"]
    return True, "homozygous", []


def _best_pair(hets: list[FindingVariant]) -> tuple[FindingVariant, FindingVariant, str, list[str]] | None:
    """The strongest two heterozygous variants not known to be on the same allele."""
    for i in range(len(hets)):
        for j in range(i + 1, len(hets)):
            a, b = hets[i], hets[j]
            if a.variant.key == b.variant.key:
                continue
            phase, why = phase_of(a.transmission, b.transmission, a.proband_gt, b.proband_gt)
            if phase == "cis":
                continue
            extra = [] if phase == "trans" else ["phase unknown: confirm the variants are on different alleles"]
            return a, b, f"compound heterozygous; {why}", extra
    return None


def _merge_same_variants(fs: list[Finding]) -> list[Finding]:
    """One finding per variant set: a hemizygous variant fitting XLD and XLR is one line, 'XLD/XLR'."""
    merged: dict[tuple, Finding] = {}
    for f in fs:
        k = tuple(sorted(fv.variant.key for fv in f.variants))
        if k in merged:
            m = merged[k]
            m.moi = "/".join(sorted(set(m.moi.split("/")) | {f.moi}))
            m.flags.extend(fl for fl in f.flags if fl not in m.flags)
        else:
            merged[k] = f
    return list(merged.values())


def _annotate(f: Finding, ex_by_gene: dict[str, list[ExomiserRow]], gene_lists: list[GeneList], gene_info: dict[str, GeneInfo]) -> None:
    rows = ex_by_gene.get(f.gene, [])
    if rows:
        modes = set(f.moi.split("/"))
        matching = [r for r in rows if norm_moi(r.moi) & modes] or rows
        best = min(matching, key=lambda r: r.rank)
        f.exomiser_rank = best.rank
        f.exomiser_gene_score = best.gene_combined
        scores = [r.gene_pheno for r in rows if r.gene_pheno is not None]
        f.pheno_score = max(scores) if scores else None
        f.disease = best.disease_name
    ids = {fv.gene.gene_id for fv in f.variants if fv.gene.gene_id}
    f.gene_lists = [gl.name for gl in gene_lists if gl.contains(f.gene, ids)]
    if not f.disease:
        f.disease = gene_disease(f.gene, gene_info)


def _assign_tier(f: Finding, s: Settings, phenotype_given: bool) -> None:
    classes = [fv.tier_class for fv in f.variants]
    support: list[str] = []
    if f.pheno_score is not None and f.pheno_score >= s.pheno_score_min:
        support.append(f"phenotype score {f.pheno_score:.2f}")
    if f.gene_lists:
        support.append("on gene list " + ", ".join(f.gene_lists))
    if support:
        backing = "; ".join(support)
    elif phenotype_given:
        backing = "no phenotype or gene-list support"
    else:
        backing = "no phenotype or gene list given"
    all_plp = all(c in ("P", "LP") for c in classes)
    any_plp = any(c in ("P", "LP") for c in classes)
    # A trusted de novo call with a predicted effect (has_effect): an intronic, flanking or splice-region
    # de novo VUS with nothing else for it is not a tier-2 lead.
    de_novo = f.moi in ("AD", "XLD") and any(
        fv.transmission == "de_novo" and fv.de_novo_doubt is None and has_effect(fv.gene) for fv in f.variants
    )
    points = f.max_points
    # Exomiser's rank is the gene's: it puts at tier 3 only the variants Exomiser reported, not every variant
    # in a top-ranked gene that its filters removed (intronic, common, failed allele balance).
    in_top_n = (
        f.exomiser_rank is not None
        and f.exomiser_rank <= s.top_n
        and any(fv.exomiser is not None or fv.gene.source == "exomiser" for fv in f.variants)
    )
    # For the gene-list rule, a predicted effect (has_effect): a splice-region or polypyrimidine-tract change needs
    # PP3, or homopolymer artefacts in listed genes fill tier 3.
    protein = any(has_effect(fv.gene) for fv in f.variants)
    label = "/".join(c or "unclassified" for c in classes)

    # A gene with no known disease (no OMIM/ClinGen entry and none from Exomiser): a P/LP call there rests on
    # PVS1 or PS2 without a known mechanism, and "dominant" is only one of the modes tried.
    known_disease = bool(f.disease)
    if not support and not known_disease:
        backing += "; no known disease for the gene"
    if all_plp:
        f.tier = 1 if support else (2 if known_disease else 3)
        f.reason = f"{label}; {f.evidence}; {backing}"
    elif any_plp:
        f.tier = 2 if support else 3
        f.reason = f"{label}; {f.evidence}; {backing}"
    elif de_novo and (support or (points >= s.vus_points_min and known_disease)):
        f.tier = 2
        f.reason = f"{label} de novo in a dominant gene; {points} ACMG points; {backing}"
    elif support and points >= s.vus_points_min:
        f.tier = 2
        f.reason = f"{label} with {points} ACMG points; {f.evidence}; {backing}"
    elif in_top_n:
        f.tier = 3
        f.reason = f"{label}; Exomiser rank {f.exomiser_rank}; {f.evidence}; {backing}"
    elif f.gene_lists and protein:
        f.tier = 3
        f.reason = f"{label} protein-altering or splice variant; {f.evidence}; {backing}"
    else:
        f.tier = None
        f.reason = f"{label}; below tier 3"


def _check_disagreements(f: Finding, s: Settings, exomiser_ran: bool, stats: Counter) -> None:
    """Flag variants ClinVar calls benign or Exomiser filtered out; hold a contradicted P/LP finding at tier 3,
    and one resting on a P/LP call Exomiser removed at exomiser_removed_max_tier unless ClinVar backs the call."""
    contradicted = False
    removed = False
    for fv in f.variants:
        cv = clinvar_disagreement(fv, s)
        if cv:
            f.flags.append(cv)
            if fv.tier_class in ("P", "LP"):
                contradicted = True
        ex = exomiser_dropped(fv, exomiser_ran)
        if ex:
            f.flags.append(ex)
            if fv.tier_class in ("P", "LP") and not (
                s.exomiser_removed_clinvar_stars > 0
                and clinvar_pathogenic_stars(fv.variant.clinvar) >= s.exomiser_removed_clinvar_stars
            ):
                removed = True
        for extra in (pm2_not_counted(fv), class_not_counted(fv)):
            if extra and extra not in f.flags:
                f.flags.append(extra)
    if contradicted and f.tier is not None and f.tier < 3:
        stats["plp_held_at_tier_3_by_clinvar"] += 1
        f.reason = f"held at tier 3 (was {f.tier}): ClinVar classifies it benign; " + f.reason
        f.tier = 3
    elif removed and f.tier is not None and f.tier < s.exomiser_removed_max_tier:
        # Exomiser's filters removed it: most often allele balance (a mosaic or an artefact), frequency or quality.
        stats["plp_held_by_exomiser_removal"] += 1
        f.reason = f"held at tier {s.exomiser_removed_max_tier} (was {f.tier}): Exomiser removed it; " + f.reason
        f.tier = s.exomiser_removed_max_tier


def _sort_key(f: Finding) -> tuple:
    return (
        f.tier,
        -(f.pheno_score or 0.0),
        0 if f.gene_lists else 1,
        -f.max_points,
        f.exomiser_rank if f.exomiser_rank is not None else 10**9,
        f.gene,
    )


def _second_hits(
    symbol: str,
    mois: set[str],
    fvs: list[FindingVariant],
    gene_findings: list[Finding],
    case: Case,
    s: Settings,
    ex_by_gene: dict[str, list[ExomiserRow]],
    gene_lists: list[GeneList],
) -> list[SecondHit]:
    recessive = "AR" in mois or ("XLR" in mois and case.sex == "female")
    if not recessive or any(set(f.moi.split("/")) & {"AR", "XLR"} for f in gene_findings):
        return []
    reported = {fv.variant.key for f in gene_findings for fv in f.variants}
    rows = ex_by_gene.get(symbol, [])
    pheno = max((r.gene_pheno for r in rows if r.gene_pheno is not None), default=None)
    listed = [gl.name for gl in gene_lists if gl.contains(symbol, {fv.gene.gene_id for fv in fvs})]
    if not ((pheno is not None and pheno >= s.pheno_score_min) or listed):
        return []
    return [
        SecondHit(
            gene=symbol,
            variant=fv,
            pheno_score=pheno,
            gene_lists=listed,
            note="one P/LP allele in a recessive gene: look for a second hit (CNV/SV, deep intronic, low coverage)",
        )
        for fv in fvs
        if fv.zygosity == "het"
        and fv.tier_class in ("P", "LP")
        and fv.variant.key not in reported
        and _rare(fv, s.max_af_recessive)
    ]
