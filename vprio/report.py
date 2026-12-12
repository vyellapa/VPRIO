"""Write the prioritised list as TSV (one row per variant), JSON (one object per finding) and HTML."""

from __future__ import annotations

import csv
import html
import json
from pathlib import Path

from .case import Case
from .prioritise import Finding, FindingVariant, Result
from .vcf import key_str

COLUMNS = [
    "rank",
    "tier",
    "finding",
    "gene",
    "moi",
    "inheritance_evidence",
    "variant",
    "hgvsc",
    "hgvsp",
    "consequence",
    "impact",
    "proband_gt",
    "mother_gt",
    "father_gt",
    "gnomad_popmax_af",
    "clinvar",
    "acmg_class",
    "acmg_points",
    "acmg_criteria",
    "exomiser_rank",
    "exomiser_gene_score",
    "exomiser_pheno_score",
    "exomiser_variant_score",
    "exomiser_acmg_class",
    "exomiser_acmg_evidence",
    "exomiser_spliceai",
    "gene_lists",
    "disease",
    "flags",
    "reason",
]

DISCLAIMER = (
    "A prioritisation aid for review by a clinical scientist. Classifications are automated drafts "
    "(fastVEP, ACMG/AMP with ClinGen SVI); literature criteria such as PS3, PS4 and PP1 are not "
    "assessed. Not a diagnostic report."
)


def _num(x: float | int | None, digits: int = 3) -> str:
    if x is None:
        return ""
    return str(x) if isinstance(x, int) else f"{x:.{digits}g}"


def _gt(fv: FindingVariant, sample: str | None) -> str:
    if not sample:
        return ""
    g = fv.variant.genotypes.get(sample)
    return g.display() if g else ""


NOT_REPORTED = "not reported"


def _exomiser_status(fv: FindingVariant, exomiser_ran: bool) -> str:
    """'not reported' when Exomiser ran and its output has no row for the variant: its filters removed it.
    Empty when Exomiser did not run, so the two cases no longer look alike."""
    return NOT_REPORTED if exomiser_ran and fv.exomiser is None and fv.gene.source != "exomiser" else ""


def _exomiser_cols(fv: FindingVariant, exomiser_ran: bool = False) -> dict[str, str]:
    """Exomiser's own ACMG call, for comparison only: fastVEP's is the classification of record."""
    e = fv.exomiser
    return {
        "exomiser_acmg_class": e.acmg_class if e else _exomiser_status(fv, exomiser_ran),
        "exomiser_acmg_evidence": e.acmg_evidence if e else "",
        "exomiser_spliceai": _num(e.spliceai if e else None),
    }


def _row(f: Finding, fv: FindingVariant, case: Case, exomiser_ran: bool = False) -> dict[str, str]:
    g, v = fv.gene, fv.variant
    return {
        "rank": str(f.rank or ""),
        "tier": str(f.tier or ""),
        "finding": f"{f.gene}:{f.moi}",
        "gene": f.gene,
        "moi": f.moi,
        "inheritance_evidence": f.evidence,
        "variant": key_str(v.key),
        "hgvsc": g.hgvsc,
        "hgvsp": g.hgvsp,
        "consequence": g.consequence,
        "impact": g.impact,
        "proband_gt": _gt(fv, case.proband),
        "mother_gt": _gt(fv, case.mother),
        "father_gt": _gt(fv, case.father),
        "gnomad_popmax_af": _num(v.gnomad_af),
        "clinvar": v.clinvar,
        "acmg_class": g.acmg_class or ("not run" if g.source == "exomiser" else ""),
        "acmg_points": "" if g.source == "exomiser" else str(g.acmg_points),
        "acmg_criteria": ",".join(g.acmg_criteria),
        "exomiser_rank": _num(f.exomiser_rank),
        "exomiser_gene_score": _num(f.exomiser_gene_score),
        "exomiser_pheno_score": _num(f.pheno_score),
        "exomiser_variant_score": _num(fv.exomiser.variant_score if fv.exomiser else None),
        **_exomiser_cols(fv, exomiser_ran),
        "gene_lists": ",".join(f.gene_lists),
        "disease": f.disease,
        "flags": "; ".join(f.flags),
        "reason": f.reason,
    }


def write_tsv(result: Result, case: Case, path: Path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for f in result.findings:
            for fv in f.variants:
                w.writerow(_row(f, fv, case, result.exomiser_ran))


ANNOTATED_COLUMNS = [
    "priority",
    "tier",
    "rank",
    "gene",
    "chrom",
    "pos",
    "ref",
    "alt",
    "transcript",
    "mane_select",
    "hgvsc",
    "hgvsp",
    "consequence",
    "impact",
    "zygosity",
    "transmission",
    "proband_gt",
    "mother_gt",
    "father_gt",
    "gnomad_popmax_af",
    "gnomad_af",
    "clinvar",
    "acmg_class",
    "acmg_points",
    "acmg_criteria",
    "acmg_by_inheritance",
    "gene_inheritance",
    "inheritance_fit",
    "disease",
    "exomiser_rank",
    "exomiser_pheno_score",
    "exomiser_variant_score",
    "exomiser_acmg_class",
    "exomiser_acmg_evidence",
    "exomiser_spliceai",
    "gene_lists",
    "second_hit_flag",
    "flags",
    "reason",
]


def write_annotated_tsv(result: Result, case: Case, path: Path) -> None:
    """Every candidate variant with its annotations, in priority order: the list an interpretation tool imports.

    chrom/pos/ref/alt are as in the analysed VCF (after normalisation), so rows join back to it.
    """
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ANNOTATED_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i, r in enumerate(result.annotated, 1):
            fv, g, v, f = r.fv, r.fv.gene, r.fv.variant, r.finding
            tiered = f is not None and f.rank is not None
            if f is not None:
                fit = f"{f.moi}: {f.evidence}"
            else:
                fit = "none: " + "; ".join(r.no_fit) if r.no_fit else "none"
            w.writerow(
                {
                    "priority": str(i),
                    "tier": str(f.tier) if tiered else "",
                    "rank": str(f.rank) if tiered else "",
                    "gene": g.symbol,
                    "chrom": v.chrom,
                    "pos": str(v.pos),
                    "ref": v.ref,
                    "alt": v.alt,
                    "transcript": g.transcript,
                    "mane_select": g.mane,
                    "hgvsc": g.hgvsc,
                    "hgvsp": g.hgvsp,
                    "consequence": g.consequence,
                    "impact": g.impact,
                    "zygosity": fv.zygosity,
                    "transmission": fv.transmission,
                    "proband_gt": _gt(fv, case.proband),
                    "mother_gt": _gt(fv, case.mother),
                    "father_gt": _gt(fv, case.father),
                    "gnomad_popmax_af": _num(v.gnomad_af),
                    "gnomad_af": _num(v.gnomad_all_af),
                    "clinvar": v.clinvar,
                    "acmg_class": g.acmg_class or ("not run" if g.source == "exomiser" else ""),
                    "acmg_points": "" if g.source == "exomiser" else str(g.acmg_points),
                    "acmg_criteria": ",".join(g.acmg_criteria),
                    "acmg_by_inheritance": "|".join(f"{m}:{c or ''}:{'+'.join(cr)}" for m, c, cr in g.acmg_by_moi),
                    "gene_inheritance": r.gene_inheritance,
                    "inheritance_fit": fit,
                    "disease": r.disease,
                    "exomiser_rank": _num(r.exomiser_rank),
                    "exomiser_pheno_score": _num(r.pheno_score),
                    "exomiser_variant_score": _num(fv.exomiser.variant_score if fv.exomiser else None),
                    **_exomiser_cols(fv, result.exomiser_ran),
                    "gene_lists": ",".join(r.gene_lists),
                    "second_hit_flag": "yes" if r.second_hit else "",
                    "flags": "; ".join(dict.fromkeys([*(f.flags if f is not None else []), *r.variant_flags])),
                    "reason": f.reason if f is not None else "",
                }
            )


def write_second_hits(result: Result, case: Case, path: Path) -> None:
    cols = ["gene", "variant", "hgvsc", "hgvsp", "acmg_class", "acmg_criteria", "proband_gt", "mother_gt", "father_gt", "exomiser_pheno_score", "gene_lists", "note"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for h in result.second_hits:
            fv = h.variant
            w.writerow([
                h.gene, key_str(fv.variant.key), fv.gene.hgvsc, fv.gene.hgvsp, fv.gene.acmg_class or "",
                ",".join(fv.gene.acmg_criteria), _gt(fv, case.proband), _gt(fv, case.mother), _gt(fv, case.father),
                _num(h.pheno_score), ",".join(h.gene_lists), h.note,
            ])


def write_json(result: Result, case: Case, path: Path, meta: dict) -> None:
    def variant(fv: FindingVariant) -> dict:
        return {
            "variant": key_str(fv.variant.key),
            "gene": fv.gene.symbol,
            "transcript": fv.gene.transcript,
            "mane_select": fv.gene.mane,
            "hgvsc": fv.gene.hgvsc,
            "hgvsp": fv.gene.hgvsp,
            "consequence": fv.gene.consequence,
            "impact": fv.gene.impact,
            "zygosity": fv.zygosity,
            "transmission": fv.transmission,
            "genotypes": {s: g.display() for s, g in fv.variant.genotypes.items()},
            "gnomad_popmax_af": fv.variant.gnomad_af,
            "clinvar": fv.variant.clinvar,
            "acmg": {
                "source": fv.gene.source,
                "class": fv.gene.acmg_class,
                "criteria": fv.gene.acmg_criteria,
                "points": fv.gene.acmg_points,
                "by_inheritance": [{"moi": m, "class": c, "criteria": cr} for m, c, cr in fv.gene.acmg_by_moi],
            },
            "exomiser": (NOT_REPORTED if _exomiser_status(fv, result.exomiser_ran) else None)
            if fv.exomiser is None
            else {
                "rank": fv.exomiser.rank,
                "moi": fv.exomiser.moi,
                "variant_score": fv.exomiser.variant_score,
                "acmg_qa_only": fv.exomiser.acmg_class,
                "acmg_evidence_qa_only": fv.exomiser.acmg_evidence,
                "spliceai": fv.exomiser.spliceai,
            },
        }

    doc = {
        "meta": meta,
        "case": {"proband": case.proband, "sex": case.sex, "mother": case.mother, "father": case.father},
        "findings": [
            {
                "rank": f.rank,
                "tier": f.tier,
                "gene": f.gene,
                "moi": f.moi,
                "inheritance_evidence": f.evidence,
                "reason": f.reason,
                "flags": f.flags,
                "exomiser_rank": f.exomiser_rank,
                "exomiser_gene_score": f.exomiser_gene_score,
                "exomiser_pheno_score": f.pheno_score,
                "gene_lists": f.gene_lists,
                "disease": f.disease,
                "variants": [variant(fv) for fv in f.variants],
            }
            for f in result.findings
        ],
        "second_hit_flags": [
            {"gene": h.gene, "variant": variant(h.variant), "exomiser_pheno_score": h.pheno_score, "gene_lists": h.gene_lists, "note": h.note}
            for h in result.second_hits
        ],
        "stats": result.stats,
    }
    path.write_text(json.dumps(doc, indent=2) + "\n")


_CSS = """
body{font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif;margin:24px;color:#1d1d1f;max-width:1400px}
h1{font-size:20px;margin:0 0 4px} h2{font-size:16px;margin:28px 0 8px}
.note{color:#555;font-size:12.5px;margin:6px 0 16px}
table{border-collapse:collapse;width:100%;font-size:12.5px}
th,td{border-bottom:1px solid #e3e3e3;padding:5px 7px;text-align:left;vertical-align:top}
th{background:#f6f6f7;position:sticky;top:0}
.t1{border-left:4px solid #b42318}.t2{border-left:4px solid #dc6803}.t3{border-left:4px solid #98a2b3}
.mono{font-family:ui-monospace,Menlo,monospace;font-size:12px}
dl{display:grid;grid-template-columns:max-content 1fr;gap:2px 12px;font-size:13px} dt{color:#555}
.warn{background:#fef3f2;border:1px solid #fda29b;color:#912018;padding:8px 12px;border-radius:6px;margin:8px 0;font-size:13px}
"""


def _e(x: object) -> str:
    return html.escape("" if x is None else str(x))


def write_html(result: Result, case: Case, path: Path, meta: dict) -> None:
    parts = [
        "<!doctype html><html><head><meta charset='utf-8'>",
        f"<title>vprio: {_e(case.proband)}</title><style>{_CSS}</style></head><body>",
        f"<h1>Prioritised variants: {_e(case.proband)}</h1>",
        f"<p class='note'>{_e(DISCLAIMER)}</p>",
    ]
    for w in meta.get("warnings", []):
        parts.append(f"<div class='warn'><strong>Warning:</strong> {_e(w)}</div>")
    parts.append("<dl>")
    for label, value in (
        ("Proband", f"{case.proband} ({case.sex})"),
        ("Mother", case.mother or "not genotyped"),
        ("Father", case.father or "not genotyped"),
        ("HPO terms", ", ".join(meta.get("hpo_terms", [])) or "none"),
        ("Gene lists", ", ".join(meta.get("gene_lists", [])) or "none"),
        ("Stages", ", ".join(f"{k}: {v}" for k, v in meta.get("stages", {}).items())),
    ):
        parts.append(f"<dt>{_e(label)}</dt><dd>{_e(value)}</dd>")
    parts.append("</dl>")

    head = ["#", "Gene", "MOI", "Variant", "HGVS", "Consequence", "Genotypes (P/M/F)", "gnomAD", "ACMG", "Criteria", "Exomiser", "Why"]
    for tier, title in ((1, "Tier 1"), (2, "Tier 2"), (3, "Tier 3")):
        rows = [f for f in result.findings if f.tier == tier]
        parts.append(f"<h2>{title} ({len(rows)})</h2>")
        if not rows:
            parts.append("<p class='note'>None.</p>")
            continue
        parts.append("<table><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr>")
        for f in rows:
            for i, fv in enumerate(f.variants):
                g = fv.gene
                if f.exomiser_rank:
                    ex = f"rank {f.exomiser_rank}, pheno {_num(f.pheno_score)}" if i == 0 else ""
                else:
                    ex = _exomiser_status(fv, result.exomiser_ran)
                cells = [
                    str(f.rank) if i == 0 else "",
                    f.gene if i == 0 else "",
                    f.moi if i == 0 else "",
                    key_str(fv.variant.key),
                    " ".join(x for x in (g.hgvsc.split(":")[-1], g.hgvsp.split(":")[-1]) if x),
                    g.consequence,
                    " / ".join(_gt(fv, s) or "-" for s in (case.proband, case.mother, case.father)),
                    _num(fv.variant.gnomad_af),
                    g.acmg_class or "not run",
                    ", ".join(g.acmg_criteria),
                    ex,
                    (f.reason + (" | " + "; ".join(f.flags) if f.flags else "")) if i == 0 else "",
                ]
                mono = {3, 4}
                parts.append(
                    f"<tr class='t{tier}'>"
                    + "".join(f"<td class='mono'>{_e(c)}</td>" if j in mono else f"<td>{_e(c)}</td>" for j, c in enumerate(cells))
                    + "</tr>"
                )
        parts.append("</table>")

    parts.append(f"<h2>Possible missed second hits ({len(result.second_hits)})</h2>")
    if result.second_hits:
        parts.append("<table><tr><th>Gene</th><th>Variant</th><th>HGVS</th><th>ACMG</th><th>Genotypes (P/M/F)</th><th>Note</th></tr>")
        for h in result.second_hits:
            fv = h.variant
            parts.append(
                "<tr>"
                + "".join(
                    f"<td>{_e(c)}</td>"
                    for c in (
                        h.gene,
                        key_str(fv.variant.key),
                        fv.gene.hgvsp.split(":")[-1] or fv.gene.hgvsc.split(":")[-1],
                        f"{fv.gene.acmg_class} ({', '.join(fv.gene.acmg_criteria)})",
                        " / ".join(_gt(fv, s) or "-" for s in (case.proband, case.mother, case.father)),
                        h.note,
                    )
                )
                + "</tr>"
            )
        parts.append("</table>")
    else:
        parts.append("<p class='note'>None.</p>")

    parts.append(
        f"<p class='note'>All {len(result.annotated)} candidate variants, with every annotation and the tiers above, "
        "are in annotated_variants.tsv.</p>"
    )
    parts.append("<h2>Run statistics</h2><dl>")
    for k, v in sorted(result.stats.items()):
        parts.append(f"<dt>{_e(k)}</dt><dd>{_e(v)}</dd>")
    parts.append(f"</dl><p class='note'>vprio {_e(meta.get('vprio_version'))}, {_e(meta.get('finished'))}</p></body></html>")
    path.write_text("\n".join(parts))
