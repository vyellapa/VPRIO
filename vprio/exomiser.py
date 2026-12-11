"""Run Exomiser (15.x command line) for phenotype-driven ranking, and read its TSV_VARIANT output.

The job files follow the examples shipped in Exomiser's repository
(exomiser-cli/src/test/resources/pfeiffer-phenopacket.yml and pfeiffer-family.yml,
exomiser-cli/src/main/resources/examples/output-options.yml). The analysis itself is one of
Exomiser's presets: 'exome' (coding and splice variants) or 'genome' (Genomiser; needs REMM).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from . import yamlish
from .case import Case, Phenotype
from .util import PipelineError, log, run_cmd
from .vcf import Key, minimal_key

ASSEMBLY = {"GRCh38": "hg38", "GRCh37": "hg19"}
_SEX = {"male": "MALE", "female": "FEMALE"}
_AFFECTED = {True: "AFFECTED", False: "UNAFFECTED"}

REQUIRED_COLUMNS = (
    "#RANK",
    "GENE_SYMBOL",
    "MOI",
    "EXOMISER_GENE_COMBINED_SCORE",
    "EXOMISER_GENE_PHENO_SCORE",
    "CONTIG",
    "START",
    "REF",
    "ALT",
)


@dataclass
class ExomiserRow:
    rank: int
    gene: str
    moi: str
    p_value: float | None
    gene_combined: float | None
    gene_pheno: float | None
    gene_variant: float | None
    variant_score: float | None
    contributing: bool
    key: Key
    functional_class: str
    hgvs: str
    acmg_class: str  # Exomiser's own call: kept for QA, never shown as the classification
    acmg_evidence: str
    disease_id: str
    disease_name: str
    spliceai: float | None = None  # SpliceAI max delta score from Exomiser's data (ALL_PATH), when it has one


def _features(ph: Phenotype) -> list[dict]:
    out = []
    for term in ph.hpo_ids:
        t = {"id": term}
        if term in ph.labels:
            t["label"] = ph.labels[term]
        out.append({"type": t})
    return out


def _metadata() -> dict:
    return {
        "created": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "createdBy": "vprio",
        "resources": [
            {
                "id": "hp",
                "name": "human phenotype ontology",
                "url": "http://purl.obolibrary.org/obo/hp.owl",
                "version": "unknown",
                "namespacePrefix": "HP",
                "iriPrefix": "http://purl.obolibrary.org/obo/HP_",
            }
        ],
        "phenopacketSchemaVersion": 1.0,
    }


def phenopacket(case: Case, ph: Phenotype, case_id: str) -> dict:
    """A v1 phenopacket, or a v1 family when relatives are genotyped (as Exomiser's examples)."""
    subject = {"id": case.proband, "sex": _SEX.get(case.sex, "UNKNOWN_SEX")}
    if len(case.members) == 1:
        return {"id": case_id, "subject": subject, "phenotypicFeatures": _features(ph), "metaData": _metadata()}
    persons = []
    for p in case.members.values():
        person: dict = {"individualId": p.id}
        if p.father in case.members:
            person["paternalId"] = p.father
        if p.mother in case.members:
            person["maternalId"] = p.mother
        person["sex"] = _SEX.get(p.sex, "UNKNOWN_SEX")
        person["affectedStatus"] = _AFFECTED.get(p.affected, "MISSING")
        persons.append(person)
    return {
        "id": case_id,
        "proband": {"subject": subject, "phenotypicFeatures": _features(ph)},
        "pedigree": {"persons": persons},
        "metaData": _metadata(),
    }


def write_ped(case: Case, path: Path) -> None:
    """The genotyped family as a PED file whose sample names match the VCF."""
    with open(path, "w") as fh:
        for p in case.members.values():
            fh.write(
                "\t".join(
                    [
                        p.family,
                        p.id,
                        p.father if p.father in case.members else "0",
                        p.mother if p.mother in case.members else "0",
                        {"male": "1", "female": "2"}.get(p.sex, "0"),
                        {True: "2", False: "1"}.get(p.affected, "0"),
                    ]
                )
                + "\n"
            )


def output_options(outdir: Path, name: str) -> dict:
    return {
        "outputContributingVariantsOnly": False,
        "numGenes": 0,
        "outputDirectory": str(outdir),
        "outputFileName": name,
        "outputFormats": ["TSV_VARIANT", "TSV_GENE", "HTML", "JSON"],
    }


def build_command(cfg, *, assembly: str, sample: Path, vcf: Path, ped: Path | None, output: Path) -> list[str]:
    """`java -D... -jar exomiser-cli.jar analyse --sample ... --vcf ... --assembly ... --preset ... --output ...`."""
    asm = ASSEMBLY[assembly]
    props = [
        f"-Dexomiser.data-directory={cfg.data_directory}",
        f"-Dexomiser.{asm}.data-version={cfg.data_version}",
        f"-Dexomiser.phenotype.data-version={cfg.phenotype_data_version or cfg.data_version}",
    ]
    if cfg.remm_path:
        props.append(f"-Dexomiser.{asm}.remm-path={cfg.remm_path}")
    cmd = [cfg.java, *cfg.java_opts, *props, "-jar", str(cfg.jar)]
    if cfg.subcommand:
        cmd.append(cfg.subcommand)
    cmd += ["--sample", str(sample), "--vcf", str(vcf), "--assembly", asm]
    if ped is not None:
        cmd += ["--ped", str(ped)]
    cmd += ["--preset", cfg.preset, "--output", str(output)]
    return cmd


def run(cfg, case: Case, ph: Phenotype, vcf: Path, assembly: str, workdir: Path, logdir: Path) -> Path:
    """Write the job files, run Exomiser and return the path of its variants.tsv."""
    if cfg.preset == "genome" and not cfg.remm_path:
        raise PipelineError("Exomiser preset 'genome' needs remm_path (REMM scores) in [exomiser]")
    for what, value in (("jar", cfg.jar), ("data_directory", cfg.data_directory), ("data_version", cfg.data_version)):
        if not value:
            raise PipelineError(f"[exomiser] {what} is not set in the config")
    outdir = workdir / "exomiser"
    outdir.mkdir(parents=True, exist_ok=True)
    sample = outdir / "sample.phenopacket.yml"
    sample.write_text(yamlish.dump(phenopacket(case, ph, case_id=f"{case.proband}-vprio")))
    ped = None
    if len(case.members) > 1:
        ped = outdir / "family.ped"
        write_ped(case, ped)
    options = outdir / "output-options.yml"
    options.write_text(yamlish.dump(output_options(outdir, "exomiser")))
    cmd = build_command(cfg, assembly=assembly, sample=sample, vcf=vcf, ped=ped, output=options)
    run_cmd(cmd, logdir / "exomiser.log")
    tsv = outdir / "exomiser.variants.tsv"
    if not tsv.is_file():
        found = sorted(outdir.glob("*.variants.tsv"))
        if not found:
            raise PipelineError(f"Exomiser finished but wrote no *.variants.tsv in {outdir}")
        tsv = found[0]
    log.info("Exomiser output: %s", tsv)
    return tsv


def _f(value: str | None) -> float | None:
    if value in (None, "", "."):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _path_score(all_path: str | None, source: str) -> float | None:
    """One source's score from ALL_PATH, which Exomiser writes as 'REVEL=0.81,SPLICE_AI=0.45'."""
    for item in (all_path or "").split(","):
        name, sep, value = item.strip().partition("=")
        if sep and name == source:
            return _f(value)
    return None


def spliceai_scores(rows: list[ExomiserRow]) -> dict[Key, float]:
    """SNVs Exomiser has a SpliceAI score for, keyed as fastVEP's lookups are.

    Exomiser's SpliceAI comes from Illumina's precomputed SNV file, so it covers SNVs gnomAD has
    never seen; fastVEP's SpliceAI database is distilled from gnomAD and does not. Only SNVs:
    Exomiser's file has no indels, and an SNV's key is the same however a tool pads alleles.
    """
    out: dict[Key, float] = {}
    for r in rows:
        k = r.key
        if r.spliceai is None or len(k[2]) != 1 or len(k[3]) != 1:
            continue
        out[k] = max(out.get(k, 0.0), r.spliceai)
    return out


def read_variants_tsv(path: Path) -> list[ExomiserRow]:
    """Rows of Exomiser's TSV_VARIANT output: one per variant per compatible mode of inheritance."""
    rows: list[ExomiserRow] = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in REQUIRED_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise PipelineError(f"{path} is not an Exomiser variants.tsv: missing {', '.join(missing)}")
        for r in reader:
            try:
                rank, start = int(r["#RANK"]), int(r["START"])
            except (TypeError, ValueError):
                continue
            rows.append(
                ExomiserRow(
                    rank=rank,
                    gene=r["GENE_SYMBOL"],
                    moi=r["MOI"],
                    p_value=_f(r.get("P-VALUE")),
                    gene_combined=_f(r.get("EXOMISER_GENE_COMBINED_SCORE")),
                    gene_pheno=_f(r.get("EXOMISER_GENE_PHENO_SCORE")),
                    gene_variant=_f(r.get("EXOMISER_GENE_VARIANT_SCORE")),
                    variant_score=_f(r.get("EXOMISER_VARIANT_SCORE")),
                    contributing=(r.get("CONTRIBUTING_VARIANT") or "0").strip() in ("1", "true", "True"),
                    key=minimal_key(r["CONTIG"], start, r["REF"], r["ALT"]),
                    functional_class=r.get("FUNCTIONAL_CLASS", "") or "",
                    hgvs=r.get("HGVS", "") or "",
                    acmg_class=r.get("EXOMISER_ACMG_CLASSIFICATION", "") or "",
                    acmg_evidence=r.get("EXOMISER_ACMG_EVIDENCE", "") or "",
                    disease_id=r.get("EXOMISER_ACMG_DISEASE_ID", "") or "",
                    disease_name=r.get("EXOMISER_ACMG_DISEASE_NAME", "") or "",
                    spliceai=_path_score(r.get("ALL_PATH"), "SPLICE_AI"),
                )
            )
    log.info("Exomiser: %d variant rows in %d genes", len(rows), len({r.gene for r in rows}))
    return rows
