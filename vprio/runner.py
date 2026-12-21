"""The pipeline: inputs -> normalise -> Exomiser -> fastVEP -> prioritise -> reports."""

from __future__ import annotations

import json
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from . import __version__, exomiser, fastvep, genedisease, report
from .case import Case, load_gene_list, load_hpo, load_ped, resolve_case
from .config import Config
from .exomiser import ExomiserRow
from .fastvep import AnnotatedVariant, GeneAnnot, GeneInfo
from .inheritance import transmission
from .prioritise import INHERITED, Settings, de_novo_doubt, is_qualifying, prioritise
from .regions import Regions
from .util import PipelineError, log, open_text, resolve_tool, run_cmd, run_pipeline, setup_logging, sha256_file, tool_version
from .vcf import Genotype, Key, iter_records, match_contigs, minimal_key, parse_header


def run(args, cfg: Config) -> int:
    out = Path(args.out)
    work, logs = out / "work", out / "logs"
    for d in (out, work, logs):
        d.mkdir(parents=True, exist_ok=True)
    setup_logging(args.verbose, logs / "vprio.log")
    stages: dict[str, str] = {}
    manifest: dict = {
        "vprio_version": __version__,
        "started": _now(),
        "command": sys.argv,
        "stages": stages,
        "status": "failed",
    }
    try:
        _apply_overrides(args, cfg.prioritisation)
        manifest["config"] = cfg.as_dict()
        _run(args, cfg, out, work, logs, stages, manifest)
        manifest["status"] = "ok"
        return 0
    finally:
        manifest["finished"] = _now()
        (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2, default=str) + "\n")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _apply_overrides(args, s: Settings) -> None:
    if args.top_n is not None:
        s.top_n = args.top_n
    if args.pheno_score_min is not None:
        s.pheno_score_min = args.pheno_score_min
    if args.gene_list_mode is not None:
        s.gene_list_mode = args.gene_list_mode


def _run(args, cfg: Config, out: Path, work: Path, logs: Path, stages: dict[str, str], manifest: dict) -> None:
    # 1. inputs
    vcf = Path(args.vcf)
    if not vcf.is_file():
        raise PipelineError(f"VCF not found: {vcf}")
    with open_text(vcf) as fh:
        try:
            header = parse_header(fh)
        except ValueError as exc:
            raise PipelineError(f"{vcf}: {exc}") from exc
    ped = load_ped(Path(args.ped)) if args.ped else None
    case = resolve_case(header.samples, ped, args.proband, args.mother, args.father, args.sex)
    log.info("proband %s (%s); mother %s; father %s", case.proband, case.sex, case.mother or "-", case.father or "-")
    ph = load_hpo(args.hpo or [], [Path(p) for p in args.hpo_file or []], Path(args.phenopacket) if args.phenopacket else None)
    log.info("%d HPO terms", len(ph.hpo_ids))
    gene_lists = [load_gene_list(spec, cfg.prioritisation.panel_min_confidence) for spec in args.gene_list or []]
    omim_links = genedisease.load(cfg.hpo_annotations) if cfg.hpo_annotations else None  # read now: fail before the tools run
    manifest["inputs"] = {
        "vcf": {"path": str(vcf.resolve()), "sha256": sha256_file(vcf)},
        "ped": str(Path(args.ped).resolve()) if args.ped else None,
        "case": {"proband": case.proband, "sex": case.sex, "mother": case.mother, "father": case.father},
        "hpo_terms": ph.hpo_ids,
        "excluded_hpo_terms": ph.excluded,
        "gene_lists": {gl.name: len(gl.genes) + len(gl.gene_ids) for gl in gene_lists},
        "hpo_annotations": {"path": cfg.hpo_annotations, "version": genedisease.version(cfg.hpo_annotations)} if omim_links else None,
    }

    run_exomiser = args.exomiser_tsv is None and cfg.exomiser.enabled and not args.skip_exomiser and bool(ph.hpo_ids)
    run_fastvep = args.fastvep_vcf is None and cfg.fastvep.enabled and not args.skip_fastvep
    if cfg.exomiser.enabled and not ph.hpo_ids and args.exomiser_tsv is None:
        log.warning("no HPO terms: Exomiser is skipped and nothing is ranked by phenotype")
    tools: dict[str, str] = {}
    manifest["tools"] = tools

    # 2. normalise (only the tools read the VCF; precomputed outputs do not need it)
    analysis_vcf = vcf
    if (run_exomiser or run_fastvep) and not args.no_normalise:
        t0 = time.time()
        contig_info: dict = {}
        analysis_vcf = normalise(
            cfg, vcf, case, Path(args.regions) if args.regions else None, work, logs, tools, header.contigs, contig_info
        )
        manifest["inputs"]["contigs"] = contig_info
        stages["normalise"] = f"done ({time.time() - t0:.0f}s)"
    else:
        stages["normalise"] = "skipped"

    # 3. Exomiser: phenotype-driven ranking
    rows: list[ExomiserRow] | None = None
    if args.exomiser_tsv:
        rows = exomiser.read_variants_tsv(Path(args.exomiser_tsv))
        stages["exomiser"] = "precomputed"
    elif run_exomiser:
        t0 = time.time()
        tools["java"] = tool_version([cfg.exomiser.java, "-version"])
        tools["exomiser_jar"] = Path(cfg.exomiser.jar).name
        tsv = exomiser.run(cfg.exomiser, case, ph, analysis_vcf, cfg.assembly, work, logs)
        rows = exomiser.read_variants_tsv(tsv)
        stages["exomiser"] = f"ran ({time.time() - t0:.0f}s)"
    else:
        stages["exomiser"] = "skipped"

    # 4. fastVEP: ACMG classification of record, streamed
    warnings: list[str] = []
    manifest["warnings"] = warnings
    stats: Counter = Counter()
    gene_info: dict[str, GeneInfo] = {}
    regions = gnomad_regions(cfg)
    if regions is not None:
        stats["gnomad_regions"] = len(regions)
    keep = make_keep(case, cfg.prioritisation, {r.key for r in rows or []}, regions, cfg.assembly)
    variants: list[AnnotatedVariant] | None = None
    read = lambda lines: list(  # noqa: E731
        fastvep.read_annotated_vcf(lines, samples=case.trio, proband=case.proband, keep=keep, gene_info=gene_info, stats=stats)
    )
    if args.fastvep_vcf:
        with open_text(args.fastvep_vcf) as fh:
            variants = read(fh)
        stages["fastvep"] = "precomputed"
    elif run_fastvep:
        t0 = time.time()
        binary = resolve_tool(cfg.fastvep.binary)
        if binary is None:
            raise PipelineError(f"fastVEP not found: {cfg.fastvep.binary}")
        tools["fastvep"] = tool_version([binary, "--version"])
        if cfg.fastvep.check_stack_script:
            check_stack(cfg, binary, logs)
        sa_dir = None
        if cfg.fastvep.exomiser_spliceai and rows and cfg.fastvep.sa_dir:
            scores = exomiser.spliceai_scores(rows)
            sa_dir = fastvep.case_sa_dir(binary, Path(cfg.fastvep.sa_dir), scores, work, logs)
            stats["exomiser_spliceai_snvs"] = len(scores) if sa_dir else 0
        cmd = fastvep.build_command(
            cfg.fastvep, vcf=analysis_vcf, fasta=cfg.reference_fasta, proband=case.proband, mother=case.mother, father=case.father,
            sa_dir=sa_dir,
        )
        cmd[0] = binary
        tee = work / "fastvep.annotated.vcf.gz" if cfg.fastvep.keep_annotated_vcf else None
        variants = read(fastvep.stream(cmd, logs, tee))
        stages["fastvep"] = f"ran ({time.time() - t0:.0f}s)"
        for w in fastvep.log_warnings(logs / "fastvep.log"):
            log.warning("%s", w)
            warnings.append(w)
        if sa_dir is not None and fastvep.answered_twice(logs / "fastvep.log", "spliceai"):
            log.info(
                "fastVEP's note that some `spliceAI` lookups were answered by more than one database is expected: for variants gnomAD "
                "also has, Exomiser's score (the same Illumina score) was used in place of gnomAD's copy"
            )
    else:
        stages["fastvep"] = "skipped"

    if (
        variants
        and case.mother and case.father
        and ("hiConfDeNovo" in header.info or "loConfDeNovo" in header.info)
        and all(v.de_novo_call is None for v in variants)
    ):
        msg = (
            "the input VCF has GATK's PossibleDeNovo annotation (hiConfDeNovo) but the annotated VCF does not: "
            "de novo calls are judged on parental read depth alone"
        )
        log.warning("%s", msg)
        warnings.append(msg)
    if variants is not None and variants and not any(v.genotypes for v in variants):
        log.info("the annotated VCF has no genotypes: reading them from %s", analysis_vcf)
        gts = load_genotypes(analysis_vcf, {v.key for v in variants}, case.trio)
        for v in variants:
            v.genotypes = gts.get(v.key, {})
    if variants is None:
        if rows is None:
            raise PipelineError(
                "nothing to prioritise: enable [fastvep] and/or [exomiser] (with HPO terms) in the config, "
                "or pass --fastvep-vcf / --exomiser-tsv"
            )
        log.warning("fastVEP did not run: there is no ACMG classification, and candidates come from Exomiser only")
        variants = variants_from_exomiser(rows, load_genotypes(analysis_vcf, {r.key for r in rows}, case.trio))

    # 5. prioritise
    if omim_links is not None:
        symbols = {g.symbol for v in variants for g in v.genes if g.symbol}
        n_omim = genedisease.annotate(gene_info, symbols, omim_links)
    else:
        msg = "hpo_annotations is not set: genes ClinGen has not curated have no known disease, and their mode is unknown"
        log.warning("%s", msg)
        warnings.append(msg)
    result = prioritise(
        variants,
        gene_info,
        rows,
        case,
        gene_lists,
        phenotype_given=bool(ph.hpo_ids) and rows is not None,
        settings=cfg.prioritisation,
        assembly=cfg.assembly,
    )
    result.stats.update({f"fastvep_{k}": v for k, v in stats.items()})
    if omim_links is not None:
        result.stats["omim_annotated_genes"] = n_omim

    # 6. reports
    meta = {
        "vprio_version": __version__,
        "finished": _now(),
        "assembly": cfg.assembly,
        "hpo_terms": ph.hpo_ids,
        "gene_lists": [gl.name for gl in gene_lists],
        "stages": stages,
        "warnings": warnings,
    }
    outputs = {
        "annotated": out / "annotated_variants.tsv",
        "tsv": out / "prioritised_variants.tsv",
        "json": out / "prioritised_variants.json",
        "html": out / "report.html",
        "second_hits": out / "second_hit_flags.tsv",
    }
    report.write_annotated_tsv(result, case, outputs["annotated"])
    report.write_tsv(result, case, outputs["tsv"])
    report.write_json(result, case, outputs["json"], meta)
    report.write_html(result, case, outputs["html"], meta)
    report.write_second_hits(result, case, outputs["second_hits"])
    manifest["outputs"] = {k: str(v) for k, v in outputs.items()}
    manifest["stats"] = result.stats
    s = result.stats
    log.info(
        "tier 1: %d, tier 2: %d, tier 3: %d; possible missed second hits: %d",
        s.get("tier_1", 0), s.get("tier_2", 0), s.get("tier_3", 0), s.get("second_hit_flags", 0),
    )
    log.info("wrote %s", outputs["html"])


# INFO fields kept when the input's annotations are stripped: what a structural variant needs, and
# GATK PossibleDeNovo's calls (the children whose de novo call it supports), which vprio reads.
SV_INFO_KEPT = ("END", "SVTYPE", "SVLEN", "CIPOS", "CIEND", "IMPRECISE")
INFO_KEPT = (*SV_INFO_KEPT, "hiConfDeNovo", "loConfDeNovo")


def reference_contigs(fasta: str) -> list[tuple[str, int]] | None:
    """(name, length) of every sequence in the reference, from its .fai; None if there is no index."""
    fai = Path(fasta + ".fai")
    if not fai.is_file():
        return None
    out = []
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 2:
                out.append((f[0], int(f[1])))
    return out


def normalise(
    cfg: Config,
    vcf: Path,
    case: Case,
    regions: Path | None,
    work: Path,
    logs: Path,
    tools: dict[str, str],
    contigs: list[str] | None = None,
    info: dict | None = None,
) -> Path:
    """The family's samples, earlier annotations removed, contigs named as in the reference,
    multi-allelic records split, indels left-aligned.

    Earlier annotations go because an input already run through VEP or another tool carries its own
    CSQ, and fastVEP's output must hold only fastVEP's. Contigs are renamed because the VCF may say
    'chr1' or 'M' where the reference says '1' or 'MT', and bcftools stops at the first record it
    cannot find in the reference; records on contigs the reference lacks (decoys, alt haplotypes
    named differently) are left out with a warning.
    """
    bcftools = resolve_tool(cfg.bcftools)
    if bcftools is None:
        raise PipelineError(f"bcftools not found ({cfg.bcftools}): install it, or pass --no-normalise")
    tools["bcftools"] = tool_version([bcftools, "--version"])
    out = work / "normalised.vcf.gz"
    view = [bcftools, "view", "--samples", ",".join(case.family_samples), "--min-ac", "1", "--output-type", "u"]
    if regions is not None:
        view += ["--targets-file", str(regions)]
    view.append(str(vcf))
    strip = [bcftools, "annotate", "--remove", "^" + ",".join(f"INFO/{k}" for k in INFO_KEPT), "--output-type", "u"]
    steps = [view, strip]
    ref = reference_contigs(cfg.reference_fasta) if cfg.reference_fasta else None
    if cfg.reference_fasta and ref is None:
        log.warning("no .fai index next to %s: contig names are not checked against the reference", cfg.reference_fasta)
    if ref and contigs is not None and not contigs:
        raise PipelineError(
            f"{vcf} has no ##contig header lines, which bcftools needs to select samples: add them with "
            f"`bcftools reheader --fai <reference>.fai`, using the reference the VCF was called against"
        )
    if ref and contigs:
        rename, dropped = match_contigs(contigs, [name for name, _ in ref])
        if rename:
            rename_file = work / "contig_rename.tsv"
            rename_file.write_text("".join(f"{a}\t{b}\n" for a, b in rename.items()))
            strip += ["--rename-chrs", str(rename_file)]
            log.info("contigs renamed to match the reference: %s", _some(f"{a}->{b}" for a, b in rename.items()))
        if dropped:
            log.warning(
                "%d contig(s) in the VCF are not in the reference, and any records on them are left out: %s",
                len(dropped), _some(dropped),
            )
        targets = work / "reference_contigs.tsv"
        targets.write_text("".join(f"{name}\t1\t{length}\n" for name, length in ref))
        steps.append([bcftools, "view", "--targets-file", str(targets), "--output-type", "u", "-"])
        if info is not None:
            info["contigs_renamed"] = rename
            info["contigs_dropped"] = dropped
    strip.append("-")
    norm = [bcftools, "norm", "--multiallelics", "-any", "--output-type", "z", "--output", str(out)]
    if cfg.reference_fasta:
        norm += ["--fasta-ref", cfg.reference_fasta, "--check-ref", "w"]
    else:
        log.warning("no reference_fasta in the config: multi-allelic records are split but indels are not left-aligned")
    norm.append("-")
    run_pipeline([*steps, norm], logs / "normalise.log")
    run_cmd([bcftools, "index", "--tbi", str(out)], logs / "normalise_index.log")
    return out


def _some(items, n: int = 8) -> str:
    items = list(items)
    return ", ".join(items[:n]) + (f" and {len(items) - n} more" if len(items) > n else "")


def check_stack(cfg: Config, binary: str, logs: Path) -> None:
    """fastVEP's own probe: a missing annotation source turns calls into VUS without an error."""
    cmd = [sys.executable, cfg.fastvep.check_stack_script, "--gff3", cfg.fastvep.gff3, "--sa-dir", cfg.fastvep.sa_dir, "--fastvep", binary]
    if cfg.reference_fasta:
        cmd += ["--fasta", cfg.reference_fasta]
    if cfg.fastvep.acmg_config:
        cmd += ["--acmg-config", cfg.fastvep.acmg_config]
    run_cmd(cmd, logs / "fastvep_check_stack.log")


def gnomad_regions(cfg: Config) -> Regions | None:
    """The regions fastVEP's gnomAD frequencies were built for; None (PM2 counted everywhere) when not configured."""
    path = cfg.fastvep.gnomad_regions
    if not path:
        log.info("[fastvep] gnomad_regions is not set: PM2 is counted everywhere, including where gnomAD has no data")
        return None
    if not Path(path).is_file():
        log.warning(
            "[fastvep] gnomad_regions %s does not exist (`vprio-data gnomad` writes it): PM2 is counted everywhere, "
            "including where gnomAD has no data", path,
        )
        return None
    regions = Regions.from_bed(Path(path))
    log.info("gnomAD regions: %d intervals from %s; PM2 outside them is not counted", len(regions), path)
    return regions


def make_keep(
    case: Case, s: Settings, exomiser_keys: set[Key], regions: Regions | None = None, assembly: str = "GRCh38"
) -> Callable[[AnnotatedVariant], bool]:
    """Which streamed variants to hold in memory: carried by the proband, passing, rare, and qualifying.

    Also marks each variant as inside or outside gnomAD's regions, which decides whether PM2 counts.
    """

    def keep(v: AnnotatedVariant) -> bool:
        if s.require_pass and v.filter not in ("PASS", ".", ""):
            return False
        if v.genotypes:
            g = v.genotypes.get(case.proband)
            if g is None or g.alt_copies() == 0:
                return False
        if regions is not None:
            v.gnomad_covered = regions.overlaps(v.chrom, v.pos, v.pos + max(len(v.ref), 1) - 1)
        if v.key in exomiser_keys:
            return True
        if v.gnomad_af is not None and v.gnomad_af > s.max_af_recessive:
            return False
        doubted = False
        if v.genotypes and case.mother and case.father:
            t = transmission(v.genotypes.get(case.proband), v.genotypes.get(case.mother), v.genotypes.get(case.father))
            doubted = (t == "de_novo" and de_novo_doubt(v, case, s, assembly) is not None) or t in INHERITED
        return any(is_qualifying(g, v, doubted) for g in v.genes)

    return keep


def load_genotypes(vcf: Path, keys: set[Key], samples: list[str]) -> dict[Key, dict[str, Genotype]]:
    out: dict[Key, dict[str, Genotype]] = {}
    if not keys:
        return out
    with open_text(vcf) as fh:
        header = parse_header(fh)
        idx = {s: header.samples.index(s) for s in samples if s in header.samples}
        for rec in iter_records(fh):
            for ai, alt in enumerate(rec.alts, 1):
                k = minimal_key(rec.chrom, rec.pos, rec.ref, alt)
                if k in keys:
                    out[k] = {s: rec.genotype(i).for_alt(ai) for s, i in idx.items()}
    return out


def variants_from_exomiser(rows: list[ExomiserRow], genotypes: dict[Key, dict[str, Genotype]]) -> list[AnnotatedVariant]:
    """Candidates when fastVEP did not run: Exomiser's variants, without an ACMG classification."""
    by_key: dict[Key, AnnotatedVariant] = {}
    for r in sorted(rows, key=lambda r: r.rank):
        av = by_key.get(r.key)
        if av is None:
            av = AnnotatedVariant(
                key=r.key, chrom=r.key[0], pos=r.key[1], ref=r.key[2], alt=r.key[3], filter="PASS", genes=[],
                genotypes=genotypes.get(r.key, {}),
            )
            by_key[r.key] = av
        if not any(g.symbol == r.gene for g in av.genes):
            av.genes.append(GeneAnnot(symbol=r.gene, consequence=r.functional_class.lower(), hgvsc=r.hgvs, source="exomiser"))
    return list(by_key.values())
