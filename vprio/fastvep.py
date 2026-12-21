"""Run fastVEP (`annotate --acmg`) and read the annotated VCF it writes.

fastVEP is the ACMG classification of record. Its VCF carries, per record:
  CSQ             VEP-style consequences, with ACMG, ACMG_CRITERIA and (with --acmg) ACMG_DISORDERS
  FV_GNOMAD       gnomAD frequencies          FV_CLINVAR      ClinVar significance
  FV_OMIM         gene-disease text with ClinGen validity and inheritance ('.../AR, MONDO:...')
  FV_GNOMAD_GENE  gene constraint (pLI, LOEUF)
Field layouts are read from the ##INFO headers, never assumed.
"""

from __future__ import annotations

import gzip
import subprocess
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Iterator

from .acmg import CLASS_RANK, normalise_class, total_points
from .inheritance import mois_from_text, weak_validity
from .util import PipelineError, log, run_cmd
from .vcf import Genotype, Key, decode, iter_records, minimal_key, parse_header, split_entries, vep_alleles

# gnomAD populations used for the popmax frequency: the bottlenecked ones (ASJ, FIN), and the
# mixed bins (MID, OTH, REMAINING), are left out, as for ClinGen's frequency criteria.
POPMAX_FIELDS = ("AFR_AF", "AMR_AF", "EAS_AF", "NFE_AF", "SAS_AF")
_SKIP_ALT = (".", "*")


@dataclass
class GeneAnnot:
    symbol: str
    gene_id: str = ""
    transcript: str = ""
    consequence: str = ""
    impact: str = ""
    hgvsc: str = ""
    hgvsp: str = ""
    mane: str = ""
    canonical: bool = False
    acmg_class: str | None = None
    acmg_criteria: list[str] = field(default_factory=list)
    acmg_by_moi: list[tuple[str, str | None, list[str]]] = field(default_factory=list)
    source: str = "fastvep"  # "exomiser" when fastVEP did not run

    @property
    def acmg_points(self) -> int:
        return total_points(self.acmg_criteria)


@dataclass
class AnnotatedVariant:
    key: Key
    chrom: str
    pos: int
    ref: str
    alt: str
    filter: str
    genes: list[GeneAnnot]
    gnomad_af: float | None = None  # popmax over POPMAX_FIELDS
    gnomad_all_af: float | None = None
    clinvar: str = ""
    genotypes: dict[str, Genotype] = field(default_factory=dict)
    # Inside the regions fastVEP's gnomAD frequencies were built for; None when those regions are not known.
    gnomad_covered: bool | None = None
    # GATK PossibleDeNovo's call for the proband ('high', 'low' or 'none'); None when the VCF has no such annotation.
    de_novo_call: str | None = None


@dataclass
class GeneInfo:
    symbol: str
    omim: list[str] = field(default_factory=list)  # fastVEP's 'omim' key: ClinGen gene-disease validity text
    mois: set[str] = field(default_factory=set)
    weak_mois: set[str] = field(default_factory=set)  # from ClinGen Limited/Disputed/Refuted curations only
    # OMIM's diseases for the gene and their modes, from HPO's annotations (genedisease.py)
    omim_diseases: list[str] = field(default_factory=list)
    omim_mois: set[str] = field(default_factory=set)
    pli: float | None = None
    loeuf: float | None = None


def build_command(
    cfg, *, vcf: Path, fasta: str, proband: str, mother: str | None, father: str | None, sa_dir: Path | None = None
) -> list[str]:
    cmd = [cfg.binary, "annotate", "-i", str(vcf), "-o", "-", "--output-format", "vcf"]
    if cfg.transcript_cache:
        # A named cache takes precedence and the GFF3 is not read, so fastVEP asks for --gff3 to be left out.
        if not Path(cfg.transcript_cache).is_file():
            raise PipelineError(f"[fastvep] transcript_cache {cfg.transcript_cache} does not exist: build it with `vprio-data reference`")
        cmd += ["--transcript-cache", str(cfg.transcript_cache)]
    elif cfg.gff3:
        cmd += ["--gff3", str(cfg.gff3)]
    else:
        raise PipelineError("[fastvep] set gff3 or transcript_cache in the config")
    if fasta:
        cmd += ["--fasta", fasta]
    if sa_dir is not None or cfg.sa_dir:
        cmd += ["--sa-dir", str(sa_dir if sa_dir is not None else cfg.sa_dir)]
    else:
        log.warning("[fastvep] sa_dir is not set: without the reference stack nearly every call is VUS")
    cmd += ["--acmg", "--hgvs", "--pick-allele-gene", "--no-progress"]
    if cfg.acmg_config:
        cmd += ["--acmg-config", str(cfg.acmg_config)]
    if cfg.functional_evidence:
        cmd += ["--functional-evidence", str(cfg.functional_evidence)]
    if mother or father:  # trio flags enable PS2/PM6 (de novo) and BP2
        cmd += ["--proband", proband]
        if mother:
            cmd += ["--mother", mother]
        if father:
            cmd += ["--father", father]
    return cmd


# The per-case SpliceAI database is named to sort after every database in the shared directory:
# when two databases answer the same allele under one key, fastVEP keeps the one whose path sorts last.
CASE_SPLICEAI = "zz_exomiser_spliceai"
_CHROM_ORDER = {c: i for i, c in enumerate([*map(str, range(1, 23)), "X", "Y"])}


def write_spliceai_vcf(scores: dict[Key, float], path: Path) -> int:
    """Scores in Illumina's SpliceAI VCF layout, as fastVEP's own gnomAD extractor writes them.

    Only the maximum delta score is known, so it goes into all four DS fields and the positions are 0:
    every ACMG reader of SpliceAI in fastVEP (PVS1's splice branch, PP3, BP4, BP7) reads only the maximum.
    """
    keys = sorted((k for k in scores if k[0] in _CHROM_ORDER), key=lambda k: (_CHROM_ORDER[k[0]], k[1], k[2], k[3]))
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(
            '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAI max delta score from Exomiser\'s data '
            "(Illumina's precomputed SNV scores). Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL\">\n"
        )
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for k in keys:
            ds = f"{scores[k]:.4g}"
            fh.write(f"chr{k[0]}\t{k[1]}\t.\t{k[2]}\t{k[3]}\t.\t.\tSpliceAI={k[3]}|exomiser|{ds}|{ds}|{ds}|{ds}|0|0|0|0\n")
    return len(keys)


def case_sa_dir(binary: str, shared: Path, scores: dict[Key, float], workdir: Path, logdir: Path) -> Path | None:
    """The shared databases plus one built from Exomiser's SpliceAI scores, as a per-case --sa-dir.

    fastVEP reads one flat directory, so the shared databases are linked in, never copied; the
    shared directory itself is left untouched (case runs may mount it read-only). Returns None
    when there is nothing to add.
    """
    if not scores:
        return None
    sa = workdir / "sa"
    if sa.exists():
        for entry in sa.iterdir():
            if entry.is_symlink() or entry.is_file():
                entry.unlink()
    sa.mkdir(parents=True, exist_ok=True)
    for entry in sorted(shared.iterdir()):
        if entry.is_file():
            (sa / entry.name).symlink_to(entry.resolve())
    vcf = workdir / "exomiser_spliceai.vcf"
    n = write_spliceai_vcf(scores, vcf)
    if n == 0:
        return None
    run_cmd(
        [binary, "sa-build", "--source", "spliceai", "-i", str(vcf), "-o", str(sa / CASE_SPLICEAI), "--assembly", "GRCh38"],
        logdir / "fastvep_sa_build_spliceai.log",
    )
    if not any(sa.glob(CASE_SPLICEAI + ".osa*")):
        raise PipelineError(f"fastvep sa-build wrote no {CASE_SPLICEAI}.osa2 in {sa}")
    log.info("fastVEP reads Exomiser's SpliceAI scores for %d SNVs (%s)", n, sa)
    return sa


_STACK_WARNING = "incomplete reference stack"


def log_warnings(path: Path) -> list[str]:
    """fastVEP warnings that change what its classifications mean, for the top of the report.

    The one that matters is a reference stack with sources missing: fastVEP still classifies,
    but criteria that need the missing data are not evaluated, so a VUS can mean nothing was checked.
    """
    try:
        lines = path.read_text(errors="replace").splitlines()
    except OSError:
        return []
    out = []
    for line in lines:
        if _STACK_WARNING in line:
            text = line.split(":", 1)[1].strip() if line.lower().startswith("warning:") else line.strip()
            out.append(f"fastVEP: {text}")
    return out


def answered_twice(path: Path, source: str) -> bool:
    """Whether fastVEP reported allele lookups answered by more than one database under `source`.

    The key's case varies by builder (fastVEP 0.6.2 reports SpliceAI as `spliceAI`), so it is compared without case.
    """
    try:
        text = path.read_text(errors="replace").lower()
    except OSError:
        return False
    return f"under the key `{source.lower()}`" in text


def stream(cmd: list[str], logdir: Path, tee: Path | None = None) -> Iterator[str]:
    """Run fastVEP and yield its VCF output line by line, so a genome never sits in memory."""
    logdir.mkdir(parents=True, exist_ok=True)
    errlog = logdir / "fastvep.log"
    log.info("running: %s", " ".join(cmd))
    with open(errlog, "w") as err:
        err.write("$ " + " ".join(cmd) + "\n")
        err.flush()
        try:
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err, text=True, bufsize=1 << 20)
        except OSError as exc:
            raise PipelineError(f"cannot start fastVEP ({cmd[0]}): {exc}") from exc
        assert proc.stdout is not None
        out = gzip.open(tee, "wt") if tee else None
        completed = False
        try:
            for line in proc.stdout:
                if out:
                    out.write(line)
                yield line
            completed = True
        finally:
            if out:
                out.close()
            proc.stdout.close()
            rc = proc.wait()
    # Judge fastVEP only on a full read: when the reader stops early, its own error is the one to report.
    if completed and rc != 0:
        tail = "\n".join(errlog.read_text(errors="replace").splitlines()[-20:])
        raise PipelineError(f"fastVEP failed (exit {rc}); last lines of {errlog}:\n{tail}")


def _float(x: str | None) -> float | None:
    if x in (None, "", "."):
        return None
    try:
        return float(x)
    except ValueError:
        return None


def _match(entries: list[dict[str, str]], allele_field: str, alt: str, vep_allele: str, n_alts: int) -> list[dict[str, str]]:
    if n_alts == 1:
        return entries
    return [e for e in entries if e.get(allele_field) in (alt, vep_allele)]


def _gene_annots(entries: list[dict[str, str]]) -> list[GeneAnnot]:
    """One annotation per gene: the MANE Select, else canonical, else most pathogenic transcript."""
    best: dict[str, GeneAnnot] = {}
    for e in entries:
        symbol = decode(e.get("SYMBOL", "")) or e.get("Gene", "")
        if not symbol:
            continue  # intergenic
        by_moi = []
        for part in filter(None, e.get("ACMG_DISORDERS", "").split("&")):
            bits = part.split(":")
            if len(bits) >= 2:
                crit = [c for c in (bits[2] if len(bits) > 2 else "").split("+") if c]
                by_moi.append((bits[0], normalise_class(bits[1]), crit))
        ga = GeneAnnot(
            symbol=symbol,
            gene_id=e.get("Gene", "").split(".")[0],
            transcript=e.get("Feature", ""),
            consequence=e.get("Consequence", ""),
            impact=e.get("IMPACT", ""),
            hgvsc=decode(e.get("HGVSc", "")),
            hgvsp=decode(e.get("HGVSp", "")),
            mane=e.get("MANE_SELECT", ""),
            canonical=e.get("CANONICAL", "") == "YES",
            acmg_class=normalise_class(e.get("ACMG")),
            acmg_criteria=[c for c in e.get("ACMG_CRITERIA", "").split("&") if c],
            acmg_by_moi=by_moi,
        )
        prev = best.get(symbol)
        if prev is None or _rank(ga) > _rank(prev):
            best[symbol] = ga
    return list(best.values())


def _rank(g: GeneAnnot) -> tuple[bool, bool, int]:
    return (bool(g.mane), g.canonical, CLASS_RANK.get(g.acmg_class or "", 0))


def _gene_info(info: dict[str, str], fv: dict[str, list[str] | None], into: dict[str, GeneInfo]) -> None:
    omim_fields = fv.get("FV_OMIM")
    if omim_fields and "FV_OMIM" in info:
        for e in split_entries(info["FV_OMIM"], omim_fields):
            symbol = decode(e.get("SYMBOL", ""))
            if not symbol or (symbol in into and into[symbol].omim):
                continue
            gi = into.setdefault(symbol, GeneInfo(symbol))
            gi.omim = [decode(p) for p in e.get("PHENOTYPES", "").split("&") if p]
            for p in gi.omim:
                if weak_validity(p):
                    gi.weak_mois |= mois_from_text(p)
                else:
                    gi.mois |= mois_from_text(p)
    constraint_fields = fv.get("FV_GNOMAD_GENE")
    if constraint_fields and "FV_GNOMAD_GENE" in info:
        for e in split_entries(info["FV_GNOMAD_GENE"], constraint_fields):
            symbol = decode(e.get("SYMBOL", ""))
            if symbol:
                gi = into.setdefault(symbol, GeneInfo(symbol))
                gi.pli, gi.loeuf = _float(e.get("PLI")), _float(e.get("LOEUF"))


def _gatk_de_novo(info: dict[str, str], proband: str | None) -> str:
    if proband in info.get("hiConfDeNovo", "").split(","):
        return "high"
    if proband in info.get("loConfDeNovo", "").split(","):
        return "low"
    return "none"


def read_annotated_vcf(
    lines: Iterable[str],
    *,
    samples: list[str],
    proband: str | None,
    keep: Callable[[AnnotatedVariant], bool] | None = None,
    gene_info: dict[str, GeneInfo] | None = None,
    stats: Counter | None = None,
) -> Iterator[AnnotatedVariant]:
    """Annotated variants (one per ALT) from a fastVEP VCF, skipping ALTs the proband does not carry."""
    stats = stats if stats is not None else Counter()
    gene_info = gene_info if gene_info is not None else {}
    it = iter(lines)
    try:
        header = parse_header(it)
    except ValueError as exc:
        raise PipelineError(f"annotated VCF: {exc}") from exc
    csq_fields = header.format_fields("CSQ")
    if csq_fields is None:
        raise PipelineError("the annotated VCF has no CSQ header: was it written by `fastvep annotate`?")
    if "ACMG" not in csq_fields:
        log.warning("CSQ has no ACMG field: fastVEP ran without --acmg, so nothing is classified")
    fv = {k: header.format_fields(k) for k in ("FV_GNOMAD", "FV_CLINVAR", "FV_OMIM", "FV_GNOMAD_GENE")}
    # GATK's PossibleDeNovo (hiConfDeNovo/loConfDeNovo: the children whose de novo call it supports), when present.
    gatk_de_novo = bool(proband) and ("hiConfDeNovo" in header.info or "loConfDeNovo" in header.info)
    sample_idx = {s: header.samples.index(s) for s in samples if s in header.samples}
    proband_idx = sample_idx.get(proband) if proband else None
    if samples and not sample_idx:
        log.warning("the annotated VCF has none of the case's samples; genotypes will be read from the input VCF")

    for rec in iter_records(it):
        stats["records"] += 1
        alleles = vep_alleles(rec.ref, rec.alts)
        proband_gt = rec.genotype(proband_idx) if proband_idx is not None else None
        for ai, alt in enumerate(rec.alts, 1):
            if alt in _SKIP_ALT or alt.startswith("<") or "[" in alt or "]" in alt:
                stats["alts_skipped_symbolic"] += 1
                continue
            if proband_gt is not None and proband_gt.for_alt(ai).alt_copies() == 0:
                stats["alts_not_in_proband"] += 1
                continue
            info = rec.info
            entries = _match(split_entries(info.get("CSQ", ""), csq_fields), "Allele", alt, alleles[ai - 1], len(rec.alts))
            _gene_info(info, fv, gene_info)
            popmax = all_af = None
            if fv["FV_GNOMAD"] and "FV_GNOMAD" in info:
                g = _match(split_entries(info["FV_GNOMAD"], fv["FV_GNOMAD"]), "ALLELE", alt, alleles[ai - 1], len(rec.alts))
                if g:
                    all_af = _float(g[0].get("ALL_AF"))
                    pops = [x for x in (_float(g[0].get(f)) for f in POPMAX_FIELDS) if x is not None]
                    popmax = max(pops) if pops else all_af
            clinvar = ""
            if fv["FV_CLINVAR"] and "FV_CLINVAR" in info:
                c = _match(split_entries(info["FV_CLINVAR"], fv["FV_CLINVAR"]), "ALLELE", alt, alleles[ai - 1], len(rec.alts))
                if c:
                    # ClinVar's VCF writes spaces as underscores ('criteria_provided,_multiple_submitters')
                    sig = decode(c[0].get("SIGNIFICANCE", "")).replace("_", " ")
                    review = decode(c[0].get("REVIEW_STATUS", "")).replace("_", " ")
                    clinvar = f"{sig} ({review})" if review else sig
            av = AnnotatedVariant(
                key=minimal_key(rec.chrom, rec.pos, rec.ref, alt),
                chrom=rec.chrom,
                pos=rec.pos,
                ref=rec.ref,
                alt=alt,
                filter=rec.filter,
                genes=_gene_annots(entries),
                gnomad_af=popmax,
                gnomad_all_af=all_af,
                clinvar=clinvar,
                genotypes={s: rec.genotype(i).for_alt(ai) for s, i in sample_idx.items()},
                de_novo_call=_gatk_de_novo(info, proband) if gatk_de_novo else None,
            )
            stats["alts_read"] += 1
            for g in av.genes:  # the class mix shows when a missing source has left everything VUS
                stats[f"acmg_class_{g.acmg_class or 'none'}"] += 1
            if keep is None or keep(av):
                stats["alts_kept"] += 1
                yield av
