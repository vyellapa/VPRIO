"""`vprio check`: confirm the configured tools and reference data are reachable before a run."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from . import genedisease
from .config import Config
from .exomiser import ASSEMBLY
from .util import resolve_tool, tool_version


def check(cfg: Config) -> int:
    rows: list[tuple[str, str, str]] = []
    probe_report: list[str] = []

    def add(name: str, ok: bool | None, detail: str) -> None:
        rows.append((name, {True: "ok", False: "FAIL", None: "warn"}[ok], detail))

    bcf = resolve_tool(cfg.bcftools)
    add("bcftools", bool(bcf), tool_version([bcf, "--version"]) if bcf else f"not found: {cfg.bcftools}")
    if cfg.reference_fasta:
        add("reference FASTA", Path(cfg.reference_fasta).is_file(), cfg.reference_fasta)
    else:
        add("reference FASTA", None, "not set: indels will not be left-aligned, and fastVEP calls no missense changes")

    if cfg.hpo_annotations:
        d = Path(cfg.hpo_annotations)
        missing = [f for f in genedisease.FILES if not (d / f).is_file()]
        if missing:
            add("OMIM gene-disease (HPO)", False, f"{d} lacks {', '.join(missing)}: run `vprio-data hpo`")
        else:
            add("OMIM gene-disease (HPO)", True, f"{d} (release {genedisease.version(d) or 'unknown'})")
    else:
        add("OMIM gene-disease (HPO)", None, "not set: genes ClinGen has not curated have no known disease or mode")

    ex = cfg.exomiser
    if ex.enabled:
        java = resolve_tool(ex.java)
        add("java (Exomiser 15 needs 21+)", bool(java), tool_version([java, "-version"]) if java else f"not found: {ex.java}")
        add("Exomiser jar", bool(ex.jar) and Path(ex.jar).is_file(), ex.jar or "not set")
        data = Path(ex.data_directory) if ex.data_directory else None
        add("Exomiser data directory", bool(data) and data.is_dir(), ex.data_directory or "not set")
        if data and data.is_dir() and ex.data_version:
            asm = ASSEMBLY[cfg.assembly]
            for sub in (f"{ex.data_version}_{asm}", f"{ex.phenotype_data_version or ex.data_version}_phenotype"):
                add(f"Exomiser data {sub}", (data / sub).is_dir() or None, str(data / sub))
        if ex.preset == "genome":
            add("REMM (preset genome)", bool(ex.remm_path) and Path(ex.remm_path).is_file(), ex.remm_path or "not set")
    else:
        add("Exomiser", None, "disabled: no phenotype ranking")

    fv = cfg.fastvep
    if fv.enabled:
        binary = resolve_tool(fv.binary)
        add("fastVEP", bool(binary), tool_version([binary, "--version"]) if binary else f"not found: {fv.binary}")
        add("fastVEP GFF3", bool(fv.gff3) and Path(fv.gff3).is_file(), fv.gff3 or "not set")
        add("fastVEP sa_dir", bool(fv.sa_dir) and Path(fv.sa_dir).is_dir(), fv.sa_dir or "not set: nearly every call will be VUS")
        if fv.gnomad_regions:
            ok = Path(fv.gnomad_regions).is_file()
            add("gnomAD regions", ok or None, fv.gnomad_regions if ok else f"{fv.gnomad_regions} missing: PM2 will count where gnomAD has no data")
        else:
            add("gnomAD regions", None, "not set: PM2 will count where gnomAD has no data")
        if fv.check_stack_script and binary:
            cmd = [sys.executable, fv.check_stack_script, "--gff3", fv.gff3, "--sa-dir", fv.sa_dir, "--fastvep", binary]
            if cfg.reference_fasta:
                cmd += ["--fasta", cfg.reference_fasta]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            report = (proc.stdout + proc.stderr).strip().splitlines()
            # The probe's verdict is "INCOMPLETE: N source(s) answered nothing: A, B" or "Complete: ...",
            # followed by a pointer to its docs; show the verdict, because it names what is missing.
            verdict = next((ln for ln in report if ln.startswith(("INCOMPLETE:", "Complete:"))), report[-1] if report else "")
            add("fastVEP annotation stack", proc.returncode == 0, verdict)
            if proc.returncode != 0:
                probe_report = report
    else:
        add("fastVEP", None, "disabled: no ACMG classification")

    width = max(len(r[0]) for r in rows)
    for name, status, detail in rows:
        print(f"{status:<5} {name:<{width}}  {detail}")
    if probe_report:
        print("\nfastVEP's probe report (rebuild the MISSING sources with `vprio-data`, then check again):")
        for line in probe_report:
            print(f"  {line}")
    return 1 if any(r[1] == "FAIL" for r in rows) else 0
