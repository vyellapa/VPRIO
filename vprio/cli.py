"""Command line: `vprio run` prioritises one case; `vprio check` tests the configured tools."""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from . import __version__
from .config import load_config
from .util import PipelineError


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="vprio",
        description="Rare-disease variant prioritisation: Exomiser phenotype ranking, fastVEP ACMG classification and gene lists.",
    )
    p.add_argument("--version", action="version", version=f"vprio {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    r = sub.add_parser("run", help="prioritise the variants of one case")
    inp = r.add_argument_group("case")
    inp.add_argument("--vcf", required=True, help="genotyped VCF (plain or bgzipped): single sample, trio or family")
    inp.add_argument("--ped", help="PED file for a family VCF")
    inp.add_argument("--proband", help="proband sample ID (default: the affected child in the PED, or the only sample)")
    inp.add_argument("--mother", help="mother's sample ID, when there is no PED file")
    inp.add_argument("--father", help="father's sample ID, when there is no PED file")
    inp.add_argument("--sex", choices=["male", "female"], help="proband sex, when there is no PED file")
    inp.add_argument("--hpo", action="append", metavar="TERMS", help="HPO terms, e.g. HP:0001250,HP:0001263 (repeatable)")
    inp.add_argument(
        "--hpo-file",
        action="append",
        metavar="FILE",
        help="text file of HPO terms: one ID per line with an optional label (HP:0001250  Seizure), '#' for comments (repeatable)",
    )
    inp.add_argument("--phenopacket", metavar="JSON", help="read HPO terms from a phenopacket (JSON)")
    inp.add_argument(
        "--gene-list",
        action="append",
        metavar="[NAME=]FILE",
        help="gene list: one symbol per line, a TSV/CSV with a gene column, or PanelApp-style JSON (repeatable)",
    )
    inp.add_argument("--regions", metavar="BED", help="restrict the analysis to these regions")

    opt = r.add_argument_group("run")
    opt.add_argument(
        "--config",
        type=Path,
        default=_default_config(),
        help="TOML config with tool and data paths (see config.example.toml); default $VPRIO_CONFIG",
    )
    opt.add_argument("--out", default="vprio_out", help="output directory (default: vprio_out)")
    opt.add_argument("--gene-list-mode", choices=["boost", "filter"], help="gene lists add support (boost) or restrict the output (filter)")
    opt.add_argument("--top-n", type=int, help="Exomiser gene ranks reaching tier 3 on rank alone (default 10)")
    opt.add_argument("--pheno-score-min", type=float, help="Exomiser phenotype score that counts as support (default 0.6)")
    opt.add_argument("--skip-exomiser", action="store_true", help="do not run Exomiser even if configured")
    opt.add_argument("--skip-fastvep", action="store_true", help="do not run fastVEP even if configured")
    opt.add_argument("--exomiser-tsv", metavar="FILE", help="use an existing Exomiser variants.tsv instead of running Exomiser")
    opt.add_argument("--fastvep-vcf", metavar="FILE", help="use an existing `fastvep annotate --acmg` VCF instead of running fastVEP")
    opt.add_argument("--no-normalise", action="store_true", help="give the VCF to the tools as is (already split and left-aligned)")
    opt.add_argument("-v", "--verbose", action="store_true")

    c = sub.add_parser("check", help="check that the configured tools and data are reachable")
    c.add_argument("--config", type=Path, default=_default_config(), required=_default_config() is None)
    return p


def _default_config() -> Path | None:
    """The container image sets VPRIO_CONFIG to its built-in config, so `--config` can be left out there."""
    value = os.environ.get("VPRIO_CONFIG")
    return Path(value) if value else None


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        cfg = load_config(args.config)
        if args.command == "check":
            from .checks import check

            return check(cfg)
        from .runner import run

        return run(args, cfg)
    except PipelineError as exc:
        print(f"vprio: error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("vprio: interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
