"""Configuration: tool locations, reference data and prioritisation thresholds, read from TOML."""

from __future__ import annotations

import os
import tomllib
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from typing import Any

from .prioritise import Settings
from .util import PipelineError


@dataclass
class ExomiserConfig:
    enabled: bool = False
    java: str = "java"
    jar: str = ""
    data_directory: str = ""
    data_version: str = ""  # e.g. "2602": the genome data release (<version>_hg38)
    phenotype_data_version: str = ""  # defaults to data_version (<version>_phenotype)
    preset: str = "exome"  # "exome", or "genome" (Genomiser) when REMM is installed
    remm_path: str = ""
    subcommand: str = "analyse"  # Exomiser 15.x; set to "" for 14.x and earlier
    java_opts: list[str] = field(default_factory=lambda: ["-Xmx12g"])


@dataclass
class FastVepConfig:
    enabled: bool = False
    binary: str = "fastvep"
    gff3: str = ""
    transcript_cache: str = ""  # a pre-built `fastvep cache`; lets runs read the data directory without writing to it
    sa_dir: str = ""
    acmg_config: str = ""
    functional_evidence: str = ""  # curator-approved PS3/BS3 rows
    check_stack_script: str = ""  # fastVEP's scripts/check_acmg_stack.py, run before each case
    keep_annotated_vcf: bool = False  # also write the whole annotated VCF (large for a genome)
    # The BED of regions the gnomAD frequencies were built for (`vprio-data gnomad` writes sources/targets.bed).
    # Outside them a missing frequency is not absence from gnomAD, so PM2 there is not counted.
    gnomad_regions: str = ""
    # Give fastVEP Exomiser's SpliceAI scores (Illumina's, all SNVs) for the variants Exomiser reports:
    # the shared SpliceAI database comes from gnomAD and has nothing for variants gnomAD has not seen.
    exomiser_spliceai: bool = True


@dataclass
class Config:
    assembly: str = "GRCh38"
    bcftools: str = "bcftools"
    reference_fasta: str = ""
    # HPO's genes_to_disease.txt and phenotype.hpoa (`vprio-data hpo`): OMIM's diseases and modes for the genes
    # ClinGen has not curated. Without them those genes have no known disease and their mode is unknown.
    hpo_annotations: str = ""
    exomiser: ExomiserConfig = field(default_factory=ExomiserConfig)
    fastvep: FastVepConfig = field(default_factory=FastVepConfig)
    prioritisation: Settings = field(default_factory=Settings)

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)


_PATH_KEYS = {"hpo_annotations", "gnomad_regions", "jar", "data_directory", "remm_path", "gff3", "transcript_cache", "sa_dir", "acmg_config", "functional_evidence", "check_stack_script", "reference_fasta", "binary", "java", "bcftools"}


def _resolve(base: Path, key: str, value: Any) -> Any:
    """Relative paths in the config are read from the config file's directory.

    A bare tool name ('java', 'fastvep') has no separator and is left for a PATH lookup.
    """
    if key not in _PATH_KEYS or not isinstance(value, str) or not value:
        return value
    p = Path(value).expanduser()
    if p.is_absolute() or os.sep not in value:
        return str(p)
    return str((base / p).resolve())


def _section(cls: type, data: dict, name: str, base: Path) -> Any:
    known = {f.name for f in fields(cls)}
    unknown = sorted(set(data) - known)
    if unknown:
        raise PipelineError(f"unknown key(s) in [{name}] of the config: {', '.join(unknown)}")
    return cls(**{k: _resolve(base, k, v) for k, v in data.items()})


def load_config(path: Path | None) -> Config:
    if path is None:
        return Config()
    try:
        data = tomllib.loads(Path(path).read_text())
    except (OSError, tomllib.TOMLDecodeError) as exc:
        raise PipelineError(f"cannot read config {path}: {exc}") from exc
    base = Path(path).resolve().parent
    general = data.pop("general", {})
    sections = {name: data.pop(name, {}) for name in ("exomiser", "fastvep", "prioritisation")}
    if data:
        raise PipelineError(f"unknown section(s) in the config: {', '.join(sorted(data))}")
    unknown = sorted(set(general) - {"assembly", "bcftools", "reference_fasta", "hpo_annotations"})
    if unknown:
        raise PipelineError(f"unknown key(s) in [general] of the config: {', '.join(unknown)}")
    cfg = Config(
        **{k: _resolve(base, k, v) for k, v in general.items()},
        exomiser=_section(ExomiserConfig, sections["exomiser"], "exomiser", base),
        fastvep=_section(FastVepConfig, sections["fastvep"], "fastvep", base),
        prioritisation=_section(Settings, sections["prioritisation"], "prioritisation", base),
    )
    if cfg.assembly not in ("GRCh38", "GRCh37"):
        raise PipelineError(f"assembly must be GRCh38 or GRCh37, not {cfg.assembly!r}")
    if cfg.exomiser.preset not in ("exome", "genome"):
        raise PipelineError(f"[exomiser] preset must be 'exome' or 'genome', not {cfg.exomiser.preset!r}")
    if cfg.prioritisation.gene_list_mode not in ("boost", "filter"):
        raise PipelineError("[prioritisation] gene_list_mode must be 'boost' or 'filter'")
    return cfg
