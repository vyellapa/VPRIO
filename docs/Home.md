# vprio

vprio turns a genotyped VCF (singleton, trio or family) into a ranked, annotated list of candidate
variants, for a clinical scientist and their interpretation tool. It combines:

- **Exomiser 15.1.0** for phenotype-driven ranking, when HPO terms are given
- **fastVEP 0.6.2** for ACMG/AMP classification with the ClinGen SVI recommendations
- **inheritance checks**: de novo, inherited from which parent, homozygous, compound heterozygous,
  X-linked hemizygous and mitochondrial
- **gene lists**, as support or as a filter

Everything runs from one container image, `vyellapa/vprio`. The reference data is built once into a folder
that you mount. A case run needs no network access: with networking switched off, a fastVEP run gave the
same output as a networked one. Exomiser has not yet been tested offline.

## Pages

1. [Installation](Installation.md): Docker, Apptainer or Singularity on HPC, or from source
2. [Reference data](Reference-data.md): building and refreshing `/data` with `vprio-data`
3. [Running a case](Running-a-case.md): inputs, commands, and how singletons and trios differ
4. [Outputs](Outputs.md): `annotated_variants.tsv`, the report, the tiers
5. [Configuration](Configuration.md): every setting in the TOML config
6. [Troubleshooting](Troubleshooting.md): common errors and what they mean

## Quick start

```bash
# 1. Build the reference data, once per machine. Resumable: run it again after a stop.
docker run --rm -v /srv/vprio-data:/data vyellapa/vprio:0.1.2 vprio-data all

# 2. Check that every tool and data source answers
docker run --rm -v /srv/vprio-data:/data:ro vyellapa/vprio:0.1.2 vprio check

# 3. Run a case: the VCF, PED and HPO file are in the current folder
docker run --rm -v /srv/vprio-data:/data:ro -v "$PWD":/case vyellapa/vprio:0.1.2 \
  vprio run --vcf /case/trio.vcf.gz --ped /case/family.ped --hpo-file /case/hpo.txt --out /case/results
```

Then import `results/annotated_variants.tsv` into your interpretation tool, or open `results/report.html`.

## Status

vprio is at version 0.1.2 and has not been validated on solved cases.

- **Tested:** 29 automated tests, covering real fastVEP output and a synthetic trio. vprio has also run end
  to end in the container on a real GRCh38 singleton, with fastVEP and part of its reference data.
- **Not yet run:** Exomiser with its full data, and the `exomiser`, `revel` and `gnomad` data components.
- **Before clinical use:** validate it under the laboratory's quality system (CAP/CLIA or ISO 15189), and
  pin the image by digest.

vprio is a prioritisation aid for review by a clinical scientist, not a diagnostic report.
