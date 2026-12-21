# Running a case

Mount the reference data read-only at `/data`, and the folder holding the case's files at `/case`. Results
are written to the folder named by `--out`.

```bash
docker run --rm -v /srv/vprio-data:/data:ro -v "$PWD":/case vyellapa/vprio:0.1.6 \
  vprio run --vcf /case/trio.vcf.gz --ped /case/family.ped --hpo-file /case/hpo.txt --out /case/results
```

## Case inputs

| Option | What |
| --- | --- |
| `--vcf` | Genotyped VCF, plain or bgzipped. GRCh38 by default (`assembly` in the config). Required |
| `--ped` | PED file for a family VCF: family, sample, father, mother, sex (1 male, 2 female), phenotype (2 affected, 1 unaffected) |
| `--proband` | Proband sample ID. Default: the affected individual in the PED whose parents are both in the VCF, or the only sample |
| `--mother`, `--father`, `--sex` | When there is no PED: the parents' sample IDs, and the proband's sex (`male` or `female`). Parents named this way are taken as unaffected |
| `--hpo-file` | Text file of HPO terms (format below). Repeatable |
| `--hpo` | HPO terms, comma-separated: `--hpo HP:0001250,HP:0001263`. Repeatable |
| `--phenopacket` | Read the HPO terms from a phenopacket (JSON) |
| `--gene-list [NAME=]FILE` | Gene list (format below). Repeatable. Without `NAME=`, the file name is the list's name |
| `--regions BED` | Restrict the analysis to these regions |

## Run options

| Option | What |
| --- | --- |
| `--out` | Output folder (default `vprio_out`) |
| `--config` | Your own TOML config (see [Configuration](Configuration.md)). The image has one built in |
| `--gene-list-mode` | `boost` (default): being on a list counts as support. `filter`: report listed genes only |
| `--top-n`, `--pheno-score-min` | Override the config's thresholds for this run |
| `--skip-exomiser`, `--skip-fastvep` | Leave a tool out of this run |
| `--exomiser-tsv`, `--fastvep-vcf` | Use existing tool outputs instead of running the tools (see below) |
| `--no-normalise` | Give the VCF to the tools as it is |
| `-v`, `--verbose` | More detail in the log |

Exomiser runs only when the case has HPO terms. Without them, nothing is ranked by phenotype, and fastVEP's
classification, the inheritance checks and any gene lists decide the tiers.

Before the tools run, vprio normalises the VCF with bcftools. It keeps the case's samples and the records
where they carry an ALT allele, and removes earlier INFO annotations (a VEP `CSQ`, say) apart from the SV
fields. When the config names a reference FASTA, it renames the VCF's contigs to the reference's (`chr1`
to `1`, `M` or `chrM` to `MT` for the Ensembl reference) and leaves out records on contigs the reference
does not have, such as decoys, with a warning. It then splits multi-allelic records and left-aligns indels.

### HPO text file

One HPO ID per line. A label after the ID is optional, and `#` starts a comment:

```text
# patient phenotype
HP:0001250	Seizure
HP:0001263
```

Several IDs on one line are all read, and `HP_0001250` is read as `HP:0001250`. A line with no valid ID stops
the run and names its line number, so a mistyped term is never skipped silently.

### Gene lists

Any of these forms:
- one HGNC symbol or Ensembl gene ID (`ENSG…`) per line
- a BED (chrom, start, end, symbol; any Ensembl gene ID column is read too)
- a TSV or CSV with a header row. The gene column may be called `gene`, `gene_symbol`, `symbol`,
  `hgnc_symbol`, `gene symbol` or `entity_name`. An optional inheritance column may be called
  `mode_of_inheritance`, `model_of_inheritance`, `inheritance` or `moi`. An optional confidence column may
  be called `confidence_level`, `confidence` or `gel_status` (PanelApp's TSV export), with numbers or the
  words green, amber and red
- PanelApp-style JSON (`{"genes": [...]}`)

Genes below green (confidence 3, `panel_min_confidence`) are left out, in JSON lists and in tables with a
confidence column. A gene with a blank confidence is kept. A table without a confidence column is used
whole.

## Examples

```bash
# Singleton with HPO terms
vprio run --vcf /case/sample.vcf.gz --hpo-file /case/hpo.txt --out /case/results

# Trio without a PED file
vprio run --vcf /case/trio.vcf.gz --proband CHILD --mother MUM --father DAD --sex female \
  --hpo-file /case/hpo.txt --out /case/results

# Trio, reporting only genes on an epilepsy panel
vprio run --vcf /case/trio.vcf.gz --ped /case/family.ped --gene-list epilepsy=/case/panel.tsv \
  --gene-list-mode filter --out /case/results
```

In the image, each command runs as `docker run ... vyellapa/vprio:0.1.6 vprio run ...`.

## Singletons and trios

| Inheritance | Singleton | Trio |
| --- | --- | --- |
| De novo | Cannot be detected | Detected. In doubt (flagged, PS2/PM6 not counted) when a parent's read depth is below 10, or when the VCF carries GATK's PossibleDeNovo annotation and it does not call the variant high confidence. Only a de novo VUS with a predicted effect (HIGH or MODERATE impact, a canonical or 5th-base splice change, or PP3) can reach tier 2 |
| Dominant | Fits | Does not fit when inherited from an unaffected parent. Flagged when the parent's affected status is unknown |
| Compound heterozygous | Fits, flagged "phase unknown" unless phased genotypes in the VCF settle it | Fits when the variants came one from each parent. Does not fit when both came from the same parent. Flagged "phase unknown" when one is de novo |
| Homozygous | Fits | Does not fit when an unaffected parent is also homozygous. Flagged when a parent is not a carrier: check for a deletion or uniparental disomy |
| X-linked recessive (hemizygous) | Fits | Does not fit when the allele is seen only in the father |
| Mitochondrial | Fits; heteroplasmy is not assessed | Notes whether the mother carries it |

## Resources and network

- **Memory:** Exomiser is given 12 GB of Java heap (`java_opts` in the config), so allow the container more
  than that.
- **Network:** a case run reads only the mounted data. Add `--network none` to `docker run` to enforce it.
  This has been tested with fastVEP, not yet with Exomiser.

## Re-using tool outputs

`--exomiser-tsv` (an Exomiser `variants.tsv`) and `--fastvep-vcf` (a `fastvep annotate --acmg` VCF)
re-prioritise from existing outputs without re-running the tools. Add `--no-normalise` when the VCF is
already split and left-aligned.
