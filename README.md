# vprio: rare-disease variant prioritisation

`vprio` takes a genotyped VCF (singleton, trio or family) and, optionally, HPO terms, gene lists and a
pedigree, and writes a tiered list of candidate diagnoses for a clinical scientist to review.

It runs in five stages:

1. **Normalise** with bcftools: the family's samples, multi-allelic records split, indels left-aligned.
2. **Rank by phenotype** with [Exomiser](https://exomiser.readthedocs.io/) 15.x, when HPO terms are given.
3. **Classify** with fastVEP (`annotate --acmg`), the ACMG classification of record. Its output is
   streamed, so a genome is never held in memory: only variants the proband carries, that pass
   filters, are rare, and could matter are kept.
4. **Prioritise**: test each gene's variants against its modes of inheritance, then tier them.
5. **Report**: TSV, JSON, HTML and a provenance manifest.

Not here yet: literature evidence (functional studies, case reports, segregation), and SV/CNV,
repeat-expansion and mtDNA-heteroplasmy analysis.

It needs Python 3.11+ and nothing else from PyPI. The external tools are optional, as listed below.

**Documentation:** the [wiki](https://github.com/vyellapa/VPRIO/wiki) covers installation, reference data,
running a case, outputs, configuration and troubleshooting. Its pages are kept in [`docs/`](docs/Home.md).

## Quick start

```bash
pip install -e .                       # or run in place with: python3 -m vprio ...
cp config.example.toml config.toml     # then edit the paths
vprio check --config config.toml       # tests every tool and data path

vprio run --config config.toml \
  --vcf trio.vcf.gz --ped family.ped \
  --hpo HP:0001250,HP:0001263 \
  --gene-list epilepsy=epilepsy_panel.tsv \
  --out results/case01
```

Open `results/case01/report.html`.

## Docker

The image `vyellapa/vprio` holds the code and the tools, and nothing else: vprio, Exomiser 15.1.0's
command line, fastVEP v0.6.2, bcftools, samtools, Java 21 and Python 3. Reference data lives in a folder
you mount at `/data`, which the image's `vprio-data` command builds. Case files and results live in
another mounted folder, so nothing patient-derived ever becomes part of an image.

Published for linux/amd64 and linux/arm64. Clinical runs should pin a digest
(`vyellapa/vprio@sha256:...`), because a tag can be moved and a digest cannot.

| Version | Digest | Changes |
| --- | --- | --- |
| 0.1.6 | `sha256:8a61bfcdd9633e29a22d2270ecf46ba5c9afa050a9844d2aeccd6b5bae3e2bdc` | OMIM's diseases and modes (from HPO's annotation files, `vprio-data hpo`) for the genes ClinGen has not curated: they now have a known disease, and a gene's mode is never taken from Exomiser or fastVEP; ClinVar's compound wordings (`.../Pathogenic, low penetrance`, `&risk factor`) read correctly |
| 0.1.5 | `sha256:71851a751872691aeea7b3a21ec9d4ea81b9d2f3851a0483d0ac12dab8a63784` | PM2 not counted outside gnomAD's regions; PS2/PM6 only for trusted de novo calls with a predicted effect (GATK PossibleDeNovo read); gene modes from OMIM/ClinGen and gene lists before Exomiser's; Exomiser's top-N tiers only what Exomiser reported; P/LP calls Exomiser removed held at tier 2 unless ClinVar backs them (2+ stars); BED gene lists |
| 0.1.4 | `sha256:6446334ceb98f169c94df8fe83728f112dc56cb18646c8de9492f599e7ff1de8` | a P/LP call ClinVar classifies benign with 2+ review stars is held at tier 3 and flagged (`clinvar_benign_stars_min`); a P/LP call Exomiser ran on but did not report is flagged, and Exomiser's columns say `not reported` instead of staying empty; docs recommend gnomAD's joint release |
| 0.1.3 | `sha256:e880123194c23a820eba8cf81ae19b6a8c4759888edef53739df08299755a2ac` | contigs renamed to the reference's before normalising (`M`/`chrM` to `MT`, `chr1` to `1`), so DRAGEN-style VCFs no longer stop bcftools; records on contigs the reference lacks are left out with a warning; a clear error for a VCF without `##contig` lines |
| 0.1.2 | `sha256:cb3d847053f1b5e378884cd4521f0352b1492d4311007f64144feb89fa0d6c76` | fastVEP gets Exomiser's SpliceAI scores for SNVs gnomAD has not seen; Exomiser's ACMG call and SpliceAI score as columns; gene-list tables honour a confidence column; `vprio-data` goes on past a failed component; `CLINGEN_CSV`; `vprio check` names the missing sources |
| 0.1.1 | `sha256:3ca722c6869b129e9b597ad7b5d8b393608c7d5206f5d8d645299320f62274fc` | `annotated_variants.tsv`; HPO text files read every ID on a line; `CLINVAR_VCF` for a local ClinVar file; fastVEP transcript cache, so `/data` can be read-only; a warning banner when fastVEP's data is incomplete |
| 0.1.0 | `sha256:982feed12f6c6cd390eb10f63eb5d47b181e6a5eb5b2ffdbc2881134b390a5aa` | First release |

```bash
docker pull vyellapa/vprio:0.1.6

# 1. Build the reference data, once per machine. Resumable: run it again after a stop.
docker run --rm -v /srv/vprio-data:/data vyellapa/vprio:0.1.6 vprio-data all

# 2. Check that every tool and data source answers.
docker run --rm -v /srv/vprio-data:/data:ro vyellapa/vprio:0.1.6 vprio check

# 3. Run a case: inputs in the current folder, results written beside them.
docker run --rm -v /srv/vprio-data:/data:ro -v "$PWD":/case vyellapa/vprio:0.1.6 \
  vprio run --vcf /case/trio.vcf.gz --ped /case/family.ped --hpo-file /case/hpo.txt \
  --gene-list /case/panel.tsv --out /case/results
```

`vprio-data` builds one component at a time (`vprio-data --help` lists them). Every source and
version is recorded in `/data/MANIFEST.tsv`:

| Component | Disk | Notes |
| --- | --- | --- |
| `reference` | ~1.2 GB | Ensembl 115 GRCh38 FASTA (bgzipped, indexed), GFF3, fastVEP transcript cache |
| `exomiser` | 37 GB download, about twice that while unzipping | Exomiser data release 2512 (genome + phenotype) |
| `clinvar`, `clinvar_protein`, `gnomad_genes`, `clingen`, `repeatmasker` | under 1 GB built | Small downloads |
| `hpo` | ~40 MB | HPO's OMIM gene-disease links and inheritance (release v2026-12-09), for the genes ClinGen has not curated |
| `revel` | 6.5 GB while building | REVEL v1.3, for missense PP3/BP4 |
| `gnomad` | a few GB | gnomAD v4.1 frequencies, SpliceAI and PhyloP, fetched only for exons ± 50 bp. Bound by the network: expect hours |
| `check` | | fastVEP's probe that every source answers |

- **Reusing files you already keep:** mount their folder and point `vprio-data` at them.
  - `CLINVAR_VCF=/refs/clinvar_20261129.vcf.gz` builds ClinVar from your dated NCBI file instead of downloading. The file is still checked for NCBI's `AF_EXAC` field.
  - `REGIONS=/refs/mane_cds_splice_pad20.bed` limits the gnomAD fetch to your regions. It is faster, but positions outside the regions read as absent from gnomAD.
  - A VEP cache is not a substitute for the `gnomad` step: fastVEP's frequency criteria need allele numbers, homozygote counts and filters, and the cache holds frequencies only.
- **HPC clusters (Apptainer/Singularity):** pull the same image with `apptainer pull vprio.sif docker://vyellapa/vprio:0.1.6`. Then `apptainer run --bind /path/vprio-data:/data,"$PWD":/case vprio.sif vprio run --vcf /case/...`. Use `run`, not `exec`, so the image's entrypoint applies `VPRIO_EXTRA_CA`.
- **Linux file ownership:** add `--user "$(id -u):$(id -g)"` so `/data` and the results belong to you.
- **Memory:** Exomiser is given 12 GB (`java_opts`), so allow Docker at least that.
- **Pinned versions:** Exomiser 15.1.0 with data 2512, fastVEP v0.6.2, Ensembl 115 and gnomAD v4.1. ClinVar is whatever is current when you build; set `CLINVAR_VCF_URL` to a dated weekly file to pin it.
- **Your own settings:** put them in a TOML (see `config.example.toml`), mount it, and pass `--config`.
- **Rebuilding the image:** use `docker build -t vprio .`. The `.dockerignore` is an allowlist, so VCFs, results and data in this folder never reach the build.
- **Behind a TLS-inspecting proxy** (common on institutional networks), a container cannot verify some download hosts. Supply the proxy's root certificate; neither route stores it in the image:
  - building: `docker build --secret id=extra_ca,src=root-ca.pem -t vprio .` (only the download stage uses it)
  - running: add `-v /path/root-ca.pem:/certs/root-ca.pem:ro -e VPRIO_EXTRA_CA=/certs/root-ca.pem`

## Inputs

| Option | What | Notes |
| --- | --- | --- |
| `--vcf` | Genotyped VCF, plain or bgzipped | Required. GRCh38 by default (`assembly` in the config) |
| `--ped` | PED file | Gives the proband, parents, sexes and affected status |
| `--proband`, `--mother`, `--father`, `--sex` | Sample IDs, when there is no PED | Parents named this way are taken as unaffected |
| `--hpo`, `--hpo-file`, `--phenopacket` | HPO terms | Without them Exomiser is skipped and nothing is ranked by phenotype |
| `--gene-list [NAME=]FILE` | Gene lists (repeatable) | One symbol or Ensembl ID per line; a TSV/CSV with a `gene`/`gene_symbol`/`symbol` column (optional `inheritance` and confidence columns); a BED with the symbol in the name column; or PanelApp-style JSON. Genes below green are left out when a confidence is given |
| `--gene-list-mode` | `boost` (default) or `filter` | Boost: being on a list counts as support. Filter: only listed genes are reported |
| `--regions BED` | Restrict the analysis to regions | |
| `--exomiser-tsv`, `--fastvep-vcf` | Existing outputs | Re-prioritise without re-running a tool |

An HPO text file (`--hpo-file`) holds one ID per line, optionally followed by a label.
Several IDs on one line are all read, `HP_0001250` is read as `HP:0001250`, and `#` starts a comment.
A line with no valid ID stops the run with its line number, so a mistyped term is never dropped silently.

```text
# patient phenotype
HP:0001250	Seizure
HP:0001263	Global developmental delay
```

## Outputs

| File | Content |
| --- | --- |
| `annotated_variants.tsv` | **The list for an interpretation tool.** One row per candidate variant and gene, in priority order, tiered findings first. Candidates are carried by the proband, pass filters, are Exomiser-ranked or rare, and are P/LP, protein-altering, splice-affecting or at least 2 ACMG points (never B/LB). Columns: chrom/pos/ref/alt as in the analysed VCF, transcript, HGVS, consequence, zygosity, transmission, genotypes, gnomAD, ClinVar, ACMG class/points/criteria, gene inheritance, how the genotype fits it (or why not), disease, Exomiser scores, gene lists, tier, rank and reason |
| `report.html` | The case, each tier as a table, possible missed second hits, run statistics |
| `prioritised_variants.tsv` | One row per variant; the two variants of a compound heterozygote share a rank |
| `prioritised_variants.json` | One object per finding, with every criterion |
| `second_hit_flags.tsv` | A single P/LP allele in a recessive gene with phenotype or gene-list support |
| `run_manifest.json` | Command, config, input checksums, tool versions, stage timings, statistics |
| `logs/`, `work/` | Each tool's log; Exomiser's job files and outputs; the normalised VCF |

## How variants are tiered

A **finding** is a gene, a mode of inheritance, and the variants whose genotypes fit it.
- **AD/XLD:** de novo, or inherited from an affected parent. A variant inherited from an unaffected parent does not fit.
- **AR:** homozygous, or two heterozygous variants not on the same allele (phase from the parents or from phased genotypes).
- **XLR in a male:** hemizygous.
- **MT:** any call.

A gene's modes come from ClinGen's curations (Moderate or stronger, through fastVEP's annotation) and from gene lists. When those name none, they come from OMIM's diseases for the gene, read from HPO's annotation files (`hpo_annotations`, built by `vprio-data hpo`), and then from ClinGen's Limited, Disputed and Refuted curations. The modes Exomiser and fastVEP tested a variant under are never used: Exomiser tests every mode, so its mode is not the gene's. If no mode is known, every mode is tried and the finding is flagged. A gene has a known disease when ClinGen, OMIM (through HPO's files) or Exomiser names one.

| Tier | Rule |
| --- | --- |
| 1 | Every variant P/LP (fastVEP), the genotype fits, and supported by phenotype (Exomiser gene phenotype score ≥ 0.6) or a gene list. A P/LP call Exomiser removed is held at tier 2 unless ClinVar calls it P/LP with 2+ review stars |
| 2 | P/LP that fits but lacks support, in a gene with a known disease; a P/LP + VUS compound het with support; a trusted de novo VUS in a dominant gene with a predicted effect (HIGH or MODERATE impact, a canonical or 5th-base splice change, or PP3), with support, or with ≥ 3 ACMG points in a gene with a known disease; a VUS with ≥ 3 points and support |
| 3 | A fitting variant Exomiser reported in one of its top 10 genes; P/LP without support in a gene with no known disease; a P/LP + VUS compound het without support; a VUS with a predicted effect in a listed gene |

Within a tier, findings sort by:
1. Phenotype score.
2. Gene-list membership.
3. ACMG points.
4. Exomiser rank.

Every row states its reason, for example `P/VUS; compound heterozygous; one from each parent; on gene list renal`.

Rarity uses gnomAD popmax over AFR, AMR, EAS, NFE and SAS: ≤ 0.1% for dominant calls, ≤ 1% otherwise.

fastVEP's class is the classification of record. Exomiser's own ACMG call is kept in the JSON for QA only, because it counts ClinVar assertions (PP5) alongside the evidence behind them.

Without fastVEP, candidates come from Exomiser alone and every class reads `not run`.

## Tests

```bash
python3 -m unittest discover -s tests -t .
```

There are 64 tests:
- Real fastVEP output (`tests/data/fastvep_benchmark_excerpt.vcf`, two records copied from fastVEP's ACMG benchmark, Apache-2.0).
- A synthetic trio (`tests/fixtures.py`) covering:
  - a de novo variant, a hemizygous X-linked variant, a homozygous variant, a compound heterozygote in trans and a single P allele in a recessive gene
  - variants inherited from an unaffected parent, too common, failing FILTER, likely benign, or not carried by the proband
  - an mtDNA variant and an SV
- Command construction for both tools, with stand-in executables so the Exomiser job files and fastVEP streaming run end to end.
- bcftools normalisation, when bcftools is installed, including a VCF that names contigs `chr1` and `chrM` against a reference that says `1` and `MT`, with a decoy contig left out.
- HPO text files: labels before or after the ID, several IDs on a line, `HP_` IDs, and a line with no ID refused.
- Exomiser's SpliceAI scores reaching fastVEP: SNVs only, written in SpliceAI's layout, in a per-case directory that leaves the shared one untouched.
- Gene-list tables with a confidence column (numbers or PanelApp's colours).
- `vprio check` naming the sources fastVEP's probe found missing.
- De novo calls and PM2: a trusted coding de novo VUS reaches tier 2, an intronic one does not; a thin parent or GATK's PossibleDeNovo not calling it puts the call in doubt and PS2/PM6 stop counting; PM2 outside gnomAD's regions is not counted, without changing fastVEP's class; GATK's `hiConfDeNovo`/`loConfDeNovo` read from the annotated VCF; BED gene lists.
- ClinVar review stars read from fastVEP's annotation, including compound wordings (`Pathogenic/Likely pathogenic/Pathogenic, low penetrance`, `Benign&risk factor`); a P/LP call ClinVar calls benign with two stars held at tier 3, with one star left alone; a P/LP call Exomiser ran on but did not report flagged and shown as `not reported`, and left empty when Exomiser did not run.
- OMIM's diseases and modes from HPO's files: Mendelian links only (no susceptibility, Orphanet or somatic-only entries); ClinGen leads where it has a curation; an OMIM-recessive gene's single null allele is a carrier however Exomiser reported it; an OMIM disease counts as a known disease.

## Status and what to check on the first real run

- **fastVEP 0.6.2 has run for real in the container.** The case was a 507-variant GRCh38 singleton, with `/data` mounted read-only and part of the reference data. That part covered the FASTA, gene models, ClinVar, the ClinVar protein index, gnomAD constraint, ClinGen and RepeatMasker. Every call was VUS, as expected without gnomAD, REVEL, SpliceAI and PhyloP, and the report's warning banner said so. Build the full set with `vprio-data all` before real use.
- **Exomiser's SpliceAI scores reach fastVEP's classification (0.1.2).** This was tested in the container with fastVEP 0.6.2 on a synthetic intron +5 SNV in CFTR. With an Exomiser SpliceAI score of 0.62, fastVEP's splice PP3 fired. With the pass-through off it did not. When a gnomAD-style database also scored the variant (0.05), Exomiser's score was used, and without the pass-through the low score gave BP4.
- **ClinVar and Exomiser disagreements are flagged (0.1.4).** On a real targeted-panel case, three homozygous 1-bp duplications reached tier 1 as LP (PVS1 plus PM2) although ClinVar classifies each Benign/Likely benign with multiple submitters and Exomiser's frequency filter had removed them. fastVEP's exome-only gnomAD data had no frequency for them. 0.1.4 holds such calls at tier 3 with a flag, and the docs recommend building gnomAD from the joint release.
- **Apparent de novo noise is kept out of tier 2 (0.1.5).** On real whole-genome trios, 0.1.4 put tens of thousands of VUS per genome in tier 2: intronic and flanking child-only calls, mostly genotyping errors, scored PM6 or PS2 plus PM2 because gnomAD's frequencies were built for exons only. 0.1.5 counts PS2/PM6 only for a trusted call with a predicted effect (HIGH or MODERATE impact, a canonical or 5th-base splice change, or PP3), and does not count PM2 outside gnomAD's regions. A homozygous call neither parent carries is not a trusted de novo, PVS1 on a non-coding transcript is not counted, and a P/LP call resting on criteria not counted is tiered by the points that remain. Also in 0.1.5: a gene's mode of inheritance comes from OMIM/ClinGen (Moderate or stronger) and gene lists, and only otherwise from weaker ClinGen curations or the modes Exomiser reported it in (Exomiser tests every mode, which had made carriers of recessive alleles dominant findings); PS2/PM6 are not counted for an inherited variant; Exomiser's top-N rule tiers only variants Exomiser reported; in a gene with no known disease and no support, a de novo VUS is not tier 2 and a P/LP call is tier 3; a listed gene's splice-region change needs PP3 for tier 3; and a P/LP call Exomiser removed is held at tier 2 unless ClinVar backs it with 2+ stars.
- **Genes ClinGen has not curated get OMIM's diseases and modes (0.1.6).** ClinGen curates about 3,100 genes; OMIM links about 4,900 to Mendelian diseases, so about 2,000 disease genes looked disease-free to 0.1.5. Their P/LP calls without support were held at tier 3 ("no known disease"), and their mode fell back to the one Exomiser tested, which made carriers in recessive genes such as SLC12A3, CYP21A2 and GALT dominant findings. 0.1.6 reads OMIM's links and inheritance from HPO's free annotation files, after ClinGen and before ClinGen's weak curations, and no longer reads a gene's mode from Exomiser or fastVEP. ClinVar's compound wordings (`Pathogenic/Likely pathogenic/Pathogenic, low penetrance`, as for TP53 p.R337H, or `Benign&risk factor`) are now read as P/LP or benign.
- **DRAGEN-style contig names are handled (0.1.3).** A whole-genome VCF that names the mitochondrion `M` stopped 0.1.2's normalisation against the Ensembl reference (`MT`) on a real cluster run. 0.1.3 renames the contigs first. It was tested in the container, on both architectures, with a synthetic VCF using `chr1`…`chrM` and two decoy contigs: the records came out as `1`…`MT`, and the decoys were left out with a warning.
- **Exomiser 15.1.0 has not run with real data yet.** Its 37 GB data release was not downloaded on the development laptop. The job files mirror Exomiser's own examples (`pfeiffer-phenopacket.yml`, `pfeiffer-family.yml`, `output-options.yml`). Every flag vprio passes was checked against 15.1.0's `analyse --help`. On the first real case, check that `logs/exomiser.log` is clean.
- **Exomiser and fastVEP variants are joined on chrom-pos-ref-alt after trimming shared bases.** `exomiser_variants_not_annotated` in the run statistics counts Exomiser variants with no fastVEP match. If it is large, the two tools represent some alleles differently.
- **Thresholds are starting values.** Set them on your own solved cases.
- **Clinical use:**
  - Validate under the lab's quality system (CAP/CLIA or ISO 15189) before reporting.
  - Pin the image by digest, not by tag.
  - Keep `/data/MANIFEST.tsv` with the validation record. It names every data release the results depend on.

This is a prioritisation aid for review by a clinical scientist, not a diagnostic report.

## Third-party software

The image bundles these, each under its own licence:

| Software | Licence | Source |
| --- | --- | --- |
| Exomiser 15.1.0 command line | AGPL-3.0 | https://github.com/exomiser/Exomiser/tree/15.1.0 |
| fastVEP v0.6.2 | Apache-2.0 (`/opt/fastvep/LICENSE.md` in the image) | https://github.com/Huang-lab/fastVEP/tree/v0.6.2 |
| Eclipse Temurin 21 (Java runtime) | GPL-2.0 with Classpath Exception | https://adoptium.net |
| Ubuntu 24.04 packages: bcftools, samtools, tabix, Python 3.12 | See `/usr/share/doc/<package>/copyright` in the image | https://packages.ubuntu.com |
