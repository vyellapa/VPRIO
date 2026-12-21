# Reference data

The tools read their reference data from one folder, mounted at `/data`. `vprio-data` builds it, once per
machine. Each component skips what is already built, so a stopped run resumes when you run it again. Every
source, and what it was built from, is appended to `/data/MANIFEST.tsv`. Keep that file with your
validation record.

```bash
docker run --rm -v /srv/vprio-data:/data vyellapa/vprio:0.1.5 vprio-data all
docker run --rm vyellapa/vprio:0.1.5 vprio-data --help
```

## Components

| Component | What | Disk | Tested |
| --- | --- | --- | --- |
| `reference` | Ensembl 115 GRCh38 FASTA (bgzipped, indexed), GFF3 gene models, fastVEP transcript cache | about 1.2 GB | yes |
| `exomiser` | Exomiser data release 2512, genome and phenotype | 37 GB download, about twice that while unzipping | no |
| `clinvar` | ClinVar, allele level (NCBI release, MD5-checked) | 0.2 GB download | yes |
| `clinvar_protein` | ClinVar protein and splice index, from `variant_summary` | 0.4 GB download | yes |
| `gnomad_genes` | gnomAD v4.1 gene constraint | 0.1 GB download | yes |
| `clingen` | ClinGen gene-disease validity | 1 MB | yes |
| `hpo` | HPO's OMIM gene-disease links (`genes_to_disease.txt`) and disease inheritance (`phenotype.hpoa`), for the genes ClinGen has not curated | about 40 MB | yes |
| `repeatmasker` | UCSC RepeatMasker intervals, for BP3 | 0.2 GB download | yes |
| `revel` | REVEL v1.3, for missense PP3/BP4 | 0.7 GB download, 6.5 GB while building | no |
| `gnomad` | gnomAD v4.1 frequencies, SpliceAI and PhyloP, fetched for exons ± 50 bp only | a few GB; hours, bound by the network | no |
| `check` | fastVEP's own probe that every source answers | | |

Two names build groups of components:
- `fastvep` builds `clinvar clinvar_protein gnomad_genes clingen repeatmasker revel gnomad`.
- `all` builds `reference exomiser fastvep hpo check`.

When several components are named, one that fails (a server outage, say) is reported and the rest still
run. The last line names the ones that failed, and the exit status is non-zero. Run `vprio-data` again with
just those names once the cause is fixed.

The SpliceAI and PhyloP databases come from gnomAD, so they have nothing for variants gnomAD has not seen.
For SNVs that Exomiser reports, vprio fills that gap from Exomiser's data at run time (see Outputs).

Without the `gnomad` and `revel` components, fastVEP still classifies, but most calls come out VUS, and the
report opens with a warning banner.

A VEP cache cannot replace the `gnomad` component. fastVEP's frequency criteria (BA1, BS1, BS2, PM2) need
allele numbers, homozygote counts and filters, and a VEP cache stores frequencies only.

## Settings

Set these as environment variables, with `docker run -e NAME=value`:

| Variable | Effect |
| --- | --- |
| `CLINVAR_VCF` | Build ClinVar from an NCBI ClinVar VCF you already keep, instead of downloading it. The file must carry NCBI's `AF_EXAC` field, and is checked against its `.md5` when one sits beside it |
| `CLINGEN_CSV` | Build ClinGen gene-disease validity from a CSV export saved from search.clinicalgenome.org/kb/gene-validity, instead of downloading it. Use this when ClinGen's download server is down |
| `CLINVAR_VCF_URL` | Download a dated weekly ClinVar file instead of the current one, to pin ClinVar |
| `REGIONS` | A BED file to fetch gnomAD for, instead of exons ± 50 bp. A smaller set is faster, but positions outside it read as absent from gnomAD |
| `PAD` | Padding around exons for the gnomAD fetch (default 50) |
| `CHROMS` | Chromosomes to fetch gnomAD for (default 1–22, X and Y) |
| `GNOMAD_RELEASE` | `exomes` (default), `joint` or `genomes`. `joint` is recommended: it adds gnomAD's genomes to the exomes, so a variant the exomes lack or filtered still gets a frequency. SpliceAI and PhyloP always come from the exomes, because the joint release carries neither |
| `ENSEMBL_RELEASE`, `EXOMISER_DATA_VERSION`, `HPO_RELEASE` | Pinned releases (115, 2512 and v2026-12-09, a tag of github.com/obophenotype/human-phenotype-ontology) |
| `JOBS` | Parallel downloads and builds (default 4) |
| `KEEP_SOURCES=1` | Keep the downloaded files after building |

`vprio-data --data-dir DIR` builds into a folder other than `/data`.

### Switching gnomAD frequencies to the joint release

The builder skips a chromosome whose `gnomad_chr<N>.osa2` already exists, so move the exome files aside
first and keep them until the joint build is checked. SpliceAI and PhyloP are already built and are kept.

```bash
mkdir -p /srv/vprio-data/fastvep/gnomad_exomes_backup
mv /srv/vprio-data/fastvep/sa/gnomad_chr*.osa2* /srv/vprio-data/fastvep/gnomad_exomes_backup/
docker run --rm -e GNOMAD_RELEASE=joint -v /srv/vprio-data:/data vyellapa/vprio:0.1.5 vprio-data gnomad
docker run --rm -v /srv/vprio-data:/data:ro vyellapa/vprio:0.1.5 vprio check
```

To try it on a few chromosomes first, move only those files and add `-e CHROMS="8 11 17"`.

For example, to build ClinVar from a dated file you already keep:

```bash
docker run --rm -v /srv/vprio-data:/data -v /path/to/refs:/refs:ro \
  -e CLINVAR_VCF=/refs/clinvar_20261129.vcf.gz \
  vyellapa/vprio:0.1.5 vprio-data clinvar
```

## Refreshing ClinVar

ClinVar changes weekly. To refresh it, delete the two built ClinVar files, then build them again:

```bash
rm /srv/vprio-data/fastvep/sa/clinvar.osa2 /srv/vprio-data/fastvep/sa/clinvar_protein.oga
docker run --rm -v /srv/vprio-data:/data vyellapa/vprio:0.1.5 vprio-data clinvar clinvar_protein check
```

For clinical work, treat each refresh as a change: re-run your validation cases before using it.
