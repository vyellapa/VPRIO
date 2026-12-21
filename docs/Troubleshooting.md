# Troubleshooting

### Every call is VUS, and the report shows a red warning banner

fastVEP ran without some of its reference sources, and the banner names them. Build the missing components
(`vprio-data fastvep`), then run `vprio check`. With `check_stack_script` set in the config, as it is in the
image, a run stops before it starts when a source is missing.

### `curl: (60)`, or "failed to verify the legitimacy of the server", inside the container

The network inspects TLS and re-signs traffic with its own root certificate, which the container does not
trust. Give the container that certificate. It is a public certificate, not a secret, and this route does
not store it in the image:

```bash
docker run --rm -v /path/root-ca.pem:/certs/root-ca.pem:ro -e VPRIO_EXTRA_CA=/certs/root-ca.pem \
  -v /srv/vprio-data:/data vyellapa/vprio:0.1.5 vprio-data all
```

When building the image, pass it as a build secret: `docker build --secret id=extra_ca,src=root-ca.pem .`

### The `clingen` component fails with `curl: (35)`, an empty reply or HTTP 500

ClinGen's export server has outages while the rest of its site works. Try later, or open
https://search.clinicalgenome.org/kb/gene-validity, download the CSV, and build from it:

```bash
docker run --rm -v /srv/vprio-data:/data -v "$PWD":/in:ro -e CLINGEN_CSV=/in/Clingen-Gene-Disease-Summary.csv \
  vyellapa/vprio:0.1.5 vprio-data clingen
```

### `hpo_annotations /data/hpo lacks genes_to_disease.txt, phenotype.hpoa`

The image's configuration reads OMIM's gene-disease links from `/data/hpo` (since 0.1.6), and a data
directory built for an earlier version does not have them. Add them, about 40 MB:

```bash
docker run --rm -v /srv/vprio-data:/data vyellapa/vprio:0.1.6 vprio-data hpo
```

To run without them, set `hpo_annotations = ""` in your own config: genes ClinGen has not curated then have
no known disease, as before 0.1.6.

### `vprio check` says `FAIL fastVEP annotation stack`

The line names the sources that answered nothing, and fastVEP's whole probe report follows the table. Build
those components with `vprio-data`, then check again.

### `fastvep.log` says some `spliceAI` lookups were answered by more than one database

Expected when Exomiser ran: vprio adds Exomiser's SpliceAI scores beside the shared databases, and for
variants gnomAD also has, fastVEP keeps Exomiser's. See Outputs.

### A download stops partway, or fails a checksum

Run the same `vprio-data` command again: each component resumes, and a partial download is never used. A
checksum that keeps failing on a managed network usually means a proxy returned a block page in place of
the file.

### `No space left on device`

Docker Desktop's virtual disk is full, even when the computer has free space. Raise its limit under
Settings, Resources, or remove images you no longer need. The `exomiser` component needs about 75 GB free
while it unzips.

### `The sequence "M" was not found`, or `faidx_fetch_seq failed`, while normalising

vprio 0.1.2 and earlier gave bcftools the VCF's contig names unchanged, so a VCF that says `M` or `chrM`
(or `chr1`) against the Ensembl reference, which says `MT` (and `1`), stopped at the first such record.
From 0.1.3 vprio renames the VCF's contigs to the reference's before normalising, logs the renaming, and
records it under `inputs.contigs` in `run_manifest.json`. Records on contigs the reference does not have,
such as decoys (`chrUn_…`, `chrEBV`) or differently named alt contigs, are left out with a warning that
names them.

### `has no ##contig header lines`

bcftools cannot select samples from a VCF whose header lacks `##contig` lines. Add them with
`bcftools reheader --fai <reference>.fai`, using the reference the VCF was called against.

### A frameshift or other P/LP call that ClinVar calls benign

From 0.1.4 such a call is held at tier 3 with a flag naming ClinVar's classification. The usual cause is a
variant common in the population that fastVEP's gnomAD database has no frequency for, often because the
gnomAD exomes lack or filtered the site, so its absence reads as PM2. Building gnomAD from the joint release
(`GNOMAD_RELEASE=joint`, see [Reference data](Reference-data.md)) gives fastVEP the genomes' frequencies too.
If Exomiser ran, the same variant usually shows `not reported` in `exomiser_acmg_class`: Exomiser's frequency
filter removed it.

### `nothing to prioritise`

Neither tool ran: fastVEP is disabled, and Exomiser is disabled or has no HPO terms. Enable `[fastvep]` in
the config, give HPO terms, or pass `--fastvep-vcf` or `--exomiser-tsv`.

### `proband ... is not a sample in the VCF`, or `cannot tell which affected individual is the proband`

The sample IDs in the PED file or the options must match the VCF header exactly. When a PED file has
several affected individuals, name the proband with `--proband`.

### `unknown key(s) in [section] of the config`

A key is misspelt. vprio refuses unknown keys rather than ignoring them.

### Exomiser runs out of memory

Raise `java_opts` in `[exomiser]` (default `-Xmx12g`), and the container's memory limit.

### Where to look

`logs/` in the output folder holds each tool's full log. `run_manifest.json` records the command, the
versions, the warnings and whether the run finished.
