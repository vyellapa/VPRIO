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
  -v /srv/vprio-data:/data vyellapa/vprio:0.1.2 vprio-data all
```

When building the image, pass it as a build secret: `docker build --secret id=extra_ca,src=root-ca.pem .`

### The `clingen` component fails with `curl: (35)`, an empty reply or HTTP 500

ClinGen's export server has outages while the rest of its site works. Try later, or open
https://search.clinicalgenome.org/kb/gene-validity, download the CSV, and build from it:

```bash
docker run --rm -v /srv/vprio-data:/data -v "$PWD":/in:ro -e CLINGEN_CSV=/in/Clingen-Gene-Disease-Summary.csv \
  vyellapa/vprio:0.1.2 vprio-data clingen
```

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
