# Installation

The image `vyellapa/vprio` holds the code and the tools, and no data:

- vprio, and `vprio-data`, which builds the reference data
- Exomiser 15.1.0's command line, on Java 21
- fastVEP 0.6.2
- bcftools 1.19, samtools 1.19.2 and tabix, from Ubuntu 24.04
- Python 3.12

It is published for linux/amd64 and linux/arm64.

| Version | Digest |
| --- | --- |
| 0.1.6 | `sha256:8a61bfcdd9633e29a22d2270ecf46ba5c9afa050a9844d2aeccd6b5bae3e2bdc` |
| 0.1.5 | `sha256:71851a751872691aeea7b3a21ec9d4ea81b9d2f3851a0483d0ac12dab8a63784` |
| 0.1.4 | `sha256:6446334ceb98f169c94df8fe83728f112dc56cb18646c8de9492f599e7ff1de8` |
| 0.1.3 | `sha256:e880123194c23a820eba8cf81ae19b6a8c4759888edef53739df08299755a2ac` |
| 0.1.2 | `sha256:cb3d847053f1b5e378884cd4521f0352b1492d4311007f64144feb89fa0d6c76` |
| 0.1.1 | `sha256:3ca722c6869b129e9b597ad7b5d8b393608c7d5206f5d8d645299320f62274fc` |
| 0.1.0 | `sha256:982feed12f6c6cd390eb10f63eb5d47b181e6a5eb5b2ffdbc2881134b390a5aa` |

For clinical work, pull by digest: a tag can be moved, a digest cannot.

## Docker

```bash
docker pull vyellapa/vprio@sha256:6446334ceb98f169c94df8fe83728f112dc56cb18646c8de9492f599e7ff1de8
docker run --rm vyellapa/vprio:0.1.6 vprio --version
```

On Linux, add `--user "$(id -u):$(id -g)"` to `docker run`, so that the files written to `/data` and to the
results folder belong to you.

## Apptainer or Singularity (HPC clusters)

Most clusters run Apptainer rather than Docker. The same image works there: `vprio-data` and `vprio check`
have run under Apptainer on an HPC cluster.

```bash
apptainer pull vprio.sif docker://vyellapa/vprio@sha256:6446334ceb98f169c94df8fe83728f112dc56cb18646c8de9492f599e7ff1de8
apptainer run --bind /path/to/vprio-data:/data vprio.sif vprio check
apptainer run --bind /path/to/vprio-data:/data,"$PWD":/case vprio.sif \
  vprio run --vcf /case/sample.vcf.gz --hpo-file /case/hpo.txt --out /case/results
```

Use `apptainer run`, not `exec`, so that the image's entrypoint runs. The entrypoint applies
`VPRIO_EXTRA_CA` (see [Troubleshooting](Troubleshooting.md)).

## From source

vprio needs Python 3.11 or newer and nothing from PyPI. It finds the tools and the data through its config
file.

```bash
git clone https://github.com/vyellapa/VPRIO.git
cd VPRIO
pip install -e .                     # or run in place: python3 -m vprio ...
python3 -m unittest discover -s tests -t .
cp config.example.toml config.toml   # then point it at your Exomiser, fastVEP and data
vprio check --config config.toml
```

## Building the image

```bash
docker build -t vprio .
```

The build downloads the fastVEP release binary and the Exomiser release, and checks each against its
published SHA-256 checksum. It also fetches fastVEP's scripts at the same tag. Then it runs the test suite,
so a build with failing tests fails. The `.dockerignore` is an allowlist: VCFs, results and data in the
folder never reach the build.

On a network that inspects TLS, pass the proxy's root certificate as a build secret. Only the download stage
uses it, and it never reaches the image:

```bash
docker build --secret id=extra_ca,src=root-ca.pem -t vprio .
```

To build both architectures and push:

```bash
docker buildx build --platform linux/amd64,linux/arm64 -t <you>/vprio:<version> --push .
```
