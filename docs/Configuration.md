# Configuration

vprio reads a TOML file. The image has one built in, at `/opt/vprio/config.toml`, with every data path under
`/data`. Pass your own with `--config`, or set `VPRIO_CONFIG`. `config.example.toml` in the repository
shows every key.

A misspelt key or section is an error, not a silent default. Relative paths are read from the config file's
folder.

## [general]

| Key | Default | Meaning |
| --- | --- | --- |
| `assembly` | `GRCh38` | `GRCh38` or `GRCh37` |
| `bcftools` | `bcftools` | Path or name of bcftools |
| `reference_fasta` | | Reference FASTA. Used to left-align indels, and given to fastVEP (without it, fastVEP makes no missense calls) |
| `hpo_annotations` | | Directory with HPO's `genes_to_disease.txt` and `phenotype.hpoa` (`vprio-data hpo`; `/data/hpo` in the image). Gives OMIM's diseases and modes of inheritance to the genes ClinGen has not curated. Without it those genes have no known disease and every mode is tried; with it set but the files missing, a run stops before it starts |

## [exomiser]

| Key | Default | Meaning |
| --- | --- | --- |
| `enabled` | `false` (`true` in the image) | Run Exomiser when the case has HPO terms |
| `java` | `java` | Path or name of Java (Exomiser 15 needs Java 21) |
| `jar` | | Path to `exomiser-cli-<version>.jar` |
| `data_directory` | | Folder holding `<version>_hg38/` and `<version>_phenotype/` |
| `data_version` | | Genome data release, such as `2512` |
| `phenotype_data_version` | `data_version` | Phenotype data release |
| `preset` | `exome` | `exome`, or `genome` (Genomiser, which needs `remm_path`) |
| `remm_path` | | REMM scores, for the `genome` preset |
| `subcommand` | `analyse` | Exomiser 15.x; set to `""` for 14.x and earlier |
| `java_opts` | `["-Xmx12g"]` | Java options |

## [fastvep]

| Key | Default | Meaning |
| --- | --- | --- |
| `enabled` | `false` (`true` in the image) | Run fastVEP's ACMG classification |
| `binary` | `fastvep` | Path or name of fastVEP |
| `gff3` | | Gene models |
| `transcript_cache` | | A pre-built `fastvep cache`, so runs never write next to the GFF3 |
| `sa_dir` | | fastVEP's annotation databases |
| `acmg_config` | | Optional TOML of fastVEP thresholds and per-gene overrides |
| `functional_evidence` | | Optional curator-approved PS3/BS3 rows |
| `check_stack_script` | | fastVEP's `check_acmg_stack.py`, run before each case. It stops the run if a source is missing (set in the image) |
| `keep_annotated_vcf` | `false` | Also keep fastVEP's whole annotated VCF |
| `gnomad_regions` | (`/data/fastvep/sources/targets.bed` in the image) | The regions gnomAD's frequencies were built for. PM2 outside them is not counted. Empty: PM2 counts everywhere |
| `exomiser_spliceai` | `true` | Give fastVEP Exomiser's SpliceAI scores for the SNVs Exomiser reports (see Outputs) |

## [prioritisation]

| Key | Default | Meaning |
| --- | --- | --- |
| `top_n` | `10` | Exomiser gene ranks that reach tier 3 on rank alone |
| `pheno_score_min` | `0.6` | Exomiser phenotype score that counts as support |
| `max_af_dominant` | `0.001` | gnomAD popmax for dominant and de novo calls |
| `max_af_recessive` | `0.01` | gnomAD popmax for recessive, X-linked and mitochondrial calls |
| `vus_points_min` | `3` | ACMG points for a VUS to count as pathogenic-leaning |
| `require_pass` | `true` | Ignore records whose FILTER is not PASS |
| `gene_list_mode` | `boost` | `boost` or `filter` |
| `panel_min_confidence` | `3` | Lowest PanelApp confidence kept from gene lists (3 = green), in JSON lists and in tables with a confidence column |
| `min_parent_depth` | `10` | A de novo call with a parent below this read depth is in doubt: flagged, and PS2/PM6 are not counted |
| `clinvar_benign_stars_min` | `2` | A P/LP call that ClinVar classifies Benign or Likely benign with at least this many review stars is held at tier 3 and flagged. `0` turns it off |
| `exomiser_removed_max_tier` | `2` | The best tier for a P/LP call that Exomiser ran on but removed (allele balance, frequency or quality). `1` turns the cap off |
| `exomiser_removed_clinvar_stars` | `2` | Such a call keeps tier 1 when ClinVar calls it Pathogenic or Likely pathogenic with at least this many review stars. `0`: never |

These are starting values. Set them on your own solved cases. `--top-n`, `--pheno-score-min` and
`--gene-list-mode` override them for one run.
