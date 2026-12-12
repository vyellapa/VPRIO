# Outputs

| File | Content |
| --- | --- |
| `annotated_variants.tsv` | Every candidate variant, annotated and ranked: the file to import into an interpretation tool |
| `report.html` | The case, each tier as a table, possible missed second hits, warnings and run statistics |
| `prioritised_variants.tsv` | Only the tier 1–3 findings, one row per variant |
| `prioritised_variants.json` | The same findings with every criterion and score |
| `second_hit_flags.tsv` | A single P/LP allele in a recessive gene that has phenotype or gene-list support |
| `run_manifest.json` | Command, config, input checksum, tool versions, stage timings, warnings and statistics |
| `logs/`, `work/` | Each tool's log, Exomiser's job files and outputs, and the normalised VCF |

## annotated_variants.tsv

One row per candidate variant and gene. A candidate:
- is carried by the proband and passes FILTER
- was ranked by Exomiser, or is rare: gnomAD popmax at most 1% (`max_af_recessive`)
- and, in fastVEP's call for that gene, is P/LP, or is protein-altering, affects splicing, or has at least
  2 ACMG points. B and LB calls are never candidates.

Without fastVEP, the candidates are Exomiser's variants.

Rows come in priority order: tiered findings in rank order, then every other candidate, by ACMG class, ACMG
points, phenotype score and Exomiser rank. With `--gene-list-mode filter`, only rows in listed genes are
written.

| Column | Meaning |
| --- | --- |
| `priority` | Row order |
| `tier`, `rank` | Tier 1–3 and the finding's rank; empty below tier 3. Both variants of a compound heterozygote share a rank |
| `gene` | Gene symbol |
| `chrom`, `pos`, `ref`, `alt` | As in the analysed, normalised VCF. Join on these. Contigs carry the reference's names (`1`, `X`, `MT` for the Ensembl reference), whatever the input VCF called them |
| `transcript`, `mane_select` | The transcript fastVEP classified on (MANE Select first, then canonical), and its MANE Select entry |
| `hgvsc`, `hgvsp`, `consequence`, `impact` | VEP-style annotation from fastVEP |
| `zygosity` | `het`, `hom`, `hemi` or `mito` |
| `transmission` | `de_novo`, `maternal`, `paternal`, `both_parents` or `unknown` |
| `proband_gt`, `mother_gt`, `father_gt` | Genotypes |
| `gnomad_popmax_af`, `gnomad_af` | Popmax (AFR, AMR, EAS, NFE and SAS) and overall frequency |
| `clinvar` | Significance and review status |
| `acmg_class`, `acmg_points`, `acmg_criteria` | fastVEP's classification, its points and the criteria met |
| `acmg_by_inheritance` | For genes with several modes, the call for each mode, such as `AD:LB:BS2+BP4` |
| `gene_inheritance` | The gene's modes of inheritance, from OMIM/ClinGen, Exomiser and gene lists |
| `inheritance_fit` | How the genotype fits, or why nothing fits, such as `none: AD: inherited from unaffected father` |
| `disease` | Disease names for the gene |
| `exomiser_rank`, `exomiser_pheno_score`, `exomiser_variant_score` | Exomiser's results, when HPO terms were given |
| `exomiser_acmg_class`, `exomiser_acmg_evidence` | Exomiser's own ACMG call and criteria, for comparison only. fastVEP's call is the classification of record. `not reported` means Exomiser ran but its output has no row for the variant: its filters removed it (frequency, quality, effect or inheritance). Empty means Exomiser did not run |
| `exomiser_spliceai` | SpliceAI's maximum delta score from Exomiser's data (Illumina's precomputed SNV scores), when it has one |
| `gene_lists` | The lists the gene is on |
| `second_hit_flag` | `yes` for a single P/LP allele in a recessive gene with support |
| `flags`, `reason` | Caveats (phase unknown, low parental depth, a ClinVar or Exomiser disagreement) and why the finding got its tier |

`prioritised_variants.tsv` carries the same three Exomiser columns.

## SpliceAI for variants gnomAD has not seen

fastVEP's SpliceAI and PhyloP databases are taken from gnomAD, so a variant gnomAD has never seen, such as a
private or de novo one, has no score there, and fastVEP's splice PP3 cannot fire for it. Exomiser's data
holds Illumina's precomputed SpliceAI score for every SNV in genes. When Exomiser ran, vprio builds a small
SpliceAI database from Exomiser's scores for the SNVs Exomiser reports, and gives fastVEP the shared
databases plus that one (`work/sa`). The shared data directory is not changed.

This covers SNVs only (Exomiser has no SpliceAI scores for indels), only variants Exomiser reports, and only
cases with HPO terms. Exomiser stores only scores above 0.1, so a variant it has no score for gets no splice
BP4 from this route. `run_manifest.json` records how many SNVs were passed on
(`fastvep_exomiser_spliceai_snvs`). For variants gnomAD also has, both databases answer: fastVEP keeps
Exomiser's (the same Illumina score) and notes in `logs/fastvep.log` that some `spliceAI` lookups were
answered by more than one database. That note is expected. Set `exomiser_spliceai = false` in `[fastvep]` to turn this off.

## Tiers

fastVEP's class is the classification of record. Support means an Exomiser phenotype score of at least 0.6,
or the gene being on a gene list.

| Tier | Rule |
| --- | --- |
| 1 | Every variant P/LP, the genotype fits the gene's inheritance, and supported |
| 2 | P/LP that fits but lacks support; a P/LP + VUS compound heterozygote with support; a de novo VUS in a dominant gene with support or at least 3 ACMG points; a VUS with at least 3 points and support |
| 3 | Another fitting candidate in Exomiser's top 10 genes (`top_n`); a P/LP + VUS compound heterozygote without support; a protein-altering or splice VUS in a listed gene |

A P/LP call that ClinVar classifies Benign or Likely benign with two or more review stars
(`clinvar_benign_stars_min`) is held at tier 3, its reason starts `held at tier 3`, and its flags name the
ClinVar classification. fastVEP does not use ClinVar's benign classifications (ClinGen retired BP6), so such a
call usually means fastVEP found no population frequency for a common variant and applied PM2. A P/LP call that
Exomiser ran on but did not report is flagged too, because Exomiser's filters, most often its frequency filter,
removed it. Neither flag changes fastVEP's class.

Rarity is judged on gnomAD popmax: at most 0.1% for dominant and de novo calls, and at most 1% for
recessive, X-linked and mitochondrial calls.

Within a tier, findings sort by phenotype score, then gene-list membership, then ACMG points, then Exomiser
rank.

## Warnings

If fastVEP ran without some of its reference sources, the report opens with a red banner naming them. The
same warning is in `run_manifest.json`. In that state, a VUS can mean that nothing was checked.
