"""Synthetic trio fixtures written in the layouts fastVEP and Exomiser produce.

The CSQ field list is the one in fastVEP's own benchmark output (tests/data/fastvep_benchmark_excerpt.vcf)
plus ACMG_DISORDERS, which `fastvep annotate --acmg` appends as the last field. The Exomiser columns are
those its documentation gives for TSV_VARIANT output. Variants, genes and calls are invented for tests.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import quote

CSQ_FIELDS = (
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|cDNA_position|"
    "CDS_position|Protein_position|Amino_acids|Codons|Existing_variation|REF_ALLELE|UPLOADED_ALLELE|DISTANCE|STRAND|"
    "FLAGS|CANONICAL|SYMBOL_SOURCE|HGNC_ID|MANE|MANE_SELECT|MANE_PLUS_CLINICAL|TSL|APPRIS|CCDS|ENSP|SOURCE|HGVS_OFFSET|"
    "SIFT|PolyPhen|AF|CLIN_SIG|SOMATIC|PHENO|PUBMED|MOTIF_NAME|MOTIF_POS|HIGH_INF_POS|MOTIF_SCORE_CHANGE|"
    "TRANSCRIPTION_FACTORS|ACMG|ACMG_CRITERIA|ACMG_DISORDERS"
).split("|")
GNOMAD_FIELDS = "ALLELE|ALL_AF|ALL_AC|ALL_AN|ALL_HC|AFR_AF|AMR_AF|ASJ_AF|EAS_AF|FIN_AF|MID_AF|NFE_AF|OTH_AF|REMAINING_AF|SAS_AF"

BASE_HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
    "##contig=<ID=1>", "##contig=<ID=2>", "##contig=<ID=4>", "##contig=<ID=5>", "##contig=<ID=6>",
    "##contig=<ID=7>", "##contig=<ID=19>", "##contig=<ID=20>", "##contig=<ID=X>", "##contig=<ID=MT>",
]
ANNOTATION_HEADER = [
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from fastVEP. Format: ' + "|".join(CSQ_FIELDS) + '">',
    '##INFO=<ID=FV_CLINVAR,Number=.,Type=String,Description="fastVEP ClinVar annotations. Format: ALLELE|SIGNIFICANCE|REVIEW_STATUS|PHENOTYPES|VARIANT_CLASS|SO_ACCESSION">',
    '##INFO=<ID=FV_GNOMAD,Number=.,Type=String,Description="fastVEP gnomAD annotations. Format: ' + GNOMAD_FIELDS + '">',
    '##INFO=<ID=FV_OMIM,Number=.,Type=String,Description="fastVEP OMIM annotations. Format: SYMBOL|MIM_NUMBER|PHENOTYPES">',
    '##INFO=<ID=FV_GNOMAD_GENE,Number=.,Type=String,Description="fastVEP gnomAD gene constraint annotations. Format: SYMBOL|PLI|LOEUF|MIS_Z|SYN_Z">',
]
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tMOTHER\tFATHER"


@dataclass
class V:
    name: str
    chrom: str
    pos: int
    ref: str
    alt: str
    gene: str
    gene_id: str
    consequence: str
    impact: str
    acmg: str
    criteria: str
    gts: tuple[str, str, str]  # proband, mother, father as GT:AD:DP:GQ
    filter: str = "PASS"
    gnomad_af: float | None = None
    omim: str = ""
    clinvar: str = ""


DEE6B = "Developmental and epileptic encephalopathy 6B (ClinGen Definitive/AD, MONDO:0100029)"
NPHP = "nephronophthisis 4 (ClinGen Definitive/AR, MONDO:0011752)"
USHER = "Usher syndrome type 2A (ClinGen Definitive/AR, MONDO:0010169)"

SCENARIOS = [
    V("scn1a_de_novo_lp", "2", 165991200, "C", "T", "SCN1A", "ENSG00000144285", "missense_variant", "MODERATE", "LP",
      "PS2&PM2_Supporting&PP3_Moderate&PM1", ("0/1:20,18:38:99", "0/0:30,0:30:99", "0/0:28,0:28:99"), omim=DEE6B),
    V("otc_hemizygous_lp", "X", 38401000, "G", "A", "OTC", "ENSG00000036473", "missense_variant", "MODERATE", "LP",
      "PM2_Supporting&PP3_Strong&PM1&PM5", ("1/1:0,25:25:99", "0/1:14,13:27:99", "0/0:22,0:22:99"),
      omim="Ornithine transcarbamylase deficiency (ClinGen Definitive/XL, MONDO:0010703)"),
    V("cftr_hom_p", "7", 117559590, "ATCT", "A", "CFTR", "ENSG00000001626", "inframe_deletion", "MODERATE", "P",
      "PS3&PM3_Very_Strong&PM2_Supporting&PM4", ("1/1:0,30:30:99", "0/1:15,16:31:99", "0/1:17,14:31:99"),
      gnomad_af=0.004, omim="Cystic fibrosis (ClinGen Definitive/AR, MONDO:0009061)",
      clinvar="Pathogenic|criteria_provided%2C_multiple_submitters%2C_no_conflicts"),
    V("nphp4_frameshift_p", "1", 5875102, "CT", "C", "NPHP4", "ENSG00000131697", "frameshift_variant", "HIGH", "P",
      "PVS1&PM2_Supporting&PM3", ("0/1:16,15:31:99", "0/1:18,17:35:99", "0/0:30,0:30:99"), omim=NPHP),
    V("nphp4_missense_vus", "1", 5890000, "A", "G", "NPHP4", "ENSG00000131697", "missense_variant", "MODERATE", "VUS",
      "PM2_Supporting&PP3", ("0/1:14,16:30:99", "0/0:29,0:29:99", "0/1:15,15:30:99"), omim=NPHP),
    V("ush2a_single_het_p", "1", 215900000, "G", "A", "USH2A", "ENSG00000042781", "stop_gained", "HIGH", "P",
      "PVS1&PM2_Supporting&PS4_Moderate", ("0/1:12,14:26:99", "0/1:15,13:28:99", "0/0:25,0:25:99"), omim=USHER),
    V("ush2a_synonymous_lb", "1", 216000000, "C", "T", "USH2A", "ENSG00000042781", "synonymous_variant", "LOW", "LB",
      "BP7&BP4", ("0/1:15,15:30:99", "0/0:30,0:30:99", "0/1:14,16:30:99"), omim=USHER),
    V("kcnq2_paternal_lp", "20", 63400000, "C", "T", "KCNQ2", "ENSG00000075043", "missense_variant", "MODERATE", "LP",
      "PM2_Supporting&PP3_Strong&PM1", ("0/1:15,15:30:99", "0/0:30,0:30:99", "0/1:16,14:30:99"),
      omim="Developmental and epileptic encephalopathy 7 (ClinGen Definitive/AD, MONDO:0013331)"),
    V("ttn_too_common", "2", 178600000, "A", "G", "TTN", "ENSG00000155657", "missense_variant", "MODERATE", "VUS",
      "PP3", ("0/1:15,15:30:99", "0/1:15,15:30:99", "0/0:30,0:30:99"), gnomad_af=0.02,
      omim="Dilated cardiomyopathy 1G (ClinGen Definitive/AD, MONDO:0011131)"),
    V("tubb4a_vus_exomiser", "19", 6495000, "C", "T", "TUBB4A", "ENSG00000104833", "missense_variant", "MODERATE", "VUS",
      "PM2_Supporting&PP3", ("0/1:15,15:30:99", "0/0:25,0:25:99", "./.:0,0:0:."),
      omim="Leukodystrophy, hypomyelinating, 6 (ClinGen Definitive/AD, MONDO:0013635)"),
    V("mt_tl1_p", "MT", 3243, "A", "G", "MT-TL1", "ENSG00000209082", "non_coding_transcript_exon_variant", "MODIFIER", "P",
      "PS4&PM2_Supporting&PP1_Strong", ("0/1:60,40:100:99", "0/1:80,20:100:99", "0/0:90,0:90:99"),
      omim="MELAS syndrome (ClinGen Definitive/MT, MONDO:0010789)"),
    V("nipbl_low_quality", "5", 36900000, "C", "T", "NIPBL", "ENSG00000164190", "stop_gained", "HIGH", "P",
      "PVS1&PM2_Supporting&PS2", ("0/1:10,8:18:40", "0/0:20,0:20:60", "0/0:20,0:20:60"), filter="LowQual",
      omim="Cornelia de Lange syndrome 1 (ClinGen Definitive/AD, MONDO:0007406)"),
    V("col11a2_not_in_proband", "6", 33150000, "G", "A", "COL11A2", "ENSG00000204248", "stop_gained", "HIGH", "P",
      "PVS1&PM2_Supporting", ("0/0:30,0:30:99", "0/1:15,15:30:99", "0/0:30,0:30:99"),
      omim="Otospondylomegaepiphyseal dysplasia (ClinGen Definitive/AR, MONDO:0009846)"),
]


def _enc(text: str) -> str:
    # fastVEP percent-encodes spaces, commas and colons inside INFO values
    return quote(text, safe="/()-'")


def _vep_allele(ref: str, alt: str) -> str:
    if len(ref) != len(alt) and ref[0] == alt[0]:
        return alt[1:] or "-"
    return alt


def _annotated_line(v: V) -> str:
    csq = {f: "" for f in CSQ_FIELDS}
    csq.update(
        {
            "Allele": _vep_allele(v.ref, v.alt),
            "Consequence": v.consequence,
            "IMPACT": v.impact,
            "SYMBOL": v.gene,
            "Gene": v.gene_id,
            "Feature_type": "Transcript",
            "Feature": f"ENST_{v.gene}",
            "BIOTYPE": "protein_coding",
            "HGVSc": f"ENST_{v.gene}.1:c.100{v.ref[0]}>{v.alt[0]}",
            "HGVSp": f"ENSP_{v.gene}.1:p.Arg34Cys" if v.impact == "MODERATE" else "",
            "CANONICAL": "YES",
            "MANE_SELECT": f"ENST_{v.gene}.1",
            "ACMG": v.acmg,
            "ACMG_CRITERIA": v.criteria,
        }
    )
    info = []
    if v.clinvar:
        info.append(f"FV_CLINVAR={_vep_allele(v.ref, v.alt)}|{v.clinvar}|{_enc('Test disease')}|indel|SO%3A0000159")
    if v.gnomad_af is not None:
        af = str(v.gnomad_af)
        info.append("FV_GNOMAD=" + "|".join([_vep_allele(v.ref, v.alt), af, "40", "2000", "0"] + [af] * 10))
    if v.omim:
        info.append(f"FV_OMIM={v.gene}|0|{_enc(v.omim)}")
    info.append(f"FV_GNOMAD_GENE={v.gene}|0.99|0.2|3.1|0.1")
    info.append("CSQ=" + "|".join(csq[f] for f in CSQ_FIELDS))
    return "\t".join([v.chrom, str(v.pos), v.name, v.ref, v.alt, "50", v.filter, ";".join(info), "GT:AD:DP:GQ", *v.gts])


def _plain_line(v: V) -> str:
    return "\t".join([v.chrom, str(v.pos), v.name, v.ref, v.alt, "50", v.filter, ".", "GT:AD:DP:GQ", *v.gts])


SV_LINE = "\t".join(["4", "1000000", "sv1", "N", "<DEL>", "50", "PASS", "SVTYPE=DEL;END=1005000", "GT:AD:DP:GQ", "0/1:.:.:99", "0/0:.:.:99", "0/0:.:.:99"])

EXOMISER_COLUMNS = (
    "#RANK ID GENE_SYMBOL ENTREZ_GENE_ID MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE EXOMISER_GENE_PHENO_SCORE "
    "EXOMISER_GENE_VARIANT_SCORE EXOMISER_VARIANT_SCORE CONTRIBUTING_VARIANT WHITELIST_VARIANT VCF_ID RS_ID CONTIG START "
    "END REF ALT CHANGE_LENGTH QUAL FILTER GENOTYPE FUNCTIONAL_CLASS HGVS EXOMISER_ACMG_CLASSIFICATION "
    "EXOMISER_ACMG_EVIDENCE EXOMISER_ACMG_DISEASE_ID EXOMISER_ACMG_DISEASE_NAME CLINVAR_VARIANT_ID "
    "CLINVAR_PRIMARY_INTERPRETATION CLINVAR_STAR_RATING GENE_CONSTRAINT_LOEUF GENE_CONSTRAINT_LOEUF_LOWER "
    "GENE_CONSTRAINT_LOEUF_UPPER MAX_FREQ_SOURCE MAX_FREQ ALL_FREQ MAX_PATH_SOURCE MAX_PATH ALL_PATH"
).split()

# (rank, gene, moi, pheno, combined, variant score, contig, start, ref, alt, functional class, Exomiser ACMG, disease)
EXOMISER_ROWS = [
    (1, "SCN1A", "AD", 0.92, 0.95, 0.90, "chr2", 165991200, "C", "T", "missense_variant", "LIKELY_PATHOGENIC", "Developmental and epileptic encephalopathy 6B"),
    (2, "OTC", "XR", 0.62, 0.80, 0.85, "X", 38401000, "G", "A", "missense_variant", "LIKELY_PATHOGENIC", "Ornithine transcarbamylase deficiency"),
    (3, "TUBB4A", "AD", 0.80, 0.70, 0.60, "19", 6495000, "C", "T", "missense_variant", "UNCERTAIN_SIGNIFICANCE", "Leukodystrophy, hypomyelinating, 6"),
    (4, "NPHP4", "AR", 0.55, 0.65, 1.00, "1", 5875102, "CT", "C", "frameshift_variant", "PATHOGENIC", "Nephronophthisis 4"),
    (4, "NPHP4", "AR", 0.55, 0.65, 0.70, "1", 5890000, "A", "G", "missense_variant", "UNCERTAIN_SIGNIFICANCE", "Nephronophthisis 4"),
    (5, "FAKE1", "AD", 0.50, 0.50, 0.50, "9", 1000000, "A", "T", "missense_variant", "UNCERTAIN_SIGNIFICANCE", ""),
]


# ALL_PATH as Exomiser writes it. The NPHP4 frameshift's SpliceAI score is there to show indels are not passed on.
EXOMISER_PATH = {
    ("SCN1A", 165991200): "REVEL=0.912,MVP=0.8,SPLICE_AI=0.31",
    ("NPHP4", 5875102): "SPLICE_AI=0.5",
    ("NPHP4", 5890000): "REVEL=0.4,SPLICE_AI=0.12",
}


def _exomiser_tsv() -> str:
    lines = ["\t".join(EXOMISER_COLUMNS)]
    for rank, gene, moi, pheno, comb, vs, contig, start, ref, alt, fc, acmg, disease in EXOMISER_ROWS:
        row = {c: "" for c in EXOMISER_COLUMNS}
        row.update(
            {
                "#RANK": str(rank), "ID": f"{contig}-{start}-{ref}-{alt}_{moi}", "GENE_SYMBOL": gene, "MOI": moi,
                "P-VALUE": "0.01", "EXOMISER_GENE_COMBINED_SCORE": str(comb), "EXOMISER_GENE_PHENO_SCORE": str(pheno),
                "EXOMISER_GENE_VARIANT_SCORE": str(vs), "EXOMISER_VARIANT_SCORE": str(vs), "CONTRIBUTING_VARIANT": "1",
                "CONTIG": contig, "START": str(start), "END": str(start + len(ref) - 1), "REF": ref, "ALT": alt,
                "FUNCTIONAL_CLASS": fc, "HGVS": f"{gene}:ENST_{gene}.1:c.100{ref[0]}>{alt[0]}",
                "EXOMISER_ACMG_CLASSIFICATION": acmg, "EXOMISER_ACMG_DISEASE_NAME": disease,
                "EXOMISER_ACMG_EVIDENCE": "PM2_Supporting" if acmg else "", "ALL_PATH": EXOMISER_PATH.get((gene, start), ""),
            }
        )
        lines.append("\t".join(row[c] for c in EXOMISER_COLUMNS))
    return "\n".join(lines) + "\n"


def write_hpo_annotations(d: Path) -> Path:
    """A few lines of HPO's genes_to_disease.txt and phenotype.hpoa (OMIM diseases and their inheritance)."""
    d.mkdir(parents=True, exist_ok=True)
    (d / "genes_to_disease.txt").write_text(
        "ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n"
        "NCBIGene:7399\tUSH2A\tMENDELIAN\tOMIM:276901\tmim2gene\n"
        "NCBIGene:7399\tUSH2A\tMENDELIAN\tOMIM:613809\tmim2gene\n"
        "NCBIGene:1\tGENEA\tMENDELIAN\tOMIM:100001\tmim2gene\n"
        "NCBIGene:1\tGENEA\tPOLYGENIC\tOMIM:100002\tmim2gene\n"
        "NCBIGene:1\tGENEA\tMENDELIAN\tOMIM:100003\tmim2gene\n"
        "NCBIGene:2\tGENEB\tUNKNOWN\tORPHA:1\torphanet\n"
    )
    hdr = "database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration\n"
    row = "{}\t{}\t{}\t{}\tPMID:1\tTAS\t\t\t\t\t{}\tHPO:test\n"
    (d / "phenotype.hpoa").write_text(
        "#description: test\n#version: 2026-12-09\n" + hdr
        + row.format("OMIM:276901", "Usher syndrome, type 2A", "", "HP:0000007", "I")
        + row.format("OMIM:276901", "Usher syndrome, type 2A", "", "HP:0000365", "P")
        + row.format("OMIM:613809", "Retinitis pigmentosa 39", "", "HP:0000007", "I")
        + row.format("OMIM:100001", "GENEA recessive disorder", "", "HP:0000007", "I")
        + row.format("OMIM:100001", "GENEA recessive disorder", "NOT", "HP:0000006", "I")
        + row.format("OMIM:100002", "GENEA susceptibility", "", "HP:0000006", "I")
        + row.format("OMIM:100003", "GENEA-related carcinoma", "", "HP:0001442", "I")
    )
    return d


def write_fixtures(d: Path) -> dict[str, Path]:
    d.mkdir(parents=True, exist_ok=True)
    paths = {
        "annotated": d / "trio.fastvep.vcf",
        "plain": d / "trio.vcf",
        "exomiser": d / "exomiser.variants.tsv",
        "ped": d / "family.ped",
        "hpo": d / "hpo.txt",
        "panel": d / "panel.txt",
        "panelapp": d / "panelapp.json",
        "hpo_annotations": d / "hpo_annotations",
    }
    paths["annotated"].write_text(
        "\n".join(BASE_HEADER + ANNOTATION_HEADER + [COLUMNS] + [_annotated_line(v) for v in SCENARIOS] + [SV_LINE]) + "\n"
    )
    paths["plain"].write_text("\n".join(BASE_HEADER + [COLUMNS] + [_plain_line(v) for v in SCENARIOS] + [SV_LINE]) + "\n")
    paths["exomiser"].write_text(_exomiser_tsv())
    paths["ped"].write_text("FAM1\tPROBAND\tFATHER\tMOTHER\t1\t2\nFAM1\tFATHER\t0\t0\t1\t1\nFAM1\tMOTHER\t0\t0\t2\t1\n")
    paths["hpo"].write_text("# case phenotype\nHP:0001250\tSeizure\nHP:0001263\tGlobal developmental delay\n")
    paths["panel"].write_text("# renal and sensory genes\nNPHP4\nCFTR\nUSH2A\n")
    write_hpo_annotations(paths["hpo_annotations"])
    paths["panelapp"].write_text(
        json.dumps(
            {
                "name": "Test panel",
                "genes": [
                    {"entity_name": "NPHP4", "confidence_level": "3", "mode_of_inheritance": "BIALLELIC, autosomal or pseudoautosomal"},
                    {"entity_name": "PKD1", "confidence_level": "2", "mode_of_inheritance": "MONOALLELIC, autosomal or pseudoautosomal"},
                    {"gene_data": {"gene_symbol": "OTC"}, "confidence_level": "3",
                     "mode_of_inheritance": "X-LINKED: hemizygous mutation in males, biallelic mutations in females"},
                ],
            }
        )
    )
    return paths
