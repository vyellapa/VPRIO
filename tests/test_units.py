"""Unit tests: VCF parsing (including real fastVEP output), ACMG points, inheritance, inputs, Exomiser files."""

from __future__ import annotations

import tempfile
import unittest
from collections import Counter
from pathlib import Path

from tests.fixtures import write_fixtures
from vprio import yamlish
from vprio.acmg import criterion_points, normalise_class, total_points
from vprio.case import Phenotype, load_gene_list, load_hpo, load_ped, resolve_case
from vprio.config import ExomiserConfig, FastVepConfig
from vprio.exomiser import build_command, output_options, phenopacket, read_variants_tsv, spliceai_scores
from vprio.fastvep import build_command as fastvep_command
from vprio.fastvep import answered_twice, read_annotated_vcf, write_spliceai_vcf
from vprio.inheritance import mois_from_text, norm_moi, phase_of, transmission, zygosity
from vprio.util import PipelineError
from vprio.vcf import Genotype, chrom_norm, match_contigs, minimal_key, parse_genotype, vep_alleles

DATA = Path(__file__).parent / "data"


class VcfTests(unittest.TestCase):
    def test_chrom_names(self):
        self.assertEqual(chrom_norm("chr1"), "1")
        self.assertEqual(chrom_norm("chrM"), "MT")
        self.assertEqual(chrom_norm("MT"), "MT")
        self.assertEqual(chrom_norm("X"), "X")

    def test_minimal_key_joins_padded_alleles(self):
        self.assertEqual(minimal_key("chr1", 100, "CTT", "CT"), minimal_key("1", 100, "CT", "C"))
        self.assertEqual(minimal_key("1", 100, "ACG", "ATG"), ("1", 101, "C", "T"))
        self.assertEqual(minimal_key("1", 100, "C", "CA"), ("1", 100, "C", "CA"))

    def test_genotypes(self):
        g = parse_genotype({"GT": "1/2", "DP": "30"})
        self.assertEqual(g.for_alt(2).alt_copies(), 1)
        self.assertEqual(g.for_alt(2).alleles, (-1, 1))
        self.assertEqual(parse_genotype({"GT": "0|1", "PS": "123"}).ps, "123")
        self.assertFalse(parse_genotype({"GT": "./."}).called)
        self.assertEqual(parse_genotype({"GT": "1"}).alleles, (1,))

    def test_vep_alleles(self):
        self.assertEqual(vep_alleles("CT", ["C"]), ["-"])
        self.assertEqual(vep_alleles("C", ["CA", "CAA"]), ["A", "AA"])
        self.assertEqual(vep_alleles("G", ["A", "T"]), ["A", "T"])

    def test_real_fastvep_output(self):
        """Two records copied from fastVEP's own ACMG benchmark output (sites-only)."""
        stats: Counter = Counter()
        info: dict = {}
        with open(DATA / "fastvep_benchmark_excerpt.vcf") as fh:
            variants = list(read_annotated_vcf(fh, samples=[], proband=None, gene_info=info, stats=stats))
        self.assertEqual(stats["records"], 2)
        self.assertEqual(stats["alts_skipped_symbolic"], 1)  # the NPHP4 record has ALT '.'
        (v,) = variants
        self.assertEqual(v.key, ("1", 8360361, "G", "A"))
        (g,) = v.genes
        self.assertEqual((g.symbol, g.consequence, g.impact), ("RERE", "missense_variant", "MODERATE"))
        self.assertEqual(g.acmg_class, "LB")
        self.assertEqual(g.acmg_criteria, ["PS1", "PM2_Supporting", "BP1", "BP4"])
        self.assertEqual(g.acmg_points, 3)
        self.assertEqual(g.mane, "ENST00000400908.7")
        self.assertEqual(g.hgvsp, "ENSP00000383700.1:p.Pro1049Leu")
        self.assertEqual(v.clinvar, "Pathogenic/Likely pathogenic (criteria provided, multiple submitters, no conflicts)")
        self.assertEqual(info["RERE"].mois, {"AD"})
        self.assertAlmostEqual(info["RERE"].pli, 0.9988)


    def test_match_contigs(self):
        ens = ["1", "2", "X", "Y", "MT", "KI270728.1"]
        # A DRAGEN-style VCF against the Ensembl reference: chr dropped, chrM to MT, decoys left out.
        rename, dropped = match_contigs(["chr1", "chr2", "chrX", "chrM", "chrUn_KI270302v1", "chrEBV"], ens)
        self.assertEqual(rename, {"chr1": "1", "chr2": "2", "chrX": "X", "chrM": "MT"})
        self.assertEqual(dropped, ["chrUn_KI270302v1", "chrEBV"])
        rename, dropped = match_contigs(["1", "M"], ens)  # only the mitochondrion differs
        self.assertEqual((rename, dropped), ({"M": "MT"}, []))
        self.assertEqual(match_contigs(["1", "MT"], ens), ({}, []))
        rename, _ = match_contigs(["1", "MT"], ["chr1", "chrM"])  # and the other way round
        self.assertEqual(rename, {"1": "chr1", "MT": "chrM"})


class DisagreementTests(unittest.TestCase):
    """A P/LP call that ClinVar confidently calls benign, or that Exomiser filtered out, is flagged."""

    CV2 = "Benign/Likely benign (criteria provided, multiple submitters, no conflicts)"

    def run_case(self, clinvar: str, exomiser_rows):
        from vprio.case import GeneList
        from vprio.fastvep import AnnotatedVariant, GeneAnnot
        from vprio.prioritise import Settings, prioritise
        from vprio.vcf import parse_genotype

        gene = GeneAnnot(
            "GENEA", consequence="frameshift_variant", impact="HIGH", hgvsc="c.100dup",
            acmg_class="LP", acmg_criteria=["PVS1", "PM2_Supporting"],
        )
        v = AnnotatedVariant(
            key=("4", 1000, "A", "AG"), chrom="4", pos=1000, ref="A", alt="AG", filter="PASS",
            genes=[gene], clinvar=clinvar, genotypes={"S1": parse_genotype({"GT": "1/1"})},
        )
        case = resolve_case(["S1"], None, sex="female")
        return prioritise(
            [v], {}, exomiser_rows, case, [GeneList("panel", genes={"GENEA"}, moi={"GENEA": "autosomal recessive"})],
            phenotype_given=False, settings=Settings(), assembly="GRCh38",
        )

    def test_clinvar_stars(self):
        from vprio.prioritise import clinvar_benign_stars

        self.assertEqual(clinvar_benign_stars(self.CV2), 2)
        self.assertEqual(clinvar_benign_stars("Benign (reviewed by expert panel)"), 3)
        self.assertEqual(clinvar_benign_stars("Likely benign (criteria provided, single submitter)"), 1)
        self.assertEqual(clinvar_benign_stars("Benign/Likely benign|other (criteria provided, multiple submitters, no conflicts)"), 2)
        self.assertEqual(clinvar_benign_stars("Conflicting classifications of pathogenicity (criteria provided, conflicting classifications)"), 0)
        self.assertEqual(clinvar_benign_stars("Pathogenic (reviewed by expert panel)"), 0)
        self.assertEqual(clinvar_benign_stars("Benign (no assertion criteria provided)"), 0)
        self.assertEqual(clinvar_benign_stars(""), 0)

    def test_clinvar_benign_holds_lp_at_tier_3(self):
        r = self.run_case(self.CV2, None)
        f = r.findings[0]
        self.assertEqual(f.tier, 3)
        self.assertTrue(f.reason.startswith("held at tier 3 (was 1): ClinVar classifies it benign"))
        self.assertTrue(any("ClinVar Benign/Likely benign (2 stars) disagrees with fastVEP's LP" in x for x in f.flags))
        self.assertEqual(r.stats["plp_held_at_tier_3_by_clinvar"], 1)
        self.assertFalse(any("Exomiser" in x for x in f.flags))  # Exomiser did not run: nothing to say

    def test_one_star_benign_does_not(self):
        r = self.run_case("Likely benign (criteria provided, single submitter)", None)
        self.assertEqual(r.findings[0].tier, 1)
        self.assertEqual(r.findings[0].flags, [])

    def test_exomiser_filtered_out(self):
        from vprio.report import _exomiser_cols

        ran = self.run_case("", [])  # Exomiser ran and reported nothing
        f = ran.findings[0]
        self.assertEqual(f.tier, 1)
        self.assertTrue(any("Exomiser ran but did not report GENEA 4:1000:A:AG" in x for x in f.flags))
        self.assertEqual(_exomiser_cols(f.variants[0], ran.exomiser_ran)["exomiser_acmg_class"], "not reported")
        self.assertEqual(ran.annotated[0].variant_flags, [x for x in f.flags])
        skipped = self.run_case("", None)  # Exomiser did not run: the column stays empty
        self.assertFalse(skipped.exomiser_ran)
        self.assertEqual(_exomiser_cols(skipped.findings[0].variants[0], skipped.exomiser_ran)["exomiser_acmg_class"], "")


class AcmgTests(unittest.TestCase):
    def test_points(self):
        self.assertEqual(criterion_points("PVS1"), 8)
        self.assertEqual(criterion_points("PVS1_Strong"), 4)
        self.assertEqual(criterion_points("PM2_Supporting"), 1)
        self.assertEqual(criterion_points("PM3_Very_Strong"), 8)
        self.assertEqual(criterion_points("BA1"), -8)
        self.assertEqual(criterion_points("BS1_Supporting"), -1)
        self.assertEqual(total_points(["PS1", "PM2_Supporting", "BP1", "BP4"]), 3)

    def test_class_names(self):
        for raw, want in (("Likely_pathogenic", "LP"), ("LIKELY_PATHOGENIC", "LP"), ("VUS", "VUS"), ("Benign", "B"), ("NOT_AVAILABLE", None)):
            self.assertEqual(normalise_class(raw), want)


class InheritanceTests(unittest.TestCase):
    def gt(self, s: str, dp: int | None = 30) -> Genotype:
        g = parse_genotype({"GT": s})
        return Genotype(g.alleles, g.phased, g.ps, dp)

    def test_transmission(self):
        self.assertEqual(transmission(self.gt("0/1"), self.gt("0/0"), self.gt("0/0")), "de_novo")
        self.assertEqual(transmission(self.gt("0/1"), self.gt("0/1"), self.gt("0/0")), "maternal")
        self.assertEqual(transmission(self.gt("1/1"), self.gt("0/1"), self.gt("0/1")), "both_parents")
        self.assertEqual(transmission(self.gt("0/1"), self.gt("0/0"), self.gt("./.")), "unknown")
        self.assertEqual(transmission(self.gt("0/1"), None, None), "unknown")

    def test_zygosity(self):
        self.assertEqual(zygosity(self.gt("1/1"), "X", 38401000, "male", "GRCh38"), "hemi")
        self.assertEqual(zygosity(self.gt("0/1"), "X", 100000, "male", "GRCh38"), "het")  # PAR1
        self.assertEqual(zygosity(self.gt("0/1"), "MT", 3243, "male", "GRCh38"), "mito")
        self.assertEqual(zygosity(self.gt("1/1"), "7", 1, "female", "GRCh38"), "hom")

    def test_phase(self):
        het = self.gt("0/1")
        self.assertEqual(phase_of("maternal", "paternal", het, het)[0], "trans")
        self.assertEqual(phase_of("maternal", "maternal", het, het)[0], "cis")
        self.assertEqual(phase_of("unknown", "unknown", self.gt("0|1"), self.gt("1|0"))[0], "trans")
        self.assertEqual(phase_of("de_novo", "maternal", het, het)[0], "unknown")

    def test_modes_from_text(self):
        self.assertEqual(mois_from_text("nephronophthisis 4 (ClinGen Definitive/AR, MONDO:0011752)"), {"AR"})
        self.assertEqual(mois_from_text("Ornithine transcarbamylase deficiency (ClinGen Definitive/XL, MONDO:1)"), {"XLD", "XLR"})
        self.assertEqual(mois_from_text("Usher syndrome, type 2A, 276901 (3), Autosomal recessive"), {"AR"})
        self.assertEqual(mois_from_text("BIALLELIC, autosomal or pseudoautosomal"), {"AR"})
        self.assertEqual(mois_from_text("BOTH monoallelic and biallelic, autosomal or pseudoautosomal"), {"AD", "AR"})
        self.assertEqual(mois_from_text("X-LINKED: hemizygous mutation in males, biallelic mutations in females"), {"XLR"})
        self.assertEqual(norm_moi("XR"), {"XLR"})


class InputTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.paths = write_fixtures(Path(self.tmp.name))

    def tearDown(self):
        self.tmp.cleanup()

    def test_hpo(self):
        ph = load_hpo(["HP:0000001,HP:0000002"], [self.paths["hpo"]], None)
        self.assertEqual(ph.hpo_ids, ["HP:0000001", "HP:0000002", "HP:0001250", "HP:0001263"])
        self.assertEqual(ph.labels["HP:0001250"], "Seizure")
        with self.assertRaises(PipelineError):
            load_hpo(["HP:12"], [], None)

    def test_hpo_text_file_forms(self):
        f = Path(self.tmp.name) / "terms.txt"
        f.write_text(
            "# exported from the clinic note\n"
            "HP:0001250\tSeizure\n"
            "HP:0001263, HP:0000252\n"  # two IDs on one line: both are read
            "Global developmental delay (HP_0001263)\n"  # URL form, label first
            "HP:0001249 Intellectual disability\n"
            "\n"
        )
        ph = load_hpo([], [f], None)
        self.assertEqual(ph.hpo_ids, ["HP:0001250", "HP:0001263", "HP:0000252", "HP:0001249"])
        self.assertEqual(ph.labels["HP:0001263"], "Global developmental delay")
        self.assertEqual(ph.labels["HP:0001249"], "Intellectual disability")
        bad = Path(self.tmp.name) / "bad.txt"
        bad.write_text("HP:0001250\nSeizures\n")  # a name with no ID is refused, not skipped
        with self.assertRaises(PipelineError) as ctx:
            load_hpo([], [bad], None)
        self.assertIn("line 2", str(ctx.exception))

    def test_case_from_ped(self):
        case = resolve_case(["PROBAND", "MOTHER", "FATHER"], load_ped(self.paths["ped"]))
        self.assertEqual((case.proband, case.mother, case.father, case.sex), ("PROBAND", "MOTHER", "FATHER", "male"))
        self.assertIs(case.affected["MOTHER"], False)
        self.assertEqual(case.family_samples[0], "PROBAND")

    def test_case_without_ped(self):
        self.assertEqual(resolve_case(["S1"], None).proband, "S1")
        case = resolve_case(["C", "M", "F"], None, proband="C", mother="M", father="F", sex="female")
        self.assertEqual(case.trio, ["C", "M", "F"])
        self.assertIs(case.affected["M"], False)
        with self.assertRaises(PipelineError):
            resolve_case(["A", "B"], None)

    def test_gene_lists(self):
        gl = load_gene_list(str(self.paths["panel"]))
        self.assertEqual(gl.genes, {"NPHP4", "CFTR", "USH2A"})
        self.assertEqual(gl.name, "panel")
        pa = load_gene_list(f"renal={self.paths['panelapp']}")
        self.assertEqual(pa.name, "renal")
        self.assertEqual(pa.genes, {"NPHP4", "OTC"})  # PKD1 is amber (2) and left out
        self.assertIn("BIALLELIC", pa.moi["NPHP4"])
        tsv = Path(self.tmp.name) / "g.tsv"
        tsv.write_text("gene_symbol\tinheritance\nSCN1A\tAutosomal dominant\nENSG00000131697\t\n")
        t = load_gene_list(str(tsv))
        self.assertTrue(t.contains("SCN1A") and t.contains("XYZ", {"ENSG00000131697"}))

    def test_gene_list_table_confidence(self):
        """A table's confidence column is honoured as a JSON list's is: numbers, or PanelApp's colours."""
        tsv = Path(self.tmp.name) / "panelapp.tsv"
        tsv.write_text(
            "Entity Name\tGEL_Status\tModel_Of_Inheritance\n"
            "NPHP4\t3\tBIALLELIC\nPKD1\t2\tMONOALLELIC\nOTC\t4\tX-LINKED\nABC1\t1\t\nNEW1\t\t\n"
        )
        self.assertEqual(load_gene_list(str(tsv)).genes, {"NPHP4", "OTC", "NEW1"})  # a blank confidence is kept
        self.assertEqual(load_gene_list(str(tsv), min_confidence=2).genes, {"NPHP4", "PKD1", "OTC", "NEW1"})
        words = Path(self.tmp.name) / "words.csv"
        words.write_text("gene,confidence\nNPHP4,Green\nPKD1,Amber\nABC1,red\n")
        self.assertEqual(load_gene_list(str(words)).genes, {"NPHP4"})


class ExomiserTests(unittest.TestCase):
    def test_yaml_writer(self):
        doc = {"id": "x", "subject": {"id": "P1", "sex": "MALE"}, "phenotypicFeatures": [{"type": {"id": "HP:0001250", "label": "Seizure"}}], "n": 0, "f": False, "v": 1.0, "l": []}
        self.assertEqual(
            yamlish.dump(doc),
            'id: "x"\nsubject:\n  id: "P1"\n  sex: "MALE"\nphenotypicFeatures:\n  - type:\n      id: "HP:0001250"\n      label: "Seizure"\nn: 0\nf: false\nv: 1.0\nl: []\n',
        )

    def test_family_phenopacket(self):
        with tempfile.TemporaryDirectory() as d:
            paths = write_fixtures(Path(d))
            case = resolve_case(["PROBAND", "MOTHER", "FATHER"], load_ped(paths["ped"]))
        doc = phenopacket(case, Phenotype(["HP:0001250"], {"HP:0001250": "Seizure"}), "c1")
        self.assertEqual(doc["proband"]["subject"], {"id": "PROBAND", "sex": "MALE"})
        persons = {p["individualId"]: p for p in doc["pedigree"]["persons"]}
        self.assertEqual(persons["PROBAND"]["maternalId"], "MOTHER")
        self.assertEqual(persons["PROBAND"]["affectedStatus"], "AFFECTED")
        self.assertEqual(persons["FATHER"]["affectedStatus"], "UNAFFECTED")
        single = phenopacket(resolve_case(["S1"], None, sex="female"), Phenotype(["HP:0001250"]), "c2")
        self.assertEqual(single["subject"], {"id": "S1", "sex": "FEMALE"})
        self.assertEqual(output_options(Path("/o"), "exomiser")["outputFormats"][0], "TSV_VARIANT")

    def test_command(self):
        cfg = ExomiserConfig(enabled=True, jar="/opt/ex/exomiser-cli-15.1.1.jar", data_directory="/data/ex", data_version="2602")
        cmd = build_command(cfg, assembly="GRCh38", sample=Path("s.yml"), vcf=Path("v.vcf.gz"), ped=Path("f.ped"), output=Path("o.yml"))
        self.assertEqual(cmd[:2], ["java", "-Xmx12g"])
        self.assertIn("-Dexomiser.data-directory=/data/ex", cmd)
        self.assertIn("-Dexomiser.hg38.data-version=2602", cmd)
        self.assertIn("-Dexomiser.phenotype.data-version=2602", cmd)
        tail = cmd[cmd.index("-jar"):]
        self.assertEqual(
            tail,
            ["-jar", "/opt/ex/exomiser-cli-15.1.1.jar", "analyse", "--sample", "s.yml", "--vcf", "v.vcf.gz", "--assembly", "hg38",
             "--ped", "f.ped", "--preset", "exome", "--output", "o.yml"],
        )

    def test_read_tsv(self):
        with tempfile.TemporaryDirectory() as d:
            rows = read_variants_tsv(write_fixtures(Path(d))["exomiser"])
        self.assertEqual(len(rows), 6)
        self.assertEqual(rows[0].key, ("2", 165991200, "C", "T"))  # CONTIG chr2 normalised
        self.assertEqual((rows[0].gene, rows[0].moi, rows[0].gene_pheno, rows[0].contributing), ("SCN1A", "AD", 0.92, True))
        self.assertEqual(rows[0].spliceai, 0.31)
        self.assertIsNone(rows[1].spliceai)

    def test_spliceai_for_fastvep(self):
        """Exomiser's SpliceAI scores, SNVs only, written as fastVEP's gnomAD extractor writes them."""
        with tempfile.TemporaryDirectory() as d:
            rows = read_variants_tsv(write_fixtures(Path(d))["exomiser"])
            scores = spliceai_scores(rows)
            self.assertEqual(scores, {("2", 165991200, "C", "T"): 0.31, ("1", 5890000, "A", "G"): 0.12})  # not the CT>C deletion
            vcf = Path(d) / "s.vcf"
            self.assertEqual(write_spliceai_vcf(scores, vcf), 2)
            body = [ln for ln in vcf.read_text().splitlines() if not ln.startswith("#")]
        self.assertEqual(
            body,
            [
                "chr1\t5890000\t.\tA\tG\t.\t.\tSpliceAI=G|exomiser|0.12|0.12|0.12|0.12|0|0|0|0",
                "chr2\t165991200\t.\tC\tT\t.\t.\tSpliceAI=T|exomiser|0.31|0.31|0.31|0.31|0|0|0|0",
            ],
        )

    def test_spliceai_answered_twice(self):
        """fastVEP 0.6.2's own wording, with the key spelt `spliceAI`."""
        with tempfile.TemporaryDirectory() as d:
            log = Path(d) / "fastvep.log"
            log.write_text(
                "warning: 1 allele lookup(s) were answered by more than one database under the key `spliceAI` "
                "(the first, by position, at 7:117531119).\n"
            )
            self.assertTrue(answered_twice(log, "spliceai"))
            self.assertFalse(answered_twice(log, "gnomad"))
            self.assertFalse(answered_twice(Path(d) / "missing.log", "spliceai"))

    def test_fastvep_command(self):
        cfg = FastVepConfig(enabled=True, binary="fastvep", gff3="g.gff3", sa_dir="sa")
        cmd = fastvep_command(cfg, vcf=Path("n.vcf.gz"), fasta="ref.fa", proband="P", mother="M", father=None)
        self.assertEqual(cmd[:8], ["fastvep", "annotate", "-i", "n.vcf.gz", "-o", "-", "--output-format", "vcf"])
        for flag in ("--acmg", "--pick-allele-gene", "--hgvs"):
            self.assertIn(flag, cmd)
        self.assertEqual(cmd[-4:], ["--proband", "P", "--mother", "M"])
        single = fastvep_command(cfg, vcf=Path("n.vcf.gz"), fasta="", proband="P", mother=None, father=None)
        self.assertNotIn("--proband", single)
        self.assertNotIn("--transcript-cache", single)
        with tempfile.TemporaryDirectory() as d:
            cache = Path(d) / "t.fastvep.cache"
            cache.write_bytes(b"x")
            cfg.transcript_cache = str(cache)
            cached = fastvep_command(cfg, vcf=Path("n.vcf.gz"), fasta="", proband="P", mother=None, father=None)
            self.assertEqual(cached[cached.index("--transcript-cache") + 1], str(cache))
            self.assertNotIn("--gff3", cached)  # fastVEP ignores the GFF3 when a cache is named
            cfg.transcript_cache = str(Path(d) / "missing.cache")
            with self.assertRaises(PipelineError):
                fastvep_command(cfg, vcf=Path("n.vcf.gz"), fasta="", proband="P", mother=None, father=None)


if __name__ == "__main__":
    unittest.main()
