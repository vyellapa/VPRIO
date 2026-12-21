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
        self.assertEqual(clinvar_benign_stars("Benign&risk_factor (reviewed by expert panel)"), 3)

    def test_clinvar_compound_wordings(self):
        """ClinVar's aggregate classification is read by how it starts, so compound wordings are not missed."""
        from vprio.prioritise import clinvar_benign_stars, clinvar_pathogenic_stars

        mult = "(criteria provided, multiple submitters, no conflicts)"
        self.assertEqual(clinvar_pathogenic_stars(f"Pathogenic/Likely pathogenic/Pathogenic, low penetrance {mult}"), 2)
        self.assertEqual(clinvar_pathogenic_stars(f"Pathogenic&risk factor {mult}"), 2)
        self.assertEqual(clinvar_pathogenic_stars(f"Likely pathogenic, low penetrance {mult}"), 2)
        self.assertEqual(clinvar_pathogenic_stars(f"Benign&risk factor {mult}"), 0)
        self.assertEqual(clinvar_benign_stars(f"Benign&risk factor {mult}"), 2)
        self.assertEqual(clinvar_pathogenic_stars("Conflicting classifications of pathogenicity (criteria provided, conflicting classifications)"), 0)
        self.assertEqual(clinvar_pathogenic_stars(f"Uncertain significance {mult}"), 0)
        r = self.run_case(f"Pathogenic/Likely pathogenic/Pathogenic, low penetrance {mult}", [])
        self.assertEqual(r.findings[0].tier, 1)  # ClinVar backs the call Exomiser removed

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
        self.assertEqual(f.tier, 2)  # held at tier 2: Exomiser removed it, and ClinVar does not back the call
        self.assertTrue(f.reason.startswith("held at tier 2 (was 1): Exomiser removed it"))
        self.assertEqual(ran.stats["plp_held_by_exomiser_removal"], 1)
        self.assertTrue(any("Exomiser ran but did not report GENEA 4:1000:A:AG" in x for x in f.flags))
        self.assertEqual(_exomiser_cols(f.variants[0], ran.exomiser_ran)["exomiser_acmg_class"], "not reported")
        self.assertEqual(ran.annotated[0].variant_flags, [x for x in f.flags])
        skipped = self.run_case("", None)  # Exomiser did not run: the column stays empty
        self.assertFalse(skipped.exomiser_ran)
        self.assertEqual(_exomiser_cols(skipped.findings[0].variants[0], skipped.exomiser_ran)["exomiser_acmg_class"], "")


    def test_clinvar_backs_a_call_exomiser_removed(self):
        two = self.run_case("Pathogenic (criteria provided, multiple submitters, no conflicts)", [])
        self.assertEqual(two.findings[0].tier, 1)
        one = self.run_case("Pathogenic (criteria provided, single submitter)", [])
        self.assertEqual(one.findings[0].tier, 2)
        conflicting = self.run_case("Conflicting classifications of pathogenicity (criteria provided, conflicting classifications)", [])
        self.assertEqual(conflicting.findings[0].tier, 2)


class DeNovoTests(unittest.TestCase):
    """Apparent de novo calls and PM2: what may lift a VUS into tier 2."""

    def run_case(self, *, consequence="missense_variant", impact="MODERATE", criteria=("PS2", "PM2_Supporting"),
                 acmg="VUS", covered=True, parent_dp=30, call=None, lists=(), mother=(0, 0), disease=True):
        from vprio.case import GeneList
        from vprio.fastvep import AnnotatedVariant, GeneAnnot, GeneInfo
        from vprio.prioritise import Settings, prioritise

        gene = GeneAnnot("GENEA", gene_id="ENSG00000000001", consequence=consequence, impact=impact,
                         acmg_class=acmg, acmg_criteria=list(criteria))
        gts = {"P": Genotype((0, 1), dp=30), "M": Genotype(mother, dp=parent_dp), "F": Genotype((0, 0), dp=30)}
        v = AnnotatedVariant(key=("4", 1000, "C", "T"), chrom="4", pos=1000, ref="C", alt="T", filter="PASS",
                             genes=[gene], genotypes=gts, gnomad_covered=covered, de_novo_call=call)
        case = resolve_case(["P", "M", "F"], None, "P", "M", "F", "female")
        gl = [GeneList("cancer", genes={"GENEA"})] if "GENEA" in lists else []
        if disease == "omim":
            info = {"GENEA": GeneInfo("GENEA", omim_diseases=["GENEA disorder (OMIM:100001, AD)"], omim_mois={"AD"})}
        elif disease:
            info = {"GENEA": GeneInfo("GENEA", omim=["GENEA disorder (ClinGen Definitive/AD, MONDO:0000001)"], mois={"AD"})}
        else:
            info = {}
        return prioritise([v], info, None, case, gl, phenotype_given=True, settings=Settings(), assembly="GRCh38")

    def tier(self, **kw):
        r = self.run_case(**kw)
        return (r.findings[0].tier if r.findings else None), r

    def test_trusted_coding_de_novo_vus_is_tier_2(self):
        t, r = self.tier()
        self.assertEqual(t, 2)
        self.assertIn("de novo in a dominant gene; 5 ACMG points", r.findings[0].reason)
        self.assertEqual(r.stats["de_novo_calls"], 1)
        self.assertEqual(r.stats["de_novo_calls_in_doubt"], 0)

    def test_gene_without_known_disease(self):
        """No OMIM/ClinGen/Exomiser disease and no support: a de novo VUS is not tier 2, a P/LP call is tier 3."""
        self.assertEqual(self.tier()[0], 2)
        self.assertIsNone(self.tier(disease=False)[0])
        self.assertEqual(self.tier(disease=False, lists=("GENEA",))[0], 2)  # a gene list is support
        null = dict(acmg="LP", criteria=("PVS1", "PM2_Supporting"), consequence="stop_gained", impact="HIGH", mother=(None, None))
        self.assertEqual(self.tier(**null)[0], 2)
        t, r = self.tier(disease=False, **null)
        self.assertEqual(t, 3)
        self.assertIn("no known disease for the gene", r.findings[0].reason)
        # An OMIM disease (HPO's annotations) is a known disease, like ClinGen's
        self.assertEqual(self.tier(disease="omim", **null)[0], 2)
        self.assertEqual(self.tier(disease="omim")[0], 2)

    def test_listed_gene_splice_region_needs_pp3(self):
        """A bare splice-region/polypyrimidine change in a listed gene (often a homopolymer artefact) is not tier 3."""
        kw = dict(consequence="splice_region_variant&splice_polypyrimidine_tract_variant&intron_variant", impact="LOW",
                  lists=("GENEA",), mother=(None, None))
        self.assertIsNone(self.tier(criteria=("PM2_Supporting",), **kw)[0])
        self.assertEqual(self.tier(criteria=("PM2_Supporting", "PP3"), **kw)[0], 3)

    def test_intronic_de_novo_vus_is_not_tiered(self):
        """The noise that flooded tier 2: an intronic 0/1, 0/0, 0/0 call with PM6 and PM2 where gnomAD has no data."""
        for covered in (False, True, None):
            t, _ = self.tier(consequence="intron_variant", impact="MODIFIER", criteria=("PM6", "PM2_Supporting"), covered=covered)
            self.assertIsNone(t, covered)
        # Outside gnomAD's regions it is not even a candidate: PM6 without a predicted effect and PM2 there count for nothing.
        _, r = self.tier(consequence="intron_variant", impact="MODIFIER", criteria=("PM6", "PM2_Supporting"), covered=False)
        self.assertEqual(r.annotated, [])
        _, r = self.tier(consequence="splice_region_variant&intron_variant", impact="LOW", criteria=("PM2_Supporting",), covered=False, mother=(0, 1))
        self.assertIn("PM2 not counted", r.annotated[0].variant_flags[0])

    def test_splice_region_de_novo_needs_pp3(self):
        kw = dict(consequence="splice_region_variant&intron_variant", impact="LOW", covered=True)
        self.assertIsNone(self.tier(criteria=("PS2", "PM2_Supporting"), **kw)[0])
        self.assertEqual(self.tier(criteria=("PS2", "PM2_Supporting", "PP3"), **kw)[0], 2)
        self.assertEqual(self.tier(consequence="splice_donor_5th_base_variant&intron_variant", impact="LOW", criteria=("PS2",))[0], 2)

    def test_intronic_de_novo_with_pp3_is_tier_2(self):
        t, _ = self.tier(consequence="intron_variant", impact="MODIFIER", criteria=("PS2", "PP3"), covered=False)
        self.assertEqual(t, 2)

    def test_thin_parent_puts_the_de_novo_call_in_doubt(self):
        t, r = self.tier(parent_dp=5)
        self.assertIsNone(t)  # PS2 not counted: 1 point (PM2), no support
        self.assertEqual(r.stats["de_novo_calls_in_doubt"], 1)
        self.assertEqual(r.annotated[0].fv.points, 1)

    def test_de_novo_without_effect_is_not_evidence_on_a_listed_gene(self):
        """An intronic de novo call with PS2 (4 points) in a listed gene: PS2 does not count without a predicted effect."""
        t, r = self.tier(consequence="intron_variant", impact="MODIFIER", criteria=("PS2", "PM2_Supporting"), covered=False, lists=("GENEA",))
        self.assertIsNone(t)
        self.assertEqual(r.annotated, [])

    def test_false_tier_1_patterns(self):
        """Patterns that reached tier 1 on a broad cancer gene list in real genomes, none of them believable."""
        listed = dict(lists=("GENEA",))
        # PVS1 on a non-coding transcript, inherited: no protein, so no null variant.
        t, r = self.tier(acmg="LP", criteria=("PVS1",), consequence="splice_acceptor_variant&non_coding_transcript_variant",
                         impact="HIGH", mother=(0, 1), **listed)
        self.assertIsNone(t)
        # A homozygous 'de novo' insertion downstream of the gene, LP by PS2 + PM3 + PM2: a genotyping artefact.
        rows = self.run_case(acmg="LP", criteria=("PS2", "PM2_Supporting", "PM3_Supporting"), consequence="downstream_gene_variant",
                             impact="MODIFIER", **listed)
        self.assertEqual([f.tier for f in rows.findings], [])
        # The same criteria on a frameshift, homozygous in the child with reference parents: in doubt, PS2 not counted.
        hom = self.run_case_gt((1, 1), acmg="LP", criteria=("PS2", "PM2_Supporting", "PM3_Supporting"), consequence="frameshift_variant", impact="HIGH")
        self.assertNotIn(1, [f.tier for f in hom.findings])
        self.assertTrue(any("homozygous in the proband but carried by neither parent" in x for f in hom.findings for x in f.flags))
        self.assertTrue(any("rests on criteria not counted here (PS2)" in x for f in hom.findings for x in f.flags))

    def test_true_de_novo_null_variant_stays_tier_1(self):
        t, r = self.tier(acmg="P", criteria=("PVS1", "PM2_Supporting", "PM6"), consequence="frameshift_variant", impact="HIGH", lists=("GENEA",))
        self.assertEqual(t, 1)
        self.assertEqual(r.findings[0].variants[0].tier_class, "P")

    def run_case_gt(self, proband, **kw):
        from vprio.case import GeneList
        from vprio.fastvep import AnnotatedVariant, GeneAnnot
        from vprio.prioritise import Settings, prioritise

        gene = GeneAnnot("GENEA", consequence=kw["consequence"], impact=kw["impact"], acmg_class=kw["acmg"], acmg_criteria=list(kw["criteria"]))
        gts = {"P": Genotype(proband, dp=30), "M": Genotype((0, 0), dp=30), "F": Genotype((0, 0), dp=30)}
        v = AnnotatedVariant(key=("4", 1000, "C", "T"), chrom="4", pos=1000, ref="C", alt="T", filter="PASS", genes=[gene], genotypes=gts)
        case = resolve_case(["P", "M", "F"], None, "P", "M", "F", "female")
        return prioritise([v], {}, None, case, [GeneList("cancer", genes={"GENEA"})], phenotype_given=True, settings=Settings(), assembly="GRCh38")

    def test_hemizygous_de_novo_is_not_doubted(self):
        from vprio.case import GeneList
        from vprio.fastvep import AnnotatedVariant, GeneAnnot
        from vprio.prioritise import Settings, prioritise

        gene = GeneAnnot("GENEX", consequence="stop_gained", impact="HIGH", acmg_class="P", acmg_criteria=["PVS1", "PS2", "PM2_Supporting"])
        gts = {"P": Genotype((1, 1), dp=30), "M": Genotype((0, 0), dp=30), "F": Genotype((0,), dp=30)}
        v = AnnotatedVariant(key=("X", 50_000_000, "C", "T"), chrom="X", pos=50_000_000, ref="C", alt="T", filter="PASS", genes=[gene], genotypes=gts)
        case = resolve_case(["P", "M", "F"], None, "P", "M", "F", "male")
        r = prioritise([v], {}, None, case, [GeneList("l", genes={"GENEX"})], phenotype_given=True, settings=Settings(), assembly="GRCh38")
        self.assertEqual(r.findings[0].tier, 1)
        self.assertEqual(r.stats["de_novo_calls_in_doubt"], 0)

    def test_gatk_possible_de_novo(self):
        self.assertEqual(self.tier(call="high")[0], 2)
        self.assertIsNone(self.tier(call="low")[0])
        self.assertIsNone(self.tier(call="none")[0])
        _, r = self.tier(call="none", lists=("GENEA",))
        f = r.findings[0]  # on the gene list: tier 3 as a protein-altering VUS, with the doubt shown
        self.assertEqual(f.tier, 3)
        self.assertTrue(any("de novo call in doubt (GATK's PossibleDeNovo does not call it)" in x for x in f.flags))

    def test_pm2_outside_gnomad_regions(self):
        # Not de novo (mother untyped), on a gene list, and PM2 + PP3_Moderate = 3 points inside gnomAD's regions; 2 outside them.
        kw = dict(criteria=("PM2_Supporting", "PP3_Moderate"), lists=("GENEA",), mother=(None, None))
        self.assertEqual(self.tier(**kw)[0], 2)
        t, r = self.tier(covered=False, **kw)
        self.assertEqual(t, 3)
        self.assertIn("PM2 not counted", "; ".join(r.findings[0].flags))
        self.assertEqual(r.stats["variants_outside_gnomad_regions"], 1)

    def test_lp_class_is_kept(self):
        """fastVEP's class is the class of record: an LP call outside gnomAD's regions stays LP, flagged."""
        t, r = self.tier(acmg="LP", criteria=("PVS1", "PM2_Supporting"), consequence="stop_gained", impact="HIGH", covered=False)
        self.assertEqual(t, 2)
        self.assertEqual(r.findings[0].variants[0].gene.acmg_class, "LP")

    def test_regions(self):
        from vprio.regions import Regions

        with tempfile.TemporaryDirectory() as d:
            bed = Path(d) / "t.bed"
            bed.write_text("chr4\t999\t1050\nchr4\t1040\t1100\nchrX\t10\t20\n")
            r = Regions.from_bed(bed)
        self.assertEqual(len(r), 2)  # the two chr4 intervals merge
        self.assertTrue(r.overlaps("4", 1000))  # BED start 999 is position 1000
        self.assertFalse(r.overlaps("4", 999))
        self.assertTrue(r.overlaps("chr4", 1100))
        self.assertFalse(r.overlaps("4", 1101))
        self.assertTrue(r.overlaps("4", 990, 1000))  # a deletion reaching into the region
        self.assertTrue(r.overlaps("X", 11) and not r.overlaps("X", 21) and not r.overlaps("7", 1000))

    def test_keep_marks_coverage_and_drops_doubtful_noise(self):
        from vprio.fastvep import AnnotatedVariant, GeneAnnot
        from vprio.prioritise import Settings
        from vprio.regions import Regions
        from vprio.runner import make_keep

        case = resolve_case(["P", "M", "F"], None, "P", "M", "F", "female")
        keep = make_keep(case, Settings(), set(), Regions({"4": [(999, 1050)]}))

        def variant(pos, criteria, parent_dp=30, mother=(0, 0)):
            g = GeneAnnot("GENEA", consequence="intron_variant", impact="MODIFIER", acmg_class="VUS", acmg_criteria=list(criteria))
            gts = {"P": Genotype((0, 1), dp=30), "M": Genotype(mother, dp=parent_dp), "F": Genotype((0, 0), dp=30)}
            return AnnotatedVariant(key=("4", pos, "C", "T"), chrom="4", pos=pos, ref="C", alt="T", filter="PASS", genes=[g], genotypes=gts)

        inherited = ("PM2_Supporting", "PP3")
        inside, outside = variant(1000, inherited, mother=(0, 1)), variant(5000, inherited, mother=(0, 1))
        self.assertTrue(keep(inside) and inside.gnomad_covered)  # PM2 + PP3 = 2 points
        self.assertFalse(keep(outside) or outside.gnomad_covered is not False)  # PP3 alone = 1 point
        self.assertTrue(keep(variant(5000, ("PM6", "PP3"))))  # a trusted de novo call with PP3: 3 points
        self.assertFalse(keep(variant(5000, ("PM6", "PP3"), parent_dp=4)))  # in doubt: PP3 alone
        self.assertFalse(keep(variant(1000, ("PM6", "PM2_Supporting"))))  # no predicted effect: PM2 alone

    def test_reads_gatk_de_novo_calls(self):
        lines = [
            "##fileformat=VCFv4.2",
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|ACMG|ACMG_CRITERIA">',
            '##INFO=<ID=hiConfDeNovo,Number=.,Type=String,Description="High confidence possible de novo">',
            '##INFO=<ID=loConfDeNovo,Number=.,Type=String,Description="Low confidence possible de novo">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM\tF",
        ]
        rec = "4\t{pos}\t.\tC\tT\t50\tPASS\t{info}CSQ=T|missense_variant|MODERATE|GENEA|ENSG1|VUS|PS2\tGT:DP\t0/1:30\t0/0:30\t0/0:30"
        lines += [rec.format(pos=1, info="hiConfDeNovo=P;"), rec.format(pos=2, info="loConfDeNovo=X,P;"), rec.format(pos=3, info="")]
        got = [v.de_novo_call for v in read_annotated_vcf(lines, samples=["P", "M", "F"], proband="P")]
        self.assertEqual(got, ["high", "low", "none"])
        plain = [ln for ln in lines if "ConfDeNovo,Number" not in ln]
        self.assertEqual([v.de_novo_call for v in read_annotated_vcf(plain, samples=["P", "M", "F"], proband="P")], [None] * 3)


class ModeAndRankTests(unittest.TestCase):
    """Where a gene's mode comes from, PS2/PM6 on inherited variants, and what Exomiser's rank may tier."""

    def run_case(self, variants, gene_info, exomiser_rows=None, lists=(), parents=True):
        from vprio.case import GeneList
        from vprio.prioritise import Settings, prioritise

        if parents:
            case = resolve_case(["P", "M", "F"], None, "P", "M", "F", "female")
        else:
            case = resolve_case(["P"], None, sex="female")
        gl = [GeneList("cancer", genes=set(lists))] if lists else []
        return prioritise(variants, gene_info, exomiser_rows, case, gl, phenotype_given=True, settings=Settings(), assembly="GRCh38")

    def variant(self, pos, cls, criteria, consequence="stop_gained", impact="HIGH", mother=(0, 0), parents=True):
        from vprio.fastvep import AnnotatedVariant, GeneAnnot

        gene = GeneAnnot("GENEA", consequence=consequence, impact=impact, acmg_class=cls, acmg_criteria=list(criteria))
        gts = {"P": Genotype((0, 1), dp=30)}
        if parents:
            gts |= {"M": Genotype(mother, dp=30), "F": Genotype((0, 0), dp=30)}
        return AnnotatedVariant(key=("4", pos, "C", "T"), chrom="4", pos=pos, ref="C", alt="T", filter="PASS",
                                genes=[gene], genotypes=gts, de_novo_call="high")

    def exomiser_row(self, key, moi="AD", pheno=0.1):
        from vprio.exomiser import ExomiserRow

        return ExomiserRow(rank=1, gene="GENEA", moi=moi, p_value=None, gene_combined=None, gene_pheno=pheno,
                           gene_variant=None, variant_score=0.5, contributing=True, key=key, functional_class="",
                           hgvs="", acmg_class="", acmg_evidence="", disease_id="", disease_name="")

    def test_exomiser_mode_is_not_the_gene_mode(self):
        """Exomiser tests every mode: a de novo null allele in a recessive gene is a carrier, not a dominant finding."""
        from vprio.fastvep import GeneInfo

        v = self.variant(1000, "P", ("PVS1", "PS2", "PM2_Supporting"))
        rows = [self.exomiser_row(v.key, moi="AD")]
        r = self.run_case([v], {"GENEA": GeneInfo("GENEA", mois={"AR"})}, rows, lists=("GENEA",))
        self.assertFalse([f for f in r.findings if f.tier is not None])
        self.assertEqual(len(r.second_hits), 1)
        # With no annotation at all, every mode is tried (Exomiser's AD among them, but not because Exomiser said so).
        r = self.run_case([v], {}, rows, lists=("GENEA",))
        self.assertEqual(r.findings[0].tier, 1)
        self.assertIn("gene inheritance not annotated: every mode was tried", r.findings[0].flags)
        self.assertEqual(r.annotated[0].gene_inheritance, "AD/AR (not annotated; all tried)")

    def test_omim_fills_genes_clingen_has_not_curated(self):
        """OMIM's diseases and modes (HPO's annotations) apply when ClinGen and the gene lists name no mode."""
        from tests.fixtures import write_hpo_annotations
        from vprio import genedisease
        from vprio.fastvep import GeneInfo

        with tempfile.TemporaryDirectory() as d:
            links = genedisease.load(write_hpo_annotations(Path(d)))
            self.assertEqual(genedisease.version(d), "2026-12-09")
        # MENDELIAN only (no susceptibility, no Orphanet), no somatic-only disease; a NOT-qualified mode is ignored
        self.assertEqual(links["GENEA"], [("GENEA recessive disorder (OMIM:100001, AR)", frozenset({"AR"}))])
        self.assertNotIn("GENEB", links)
        self.assertEqual(len(links["USH2A"]), 2)
        info = {}
        self.assertEqual(genedisease.annotate(info, {"GENEA", "GENEC"}, links), 1)
        self.assertEqual((info["GENEA"].omim_mois, info["GENEA"].omim_diseases), ({"AR"}, ["GENEA recessive disorder (OMIM:100001, AR)"]))
        # A de novo null allele in an OMIM-recessive gene is a carrier, however Exomiser reported it
        v = self.variant(1000, "P", ("PVS1", "PS2", "PM2_Supporting"))
        r = self.run_case([v], info, [self.exomiser_row(v.key, moi="AD")], lists=("GENEA",))
        self.assertFalse([f for f in r.findings if f.tier is not None])
        self.assertEqual(r.annotated[0].gene_inheritance, "AR")
        self.assertEqual(r.annotated[0].disease, "GENEA recessive disorder (OMIM:100001, AR)")
        # ClinGen's curation, when there is one, leads; OMIM's does not add to it
        both = {"GENEA": GeneInfo("GENEA", omim=["GENEA disorder (ClinGen Definitive/AD, MONDO:0000001)"], mois={"AD"},
                                  omim_diseases=["GENEA recessive disorder (OMIM:100001, AR)"], omim_mois={"AR"})}
        r = self.run_case([v], both, lists=("GENEA",))
        self.assertEqual((r.findings[0].tier, r.findings[0].moi), (1, "AD"))
        self.assertTrue(r.findings[0].disease.startswith("GENEA disorder (ClinGen"))
        # OMIM's modes and diseases come before ClinGen's weak curations
        refuted = "hearing loss (ClinGen Refuted/AD, MONDO:0019497)"
        weak = {"GENEA": GeneInfo("GENEA", omim=[refuted], weak_mois={"AD"}, omim_mois={"AR"},
                                  omim_diseases=["GENEA recessive disorder (OMIM:100001, AR)"])}
        r = self.run_case([v], weak, lists=("GENEA",))
        self.assertFalse([f for f in r.findings if f.tier is not None])
        self.assertEqual(r.annotated[0].disease, "GENEA recessive disorder (OMIM:100001, AR)")
        weak["GENEA"].omim_diseases, weak["GENEA"].omim_mois = [], set()
        self.assertEqual(self.run_case([v], weak, lists=("GENEA",)).annotated[0].disease, refuted)  # all there is

    def test_weak_clingen_curation_sets_no_mode(self):
        from vprio.fastvep import GeneInfo, _gene_info
        from vprio.inheritance import weak_validity

        self.assertTrue(weak_validity("colorectal cancer (ClinGen Limited/AD, MONDO:0005575)"))
        self.assertTrue(weak_validity("hereditary breast carcinoma (ClinGen Refuted/AD, MONDO:0016419)"))
        self.assertTrue(weak_validity("familial ovarian cancer (ClinGen No Known Disease Relationship/AD, MONDO:0016248)"))
        self.assertFalse(weak_validity("Bloom syndrome (ClinGen Definitive/AR, MONDO:0008876)"))
        info = {}
        fields = {"FV_OMIM": ["SYMBOL", "PHENOTYPES"]}
        _gene_info({"FV_OMIM": "GENEA|Bloom syndrome (ClinGen Definitive/AR%2C MONDO:0008876)&colorectal cancer (ClinGen Limited/AD%2C MONDO:0005575)"}, fields, info)
        self.assertEqual((info["GENEA"].mois, info["GENEA"].weak_mois), ({"AR"}, {"AD"}))
        v = self.variant(1000, "P", ("PVS1", "PS2", "PM2_Supporting"))
        r = self.run_case([v], info, lists=("GENEA",))
        self.assertFalse([f for f in r.findings if f.tier is not None])
        # A weak curation is used when it is all there is.
        r = self.run_case([v], {"GENEA": GeneInfo("GENEA", weak_mois={"AD"})}, lists=("GENEA",))
        self.assertEqual(r.findings[0].tier, 1)

    def test_inherited_variant_does_not_count_pm6(self):
        from vprio.prioritise import FindingVariant

        v = self.variant(1000, "P", ("PVS1", "PM6"), mother=(0, 1))
        g, pgt = v.genes[0], v.genotypes["P"]
        inherited = FindingVariant(v, g, pgt, "het", "maternal")
        self.assertEqual((inherited.criteria, inherited.tier_class), (["PVS1"], "LP"))
        self.assertEqual(FindingVariant(v, g, pgt, "het", "de_novo").tier_class, "P")

    def test_exomiser_rank_tiers_only_what_exomiser_reported(self):
        from vprio.fastvep import GeneInfo

        reported = self.variant(1000, "VUS", ("PM2_Supporting",), consequence="missense_variant", impact="MODERATE", parents=False)
        removed = self.variant(2000, "VUS", ("PM2_Supporting",), consequence="missense_variant", impact="MODERATE", parents=False)
        r = self.run_case([reported, removed], {"GENEA": GeneInfo("GENEA", mois={"AD"})}, [self.exomiser_row(reported.key)], parents=False)
        tiers = {f.variants[0].variant.key[1]: f.tier for f in r.findings}
        self.assertEqual(tiers, {1000: 3})
        untiered = {a.fv.variant.key[1]: a.finding.tier if a.finding else None for a in r.annotated}
        self.assertEqual(untiered[2000], None)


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

    def test_gene_list_bed(self):
        """A BED gene list: the name column is the symbol, and an Ensembl ID column is read too, not the chromosome."""
        bed = Path(self.tmp.name) / "cancer.bed"
        bed.write_text("17\t7661779\t7687538\tTP53\tENSG00000141510\n13\t48303747\t48481890\tRB1\tENSG00000139687\n")
        gl = load_gene_list(f"cancer={bed}")
        self.assertEqual(gl.genes, {"TP53", "RB1"})
        self.assertEqual(gl.gene_ids, {"ENSG00000141510", "ENSG00000139687"})
        self.assertFalse(gl.contains("17"))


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
