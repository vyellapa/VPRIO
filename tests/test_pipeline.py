"""End-to-end runs through the command line, on the synthetic trio in tests/fixtures.py.

The tools are replaced by small stand-ins where a stage must run: a 'fastvep' that prints the
annotated fixture, and a 'java' that checks Exomiser's arguments and writes the variants.tsv fixture.
"""

from __future__ import annotations

import contextlib
import csv
import io
import json
import os
import shutil
import stat
import sys
import tempfile
import unittest
from pathlib import Path

from tests.fixtures import write_fixtures
from vprio.cli import main
from vprio.util import PipelineError

# The container image points VPRIO_CONFIG at its real config; these tests choose their own.
os.environ.pop("VPRIO_CONFIG", None)


def read_findings(out: Path) -> list[tuple[int, str, int, str, str]]:
    """(rank, gene, tier, moi, evidence) per finding, in rank order."""
    seen, rows = set(), []
    with open(out / "prioritised_variants.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["rank"] not in seen:
                seen.add(r["rank"])
                rows.append((int(r["rank"]), r["gene"], int(r["tier"]), r["moi"], r["inheritance_evidence"]))
    return rows


def read_annotated(out: Path) -> list[dict[str, str]]:
    with open(out / "annotated_variants.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def second_hit_genes(out: Path) -> list[str]:
    with open(out / "second_hit_flags.tsv") as fh:
        return [r["gene"] for r in csv.DictReader(fh, delimiter="\t")]


def executable(path: Path, body: str) -> Path:
    path.write_text(f"#!{sys.executable}\n{body}")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = Path(self.tmp.name)
        self.p = write_fixtures(self.d / "in")
        self.out = self.d / "out"

    def tearDown(self):
        self.tmp.cleanup()

    def run_cli(self, *extra: str) -> int:
        return main(["run", "--vcf", str(self.p["annotated"]), "--out", str(self.out), "--no-normalise", *extra])

    def test_full_case(self):
        rc = self.run_cli(
            "--fastvep-vcf", str(self.p["annotated"]), "--exomiser-tsv", str(self.p["exomiser"]),
            "--ped", str(self.p["ped"]), "--hpo-file", str(self.p["hpo"]), "--gene-list", str(self.p["panel"]),
        )
        self.assertEqual(rc, 0)
        findings = read_findings(self.out)
        self.assertEqual(
            [(r, g, t) for r, g, t, _, _ in findings],
            [(1, "SCN1A", 1), (2, "OTC", 1), (3, "CFTR", 1), (4, "NPHP4", 2), (5, "MT-TL1", 2), (6, "TUBB4A", 3)],
        )
        by_gene = {g: (moi, ev) for _, g, _, moi, ev in findings}
        self.assertEqual(by_gene["SCN1A"], ("AD", "de novo"))
        self.assertEqual(by_gene["OTC"][0], "XLR")  # XLD is ruled out: the carrier mother is unaffected
        self.assertEqual(by_gene["CFTR"], ("AR", "homozygous; both parents carriers"))
        self.assertEqual(by_gene["NPHP4"], ("AR", "compound heterozygous; one from each parent"))
        self.assertEqual(by_gene["TUBB4A"][1], "inheritance unknown (parents not fully genotyped)")
        self.assertEqual(second_hit_genes(self.out), ["USH2A"])
        genes = {g for _, g, *_ in findings}
        for excluded in ("KCNQ2", "TTN", "NIPBL", "COL11A2"):
            self.assertNotIn(excluded, genes)  # inherited from unaffected father; common; LowQual; not in proband
        # The annotated list holds every candidate, tiered ones first in rank order, then the rest.
        rows = read_annotated(self.out)
        self.assertEqual(
            [(r["gene"], r["tier"], r["rank"]) for r in rows],
            [("SCN1A", "1", "1"), ("OTC", "1", "2"), ("CFTR", "1", "3"), ("NPHP4", "2", "4"), ("NPHP4", "2", "4"),
             ("MT-TL1", "2", "5"), ("TUBB4A", "3", "6"), ("USH2A", "", ""), ("KCNQ2", "", "")],
        )
        by = {r["gene"]: r for r in rows}
        self.assertEqual((by["CFTR"]["chrom"], by["CFTR"]["pos"], by["CFTR"]["ref"], by["CFTR"]["alt"]), ("7", "117559590", "ATCT", "A"))
        self.assertEqual(by["SCN1A"]["inheritance_fit"], "AD: de novo")
        self.assertEqual(by["SCN1A"]["transmission"], "de_novo")
        self.assertEqual(by["USH2A"]["second_hit_flag"], "yes")
        self.assertEqual(by["USH2A"]["inheritance_fit"], "none: AR: no second variant on the other allele")
        self.assertEqual(by["KCNQ2"]["inheritance_fit"], "none: AD: inherited from unaffected father")
        self.assertEqual(by["KCNQ2"]["acmg_class"], "LP")
        doc = json.loads((self.out / "prioritised_variants.json").read_text())
        nphp4 = next(f for f in doc["findings"] if f["gene"] == "NPHP4")
        self.assertEqual([v["acmg"]["class"] for v in nphp4["variants"]], ["P", "VUS"])
        self.assertEqual(doc["stats"]["exomiser_variants_not_annotated"], 1)  # FAKE1 is not in the VCF
        # fastVEP's classes over every ALT the proband carries, before any filter
        classes = {k.rsplit("_", 1)[1]: v for k, v in doc["stats"].items() if k.startswith("fastvep_acmg_class_")}
        self.assertEqual(classes, {"P": 5, "LP": 3, "VUS": 3, "LB": 1})
        manifest = json.loads((self.out / "run_manifest.json").read_text())
        self.assertEqual(manifest["status"], "ok")
        self.assertEqual(manifest["inputs"]["hpo_terms"], ["HP:0001250", "HP:0001263"])
        html = (self.out / "report.html").read_text()
        self.assertIn("Tier 1 (3)", html)
        self.assertIn("Not a diagnostic report", html)

    def test_classification_only(self):
        """No phenotype and no gene list: nothing can reach tier 1."""
        self.assertEqual(self.run_cli("--fastvep-vcf", str(self.p["annotated"]), "--ped", str(self.p["ped"])), 0)
        tiers = {g: t for _, g, t, _, _ in read_findings(self.out)}
        self.assertEqual(tiers, {"SCN1A": 2, "OTC": 2, "CFTR": 2, "MT-TL1": 2, "NPHP4": 3})
        self.assertEqual(second_hit_genes(self.out), [])
        # Without phenotype or gene lists, the candidates below tier 3 are still listed, untiered.
        rows = read_annotated(self.out)
        self.assertEqual(len(rows), 9)
        self.assertEqual({r["gene"] for r in rows if not r["tier"]}, {"TUBB4A", "USH2A", "KCNQ2"})

    def test_gene_list_filter(self):
        rc = self.run_cli(
            "--fastvep-vcf", str(self.p["annotated"]), "--ped", str(self.p["ped"]),
            "--gene-list", str(self.p["panel"]), "--gene-list-mode", "filter",
        )
        self.assertEqual(rc, 0)
        self.assertEqual([(g, t) for _, g, t, _, _ in read_findings(self.out)], [("CFTR", 1), ("NPHP4", 2)])
        self.assertEqual(second_hit_genes(self.out), ["USH2A"])
        self.assertEqual([r["gene"] for r in read_annotated(self.out)], ["CFTR", "NPHP4", "NPHP4", "USH2A"])

    def test_exomiser_only(self):
        """Without fastVEP there is no classification; candidates come from Exomiser."""
        rc = main([
            "run", "--vcf", str(self.p["plain"]), "--out", str(self.out), "--no-normalise",
            "--exomiser-tsv", str(self.p["exomiser"]), "--ped", str(self.p["ped"]), "--hpo-file", str(self.p["hpo"]),
        ])
        self.assertEqual(rc, 0)
        self.assertEqual(
            [(g, t) for _, g, t, _, _ in read_findings(self.out)],
            [("SCN1A", 2), ("TUBB4A", 3), ("OTC", 3), ("NPHP4", 3)],
        )
        with open(self.out / "prioritised_variants.tsv") as fh:
            self.assertEqual({r["acmg_class"] for r in csv.DictReader(fh, delimiter="\t")}, {"not run"})

    def test_nothing_to_do(self):
        rc = main(["run", "--vcf", str(self.p["plain"]), "--out", str(self.out), "--ped", str(self.p["ped"])])
        self.assertEqual(rc, 2)
        self.assertEqual(json.loads((self.out / "run_manifest.json").read_text())["status"], "failed")

    def test_tools_run_as_configured(self):
        """fastVEP is streamed from a subprocess, and Exomiser gets its job files and flags."""
        fake_fastvep = executable(
            self.d / "fastvep",
            "import sys\n"
            "if '--version' in sys.argv: print('fastvep 0.0-test'); sys.exit(0)\n"
            "import os, shutil\n"
            "args = sys.argv[1:]\n"
            "if args[0] == 'sa-build':\n"
            "    assert args[args.index('--source') + 1] == 'spliceai', args\n"
            "    shutil.copy(args[args.index('-i') + 1], args[args.index('-o') + 1] + '.osa2'); sys.exit(0)\n"
            "assert args[0] == 'annotate' and '--acmg' in args and args[args.index('--proband') + 1] == 'PROBAND', args\n"
            "sa = args[args.index('--sa-dir') + 1]\n"
            "assert sorted(os.listdir(sa)) == ['clinvar.osa2', 'zz_exomiser_spliceai.osa2'], os.listdir(sa)\n"
            "assert os.path.islink(os.path.join(sa, 'clinvar.osa2'))\n"
            "assert 'SpliceAI=T|exomiser|0.31' in open(os.path.join(sa, 'zz_exomiser_spliceai.osa2')).read()\n"
            "sys.stderr.write('warning: --acmg is running on an incomplete reference stack: 4 of the 9 sources the classifier reads are not loaded: gnomAD allele frequencies (BA1, BS1, BS2, PM2).\\n')\n"
            f"sys.stdout.write(open({str(self.p['annotated'])!r}).read())\n",
        )
        fake_java = executable(
            self.d / "java",
            "import re, shutil, sys\n"
            "a = sys.argv[1:]\n"
            "if a and a[0] == '-version': print('openjdk 21-test'); sys.exit(0)\n"
            "assert 'analyse' in a and a[a.index('--assembly') + 1] == 'hg38' and a[a.index('--preset') + 1] == 'exome', a\n"
            "sample = open(a[a.index('--sample') + 1]).read()\n"
            "assert 'HP:0001250' in sample and 'pedigree:' in sample, sample\n"
            "assert '--ped' in a\n"
            "opts = open(a[a.index('--output') + 1]).read()\n"
            "outdir = re.search(r'outputDirectory: \"(.+)\"', opts).group(1)\n"
            f"shutil.copy({str(self.p['exomiser'])!r}, outdir + '/exomiser.variants.tsv')\n",
        )
        gff3 = self.d / "genes.gff3"
        gff3.write_text("##gff-version 3\n")
        shared = self.d / "sa"
        shared.mkdir()
        (shared / "clinvar.osa2").write_text("shared")
        jar = self.d / "exomiser-cli-15.1.1.jar"
        jar.write_text("")
        config = self.d / "config.toml"
        config.write_text(
            f'[general]\nassembly = "GRCh38"\nhpo_annotations = "{self.p["hpo_annotations"]}"\n\n'
            f'[exomiser]\nenabled = true\njava = "{fake_java}"\njar = "{jar}"\ndata_directory = "{self.d}"\ndata_version = "2602"\n\n'
            f'[fastvep]\nenabled = true\nbinary = "{fake_fastvep}"\ngff3 = "{gff3}"\nsa_dir = "{shared}"\n'
        )
        rc = main([
            "run", "--vcf", str(self.p["plain"]), "--out", str(self.out), "--no-normalise", "--config", str(config),
            "--ped", str(self.p["ped"]), "--hpo-file", str(self.p["hpo"]), "--gene-list", str(self.p["panel"]),
        ])
        self.assertEqual(rc, 0, (self.out / "logs" / "vprio.log").read_text())
        self.assertEqual([g for _, g, *_ in read_findings(self.out)], ["SCN1A", "OTC", "CFTR", "NPHP4", "MT-TL1", "TUBB4A"])
        manifest = json.loads((self.out / "run_manifest.json").read_text())
        self.assertTrue(manifest["stages"]["exomiser"].startswith("ran"))
        self.assertTrue(manifest["stages"]["fastvep"].startswith("ran"))
        self.assertEqual(manifest["tools"]["fastvep"], "fastvep 0.0-test")
        # Exomiser's SpliceAI scores for its SNVs reached fastVEP; the shared directory is left as it was
        self.assertEqual(manifest["stats"]["fastvep_exomiser_spliceai_snvs"], 2)
        self.assertEqual(sorted(x.name for x in shared.iterdir()), ["clinvar.osa2"])
        scn1a = next(r for r in read_annotated(self.out) if r["gene"] == "SCN1A")
        self.assertEqual((scn1a["exomiser_acmg_class"], scn1a["exomiser_spliceai"]), ("LIKELY_PATHOGENIC", "0.31"))
        self.assertEqual(scn1a["exomiser_acmg_evidence"], "PM2_Supporting")
        # OMIM's diseases (HPO's annotations) reached the one scenario gene they name; ClinGen's still lead
        self.assertEqual(manifest["stats"]["omim_annotated_genes"], 1)
        self.assertEqual(manifest["inputs"]["hpo_annotations"]["version"], "2026-12-09")
        ush2a = next(r for r in read_annotated(self.out) if r["gene"] == "USH2A")
        self.assertTrue(ush2a["disease"].startswith("Usher syndrome type 2A (ClinGen"), ush2a["disease"])
        # fastVEP's warning about a stack with sources missing reaches the top of the report
        self.assertEqual(len(manifest["warnings"]), 1)
        self.assertIn("incomplete reference stack", manifest["warnings"][0])
        self.assertIn("class='warn'", (self.out / "report.html").read_text())

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools not installed")
    def test_normalise_with_bcftools(self):
        from vprio.case import load_ped, resolve_case
        from vprio.config import Config
        from vprio.runner import normalise
        from vprio.util import open_text

        vcf = self.d / "multi.vcf"
        lines = self.p["plain"].read_text().splitlines()
        header = [ln for ln in lines if ln.startswith("##")]
        header.append('##INFO=<ID=CSQ,Number=.,Type=String,Description="An earlier VEP run. Format: Allele|Consequence">')
        header += [ln for ln in lines if ln.startswith("#CHROM")]
        multi = "\t".join(["1", "5875102", "m1", "CT", "C,CTT", "50", "PASS", "CSQ=-|frameshift_variant", "GT", "1/2", "0/1", "0/2"])
        vcf.write_text("\n".join(header + [multi]) + "\n")
        case = resolve_case(["PROBAND", "MOTHER", "FATHER"], load_ped(self.p["ped"]))
        work, logs = self.d / "work", self.d / "logs"
        work.mkdir()
        out = normalise(Config(), vcf, case, None, work, logs, {})
        from vprio.vcf import minimal_key

        with open_text(out) as fh:
            text = fh.read()
        body = [ln.split("\t") for ln in text.splitlines() if not ln.startswith("#")]
        # Split into one ALT per record, genotypes recoded; without a FASTA the padding is kept,
        # and the join key reads CT>CTT and C>CT as the same insertion.
        self.assertEqual([(r[3], r[4], r[9]) for r in body], [("CT", "C", "1/0"), ("CT", "CTT", "0/1")])
        self.assertNotIn("CSQ", text)  # the earlier annotation is gone, so fastVEP's will be the only one
        self.assertEqual({r[7] for r in body}, {"."})
        self.assertEqual(minimal_key("1", 5875102, "CT", "CTT"), ("1", 5875102, "C", "CT"))
        self.assertTrue(Path(str(out) + ".tbi").exists())


    @unittest.skipUnless(shutil.which("bcftools"), "bcftools not installed")
    def test_normalise_renames_contigs(self):
        """A VCF that says chr1 and chrM against a reference that says 1 and MT, plus a decoy contig."""
        from vprio.case import resolve_case
        from vprio.config import Config
        from vprio.runner import normalise
        from vprio.util import open_text
        from vprio.vcf import parse_header

        seq1, seqm = "ACGT" * 25, "GATC" * 25
        fasta = self.d / "ref.fa"
        fasta.write_text(f">1\n{seq1}\n>MT\n{seqm}\n")
        Path(str(fasta) + ".fai").write_text(f"1\t100\t3\t100\t101\nMT\t100\t{3 + 101 + 4}\t100\t101\n")
        vcf = self.d / "chr.vcf"
        rows = [("chr1", 10, seq1[9], "T"), ("chrM", 73, seqm[72], "A" if seqm[72] != "A" else "C"), ("chrUn_decoy", 5, "A", "G")]
        vcf.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=100>\n##contig=<ID=chrM,length=100>\n##contig=<ID=chrUn_decoy,length=50>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            + "".join(f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT\t0/1\n" for c, p, r, a in rows)
        )
        with open_text(vcf) as fh:
            header = parse_header(fh)
        cfg = Config()
        cfg.reference_fasta = str(fasta)
        work, logs = self.d / "work", self.d / "logs"
        work.mkdir()
        info: dict = {}
        out = normalise(cfg, vcf, resolve_case(["S1"], None), None, work, logs, {}, header.contigs, info)
        with open_text(out) as fh:
            body = [ln.split("\t")[:2] for ln in fh if not ln.startswith("#")]
        self.assertEqual(body, [["1", "10"], ["MT", "73"]])
        self.assertEqual(info["contigs_renamed"], {"chr1": "1", "chrM": "MT"})
        self.assertEqual(info["contigs_dropped"], ["chrUn_decoy"])

        # Without ##contig lines bcftools cannot select samples: say so, and how to add them.
        bare = self.d / "bare.vcf"
        bare.write_text("".join(ln for ln in vcf.read_text().splitlines(keepends=True) if not ln.startswith("##contig")))
        with self.assertRaisesRegex(PipelineError, "no ##contig header lines"):
            normalise(cfg, bare, resolve_case(["S1"], None), None, work, logs, {}, [], {})


class CheckCommandTests(unittest.TestCase):
    def test_check(self):
        with tempfile.TemporaryDirectory() as d:
            cfg = Path(d) / "c.toml"
            cfg.write_text('[fastvep]\nenabled = true\nbinary = "/nonexistent/fastvep"\n')
            self.assertEqual(main(["check", "--config", str(cfg)]), 1)
            cfg.write_text("[general]\nassembly = \"GRCh38\"\n")
            self.assertEqual(main(["check", "--config", str(cfg)]), 0 if shutil.which("bcftools") else 1)
            cfg.write_text("[fastvep]\nenabeld = true\n")
            self.assertEqual(main(["check", "--config", str(cfg)]), 2)  # typo in a key is an error

    def test_check_names_missing_sources(self):
        """An incomplete annotation stack is reported by name, with the probe's full report below the table."""
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            fastvep = executable(d / "fastvep", "print('fastvep 0.6.2')\n")
            probe = d / "check_acmg_stack.py"
            probe.write_text(
                "import sys\n"
                "print('REVEL     revel     MISSING')\n"
                "print('INCOMPLETE: 2 source(s) answered nothing: REVEL, SpliceAI')\n"
                "print('See docs/ACMG_SETUP.md for what each one unlocks.')\n"
                "sys.exit(1)\n"
            )
            (d / "sa").mkdir()
            (d / "genes.gff3").write_text("")
            cfg = d / "c.toml"
            cfg.write_text(
                f'[fastvep]\nenabled = true\nbinary = "{fastvep}"\ngff3 = "{d / "genes.gff3"}"\n'
                f'sa_dir = "{d / "sa"}"\ncheck_stack_script = "{probe}"\n'
            )
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                self.assertEqual(main(["check", "--config", str(cfg)]), 1)
            text = buf.getvalue()
            self.assertRegex(text, r"FAIL\s+fastVEP annotation stack\s+INCOMPLETE: 2 source\(s\) answered nothing: REVEL, SpliceAI")
            self.assertIn("  REVEL     revel     MISSING", text)


if __name__ == "__main__":
    os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
    unittest.main()
