#!/usr/bin/env python3
"""
Self-contained checks for archaic-dna-detector.py.

Simulates genomes from the reference panel (genotypes drawn from one population's
allele frequencies, or from a known mixture of two), writes them in each supported
vendor format and checks the estimated shares. Needs only adb.tsv.gz.
"""

import bz2
import gzip
import importlib.util
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCRIPT = os.path.join(ROOT, "archaic-dna-detector.py")
DB = os.path.join(ROOT, "adb.tsv.gz")

spec = importlib.util.spec_from_file_location("detector", SCRIPT)
detector = importlib.util.module_from_spec(spec)
spec.loader.exec_module(detector)

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
results = []


class Args:
    build = "auto"
    exclude = set()
    ridge = detector.DEFAULT_RIDGE


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


def resampled_panel(panel, snps, rng):
    """A copy of the panel whose frequencies at snps are re-estimated from the stored ones.

    The stored frequencies serve as the populations' true frequencies; each is drawn again from as
    many individuals as the panel used (binomial; normal approximation above 60), which is the
    sampling noise a real panel carries and the tool corrects for. Genomes are simulated from the
    true frequencies and analysed against this noisy copy.
    """
    copy = object.__new__(type(panel))
    copy.__dict__.update(panel.__dict__)
    copy.freqs = list(panel.freqs)
    copy._index = panel._index
    levels = int(panel.levels)
    for i in snps:
        chars = []
        for k in range(panel.k):
            p = panel.decode[panel.freqs[i][k]]
            n = int(round(1.0 / panel.inv_count[panel.counts[i][k]] + 1.0))
            if n <= 60:
                a = sum(rng.random() < p for _ in range(n))
            else:
                a = min(n, max(0, int(round(rng.gauss(n * p, (n * p * (1 - p)) ** 0.5)))))
            chars.append(chr(33 + int(round(a / n * levels))))
        copy.freqs[i] = "".join(chars)
    return copy


def simulate(panel, snps, mix, rng):
    """Genotype calls {panel index: 'AG'} drawn from sum(share * frequency) of the populations in mix."""
    calls = {}
    for i in snps:
        fr = panel.freqs[i]
        p = sum(share * panel.decode[fr[k]] for k, share in mix.items())
        a1, a2 = panel.alleles[i]
        calls[i] = "".join(a1 if rng.random() < p else a2 for _ in range(2))
    return calls


def sample_from(panel, calls, label="sim"):
    s = detector.Sample(label)
    index = panel.index()
    for i, gt in calls.items():
        s.add(str(panel.chrom[i]), panel.pos37[i], f"rs{panel.rs[i]}" if panel.rs[i] else "", gt, index)
    return s


def share(result, key):
    return next(c["share"] for c in result["components"] if c["key"] == key)


def model_tests(truth):
    rng = random.Random(20261210)
    truth.index()
    snps = sorted(rng.sample(range(truth.n), 40000))
    keys = [p["key"] for p in truth.pops]
    panel = resampled_panel(truth, snps, rng)

    # One simulated genome per population, drawn from that population's own frequencies.
    misses = []
    for k in range(panel.k):
        r = detector.analyse(sample_from(panel, simulate(truth, snps, {k: 1.0}, rng)), panel, Args)
        if r["status"] != "ok" or r["components"][0]["key"] != keys[k]:
            misses.append((keys[k], r.get("components", [{}])[0].get("key")))
    check(f"single population recovered as the top group, {panel.k} populations", not misses, f"misses {misses[:3]}")

    # Two-way mixtures of populations from different families. Without the ridge the shares are
    # recovered to within 10 points (the rest goes to near-identical relatives, such as Anglo-Saxons
    # for Vikings); with the default ridge part of each share moves to the closest relatives of the
    # population, but the two true sources still lead.
    class NoRidge(Args):
        ridge = 0.0
    pairs = [("yamnaya", "etruscans", 0.5), ("vikings", "proto_saami", 0.7), ("sintashta", "yellow_river", 0.6),
             ("anglo_saxons", "swat_ia", 0.8), ("la_tene", "saka", 0.5)]
    for a, b, qa in pairs:
        ka, kb = keys.index(a), keys.index(b)
        s = sample_from(panel, simulate(truth, snps, {ka: qa, kb: 1 - qa}, rng))
        r = detector.analyse(s, panel, NoRidge)
        got_a, got_b = share(r, a), share(r, b)
        check(f"mixture {qa:.0%} {a} + {1 - qa:.0%} {b}, no ridge",
              abs(got_a - qa) <= 0.1 and abs(got_b - (1 - qa)) <= 0.1, f"estimated {got_a:.1%} + {got_b:.1%}")
        r = detector.analyse(s, panel, Args)
        top = {c["key"] for c in r["components"][:2]}
        check(f"mixture {qa:.0%} {a} + {1 - qa:.0%} {b}, default ridge: both sources on top",
              top == {a, b}, ", ".join(f"{c['key']} {c['share']:.0%}" for c in r["components"][:3]))

    # Shares sum to one and standard errors are reported.
    total = sum(c["share"] for c in r["components"])
    check("shares sum to 100%", abs(total - 1) < 1e-9, f"{total:.12f}")
    check("jackknife standard errors present", all(c["se"] is not None for c in r["components"][:5]))

    # --exclude removes a population and a whole family from the model.
    class Excl(Args):
        exclude = {keys.index("etruscans")} | {k for k, p in enumerate(panel.pops) if p["family"] == "Non-Indo-European"}
    calls = simulate(truth, snps, {keys.index("yamnaya"): 1.0}, rng)
    r = detector.analyse(sample_from(panel, calls), panel, Excl)
    check("--exclude leaves the populations out", all(c["family"] != "Non-Indo-European" for c in r["components"])
          and r["top"] == "Yamnaya", r["top"])

    # Few SNPs: still an estimate, with a warning; very few: no estimate.
    r = detector.analyse(sample_from(panel, dict(list(calls.items())[:1500])), panel, Args)
    check("1,500 SNPs gives a result with a warning", r["status"] == "ok" and any("imprecise" in w for w in r["warnings"]))
    r = detector.analyse(sample_from(panel, dict(list(calls.items())[:50])), panel, Args)
    check("50 SNPs gives no result", r["status"] == "no_result", r.get("reason"))
    return snps


def format_tests(panel, snps):
    rng = random.Random(7)
    keys = [p["key"] for p in panel.pops]
    calls = simulate(panel, snps[:15000], {keys.index("corded_ware"): 0.6, keys.index("la_tene"): 0.4}, rng)
    order = sorted(calls, key=lambda i: (panel.chrom[i], panel.pos37[i]))
    tmp = tempfile.mkdtemp(prefix="detector-test-")

    def rs(i):
        return f"rs{panel.rs[i]}" if panel.rs[i] else f"i{i}"

    def lines(fmt, items=order):
        return "".join(fmt(rs(i), panel.chrom[i], panel.pos37[i], calls[i]) + "\n" for i in items)

    def write(name, text, binary=False):
        path = os.path.join(tmp, name)
        with open(path, "wb" if binary else "w", newline="" if not binary else None) as f:
            f.write(text)
        return path

    h23 = "# This data file generated by 23andMe\n# reference human assembly build 37\n# rsid\tchromosome\tposition\tgenotype\n"
    body23 = lines(lambda r, c, p, g: f"{r}\t{c}\t{p}\t{g}")
    lifted = [i for i in order if panel.pos38[i]]
    files = {
        "23andMe": write("23andme.txt", h23 + body23),
        "23andMe .zip": None,
        "23andMe .gz": write("23andme.txt.gz", gzip.compress((h23 + body23).encode()), True),
        "23andMe .bz2": write("23andme.txt.bz2", bz2.compress((h23 + body23).encode()), True),
        "23andMe CRLF + BOM": write("crlf.txt", "﻿" + (h23 + body23).replace("\n", "\r\n")),
        "AncestryDNA": write("ancestry.txt", "#AncestryDNA raw data download\nrsid\tchromosome\tposition\tallele1\tallele2\n"
                             + lines(lambda r, c, p, g: f"{r}\t{c}\t{p}\t{g[0]}\t{g[1]}")),
        "FamilyTreeDNA / MyHeritage CSV": write("myheritage.csv", "# MyHeritage\nRSID,CHROMOSOME,POSITION,RESULT\n"
                                                + lines(lambda r, c, p, g: f'"{r}","{c}","{p}","{g}"')),
        "Illumina GSA report": write("gsa.txt", "[Header]\nGSGT Version\t2.0.4\n[Data]\n"
                                     "Sample Name\tSNP Name\tChr\tPosition\tAllele1 - Forward\tAllele2 - Forward\n"
                                     + lines(lambda r, c, p, g: f"1\t{r}\t{c}\t{p}\t{g[0]}\t{g[1]}")),
        "VCF (GRCh37)": write("sample.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                              + lines(lambda r, c, p, g: f"{c}\t{p}\t{r}\t{g[0]}\t{g[1] if g[1] != g[0] else '.'}"
                                                         f"\t.\tPASS\t.\tGT\t{'0/1' if g[0] != g[1] else '0/0'}")),
        "VCF (GRCh38, no rsIDs)": write("grch38.vcf", "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
                                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                                        + "".join(f"chr{panel.chrom[i]}\t{panel.pos38[i]}\t.\t{calls[i][0]}\t"
                                                  f"{calls[i][1] if calls[i][1] != calls[i][0] else '.'}\t.\tPASS\t.\tGT\t"
                                                  f"{'0|1' if calls[i][0] != calls[i][1] else '0|0'}\n" for i in lifted)),
        "build 36 (rsID only)": write("build36.txt", "# reference human assembly build 36\n# rsid\tchromosome\tposition\tgenotype\n"
                                      + lines(lambda r, c, p, g: f"{r}\t{c}\t{p + 17}\t{g}")),
        "reverse strand": write("flip.txt", h23 + lines(lambda r, c, p, g: f"{r}\t{c}\t{p}\t{COMP[g[0]]}{COMP[g[1]]}")),
    }
    zpath = os.path.join(tmp, "genome.zip")
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("genome_Jane_Doe_v5_Full.txt", h23 + body23)
    files["23andMe .zip"] = zpath

    def run(path):
        out = subprocess.run([sys.executable, SCRIPT, "--json", "--db", DB, path], capture_output=True, text=True)
        try:
            return json.loads(out.stdout)
        except json.JSONDecodeError:
            return {"status": "crash", "reason": out.stderr.strip().splitlines()[-1:]}

    def shares(r):
        return {c["key"]: c["share"] for c in r.get("components", [])}

    reference = run(files["23andMe"])
    check("reference file gives a result", reference.get("status") == "ok", reference.get("top", reference.get("reason")))
    ref = shares(reference)
    for name, path in files.items():
        r = run(path)
        got = shares(r)
        if name in ("VCF (GRCh38, no rsIDs)", "build 36 (rsID only)"):
            same = r.get("status") == "ok" and r.get("top") == reference.get("top")
            expect = {"VCF (GRCh38, no rsIDs)": "GRCh38", "build 36 (rsID only)": "rsID"}[name]
            same = same and r.get("coordinates") == expect
        else:
            same = r.get("status") == "ok" and all(abs(got.get(k, -1) - v) < 1e-9 for k, v in ref.items())
        check(f"format: {name}", same, f"{r.get('top') or r.get('reason')}, {r.get('qc', {}).get('panel_snps_used', 0):,} SNPs")

    def ranked_rows(*extra):
        out = subprocess.run([sys.executable, SCRIPT, "--db", DB, "--no-color", *extra, files["23andMe"]],
                             capture_output=True, text=True).stdout
        rows = [line.split() for line in out.splitlines() if re.match(r"^\s+\d+\s{2}\S", line)]
        return [float(next(t for t in row if t.endswith("%"))[:-1]) for row in rows]

    shares = ranked_rows()
    check("text output lists at most 10 populations, none below the 1% cutoff after the first",
          1 <= len(shares) <= 10 and all(v >= 1.0 for v in shares[1:]) and shares == sorted(shares, reverse=True),
          f"{len(shares)} listed: {shares}")
    shares = ranked_rows("--top", "3", "--min-share", "0")
    check("--top 3 --min-share 0 lists exactly 3", len(shares) == 3, f"{shares}")

    none = write("y_only.txt", h23 + "rs1\tY\t2655180\tA\nrs2\tMT\t16311\tC\n")
    r = run(none)
    check("file without autosomal rows gives no result", r.get("status") == "no_result", r.get("reason"))


def cli_tests():
    out = subprocess.run([sys.executable, SCRIPT, "--db", DB, "--populations"], capture_output=True, text=True)
    check("--populations lists the panel", out.returncode == 0 and "Sintashta" in out.stdout and "Corded Ware" in out.stdout)
    out = subprocess.run([sys.executable, SCRIPT, "--db", DB, "--exclude", "Atlantis", "x.txt"], capture_output=True, text=True)
    check("unknown --exclude name is an error", out.returncode == 2 and "Atlantis" in out.stderr)
    out = subprocess.run([sys.executable, SCRIPT, "--db", DB, "/nonexistent/file.txt"], capture_output=True, text=True)
    check("missing file reported, exit code 1", out.returncode == 1 and "file not found" in out.stdout)


def main():
    if not os.path.exists(DB):
        print(f"FAIL  reference panel missing: {DB}")
        return 1
    panel = detector.Panel(DB)
    snps = model_tests(panel)
    format_tests(panel, snps)
    cli_tests()
    print(f"{sum(results)}/{len(results)} passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
