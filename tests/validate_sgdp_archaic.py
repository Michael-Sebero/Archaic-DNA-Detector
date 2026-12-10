#!/usr/bin/env python3
"""
Checks archaic-dna-detector.py on present-day genomes from the Simons Genome Diversity
Project (Mallick et al. 2016), pulled down to the 1240K SNPs and packaged by the
Poseidon framework (2016_Mallick_SGDP1240K_diploid_pulldown, about 55 MB).

Each genome is written as a 23andMe-style file holding a random third of the panel's
SNPs, roughly what a consumer array shares with the panel, and the result is compared
with what the population's history predicts: East Asian genomes should fall on the
Yellow River reference, Europeans on the Indo-European and Finno-Ugric groups, South
Asians largely on the Indo-Iranian ones, and Finns, Estonians, Saami and Mansi should
list a Finno-Ugric group among their top five.

Usage: python3 tests/validate_sgdp_archaic.py [--fraction 0.33] [--all]
"""

import argparse
import importlib.util
import io
import os
import random
import shutil
import sys
import tempfile
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCRIPT = os.path.join(ROOT, "archaic-dna-detector.py")
CACHE = os.path.join(HERE, ".cache")
URL = "https://server.poseidon-adna.org/zip_file/2016_Mallick_SGDP1240K_diploid_pulldown?archive=community-archive"

spec = importlib.util.spec_from_file_location("detector", SCRIPT)
detector = importlib.util.module_from_spec(spec)
spec.loader.exec_module(detector)

# SGDP group -> (family that must hold at least `share` of the ancestry, share)
EXPECT = {
    "Han": ("Non-Indo-European", 0.8), "Japanese": ("Non-Indo-European", 0.8), "Dai": ("Non-Indo-European", 0.8),
    "Korean": ("Non-Indo-European", 0.8),
    "English": ("IE+FU", 0.8), "Orcadian": ("IE+FU", 0.8), "Icelandic": ("IE+FU", 0.8),
    "French": ("IE+FU", 0.7), "Estonian": ("IE+FU", 0.8), "Finnish": ("IE+FU", 0.8),
    "Russian": ("IE+FU", 0.8), "Hungarian": ("IE+FU", 0.7), "Polish": ("IE+FU", 0.8),
    "Norwegian": ("IE+FU", 0.8), "Czech": ("IE+FU", 0.8), "Spanish": ("IE+FU", 0.6), "Greek": ("IE+FU", 0.6),
    "Bulgarian": ("IE+FU", 0.7), "Albanian": ("IE+FU", 0.7),
    "Punjabi": ("Indo-Iranian", 0.4), "Pathan": ("Indo-Iranian", 0.4), "Kalash": ("Indo-Iranian", 0.4),
}
# Groups that should list a Finno-Ugric population among the top five.
FINNO_UGRIC = {"Finnish", "Saami", "Mansi", "Estonian"}
NUMERIC = {"1": "A", "2": "C", "3": "G", "4": "T"}


def fetch():
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, "SGDP1240K.zip")
    if not os.path.exists(path):
        print(f"downloading {URL}", file=sys.stderr)
        urllib.request.urlretrieve(URL, path + ".part")
        os.replace(path + ".part", path)
    return zipfile.ZipFile(path)


def member(z, suffix):
    return next(m for m in z.namelist() if m.endswith(suffix))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fraction", type=float, default=0.33, help="share of panel SNPs written per genome")
    ap.add_argument("--all", action="store_true", help="every SGDP genome, not only the checked groups")
    ap.add_argument("--keep", help="also write the generated 23andMe-style files to this folder")
    args = ap.parse_args()

    panel = detector.Panel(detector.DEFAULT_DB)
    by_pos = {(panel.chrom[i], panel.pos37[i]): i for i in range(panel.n)}
    z = fetch()
    fam = [line.split()[1] for line in io.TextIOWrapper(z.open(member(z, ".fam")))]
    groups = {}
    with io.TextIOWrapper(z.open(member(z, ".janno"))) as f:
        header = f.readline().rstrip("\n").split("\t")
        ci, cg = header.index("Poseidon_ID"), header.index("Group_Name")
        for line in f:
            p = line.rstrip("\n").split("\t")
            groups[p[ci]] = p[cg].split(";")[0].rsplit(".", 1)[0]
    wanted = [i for i, pid in enumerate(fam)
              if not groups.get(pid, "").startswith("Ignore")
              and (args.all or groups.get(pid) in EXPECT or groups.get(pid) in FINNO_UGRIC)]

    rows = []
    with io.TextIOWrapper(z.open(member(z, ".bim"))) as f:
        for s, line in enumerate(f):
            p = line.split()
            if p[0].isdigit() and (int(p[0]), int(p[3])) in by_pos:
                # This package writes alleles as PLINK numeric codes (1 = A, 2 = C, 3 = G, 4 = T).
                a1, a2 = (NUMERIC.get(a, a) for a in (p[4], p[5]))
                rows.append((s, p[1], p[0], p[3], a1, a2))
    rng = random.Random(2016)
    rows = [r for r in rows if rng.random() < args.fraction]
    row_len = (len(fam) + 3) // 4
    wanted_rows = {r[0] for r in rows}
    geno = {i: [] for i in wanted}
    with z.open(member(z, ".bed")) as f:
        f.read(3)
        last = max(wanted_rows)
        for s in range(last + 1):
            row = f.read(row_len)
            if s in wanted_rows:
                for i in wanted:
                    geno[i].append((row[i // 4] >> ((i % 4) * 2)) & 3)

    class Args:
        build = "auto"
        exclude = set()
        ridge = detector.DEFAULT_RIDGE

    passed = failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i in wanted:
            pid = fam[i]
            path = os.path.join(tmp, pid + ".txt")
            with open(path, "w") as out:
                out.write("# rsid\tchromosome\tposition\tgenotype\n")
                for (s, rsid, chrom, pos, a1, a2), code in zip(rows, geno[i]):
                    gt = {0: a1 + a1, 2: a1 + a2, 3: a2 + a2}.get(code)
                    if gt:
                        out.write(f"{rsid}\t{chrom}\t{pos}\t{gt}\n")
            if args.keep:
                os.makedirs(args.keep, exist_ok=True)
                shutil.copy(path, os.path.join(args.keep, f"genome_{pid.replace('.DG', '')}.txt"))
            r = detector.analyse(detector.read_sample(path, panel), panel, Args)
            group = groups[pid]
            if r["status"] != "ok":
                print(f"FAIL  {group:<16}{pid:<16}{r['reason']}")
                failed += 1
                continue
            fams = dict(r["families"])
            top = ", ".join(f"{c['population']} {c['share'] * 100:.0f}%" for c in r["components"][:5])
            ok = True
            if group in EXPECT:
                family, need = EXPECT[group]
                got = (1 - fams.get("Non-Indo-European", 0.0)) if family == "IE+FU" else fams.get(family, 0.0)
                ok = got >= need
            if group in FINNO_UGRIC:
                ok = ok and any(c["family"] == "Finno-Ugric" for c in r["components"][:5])
            checked = group in EXPECT or group in FINNO_UGRIC
            if checked:
                passed += ok
                failed += not ok
            tag = ("PASS" if ok else "FAIL") if checked else "    "
            print(f"{tag}  {group:<16}{pid:<16}{r['qc']['panel_snps_used']:>7,}  {top}")
    print(f"\n{passed} passed, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
