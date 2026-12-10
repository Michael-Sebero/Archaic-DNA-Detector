#!/usr/bin/env python3
"""
Build adb.tsv.gz, the ancient reference panel used by archaic-dna-detector.py.

Genotypes: Allen Ancient DNA Resource (AADR) v62.0, 1240K SNP set (Mallick et al. 2024,
           https://reich.hms.harvard.edu/allen-ancient-dna-resource-aadr-downloadable-genotypes-present-day-and-ancient-dna-data),
           as packaged by the Poseidon framework (https://www.poseidon-adna.org, aadr-archive):
           AADR_v62_1240K_EuropeAncientNorth, _EuropeAncientSouth and _BeyondAncient.
Liftover:  UCSC hg19ToHg38.over.chain.gz, for the GRCh38 positions.

For every population in PANEL the script selects the published individuals of the
AADR groups listed for it, counts their alleles at each autosomal 1240K SNP and
writes the allele frequencies. Pseudo-haploid individuals (most ancient genomes)
contribute one allele per SNP; diploid ones contribute the mean of their two.

Needs network access once (about 4 GB, or --aadr pointing at local copies of the
packages, unpacked or as the zip files the Poseidon server delivers). The tool
itself never touches the network.
"""

import argparse
import bisect
import collections
import gzip
import hashlib
import io
import math
import os
import re
import shutil
import sys
import time
import urllib.request
import zipfile
from array import array
from operator import itemgetter

POSEIDON = "https://server.poseidon-adna.org/zip_file/{}?archive=aadr-archive"
PACKAGES = ["AADR_v62_1240K_EuropeAncientNorth", "AADR_v62_1240K_EuropeAncientSouth",
            "AADR_v62_1240K_BeyondAncient"]
CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"

# key, label, family, region, AADR group names (regular expressions, matched against the whole name).
# Every group is a published AADR label; individuals flagged by AADR as outliers, relatives,
# contaminated or low coverage carry suffixes (_o, rel., contam, _lc) and are never matched.
PANEL = [
    # Steppe and Bronze Age Indo-Europeans
    ("yamnaya", "Yamnaya", "Steppe Bronze Age", "Pontic-Caspian steppe",
     [r"(Russia|Ukraine|Bulgaria|Hungary|Moldova)_[A-Za-z_]*Yamnaya"]),
    ("afanasievo", "Afanasievo", "Steppe Bronze Age", "Altai, Russia", [r"Russia_Afanasievo"]),
    ("corded_ware", "Corded Ware", "Steppe Bronze Age", "Central and Northern Europe",
     [r"(Czechia|Germany|Poland|Estonia|Lithuania|Switzerland)_[A-Za-z_]*CordedWare(_\d)?"]),
    ("fatyanovo", "Fatyanovo", "Steppe Bronze Age", "Upper Volga, Russia",
     [r"Russia_(Ivanovo|Moscow|Tver|Yaroslavl)_Fatyanovo_BA"]),
    ("bell_beaker", "Bell Beaker (Continental)", "Steppe Bronze Age", "Central and Western Europe",
     [r"(Czechia|Germany|Netherlands|Poland|Hungary|France|Switzerland)_[A-Za-z_]*BellBeaker"]),
    ("bell_beaker_britain", "Bell Beaker (Britain)", "Steppe Bronze Age", "Britain",
     [r"(England|Scotland|Wales)_BellBeaker"]),
    ("unetice", "Unetice", "Steppe Bronze Age", "Central Europe", [r"(Czechia|Germany|Poland)_EBA_Unetice"]),
    ("sintashta", "Sintashta", "Steppe Bronze Age", "Southern Urals, Russia", [r"Russia_MLBA_Sintashta"]),
    ("srubnaya", "Srubnaya", "Steppe Bronze Age", "Volga steppe, Russia", [r"Russia_LBA_Srubnaya(_Alakul)?"]),
    ("andronovo", "Andronovo (Alakul & Fedorovo)", "Steppe Bronze Age", "Kazakhstan and Southern Siberia",
     [r"Russia_Andronovo", r"Kazakhstan_Maitan_MLBA_Alakul", r"Kazakhstan_Shoendykol_MLBA_Fedorovo",
      r"Kazakhstan_MLBA_(Aktogai|Elunino|Kairan|KazakhMys)"]),
    # Iranian-speaking steppe nomads and Indo-Aryans
    ("scythians", "Scythians", "Indo-Iranian", "Pontic steppe and Carpathian Basin",
     [r"Ukraine_E?IA_Scythian", r"Moldova_Glinoe_Scythian", r"Hungary_IA_Scythian"]),
    ("saka", "Saka", "Indo-Iranian", "Kazakhstan and Tian Shan",
     [r"(Kazakhstan|Kyrgyzstan)_Saka_IA", r"Kyrgyzstan_TianShan_Saka"]),
    ("sarmatians", "Sarmatians & Alans", "Indo-Iranian", "Southern Urals to the Caucasus",
     [r"Russia_(Early|Late)?Sarmatian(_SouthernUrals)?", r"Kazakhstan_Sarmatian(_IA)?", r"Russia_Alan"]),
    ("swat_ia", "Swat Valley Iron Age (Indo-Aryan)", "Indo-Iranian", "Northern Pakistan",
     [r"Pakistan_(Aligrama|Barikot|Butkara|Katelai|Loebanr|Udegram)_IA"]),
    # Mediterranean and Near Eastern Indo-Europeans
    ("mycenaeans", "Mycenaean Greeks", "Hellenic", "Mainland Greece",
     [r"Greece_(Aidonia_LBA|Kastrouli_BA|Koukounaries_LBA|Lazarides_LBA|PalaceOfNestor_BA|Tiryns_LBA)"]),
    ("latins", "Iron Age Latins", "Italic", "Central Italy", [r"Italy_IA_Republic"]),
    ("armenia_lba", "Late Bronze Age Armenians", "Armenian", "Armenian Highlands", [r"Armenia_[A-Za-z]+_LBA"]),
    # Celts
    ("hallstatt", "Hallstatt", "Celtic", "Bohemia", [r"Czechia_(IA_Hallstatt|LBA_IA_Knoviz_Hallstatt)"]),
    ("la_tene", "La Tene Celts", "Celtic", "Central Europe",
     [r"(Austria|Czechia|Hungary)_IA_LaTene", r"Slovakia_LIA_LaTene", r"Hungary_LaTene"]),
    ("britons_ia", "Iron Age Britons", "Celtic", "England", [r"England_IA"]),
    # Germanic peoples
    ("wielbark", "Wielbark (Goths)", "Germanic", "Poland", [r"Poland_[A-Za-z]+_Wielbark(Culture)?_(IA|Roman)"]),
    ("anglo_saxons", "Anglo-Saxons", "Germanic", "England",
     [r"England_(EarlyMedieval_)?Saxon", r"England_Norfolk_EarlyMedieval_AngloSaxon"]),
    ("vikings", "Vikings", "Germanic", "Scandinavia", [r"(Denmark|Norway|Sweden)_(Early)?Viking"]),
    ("langobards", "Langobards", "Germanic", "Pannonia", [r"Hungary_Langobard"]),
    # Balto-Slavic peoples
    ("early_slavs", "Early Slavs", "Balto-Slavic", "Central Europe and the Balkans",
     [r"(Croatia|Czechia)_EarlyMedieval_EarlySlav", r"Serbia_EarlyMedieval_Slavic", r"Serbia_Medieval_Slav"]),
    ("baltic_ba", "Bronze Age Balts", "Balto-Slavic", "Latvia and Lithuania", [r"(Latvia|Lithuania)_BA"]),
    # Finno-Ugric peoples
    ("proto_saami", "Proto-Saami (Bolshoy Oleniy Ostrov & Levanluhta)", "Finno-Ugric", "Kola Peninsula and Finland",
     [r"Russia_BolshoyOleniyOstrov_MBA", r"Finland_Levanluhta"]),
    ("finnic_ia", "Iron Age Finnic (Estonia & Ingria)", "Finno-Ugric", "Estonia and Ingria",
     [r"Estonia_IA", r"Russia_IA_Ingria"]),
    ("hungarian_conquerors", "Hungarian Conquerors (Ugric)", "Finno-Ugric", "Carpathian Basin",
     [r"Hungary_Conqueror_Elite"]),
    # References outside the Indo-European and Finno-Ugric world, so that ancestry from pre-Roman Italy
    # and from East Asia (carried by Saka, Hungarian Conquerors and Finno-Ugric peoples) is not forced
    # onto the groups above
    ("etruscans", "Etruscans", "Non-Indo-European", "Central Italy", [r"Italy_[A-Za-z_]+_Etruscan"]),
    ("yellow_river", "Yellow River farmers", "Non-Indo-European", "Northern China", [r"China_YR_(MN|LN|LBIA)"]),
]

GROUP_SUFFIX = r"\.(AG|SG|TW|DG|AG\.SG|SG\.AG)"
MIN_SNPS = 30000          # individuals with fewer 1240K SNPs covered are left out
MIN_ALLELES = 3           # every population needs this many called individuals at a kept SNP
MIN_MAF = 0.05            # mean frequency across the panel
PALINDROMIC = ({"A", "T"}, {"C", "G"})
FREQ_LEVELS = 89          # frequencies are written as one character, chr(33 + round(f * 89))
# Called individuals per population and SNP, also one character: code c = n up to COUNT_EXACT, then
# n = COUNT_EXACT * COUNT_STEP ** (c - COUNT_EXACT), up to c = 89 (about 560 individuals).
COUNT_EXACT = 60
COUNT_STEP = 1.08


# The Poseidon server builds its zip files on the fly and sends no Content-Length, so the progress bar
# estimates their size from the AADR v62 packages as downloaded in December 2026.
EXPECTED_BYTES = {
    "AADR_v62_1240K_EuropeAncientNorth.zip": 1226060019,
    "AADR_v62_1240K_EuropeAncientSouth.zip": 555011350,
    "AADR_v62_1240K_BeyondAncient.zip": 1057759501,
}


def fmt_time(seconds):
    seconds = int(seconds)
    if seconds >= 3600:
        return f"{seconds // 3600}:{seconds // 60 % 60:02d}:{seconds % 60:02d}"
    return f"{seconds // 60}:{seconds % 60:02d}"


class Progress:
    """A one-line progress bar on stderr: share done, amount, speed and time left.

    kind "bytes" shows megabytes and the speed in megabits per second (Mbps); kind "snps" counts
    SNPs. When stderr is not a terminal, a plain line is printed every 30 seconds instead.
    """

    WINDOW = 5.0  # seconds of history behind the speed shown

    def __init__(self, label, total=0, kind="bytes", estimated=False):
        self.label = label
        self.total = total
        self.kind = kind
        self.estimated = estimated
        self.done = 0
        self.start = time.monotonic()
        self.last_draw = 0.0
        self.history = collections.deque([(self.start, 0)])
        self.tty = sys.stderr.isatty()
        self.width = 0

    def update(self, done):
        self.done = done
        now = time.monotonic()
        self.history.append((now, done))
        while len(self.history) > 2 and now - self.history[0][0] > self.WINDOW:
            self.history.popleft()
        if now - self.last_draw >= (0.25 if self.tty else 30.0):
            self.last_draw = now
            self.draw(now)

    def rate(self, now, overall=False):
        t0, d0 = (self.start, 0) if overall else self.history[0]
        return (self.done - d0) / (now - t0) if now > t0 else 0.0

    def amount(self):
        if self.kind == "bytes":
            done = f"{self.done / 1e6:,.1f}"
            return f"{done} / {'~' if self.estimated else ''}{self.total / 1e6:,.1f} MB" if self.total else f"{done} MB"
        return f"{self.done:,} / {self.total:,} SNPs" if self.total else f"{self.done:,} SNPs"

    def speed(self, rate):
        return f"{rate * 8 / 1e6:,.1f} Mbps" if self.kind == "bytes" else f"{rate:,.0f} SNPs/s"

    def draw(self, now, final=False):
        rate = self.rate(now, overall=final)
        parts = [self.label]
        if self.total:
            share = min(self.done / self.total, 1.0)
            if not final and self.estimated:
                share = min(share, 0.99)
            if self.tty:
                cols = shutil.get_terminal_size((100, 20)).columns
                bar = max(10, min(40, cols - len(self.label) - 62))
                filled = int(share * bar)
                parts.append("[" + "#" * filled + "-" * (bar - filled) + "]")
            parts.append(f"{'~' if self.estimated and not final else ''}{share:.0%}")
        elif self.tty and not final:
            bar = 20
            pos = int((now - self.start) * 8) % (2 * (bar - 3))
            pos = pos if pos < bar - 3 else 2 * (bar - 3) - pos
            parts.append("[" + " " * pos + "<=>" + " " * (bar - 3 - pos) + "]")
        parts.append(self.amount())
        if final:
            parts.append(f"done in {fmt_time(now - self.start)}, average {self.speed(rate)}")
        else:
            parts.append(self.speed(rate))
            if self.total and rate > 0 and self.done < self.total:
                parts.append(f"{'about ' if self.estimated else ''}{fmt_time((self.total - self.done) / rate)} left")
        line = "  ".join(parts)
        if self.tty:
            sys.stderr.write("\r" + line.ljust(self.width) + ("\n" if final else ""))
            self.width = len(line)
        else:
            sys.stderr.write(line + "\n")
        sys.stderr.flush()

    def finish(self):
        self.draw(time.monotonic(), final=True)


def fetch(url, cache_dir, name):
    path = os.path.join(cache_dir, name)
    if os.path.exists(path):
        return path
    for attempt in range(1, 4):
        print(f"downloading {url}", file=sys.stderr)
        received = expected = 0
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(path + ".part", "wb") as f:
                expected = int(r.headers.get("Content-Length") or 0)
                bar = Progress(name, expected or EXPECTED_BYTES.get(name, 0), "bytes", estimated=not expected)
                while True:
                    chunk = r.read(1 << 18)
                    if not chunk:
                        break
                    f.write(chunk)
                    received += len(chunk)
                    bar.update(received)
                if not expected:
                    bar.total, bar.estimated = received, False
                bar.finish()
        except OSError as e:
            print(f"\ndownload failed ({e}), attempt {attempt} of 3", file=sys.stderr)
            continue
        if (expected and received != expected) or (name.endswith(".zip") and not zipfile.is_zipfile(path + ".part")):
            print(f"incomplete download ({received:,} bytes), attempt {attempt} of 3", file=sys.stderr)
            continue
        os.replace(path + ".part", path)
        return path
    raise SystemExit(f"could not download {url}")


class Package:
    """A Poseidon package, either a directory or the zip file the Poseidon server delivers."""

    def __init__(self, name, local_dir, cache_dir):
        self.name = name
        self.zip = None
        self.dir = None
        if local_dir:
            for cand in (os.path.join(local_dir, name), local_dir):
                if os.path.exists(os.path.join(cand, name + ".bed")):
                    self.dir = cand
                    return
            zpath = os.path.join(local_dir, name + ".zip")
            if os.path.exists(zpath):
                self.zip = zipfile.ZipFile(zpath)
                return
        self.zip = zipfile.ZipFile(fetch(POSEIDON.format(name), cache_dir, name + ".zip"))

    def open(self, ext):
        target = self.name + ext
        if self.dir:
            return open(os.path.join(self.dir, target), "rb")
        member = next((m for m in self.zip.namelist() if m.rsplit("/", 1)[-1] == target), None)
        if member is None:
            raise SystemExit(f"{target} not found in {self.zip.filename}")
        return self.zip.open(member)

    def text(self, ext):
        return io.TextIOWrapper(self.open(ext), encoding="utf-8")


def compile_panel():
    out = []
    for key, label, family, region, patterns in PANEL:
        rx = re.compile("^(?:" + "|".join(patterns) + ")" + GROUP_SUFFIX + "$")
        out.append((key, label, family, region, rx))
    return out


def read_janno(pkg):
    with pkg.text(".janno") as f:
        header = f.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        rows = {}
        for line in f:
            p = line.rstrip("\n").split("\t")
            rows[p[col["Poseidon_ID"]]] = {name: (p[i] if i < len(p) else "") for name, i in col.items()}
    return rows


def read_fam(pkg):
    with pkg.text(".fam") as f:
        return [line.split()[1] for line in f if line.strip()]


def date_of(row):
    for key in ("Date_BC_AD_Median",):
        v = row.get(key, "")
        if v and v not in ("n/a", "NA"):
            try:
                return int(float(v))
            except ValueError:
                pass
    lo, hi = row.get("Date_BC_AD_Start", ""), row.get("Date_BC_AD_Stop", "")
    try:
        return int((float(lo) + float(hi)) / 2)
    except ValueError:
        return None


def select_individuals(packages, panel):
    """Return {package name: [(fam index, population index, diploid)]} and per-population notes."""
    chosen = {}
    groups = [collections.Counter() for _ in panel]
    for pkg in packages:
        janno = read_janno(pkg)
        fam = read_fam(pkg)
        for idx, pid in enumerate(fam):
            row = janno.get(pid)
            if row is None:
                continue
            names = [g.strip() for g in row.get("Group_Name", "").split(";")]
            hit = next((k for k, p in enumerate(panel) if p[4].match(names[0])), None)
            if hit is None:
                continue
            try:
                snps = int(row.get("Nr_SNPs") or 0)
            except ValueError:
                snps = 0
            if snps < MIN_SNPS:
                continue
            # AADR's own quality assessment: PASS, MERGE_PASS, PROVISIONAL_PASS are used;
            # QUESTIONABLE and CRITICAL (contamination, damage, sex or relatedness issues) are not.
            assessment = row.get("AADR_Assessment", "PASS").split(" ")[0]
            if assessment.rsplit("_", 1)[-1] != "PASS":
                continue
            # The same person can appear more than once (capture and shotgun data, I1234 and I1234.SG,
            # or damage-restricted copies); keep the copy with the most SNPs.
            base = re.sub(r"_(d|noUDG|genotyping.*|published|ss|ds)$", "", pid.split(".")[0])
            diploid = row.get("Genotype_Ploidy", "").lower() == "diploid"
            entry = (snps, pkg.name, idx, hit, diploid, names[0], date_of(row), row.get("Publication", ""))
            if base not in chosen or snps > chosen[base][0]:
                chosen[base] = entry
    per_pkg = collections.defaultdict(list)
    info = [{"n": 0, "dates": [], "pubs": collections.Counter()} for _ in panel]
    for snps, pkg_name, idx, k, diploid, group, date, pubs in chosen.values():
        per_pkg[pkg_name].append((idx, k, diploid))
        info[k]["n"] += 1
        groups[k][group] += 1
        if date is not None:
            info[k]["dates"].append(date)
        for p in pubs.split(";"):
            p = p.strip()
            if p and not p.startswith("AADR"):
                info[k]["pubs"][p] += 1
    for k, inf in enumerate(info):
        inf["groups"] = groups[k]
    return per_pkg, info, chosen


def read_bim(pkg):
    snps = []
    with pkg.text(".bim") as f:
        for line in f:
            p = line.split()
            snps.append((p[0], p[1], int(p[3]), p[4].upper(), p[5].upper()))
    return snps


def usable(chrom, a1, a2):
    return (chrom.isdigit() and 1 <= int(chrom) <= 22 and a1 in "ACGT" and a2 in "ACGT" and len(a1) == 1
            and len(a2) == 1 and a1 != a2 and {a1, a2} not in PALINDROMIC)


def count_package(pkg, members, n_snps, keep, n_pop, sums, totals, holdout=()):
    """Add allele counts of one package's selected individuals to sums/totals (n_snps x n_pop arrays).
    holdout: [(fam index, bytearray)] individuals whose genotype codes are collected instead."""
    fam_n = len(read_fam(pkg))
    held = [(i // 4, (i % 4) * 2, codes) for i, codes in holdout]
    row_len = (fam_n + 3) // 4
    # Order the individuals by bit offset in the byte, then by population, so that one itemgetter
    # and one translate per offset extract every genotype of a SNP row.
    plans = []
    for shift in (0, 2, 4, 6):
        ind = sorted((i, k) for i, k, d in members if (i % 4) * 2 == shift and not d)
        dip = sorted((i, k) for i, k, d in members if (i % 4) * 2 == shift and d)
        for subset, diploid in ((ind, False), (dip, True)):
            if not subset:
                continue
            subset.sort(key=lambda t: t[1])
            offsets = [i // 4 for i, k in subset]
            spans = []
            start = 0
            for k in range(n_pop):
                end = start
                while end < len(subset) and subset[end][1] == k:
                    end += 1
                if end > start:
                    spans.append((k, start, end))
                start = end
            table = bytes(b"0123"[(b >> shift) & 3] for b in range(256))
            getter = itemgetter(*offsets) if len(offsets) > 1 else (lambda row, o=offsets[0]: (row[o],))
            plans.append((getter, table, spans, diploid))
    with pkg.open(".bed") as f:
        magic = f.read(3)
        if magic != b"\x6c\x1b\x01":
            raise SystemExit(f"{pkg.name}.bed is not a SNP-major PLINK file")
        reader = io.BufferedReader(f, buffer_size=1 << 24) if not hasattr(f, "peek") else f
        bar = Progress(f"counting {pkg.name}", n_snps, "snps")
        for s in range(n_snps):
            row = reader.read(row_len)
            if len(row) != row_len:
                raise SystemExit(f"{pkg.name}.bed ends early at SNP {s}")
            if s % 4096 == 0:
                bar.update(s)
            if not keep[s]:
                continue
            for byte, shift, codes in held:
                codes.append((row[byte] >> shift) & 3)
            base = s * n_pop
            for getter, table, spans, diploid in plans:
                codes = bytes(getter(row)).translate(table)
                for k, a, b in spans:
                    part = codes[a:b]
                    hom1 = part.count(b"0")
                    het = part.count(b"2")
                    called = (b - a) - part.count(b"1")
                    # PLINK: 00 = homozygous A1, 10 = heterozygous, 11 = homozygous A2, 01 = missing.
                    # Each individual counts once, with 2 units for A1, 1 for a heterozygote.
                    sums[base + k] += 2 * hom1 + het
                    totals[base + k] += called
        bar.update(n_snps)
        bar.finish()


def load_chain(path):
    blocks = collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        chain = None
        for line in f:
            p = line.split()
            if not p:
                chain = None
                continue
            if p[0] == "chain":
                t_name, q_name, q_strand = p[2], p[7], p[9]
                t_pos, q_pos = int(p[5]), int(p[10])
                chain = [t_name, t_pos, q_pos] if (t_name == q_name and q_strand == "+") else None
                continue
            if chain is None:
                continue
            size = int(p[0])
            blocks[chain[0]].append((chain[1], chain[1] + size, chain[2]))
            if len(p) == 3:
                chain[1] += size + int(p[1])
                chain[2] += size + int(p[2])
    out = {}
    for name, bl in blocks.items():
        bl.sort()
        out[name.replace("chr", "")] = ([b[0] for b in bl], bl)
    return out


def lift(chain, chrom, pos):
    """1-based GRCh37 position to 1-based GRCh38 position on the same chromosome, or 0."""
    entry = chain.get(chrom)
    if not entry:
        return 0
    starts, bl = entry
    i = bisect.bisect_right(starts, pos - 1) - 1
    if i < 0:
        return 0
    t0, t1, q0 = bl[i]
    if t0 <= pos - 1 < t1:
        return q0 + (pos - 1 - t0) + 1
    return 0


def count_code(n):
    if n <= COUNT_EXACT:
        return n
    return min(FREQ_LEVELS, COUNT_EXACT + int(round(math.log(n / COUNT_EXACT) / math.log(COUNT_STEP))))


def fmt_date(years):
    if not years:
        return ""
    years = sorted(years)
    mid = years[len(years) // 2]
    mid = int(round(mid / 50.0) * 50) if abs(mid) >= 100 else mid
    return f"{-mid} BC" if mid < 0 else f"AD {mid}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aadr", help="folder with the AADR Poseidon packages (unpacked or .zip)")
    ap.add_argument("--chain", help="local hg19ToHg38.over.chain.gz")
    ap.add_argument("--cache", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), ".adb-cache"),
                    help="download folder (default .adb-cache next to this script)")
    ap.add_argument("--max-snps", type=int, default=250000,
                    help="SNPs kept in the panel, spread evenly over the genome (default 250,000)")
    ap.add_argument("--holdout", help=argparse.SUPPRESS)
    ap.add_argument("-o", "--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "adb.tsv.gz"))
    args = ap.parse_args()
    os.makedirs(args.cache, exist_ok=True)

    panel = compile_panel()
    n_pop = len(panel)
    packages = [Package(name, args.aadr, args.cache) for name in PACKAGES]
    per_pkg, info, chosen = select_individuals(packages, panel)
    holdout = collections.defaultdict(list)
    if args.holdout:
        # Validation only: leave the best-covered individual of every population with at least
        # 10 individuals out of the frequencies and write its genotypes as a 23andMe-style file.
        best = {}
        for base, (snps, pkg_name, idx, k, diploid, group, date, pubs) in chosen.items():
            if info[k]["n"] >= 10 and (k not in best or snps > best[k][0]):
                best[k] = (snps, pkg_name, idx, base, group)
        for k, (snps, pkg_name, idx, base, group) in best.items():
            per_pkg[pkg_name] = [m for m in per_pkg[pkg_name] if m[0] != idx]
            info[k]["n"] -= 1
            holdout[pkg_name].append((idx, bytearray(), k, base, group))
    for k, (key, label, family, region, rx) in enumerate(panel):
        groups = ", ".join(f"{g} ({n})" for g, n in sorted(info[k]["groups"].items()))
        print(f"{label}: {info[k]['n']} individuals: {groups}", file=sys.stderr)
        if info[k]["n"] < 5:
            raise SystemExit(f"population {label} has only {info[k]['n']} individuals")

    bim = read_bim(packages[0])
    for pkg in packages[1:]:
        if len(read_bim(pkg)) != len(bim):
            raise SystemExit(f"{pkg.name} has a different SNP set")
    n_snps = len(bim)
    keep = bytearray(1 if usable(c, a1, a2) else 0 for c, _, _, a1, a2 in bim)
    print(f"{n_snps:,} SNPs in the 1240K set, {sum(keep):,} autosomal and strand-unambiguous", file=sys.stderr)

    sums = array("I", bytes(4 * n_snps * n_pop))
    totals = array("I", bytes(4 * n_snps * n_pop))
    for pkg in packages:
        members = per_pkg.get(pkg.name, [])
        if members:
            print(f"{len(members)} individuals in {pkg.name}", file=sys.stderr)
            count_package(pkg, members, n_snps, keep, n_pop, sums, totals,
                          [(h[0], h[1]) for h in holdout.get(pkg.name, [])])

    # Keep SNPs where every population has enough called individuals and the panel-wide
    # frequency is not rare, then thin them evenly to --max-snps.
    passing = []
    for s in range(n_snps):
        if not keep[s]:
            continue
        base = s * n_pop
        t = totals[base:base + n_pop]
        if min(t) < MIN_ALLELES:
            continue
        m = sum(sums[base + k] / (2.0 * t[k]) for k in range(n_pop)) / n_pop
        if MIN_MAF <= m <= 1 - MIN_MAF:
            passing.append(s)
    print(f"{len(passing):,} SNPs called in at least {MIN_ALLELES} individuals of every population "
          f"with a panel frequency of {MIN_MAF:.0%} to {1 - MIN_MAF:.0%}", file=sys.stderr)
    if len(passing) > args.max_snps:
        step = len(passing) / args.max_snps
        passing = [passing[int(i * step)] for i in range(args.max_snps)]

    if args.holdout:
        os.makedirs(args.holdout, exist_ok=True)
        kept_index = [s for s in range(n_snps) if keep[s]]
        rank = {s: r for r, s in enumerate(kept_index)}
        for pkg_name, items in holdout.items():
            for idx, codes, k, base, group in items:
                name = os.path.join(args.holdout, f"{panel[k][0]}__{base}.txt")
                with open(name, "w") as f:
                    f.write(f"# held out of the panel: {base} ({group}), expected {panel[k][1]}\n")
                    f.write("# rsid\tchromosome\tposition\tgenotype\n")
                    for s in passing:
                        chrom, rsid, pos, a1, a2 = bim[s]
                        code = codes[rank[s]]
                        gt = {0: a1 + a1, 2: a1 + a2, 3: a2 + a2}.get(code)
                        if gt:
                            f.write(f"{rsid}\t{chrom}\t{pos}\t{gt}\n")
        print(f"wrote {sum(len(v) for v in holdout.values())} held-out genomes to {args.holdout}", file=sys.stderr)

    chain = load_chain(args.chain or fetch(CHAIN_URL, args.cache, "hg19ToHg38.over.chain.gz"))

    # The number of called individuals is stored with every frequency: the tool needs it to correct
    # squared frequencies for sampling noise (E[f_hat^2] = f^2 + f(1 - f) / n), SNP by SNP.
    lines = []
    lifted = 0
    for s in passing:
        chrom, rsid, pos, a1, a2 = bim[s]
        base = s * n_pop
        chars = []
        counts = []
        for k in range(n_pop):
            n = totals[base + k]
            f = sums[base + k] / (2.0 * n)
            chars.append(chr(33 + int(round(f * FREQ_LEVELS))))
            counts.append(chr(33 + count_code(n)))
        pos38 = lift(chain, chrom, pos)
        lifted += pos38 > 0
        rs = rsid[2:] if rsid.startswith("rs") and rsid[2:].isdigit() else ""
        lines.append((int(chrom), pos, f"{chrom}\t{pos}\t{pos38 - pos if pos38 else ''}\t{rs}\t{a1}{a2}\t{''.join(chars)}\t{''.join(counts)}\n"))
    lines.sort()

    digest = hashlib.sha256()
    with gzip.open(args.out + ".tmp", "wt", encoding="utf-8", compresslevel=9) as out:
        out.write("#adb\t1\n")
        out.write("#source\tAADR v62.0 1240K (Mallick et al. 2024), via Poseidon aadr-archive\n")
        out.write(f"#snps\t{len(lines)}\tGRCh37 positions, GRCh38 offsets from UCSC hg19ToHg38 liftover\n")
        out.write(f"#levels\t{FREQ_LEVELS}\n")
        out.write(f"#counts\t{COUNT_EXACT}\t{COUNT_STEP}\n")
        for k, (key, label, family, region, rx) in enumerate(panel):
            pubs = ",".join(p for p, _ in info[k]["pubs"].most_common(6))
            groups = ",".join(sorted(g.rsplit(".", 1)[0] for g in info[k]["groups"]))
            out.write("\t".join(["#P", key, label, family, region, fmt_date(info[k]["dates"]), str(info[k]["n"]),
                                 groups, pubs]) + "\n")
        for _, _, line in lines:
            out.write(line)
            digest.update(line.encode())
    os.replace(args.out + ".tmp", args.out)
    print(f"wrote {args.out}: {len(lines):,} SNPs ({lifted:,} with GRCh38 positions), {n_pop} populations, "
          f"{sum(i['n'] for i in info):,} ancient individuals; sha256 of rows {digest.hexdigest()[:16]}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
