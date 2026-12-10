## How to Install

```
git clone https://github.com/Michael-Sebero/Archaic-DNA-Detector

cd /home/$USER/Archaic-DNA-Detector

python3 build-adb.py

python3 archaic-dna-detector.py
```

Requires Python 3.7 or newer (3.12 or newer runs about three times faster). No other packages are needed. Keep `adb.tsv.gz` in the same folder as the script.

## Description

Archaic DNA Detector reads the raw DNA file from a consumer test and estimates how much of your autosomal DNA is shared with ancient Indo-European and Finno-Ugric peoples, such as Yamnaya, Corded Ware, Bell Beaker, Sintashta, Scythians, Celts, Goths, Anglo-Saxons, Vikings, Early Slavs and the Proto-Saami. It lists up to ten populations you are most related to, from the highest share to the lowest: the closest one is highlighted and populations below a 1% share are left out of the list.

Every population is represented by the published genomes of real ancient individuals: 1,495 genomes from the Allen Ancient DNA Resource (AADR), the curated collection of published ancient DNA. The comparison uses 237,629 SNPs.

The intention of this software is to provide a FOSS alternative to ancestry calculators. Data breaches occur often and institutions shouldn't be trusted with processing or storing client genetic data over a long period of time. Archaic DNA Detector is completely private and runs offline: the reference panel ships with the script and your DNA never leaves your machine.

## How to use Archaic DNA Detector

- Acquire a copy of your raw DNA data from a genetic testing platform. This is a plain text file (`.txt`, `.csv` or `.vcf`) with one SNP per line.
- Run the script with the file path, or run it without arguments and enter the path when prompted.

```
python3 archaic-dna-detector.py AncestryDNA.txt
```

Several files can be given at once:

```
python3 archaic-dna-detector.py genome_mother.txt genome_father.txt
```

If the vendor delivered the file compressed (`.zip`, `.gz` or `.bz2`), it can be passed as it is without unpacking it first.

### Supported files

| Vendor | Row |
|---|---|
| 23andMe | `rs4988235  2  136608646  AG` |
| AncestryDNA | `rs4988235  2  136608646  A  G` |
| FamilyTreeDNA, MyHeritage | `"rs4988235","2","136608646","AG"` |
| LivingDNA, tellmeGen, Genes for Good | same layout as 23andMe |
| Illumina GSA reports | `[Header]` / `[Data]` sections |
| VCF (Nebula, Dante Labs, other whole-genome services) | single- or multi-sample |

Tab-, comma- and space-separated text files are all accepted, with or without a header line; the columns are recognised from the header or the row layout. GRCh37 and GRCh38 positions are both recognised from the data, with an rsID fallback for older build 36 files.

### Options

| Option | Effect |
|---|---|
| `--top 20` | the most populations to list (default 10) |
| `--min-share 0` | leave populations below this share, in percent, out of the list (default 1) |
| `-v` | list every population and the closest single populations |
| `--populations` | list the reference populations, their genomes and the studies they come from |
| `--exclude Etruscans,Non-Indo-European` | leave populations or whole families out of the model |
| `--ridge 0.002` | how strongly the shares are spread over populations that fit about equally well (0 = plain least squares) |
| `--summary` | one tab-separated line per file, for batches |
| `--json` | full result as JSON |
| `--build GRCh37` | override build detection (`GRCh38`, `rsID`) |
| `--sample NAME` | sample to read from a multi-sample VCF |

### Example

Present-day English genome S_English-2 from the Simons Genome Diversity Project, limited to a random third of the panel's SNPs (about what a consumer array shares with it) and saved as a 23andMe file:

```
genome_S_English-2.txt
  Source        23andMe, SNPs matched by GRCh37 positions
  Autosomal     77,096 of 77,096 rows called; 77,096 SNPs in the ancient panel
  Closest group Anglo-Saxons  (Germanic, England, c. AD 750)

  rank  population              share   ± SE   family              period
     1  Anglo-Saxons            18.1%    2.7   Germanic            AD 750
     2  Wielbark (Goths)        14.0%    4.8   Germanic            AD 200
     3  Iron Age Latins         12.3%    7.6   Italic              650 BC
     4  Vikings                 11.0%    2.5   Germanic            AD 950
     5  Iron Age Britons         8.5%    4.6   Celtic              400 BC
     6  Langobards               5.8%    5.7   Germanic            AD 500
     7  Srubnaya                 5.8%    5.1   Steppe Bronze Age   1700 BC
     8  Etruscans                4.8%    4.8   Non-Indo-European   400 BC
     9  La Tene Celts            3.9%    2.9   Celtic              300 BC
    10  Scythians                3.5%    3.4   Indo-Iranian        300 BC
        21 other populations 12.2% together (5 more at 1% or above, past the top 10; --top or -v lists them)

  By family     Germanic 49.0%, Steppe Bronze Age 14.2%, Celtic 12.5%, Italic 12.3%, Non-Indo-European 4.8%, Indo-Iranian 3.5%, Finno-Ugric 2.8%, Balto-Slavic 0.8%
  Fit distance  0.0354  (0 = the mixture matches the sample's allele frequencies exactly)
```

In a terminal the closest population is shown in green. "Share" is the part of your DNA that the model assigns to each population; all shares add up to 100%. Populations below the 1% cutoff (`--min-share`) are not listed one by one but added up on the line below the list. "± SE" is one standard error. "By family" adds the shares up by language family. The period is the median date of the population's genomes.

## Reference populations

`python3 archaic-dna-detector.py --populations` lists the AADR groups and the studies behind each population.

| Family | Population | Period | Genomes | Region |
|---|---|---|---|---|
| Steppe Bronze Age | Yamnaya | 2900 BC | 23 | Pontic-Caspian steppe |
| | Afanasievo | 2900 BC | 26 | Altai, Russia |
| | Corded Ware | 2450 BC | 83 | Central and Northern Europe |
| | Fatyanovo | 2550 BC | 24 | Upper Volga, Russia |
| | Bell Beaker (Continental) | 2250 BC | 148 | Central and Western Europe |
| | Bell Beaker (Britain) | 2150 BC | 20 | Britain |
| | Unetice | 2000 BC | 151 | Central Europe |
| | Sintashta | 1900 BC | 33 | Southern Urals, Russia |
| | Srubnaya | 1700 BC | 21 | Volga steppe, Russia |
| | Andronovo (Alakul & Fedorovo) | 1700 BC | 27 | Kazakhstan and Southern Siberia |
| Indo-Iranian | Scythians | 300 BC | 16 | Pontic steppe and Carpathian Basin |
| | Saka | 300 BC | 17 | Kazakhstan and Tian Shan |
| | Sarmatians & Alans | 350 BC | 38 | Southern Urals to the Caucasus |
| | Swat Valley Iron Age (Indo-Aryan) | 900 BC | 82 | Northern Pakistan |
| Hellenic | Mycenaean Greeks | 1300 BC | 28 | Mainland Greece |
| Italic | Iron Age Latins | 650 BC | 6 | Central Italy |
| Armenian | Late Bronze Age Armenians | 1250 BC | 63 | Armenian Highlands |
| Celtic | Hallstatt | 700 BC | 14 | Bohemia |
| | La Tene Celts | 300 BC | 80 | Central Europe |
| | Iron Age Britons | 400 BC | 13 | England |
| Germanic | Wielbark (Goths) | AD 200 | 68 | Poland |
| | Anglo-Saxons | AD 750 | 140 | England |
| | Vikings | AD 950 | 224 | Scandinavia |
| | Langobards | AD 500 | 17 | Pannonia |
| Balto-Slavic | Early Slavs | AD 900 | 12 | Central Europe and the Balkans |
| | Bronze Age Balts | 700 BC | 9 | Latvia and Lithuania |
| Finno-Ugric | Proto-Saami (Bolshoy Oleniy Ostrov & Levanluhta) | 1800 BC | 11 | Kola Peninsula and Finland |
| | Iron Age Finnic (Estonia & Ingria) | 150 BC | 11 | Estonia and Ingria |
| | Hungarian Conquerors (Ugric) | AD 950 | 29 | Carpathian Basin |
| Non-Indo-European | Etruscans | 400 BC | 42 | Central Italy |
| | Yellow River farmers | 2100 BC | 19 | Northern China |

The two non-Indo-European populations are there so that pre-Roman Italian ancestry and the East Asian ancestry carried by the Saka, the Hungarian Conquerors and Finno-Ugric peoples are not forced onto the groups above. Leave them out with `--exclude Non-Indo-European` to see how the remainder is split. The panel covers Europe and Western and Central Asia; it is not meant for African, Native American or Near Eastern ancestry.

Individuals that the AADR marks as outliers, relatives, contaminated or low coverage are never used and neither are genomes with fewer than 30,000 SNPs. When the same person was sequenced more than once, only the copy with the most SNPs is used.

## How it works

Most ancient genomes are pseudo-haploid: at each SNP one sequencing read is picked, so each individual contributes one allele. The frequency of each allele in a population is the share of its called individuals that carry it.

Your genome is modelled as a mixture of the populations. At each SNP your expected allele frequency is the sum of each population's frequency times its share. The shares are chosen to minimise the squared difference to your genotypes over all SNPs, with every share between 0 and 100% and the shares adding up to 100%. SNPs where the populations are near 50% carry more variation, so each SNP is weighted by 1 / (m (1 - m)), where m is the mean frequency across the populations.

Many of the populations are close relatives, such as Vikings and Anglo-Saxons and fit a genome about equally well. Plain least squares would hand the whole share to whichever one the noise favours, so a small ridge penalty on the squared shares (`--ridge`) spreads it over the populations that fit about equally well.

A population represented by a few genomes has frequencies that are only rough estimates and that noise would otherwise make it look less like everyone. The squared frequencies are corrected for it, SNP by SNP, from the number of individuals called at the SNP. The standard errors come from repeating the fit 22 times with one chromosome left out each time (a block jackknife).

With `-v` the script also ranks the populations one by one by their distance to you: the weighted root mean squared difference between their allele frequencies and yours, after removing the noise of your own genotypes.

## Accuracy

- **Held-out ancient genomes** (29 genomes): the best-covered individual of every population with at least 10 genomes was left out of the reference frequencies and run through the tool. 27 have their own population among the top five and 18 have it first. Most of the others land on a population that is genetically almost the same: Afanasievo on Yamnaya, Andronovo on Srubnaya, Iron Age Finnic on Bronze Age Balts.
- **Present-day genomes** (53 genomes from the Simons Genome Diversity Project, each limited to a random third of the panel's SNPs, about 77,000): all 53 match what their history predicts.
  - Every European genome is at least 70% Indo-European and Finno-Ugric.
  - Finns, Estonians, Saami and Mansi list a Finno-Ugric population among their top five. Estonians get Iron Age Finnic first, Saami get Proto-Saami first and Mansi get Hungarian Conquerors (Ugric) and Proto-Saami.
  - Mycenaean Greeks are first or second for every Greek, Albanian and Bulgarian genome.
  - Punjabis, Pathans and Kalash lead with the Swat Valley Indo-Aryans (43 to 63%).
  - Han, Japanese, Korean and Dai genomes are 83 to 92% Yellow River farmers.
- **Repeatability:** for two genomes of the same present-day population, the leading European populations differ more than the families do. The populations of one family are close relatives and a single genome cannot always tell them apart, which the standard errors show. The `--ridge` penalty (default 0.002) was chosen to make these results agree better between genomes of the same population, at the cost of one or two held-out genomes no longer ranking their own population first.
- **Simulated genomes** (`tests/run_tests_archaic.py`): single populations and two-way mixtures drawn from the panel's frequencies, analysed against a panel re-sampled with its real sampling noise. Every single population comes out on top. With `--ridge 0`, mixture shares are recovered to within 10 points.

`python3 tests/run_tests_archaic.py` runs the offline checks. `python3 tests/validate_sgdp_archaic.py` repeats the present-day comparison; it downloads about 55 MB of SGDP data.

## Data sources

`adb.tsv.gz` is built by `build-adb.py` from:

- **Allen Ancient DNA Resource (AADR) v62.0**, 1240K SNP set (Mallick et al. 2024, *Scientific Data* 11:182), https://reich.hms.harvard.edu/allen-ancient-dna-resource-aadr-downloadable-genotypes-present-day-and-ancient-dna-data. The genotypes are taken from the Poseidon framework's AADR archive (packages `AADR_v62_1240K_EuropeAncientNorth`, `_EuropeAncientSouth` and `_BeyondAncient`), https://www.poseidon-adna.org. The studies behind each population are listed by `--populations`.
- **UCSC hg19ToHg38 liftover chain**, for the GRCh38 positions.
- **SNP filters:** autosomal SNPs only; A/T and C/G SNPs are dropped, because their strand cannot be told; every population must have at least 3 called individuals at the SNP; and the mean frequency across the populations must be between 5% and 95%.

To rebuild the panel (a one-time download of about 2.8 GB):

```
python3 build-adb.py
```

A progress bar shows each download with its size, speed in Mbps and time left, then the counting of the genotypes, which takes about 6 minutes. The Poseidon server does not announce the size of its zip files, so their percentages are estimates (marked `~`). Finished downloads are kept in `.adb-cache` and reused, so an interrupted build can be restarted.

## Limitations

- The shares describe genetic similarity to the ancient genomes, not descent from those exact people and say nothing about the languages your ancestors spoke. Many of the populations are closely related: Yamnaya and Afanasievo, or Srubnaya and Andronovo, are nearly indistinguishable, so the split between them is uncertain even when their total is not.
- Pre-Indo-European Europeans (hunter-gatherers and early farmers) are not in the panel on purpose. Their ancestry is absorbed by the Indo-European-era populations that carried it, such as the Mycenaeans, Latins and Iron Age Britons.
- Populations with few genomes (Iron Age Latins, Bronze Age Balts, Proto-Saami, Iron Age Finnic, Early Slavs) have less certain frequencies and their shares are less reliable.
- Consumer arrays share part of their SNPs with the panel, typically several tens of thousands, which is plenty for the leading populations, but the smaller shares carry standard errors of a few percent.
