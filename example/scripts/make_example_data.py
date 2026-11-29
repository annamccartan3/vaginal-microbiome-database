#!/usr/bin/env python3
"""
make_example_data.py - generate the synthetic example data set

Writes, under example/ (paths relative to this script):

  references/kraken_library.fa        mock genomes for the example Kraken 2 database
  references/taxonomy/nodes.dmp       mock taxonomy (NCBI dump format)
  references/taxonomy/names.dmp
  references/human_mock.fa            mock decontamination references
  references/phix_mock.fa
  references/synthetic_vector_mock.fa
  reads/<BioProject>/<run>_1.fastq.gz, <run>_2.fastq.gz
  samples.tsv                         sample metadata, same columns as ../samples.tsv

Everything is synthetic. Genomes are random DNA sequences; species of one genus
are copies of a random genus "ancestor" with 8% of positions substituted, so a
few reads are only classified to genus level and are re-assigned by Bracken. Taxon
names follow the GTDB names used in the thesis (R/05_taxa_pregnancy.R and
R/06_taxa_age.R look up taxa by name); the Homo sapiens and SARS-CoV-2 entries
use the taxon IDs listed in CONTAMINANT_TAXA (R/00_setup.R), so the R code runs
on the example without changes. Community composition depends on simulated
pregnancy status and age so that the models have something to find, but the
example is a software demonstration only: none of its results are biologically
meaningful.

Reads are simulated as 100 bp Illumina-style pairs with position-dependent,
binned qualities (2/12/23/37, as on NovaSeq instruments) and matching
substitution errors. Some fragments are shorter than the read length (adapter
read-through, removed by Cutadapt), some reads have low-quality tails (trimmed
by Trimmomatic), and samples contain human, PhiX and
vector reads (removed by KneadData), reads of organisms missing from the
database (left unclassified by Kraken 2) and, in a few samples, SARS-CoV-2
reads (removed in R by CONTAMINANT_TAXA). Each BioProject has its own random
taxon multipliers, a mock batch effect. Two runs fall outside the example
read-depth limits, one has no reverse-read file (skipped as unpaired) and one is
mostly unclassified (set aside before Bracken), so every filter in the pipeline
removes something.

The output is deterministic for a given --seed (default 2026). Requires only
the Python 3 standard library.

Usage:  python3 example/scripts/make_example_data.py [--seed N] [--out DIR]
"""

import argparse
import gzip
import math
import os
import random

READ_LEN = 100
GENOME_LEN = 30_000
SPECIES_DIVERGENCE = 0.08
QUAL_BINS = (2, 12, 23, 37)   # binned base qualities (keeps the FASTQ files small)

# Nextera read-through adapters (in preprocessing/adapters/NexteraTruSeq-comb.fa).
ADAPTER_R1 = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"
ADAPTER_R2 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"

# ---- Taxonomy ------------------------------------------------------------------
# (phylum, class, order, family, genus, [species epithets]); GTDB-style names.
BACTERIA = [
    ("Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Lactobacillus",
     ["crispatus", "iners", "jensenii", "gasseri"]),
    ("Bacillota", "Bacilli", "Lactobacillales", "Lactobacillaceae", "Limosilactobacillus",
     ["vaginalis"]),
    ("Bacillota", "Bacilli", "Lactobacillales", "Streptococcaceae", "Streptococcus",
     ["agalactiae"]),
    ("Actinomycetota", "Actinomycetes", "Actinomycetales", "Bifidobacteriaceae", "Bifidobacterium",
     ["vaginale", "swidsinskii", "leopoldii", "sp947292085"]),
    ("Actinomycetota", "Coriobacteriia", "Coriobacteriales", "Atopobiaceae", "Fannyhessea",
     ["vaginae"]),
    ("Bacteroidota", "Bacteroidia", "Bacteroidales", "Bacteroidaceae", "Prevotella",
     ["amnii", "bivia"]),
    ("Fusobacteriota", "Fusobacteriia", "Fusobacteriales", "Leptotrichiaceae", "Sneathia",
     ["vaginalis"]),
    ("Bacillota_C", "Negativicutes", "Veillonellales", "Megasphaeraceae", "Megasphaera",
     ["lornae"]),
    ("Pseudomonadota", "Gammaproteobacteria", "Enterobacterales", "Enterobacteriaceae", "Escherichia",
     ["coli"]),
]
# Host and virus entries with the taxon IDs of the thesis database
# (CONTAMINANT_TAXA in R/00_setup.R).
HUMAN = ("Eukaryota", "Chordata", "Mammalia", "Primates", "Hominidae", "Homo", "Homo sapiens", 2086542672)
SARS = ("Viruses", "Pisuviricota", "Pisoniviricetes", "Nidovirales", "Coronaviridae", "Betacoronavirus",
        "Betacoronavirus pandemicum", 341128742)
RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]

# ---- Mock BioProjects -------------------------------------------------------------
# (bioproject, publication, country, region, instrument, number of runs)
PROJECTS = [
    ("EXPRJ01", "Synthetic example 1", "Canada",  "North America", "Illumina NovaSeq 6000", 17),
    ("EXPRJ02", "Synthetic example 2", "Ireland", "Europe",        "Illumina HiSeq 2500",   17),
    ("EXPRJ03", "Synthetic example 3", "Kenya",   "Africa",        "Illumina NextSeq 500",  16),
    ("EXPRJ04", "Synthetic example 4", "Japan",   "Asia",          "Illumina HiSeq 4000",   16),
]

# Dominant taxa and their mean share of bacterial reads, per CST.
CST_PROFILES = {
    "I":   {"Lactobacillus crispatus": 0.80, "Lactobacillus iners": 0.06, "Lactobacillus jensenii": 0.03},
    "II":  {"Lactobacillus gasseri": 0.75, "Lactobacillus crispatus": 0.08, "Lactobacillus iners": 0.05},
    "III": {"Lactobacillus iners": 0.80, "Lactobacillus crispatus": 0.05, "Bifidobacterium vaginale": 0.04},
    "IV":  {"Bifidobacterium vaginale": 0.22, "Bifidobacterium swidsinskii": 0.08,
            "Bifidobacterium leopoldii": 0.06, "Bifidobacterium sp947292085": 0.06,
            "Fannyhessea vaginae": 0.12, "Prevotella bivia": 0.10, "Prevotella amnii": 0.06,
            "Sneathia vaginalis": 0.08, "Megasphaera lornae": 0.08, "Lactobacillus iners": 0.08},
    "V":   {"Lactobacillus jensenii": 0.75, "Lactobacillus crispatus": 0.08, "Lactobacillus iners": 0.05},
}


def rc(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def random_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, seq, rate):
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


# ---- References and taxonomy -----------------------------------------------------------

def build_references(rng):
    """Return (genomes: {species name: sequence}, taxids: {species name: taxid},
    nodes: [(taxid, parent, rank)], names: [(taxid, name)])."""
    nodes, names = [(1, 1, "no rank")], [(1, "root")]
    ids = {}
    next_id = [100]

    def node(path, rank, taxid=None):
        """Create (once) the node for a lineage path; return its taxid."""
        if path in ids:
            return ids[path]
        if taxid is None:
            taxid = next_id[0]
            next_id[0] += 1
        parent = ids[path[:-1]] if len(path) > 1 else 1
        ids[path] = taxid
        nodes.append((taxid, parent, rank))
        names.append((taxid, path[-1]))
        return taxid

    genomes, taxids = {}, {}
    for phylum, cls, order, family, genus, epithets in BACTERIA:
        lineage = ("Bacteria", phylum, cls, order, family, genus)
        for depth in range(len(lineage)):
            node(lineage[:depth + 1], RANKS[depth])
        ancestor = random_seq(rng, GENOME_LEN)
        for ep in epithets:
            name = f"{genus} {ep}"
            taxids[name] = node(lineage + (name,), "species")
            genomes[name] = mutate(rng, ancestor, SPECIES_DIVERGENCE) if len(epithets) > 1 else ancestor
    for entry, length in ((HUMAN, 60_000), (SARS, 29_903)):
        *lineage, taxid = entry
        for depth in range(len(lineage) - 1):
            node(tuple(lineage[:depth + 1]), RANKS[depth])
        taxids[lineage[-1]] = node(tuple(lineage), "species", taxid)
        genomes[lineage[-1]] = random_seq(rng, length)
    return genomes, taxids, nodes, names


def write_references(out, genomes, taxids, nodes, names, phix, vector):
    ref = os.path.join(out, "references")
    os.makedirs(os.path.join(ref, "taxonomy"), exist_ok=True)
    with open(os.path.join(ref, "kraken_library.fa"), "w") as f:
        for name, seq in genomes.items():
            seqid = name.replace(" ", "_")
            f.write(f">{seqid}|kraken:taxid|{taxids[name]} {name} (synthetic)\n{wrap(seq)}\n")
    with open(os.path.join(ref, "taxonomy", "nodes.dmp"), "w") as f:
        for taxid, parent, rank in nodes:
            f.write(f"{taxid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n")
    with open(os.path.join(ref, "taxonomy", "names.dmp"), "w") as f:
        for taxid, name in names:
            f.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")
    for fname, seqid, seq in (("human_mock.fa", "human_mock", genomes["Homo sapiens"]),
                              ("phix_mock.fa", "phix_mock", phix),
                              ("synthetic_vector_mock.fa", "synthetic_vector_mock", vector)):
        with open(os.path.join(ref, fname), "w") as f:
            f.write(f">{seqid} synthetic sequence for the example data set\n{wrap(seq)}\n")


# ---- Samples ------------------------------------------------------------------------------

def dirichlet(rng, weights, concentration):
    draws = {k: rng.gammavariate(max(concentration * w, 1e-3), 1.0) for k, w in weights.items()}
    total = sum(draws.values())
    return {k: v / total for k, v in draws.items()}


def choose_cst(rng, pregnant, age):
    if pregnant == "Y":
        p = {"I": 0.40, "II": 0.06, "III": 0.30, "IV": 0.09, "V": 0.15}
    else:
        p = {"I": 0.26, "II": 0.05, "III": 0.30, "IV": 0.31, "V": 0.08}
    if age is not None and age > 40:  # older non-Lactobacillus-dominated communities more common
        p["IV"] += 0.15
    r, acc = rng.random() * sum(p.values()), 0.0
    for cst, w in p.items():
        acc += w
        if r <= acc:
            return cst
    return "IV"


def community(rng, cst, pregnant, age, species, batch):
    """Relative abundance of each bacterial species in one sample. `batch` holds
    per-project multipliers (a mock technical/batch effect)."""
    w = {s: 0.002 for s in species}             # low background for every taxon
    w["Escherichia coli"] = 0.0                 # added to two samples only (prevalence filter)
    for s, share in CST_PROFILES[cst].items():
        w[s] += share
    lacto_dominated = cst in ("I", "II", "III", "V")
    w["Limosilactobacillus vaginalis"] += (0.06 if pregnant == "Y" else 0.015) if lacto_dominated else 0.0
    w["Streptococcus agalactiae"] += 0.004 if pregnant == "Y" else 0.03
    if pregnant == "Y":
        for s in ("Sneathia vaginalis", "Prevotella amnii", "Bifidobacterium sp947292085"):
            w[s] *= 0.3
    if age is not None:                         # Bifidobacterium rises, Lactobacillus falls with age
        shift = (age - 32) / 30
        for s in ("Bifidobacterium vaginale", "Bifidobacterium swidsinskii", "Bifidobacterium leopoldii"):
            w[s] *= math.exp(1.2 * shift)
        for s in ("Lactobacillus crispatus", "Lactobacillus gasseri"):
            w[s] *= math.exp(-0.6 * shift)
    w = {s: v * batch[s] for s, v in w.items()}
    return dirichlet(rng, w, concentration=40)


def make_samples(rng, species):
    rows, n = [], 0
    for prj, pub, country, region, instrument, n_runs in PROJECTS:
        batch = {s: math.exp(rng.gauss(0, 1.0)) for s in species}
        for i in range(n_runs):
            n += 1
            run = f"EXR{n:03d}"
            pregnant = "Y" if rng.random() < 0.45 else "N"
            age = round(rng.uniform(19, 33) if pregnant == "Y" else rng.uniform(18, 62))
            if pregnant == "N" and rng.random() < 0.08:
                age = None                      # not reported
            bmi = round(rng.gauss(25, 4.5), 1) if rng.random() > 0.15 else None
            sex = "F"
            if prj == "EXPRJ02" and i in (15, 16):
                sex, pregnant, age, bmi = "M", "N", round(rng.uniform(25, 50)), None
            cst = choose_cst(rng, pregnant, age)
            rows.append(dict(run_accession=run, biosample=f"EXSAMN{n:05d}", sample_label=f"{prj}-{i + 1:02d}",
                             bioproject=prj, publication=pub, country=country, geographic_region=region,
                             sequencing_instrument=instrument, sex=sex, age_years=age, bmi=bmi,
                             pregnant=pregnant, body_site="penile urethra" if sex == "M" else "vagina",
                             ethnicity=None, cst=cst if sex == "F" else None,  # no CST for male samples
                             abundance=community(rng, cst, pregnant, age, species, batch)))
    # E. coli in two samples only: removed by the 5% prevalence filter.
    for r in (rows[3], rows[40]):
        r["abundance"]["Escherichia coli"] = 0.05
        total = sum(r["abundance"].values())
        r["abundance"] = {k: v / total for k, v in r["abundance"].items()}
    return rows


# ---- Reads -------------------------------------------------------------------------------------

def qualities(rng, bad_tail, low_read):
    q = []
    for i in range(READ_LEN):
        mean = 37 - 6 * (i / READ_LEN) ** 3      # gentle 3' decline
        if low_read:
            mean = 18
        if bad_tail and i >= READ_LEN - 20:
            mean = 9
        raw = rng.gauss(mean, 4)
        q.append(min(QUAL_BINS, key=lambda b: abs(b - raw)))   # binned, as on NovaSeq instruments
    return q


def sequence_read(rng, template, adapter):
    """Read the first READ_LEN bases of template (+ adapter read-through), with errors."""
    seq = (template + adapter + random_seq(rng, READ_LEN))[:READ_LEN]
    q = qualities(rng, bad_tail=rng.random() < 0.10, low_read=rng.random() < 0.01)
    out = []
    for b, qi in zip(seq, q):
        if rng.random() < 10 ** (-qi / 10):
            b = rng.choice([x for x in "ACGT" if x != b])
        out.append(b)
    return "".join(out), "".join(chr(qi + 33) for qi in q)


def simulate_pair(rng, genome):
    if rng.random() < 0.04:
        frag_len = rng.randint(40, 95)            # shorter than a read: adapter read-through
    else:
        frag_len = max(READ_LEN, int(rng.gauss(260, 40)))
    start = rng.randint(0, len(genome) - frag_len)
    frag = genome[start:start + frag_len]
    if rng.random() < 0.5:
        frag = rc(frag)
    return sequence_read(rng, frag, ADAPTER_R1), sequence_read(rng, rc(frag), ADAPTER_R2)


def write_reads(rng, out, row, genomes, phix, vector, unknown, n_pairs, drop_mate=False,
                unknown_share=None):
    sources = {"unknown": unknown_share if unknown_share is not None else rng.uniform(0.03, 0.25),
               "Homo sapiens": rng.uniform(0.02, 0.12), "phix": 0.01,
               "vector": 0.01 if rng.random() < 0.25 else 0.0,
               "Betacoronavirus pandemicum": 0.02 if rng.random() < 0.12 else 0.0}
    bacterial = max(0.0, 1 - sum(sources.values()))
    weights = {s: bacterial * a for s, a in row["abundance"].items()}
    weights.update(sources)
    seqs = {**genomes, "phix": phix, "vector": vector, "unknown": unknown}
    names, cum, acc = list(weights), [], 0.0
    for k in names:
        acc += weights[k]
        cum.append(acc)

    d = os.path.join(out, "reads", row["bioproject"])
    os.makedirs(d, exist_ok=True)
    run = row["run_accession"]
    paths = [os.path.join(d, f"{run}_{m}.fastq.gz") for m in ((1,) if drop_mate else (1, 2))]
    # mtime=0 keeps the gzip files identical between runs with the same seed.
    files = [gzip.GzipFile(p, "wb", mtime=0) for p in paths]
    for i in range(1, n_pairs + 1):
        r = rng.random() * acc
        src = names[next(j for j, c in enumerate(cum) if r <= c)]
        (s1, q1), (s2, q2) = simulate_pair(rng, seqs[src])
        header = f"{run}.{i} {i} length={READ_LEN}"
        files[0].write(f"@{header}\n{s1}\n+\n{q1}\n".encode())
        if not drop_mate:                         # drop_mate: only the forward-read file is written
            files[1].write(f"@{header}\n{s2}\n+\n{q2}\n".encode())
    for f in files:
        f.close()


def write_samples(out, rows):
    cols = ["run_accession", "biosample", "sample_label", "bioproject", "publication", "country",
            "geographic_region", "sequencing_instrument", "sequencer_bin", "sex", "age_years", "bmi",
            "pregnant", "body_site", "ethnicity", "cst"]
    bins = {"Illumina HiSeq 2500": "Illumina HiSeq", "Illumina HiSeq 4000": "Illumina HiSeq",
            "Illumina NovaSeq 6000": "Illumina NovaSeq", "Illumina NextSeq 500": "Illumina NextSeq"}
    with open(os.path.join(out, "samples.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            r = dict(r, sequencer_bin=bins[r["sequencing_instrument"]])
            f.write("\t".join("NA" if r[c] is None else str(r[c]) for c in cols) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    help="output folder (default: example/)")
    ap.add_argument("--pairs", type=int, default=1500, help="read pairs per run (default 1500)")
    args = ap.parse_args()
    rng = random.Random(args.seed)

    genomes, taxids, nodes, names = build_references(rng)
    phix, vector = random_seq(rng, 5_386), random_seq(rng, 3_000)
    unknown = random_seq(rng, 200_000)   # organisms missing from the database: unclassified reads
    write_references(args.out, genomes, taxids, nodes, names, phix, vector)

    species = [f"{g} {e}" for *_, g, eps in BACTERIA for e in eps]
    rows = make_samples(rng, species)
    special = {rows[10]["run_accession"]: dict(n_pairs=600),                  # below MIN_READS
               rows[25]["run_accession"]: dict(n_pairs=2300),                 # above MAX_READS
               rows[50]["run_accession"]: dict(drop_mate=True),              # no reverse-read file
               rows[60]["run_accession"]: dict(unknown_share=0.8)}           # < MIN_CLASSIFIED_READS
    for row in rows:
        opts = special.get(row["run_accession"], {})
        write_reads(rng, args.out, row, genomes, phix, vector, unknown,
                    n_pairs=opts.get("n_pairs", args.pairs), drop_mate=opts.get("drop_mate", False),
                    unknown_share=opts.get("unknown_share"))
    write_samples(args.out, rows)
    print(f"{len(rows)} runs in {len(PROJECTS)} BioProjects written to {args.out}")


if __name__ == "__main__":
    main()
