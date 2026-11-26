"""Generate the published reference lists and independent UTR and Rfam inputs."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import random
import sys

from Bio import SeqIO
from Bio.Seq import reverse_complement
import openpyxl

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
sys.path.insert(0, str(ROOT / "upstream"))
from SwitchFinder.wrappers.chop_sequences import make_intervals_for_rw_separation_v2
from SwitchFinder.wrappers.preprocess_known_RNA_switches import dinuclShuffle


def published():
    book = openpyxl.load_workbook(DATA / "supp.xlsx", read_only=True, data_only=True)
    refs = {}
    for sheet, cols, filename in [
        ("S1", ["family", "published_auc"], "published_S1.tsv"),
        ("S2", ["fragment", "conformation1", "conformation2", "sequence"], "published_S2.tsv"),
    ]:
        with (RESULTS / filename).open("w") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(cols)
            for row in book[sheet].iter_rows(min_row=3, values_only=True):
                writer.writerow(row)
                if sheet == "S2":
                    name, c1, c2, seq = row
                    if name.removesuffix("_original") in refs or set(seq) - set("ACGT"):
                        raise ValueError(name)
                    refs[name.removesuffix("_original")] = seq
    book.close()
    if len(refs) != 3750:
        raise ValueError("Unexpected S2 reference count")
    return refs


def reference_windows(genome_path, refs):
    genome = SeqIO.to_dict(SeqIO.parse(str(genome_path), "twobit"))
    seen_ids = set()
    matched = set()
    indexed = {}
    representatives = {}
    sample = []
    rng = random.Random(2024)
    count = Counter()
    with gzip.open(DATA / "annotation.txt.gz", "rt") as f:
        records = [line.rstrip().split("\t") for line in f]
    # Keep the primary chromosome placement first when lift37 provides alternate placements.
    primary = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
    records.sort(key=lambda r: (r[2] not in primary, r[1], r[2], int(r[4])))
    with gzip.open(DATA / "human_windows.fa.gz", "wt") as fa, gzip.open(DATA / "human_unique.fa.gz", "wt") as unique:
        for r in records:
            name, chrom, strand = r[1:4]
            start, end = map(int, r[6:8])
            if start == end:
                continue
            tid = name.split(".")[0]
            exons = zip(map(int,r[9].strip(",").split(",")), map(int,r[10].strip(",").split(",")))
            pieces = []
            for a,b in exons:
                if strand == "+": a = max(a, end)
                else: b = min(b, start)
                if a < b: pieces.append(str(genome[chrom].seq[a:b]).upper())
            seq = "".join(pieces)
            if not seq: continue
            if strand == "-": seq = reverse_complement(seq)
            if tid in seen_ids:
                count["alternate_transcript_placements_omitted"] += 1
                continue
            seen_ids.add(tid)
            for part, a, b in make_intervals_for_rw_separation_v2(len(seq),186):
                key = f"{tid}_part_{part}"
                s = seq[a:b]
                if key in refs:
                    indexed[key] = s
                    if s == refs[key]: matched.add(key)
                if set(s) - set("ACGT"):
                    count["ambiguous_windows_omitted"] += 1
                    continue
                if s not in representatives:
                    representatives[s] = key
                    unique.write(f">{key}\n{s}\n")
                count["windows"] += 1
                fa.write(f">{key}\n{s}\n")
                if len(s) == 186:
                    count["full_length_windows"] += 1
                    j = rng.randrange(count["full_length_windows"])
                    if len(sample) < 12: sample.append((key,s))
                    elif j < len(sample): sample[j] = (key,s)
    with (DATA / "human_pilot.fa").open("w") as f:
        # Add six published positives as explicit recovery controls after random sampling.
        controls = sorted(matched)
        for key in random.Random(2024).sample(controls, min(6, len(controls))):
            if key not in dict(sample): sample.append((key, indexed[key]))
        for key, s in sorted(sample): f.write(f">{key}\n{s}\n")
    with (DATA/"human_pilot_labels.tsv").open("w") as f:
        f.write("fragment\tsource\n")
        for key, s in sorted(sample):
            f.write(f"{key}\t{'published_S2' if key in refs else 'genome_sample'}\n")
    with (RESULTS / "S2_sequence_audit.tsv").open("w") as f:
        f.write("fragment\tsequence_check\tmatching_sequence_representative\n")
        for k in sorted(refs):
            status = "exact" if k in matched else "different" if k in indexed else "missing_id"
            f.write(f"{k}\t{status}\t{representatives.get(refs[k],'')}\n")
    count.update(unique_sequences=len(representatives), recovered_by_sequence=sum(s in representatives for s in refs.values()), transcripts=len(seen_ids),published=len(refs),matched=len(matched),
                 missing_id=len(refs)-len(indexed),different=len(indexed)-len(matched))
    (RESULTS / "input_counts.json").write_text(json.dumps(dict(count),indent=2)+"\n")


def benchmark():
    groups = defaultdict(list)
    for r in SeqIO.parse(ROOT/"upstream/example_data/seed_riboswitches.fa", "fasta"):
        seq = str(r.seq).upper()
        if len(seq) <= 200 and set(seq) <= set("ACGT"):
            groups[r.id.split("_")[0]].append((r.id, seq))
    with (RESULTS/"published_S1.tsv").open() as f:
        displayed = [r["family"] for r in csv.DictReader(f,delimiter="\t")]
    rng = random.Random(2024)
    chosen = {name:set(rng.sample(range(len(groups[name])), min(4,len(groups[name]))))
              for name in displayed[:5]}
    random.seed(2024)
    with (DATA/"rfam_full.fa").open("w") as full, (DATA/"rfam_pilot.fa").open("w") as pilot, (DATA/"rfam_ids.tsv").open("w") as ids:
        ids.write("id\tfamily\tlabel\toriginal_id\n")
        for fam, rows in sorted(groups.items()):
            for i, (source,seq) in enumerate(rows):
                shuffled = dinuclShuffle(seq)
                assert Counter(zip(seq,seq[1:])) == Counter(zip(shuffled,shuffled[1:]))
                for label, value in ((1,seq),(0,shuffled)):
                    key = f"{fam}_{i:05d}_{label}"
                    block = f">{key}\n{value}\n"
                    full.write(block)
                    if i in chosen.get(fam, ()): pilot.write(block)
                    ids.write(f"{key}\t{fam}\t{label}\t{source}\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--genome", type=Path, help="UCSC hg19.2bit")
    args=p.parse_args()
    refs=published()
    benchmark()
    if args.genome: reference_windows(args.genome, refs)
