"""Run the authors' structure and barrier stages; normalize once per input cohort."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import time
from itertools import islice

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"upstream"))
from SwitchFinder.wrappers import (find_mutually_exclusive_stems as stems,
    fold_mutually_exclusive_structures as fold, calculate_energy_barriers as barriers,
    apply_classifier as classifier)


def fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    seen = set()
    with opener(path, "rt") as f:
        while (header := f.readline().rstrip()):
            key = header[1:]
            seq = f.readline().strip().upper()
            if (not header.startswith(">") or not re.fullmatch(r"[a-zA-Z0-9_.-]+",key)
                    or key in seen or not seq or set(seq)-set("ACTG")):
                raise ValueError(f"Invalid two-line FASTA record: {key}")
            seen.add(key)
            yield key,seq


def entries(path):
    return [x.splitlines() for x in path.read_text().split("\n$$$\n") if x]


def chunk(records, dest, jobs):
    with tempfile.TemporaryDirectory(prefix="switch_") as folder:
        tmp = Path(folder)
        inp, dot, energies = (tmp/x for x in ("batch.fa","folds.txt","energies.txt"))
        inp.write_text("".join(f">{k}\n{s}\n" for k,s in records))
        shared = ["--temp_files_folder",folder,"--num_processes",str(jobs)]
        rna = ["--RNAstructure_path",os.environ["RNAstructure_path"]]
        stems.main(["-f",str(inp),"-o",folder,*rna,*shared])
        stemfile = tmp/"output.txt"
        stemrows = {x[0]:x[1:] for x in entries(stemfile)}
        if set(stemrows) != {k for k,s in records}:
            raise RuntimeError("Incomplete stem output")
        fold.main(["-f",str(inp),"-s",str(stemfile),"-o",str(dot),*rna,*shared])
        if dot.stat().st_size:
            barriers.main(["--dotbracket",str(dot),"-o",str(energies),
                           "--path_rnapathfinder",os.environ["RNApathfinder_path"],*shared])
        else: energies.touch()
        extracted = entries(energies)
        available = {x[0] for x in extracted}
        folded = {x[0] for x in entries(dot)}
        # The upstream feature constructor assumes at least one retained record.
        valid_energy,_ = classifier.parse_energies_v7_file(str(energies))
        if valid_energy: scores = classifier.convert_energy_calculations_to_df(str(energies))
        pending = dest.with_suffix(".tmp")
        with pending.open("w") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(["fragment","status","loop_energies","barrier_heights","structure1","structure2"])
            structures={x[0]:(x[3],x[5]) for x in extracted}
            for name,seq in records:
                if name in valid_energy:
                    writer.writerow([name,"scored",*scores.loc[name],*structures[name]])
                else:
                    status = ("upstream_error" if "ERROR" in stemrows[name] else
                              "no_competing_stems" if name not in folded else
                              "no_barrier_result" if name not in available else "zero_energy")
                    writer.writerow([name,status,"","","",""])
        pending.replace(dest)


def summarize(out, mode, chunks):
    df = pd.concat([pd.read_csv(p,sep="\t") for p in chunks],ignore_index=True)
    feats = ["loop_energies","barrier_heights"]
    ok = df[df.status.eq("scored")].set_index("fragment").copy()
    counts = {str(k):int(v) for k,v in df.status.value_counts().items()}
    (out/"counts.json").write_text(json.dumps(counts,indent=2)+"\n")
    if len(ok)<2 or not np.isfinite(ok[feats].std()).all() or (ok[feats].std()==0).any():
        raise RuntimeError(f"Insufficient feature variation to rank: {counts}")
    standardized = classifier.normalize_features(ok[feats])
    ok["score"] = 0.542 + 0.128*standardized.loop_energies - 0.137*standardized.barrier_heights
    ok=ok.reset_index().sort_values(["score","fragment"],ascending=[False,True])
    ok.to_csv(out/"scores.tsv",sep="\t",index=False)
    if mode.startswith("human"):
        if mode=="human_pilot":
            labels=pd.read_csv(ROOT/"data/human_pilot_labels.tsv",sep="\t")
            df.merge(labels,on="fragment").merge(ok[["fragment","score"]],on="fragment",how="left").to_csv(
                out/"pilot_audit.tsv",sep="\t",index=False)
        if mode=="human_full":
            if len(ok)<3750: raise RuntimeError("Fewer than 3,750 scorable windows")
            top = ok.head(3750).copy()
            pub=pd.read_csv(ROOT/"results/published_S2.tsv",sep="\t")
            reference=set(pub.fragment.str.replace(r"_original$","",regex=True))
            top["in_published_S2_by_id"] = top.fragment.isin(reference)
            audit = pd.read_csv(ROOT/"results/S2_sequence_audit.tsv",sep="\t")
            top["in_published_S2_by_sequence"] = top.fragment.isin(audit.matching_sequence_representative.dropna())
            top.to_csv(out/"local_top3750.tsv",sep="\t",index=False)
        return
    meta=pd.read_csv(ROOT/"data/rfam_ids.tsv",sep="\t").rename(columns={"id":"fragment"})
    all_rows=df.merge(meta,on="fragment",validate="one_to_one")
    measured=all_rows[all_rows.status.eq("scored")]
    rows=[]
    for fam, group in all_rows.groupby("family"):
        train=measured[measured.family!=fam]
        test=measured[measured.family==fam]
        auc=None
        if train.label.nunique()==2 and test.label.nunique()==2:
            mean=train[feats].mean()
            sd=train[feats].std().replace(0,1)
            model=LinearRegression().fit((train[feats]-mean)/sd,train.label)
            auc=roc_auc_score(test.label,model.predict((test[feats]-mean)/sd))
        rows.append([fam,len(group),len(test),int(test.label.sum()),len(test)-int(test.label.sum()),auc])
    aucs=pd.DataFrame(rows,columns=["family","inputs","scored","positive_scored","negative_scored","local_auc"])
    pub=pd.read_csv(ROOT/"results/published_S1.tsv",sep="\t")
    aucs.merge(pub,on="family",how="left").to_csv(out/"family_auc.tsv",sep="\t",index=False)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=["rfam_pilot","rfam_full","human_pilot","human_full"])
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--batch",type=int,default=64)
    args=p.parse_args()
    if min(args.jobs,args.batch)<1: p.error("jobs and batch must be positive")
    filename="human_unique.fa.gz" if args.mode=="human_full" else args.mode+".fa"
    source=ROOT/"data"/filename
    out=ROOT/"results"/args.mode
    out.mkdir(exist_ok=True)
    lock=(out/".lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rb") as reader:
        digest = hashlib.sha256()
        for block in iter(lambda: reader.read(1048576), b""): digest.update(block)
    config={"uncompressed_input_sha256":digest.hexdigest(),
            "batch":args.batch,"image":os.environ["SWITCH_IMAGE"],
            "driver_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    manifest=out/"run.json"
    if manifest.exists() and json.loads(manifest.read_text())!=config:
        raise RuntimeError("Input, code or batch size changed; choose a fresh result directory before resuming.")
    manifest.write_text(json.dumps(config,indent=2)+"\n")
    stream=fasta(source)
    chunks=[]
    start=time.monotonic()
    while records:=list(islice(stream,args.batch)):
        dest=out/f"batch_{len(chunks):05d}.tsv"
        if not dest.exists(): chunk(records,dest,args.jobs)
        chunks.append(dest)
    summarize(out,args.mode,chunks)
    elapsed = round(time.monotonic()-start,1)
    print("Completed",args.mode,"in",elapsed,"seconds",flush=True)


if __name__=="__main__": main()
