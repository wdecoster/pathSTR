"""Sanity report on a newly built pathSTR database, optionally compared with the previous one.

usage: python db_report.py <new_db> [<previous_db>]
Prints a plain-text report; lines starting with "CHECK" flag something to look at.
"""
import json
import os
import sys

import pandas as pd

new_dir = sys.argv[1]
old_dir = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] else None
flags = []


def flag(msg):
    flags.append(msg)
    print(f"CHECK: {msg}")


def load(d):
    df = pd.read_parquet(os.path.join(d, "main.parquet")).reset_index(drop=True)
    rep = pd.read_parquet(os.path.join(d, "repeats.parquet"))
    meta = json.load(open(os.path.join(d, "metadata.json")))
    return df, rep, meta


new, new_rep, new_meta = load(new_dir)
old, old_rep, old_meta = load(old_dir) if old_dir else (None, None, None)

print("== metadata")
print("new:", new_meta)
print("old:", old_meta)
if new_meta.get("strchive_version") in (None, "unknown", "NaN"):
    flag(f"STRchive version of the database is {new_meta.get('strchive_version')}")

print("\n== repeats catalog rows per build")
print("new:", new_rep.groupby("build").size().to_dict())
if old is not None:
    print("old:", old_rep.groupby("build").size().to_dict())
if "hg19" not in set(new_rep["build"]):
    flag("no hg19 rows in the repeats table: hg19 uploads will be rejected")

print("\n== samples per dataset")
ns = new.groupby("dataset")["sample"].nunique()
os_ = old.groupby("dataset")["sample"].nunique() if old is not None else pd.Series(dtype=int)
print(pd.concat([ns.rename("new"), os_.rename("old")], axis=1).fillna(0).astype(int).to_string())
for ds in ns.index:
    if ds in os_.index and ns[ds] < os_[ds]:
        flag(f"{ds} has fewer samples than before ({ns[ds]} vs {os_[ds]})")
if any("LongTR" in d for d in new["dataset"].unique()):
    flag("LongTR data present in the new database")

print("\n== samples per source (hg38)")
src_col = "source" if "source" in new.columns else None
if src_col:
    print(new[new.dataset == "STRdust_hg38"].drop_duplicates("sample")[src_col].value_counts().to_string())

if old is not None:
    old_samples = set(old[old.dataset == "STRdust_hg38"]["sample"])
    new_samples = set(new[new.dataset == "STRdust_hg38"]["sample"])
    print(f"\nhg38 samples added: {len(new_samples - old_samples)}, removed: {len(old_samples - new_samples)}")
    removed = sorted(old_samples - new_samples)
    print("removed:", removed if len(removed) <= 50 else f"{removed[:50]} ... (+{len(removed) - 50})")
    if len(removed) > 10:
        flag(f"{len(removed)} hg38 samples of the previous database are missing")

print("\n== loci per dataset")
ng = new.groupby("dataset")["gene"].nunique()
print(ng.to_string())
expected = new_rep[new_rep["build"] == "hg38"]["name"].nunique()
if (ng != expected).any():
    flag(f"not all datasets have the {expected} catalog loci: {ng.to_dict()}")
if old is not None:
    old_genes = set(old[old.dataset == "STRdust_hg38"]["gene"])
    new_genes = set(new[new.dataset == "STRdust_hg38"]["gene"])
    print("loci added:", sorted(new_genes - old_genes))
    print("loci removed:", sorted(old_genes - new_genes))

print("\n== samples missing loci")
per_sample = new.groupby(["dataset", "sample"])["gene"].nunique()
expected_loci = new_rep[new_rep["build"] == "hg38"]["name"].nunique()
short = per_sample[per_sample < expected_loci]
print(f"{len(short)} sample(s) with fewer than {expected_loci} loci")
if len(short):
    print(short.sort_values().head(20).to_string())
    flag(f"{len(short)} sample(s) miss loci, e.g. {', '.join(f'{d}/{s}' for d, s in short.index[:5])}")

print("\n== missing metadata")
missing = new[["Sex", "Superpopulation"]].isna().sum().to_dict()
print(missing)
if any(missing.values()):
    flag(f"samples without sex/superpopulation: {missing}")

print("\n== missing allele lengths per dataset (fraction of rows)")
na = new.groupby("dataset")["length"].apply(lambda x: round(x.isna().mean(), 4))
print(na.to_string())
for ds, frac in na.items():
    if frac > 0.05:
        flag(f"{ds}: {frac:.1%} of allele lengths missing")

print("\n== chrX rows per sample (males should have one allele per chrX locus)")
x = new[new.chrom == "chrX"]
per = x.groupby(["dataset", "Sex", "sample"]).size()
print(per.groupby(level=[0, 1]).agg(["min", "median", "max"]).to_string())

if old is not None:
    print("\n== median allele length per locus, new vs old (STRdust_hg38, motif units)")
    def medians(df):
        d = df[df.dataset == "STRdust_hg38"]
        return d.groupby("gene")["length"].median()
    cmp = pd.concat([medians(new).rename("new"), medians(old).rename("old")], axis=1).dropna()
    cmp["diff"] = (cmp["new"] - cmp["old"]).round(2)
    big = cmp[cmp["diff"].abs() >= 1].sort_values("diff", key=abs, ascending=False)
    print(f"{len(cmp)} loci compared; {len(big)} differ by >= 1 motif unit in median:")
    print(big.to_string() if len(big) else "(none)")

print("\n== VCF archives for download")
dl = os.path.join(new_dir, "downloads")
for ds in sorted(new["dataset"].unique()):
    f = os.path.join(dl, f"pathSTR_{ds}_good_samples.zip")
    if os.path.isfile(f):
        print(f"{ds}: {os.path.getsize(f) / 1e6:.1f} MB")
    else:
        flag(f"no download archive for {ds}")

print(f"\n== {len(flags)} item(s) to check" if flags else "\n== no problems found")
