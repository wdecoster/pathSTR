"""Refresh the lists of 1000 Genomes ONT alignments that the workflow genotypes.

Writes, to --outdir (data/sample_lists/<date>/ in the workflow):
  vienna_hg38.txt       CRAM file names under the 1KG_ONT_VIENNA FTP hg38/ directory
                        (the t2t CRAMs have the same names with .t2t.)
  gustafson_hg38.txt    BAM keys in the 1000g-ont S3 bucket, aligned to hg38
  gustafson_chm13.txt   BAM keys in the 1000g-ont S3 bucket, aligned to CHM13
  changes.txt           what changed compared with --previous, and new samples without
                        sex/superpopulation in the IGSR sample table (dropped by the workflow)

Only the standard library is used: both sources are read over anonymous HTTP.
"""
import os
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from argparse import ArgumentParser

VIENNA = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/"
S3 = "https://1000g-ont.s3.amazonaws.com/"
S3_PREFIXES = {
    "gustafson_hg38.txt": "PROCESSED_DATA/ALIGNED_TO_HG38/MINIMAP2_ALIGNED_BAMS/",
    "gustafson_chm13.txt": "PROCESSED_DATA/ALIGNED_TO_CHM13/MINIMAP2_ALIGNED_BAMS/",
}
S3_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
# a list shrinking more than this compared with the previous refresh is suspicious
MAX_SHRINK = 0.1


def fetch(url):
    request = urllib.request.Request(url, headers={"User-Agent": "pathSTR-sample-list-refresh"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def vienna_crams(build="hg38"):
    """CRAM file names in the FTP directory listing of a build"""
    html = fetch(f"{VIENNA}{build}/").decode()
    return sorted(set(re.findall(r'href="([^"/]+\.cram)"', html)))


def s3_bams(prefix):
    """Keys of the .bam files under prefix, following the pages of the S3 listing"""
    keys, token = [], None
    while True:
        query = {"list-type": "2", "prefix": prefix}
        if token:
            query["continuation-token"] = token
        root = ET.fromstring(fetch(f"{S3}?{urllib.parse.urlencode(query)}"))
        keys += [k.text for k in root.findall("s3:Contents/s3:Key", S3_NS)]
        if root.findtext("s3:IsTruncated", namespaces=S3_NS) != "true":
            break
        token = root.findtext("s3:NextContinuationToken", namespaces=S3_NS)
    return sorted(k for k in keys if k.endswith(".bam"))


def sample_name(entry):
    """Sample name from a Vienna CRAM name or a Gustafson BAM key, as the workflow derives it"""
    base = os.path.basename(entry)
    if base.endswith(".cram"):
        return base.split(".")[0]
    return base.split("-")[0].split("_")[0].replace("GM", "NA")


def read_list(path):
    if not os.path.isfile(path):
        return None
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def igsr_samples_with_metadata(path):
    """Samples with both sex and superpopulation in the IGSR sample table"""
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        name, sex, superpop = (header.index(c) for c in ["Sample name", "Sex", "Superpopulation code"])
        rows = (line.rstrip("\n").split("\t") for line in f)
        return {r[name] for r in rows if len(r) > superpop and r[sex] and r[superpop]}


def main():
    args = get_args()
    lists = {"vienna_hg38.txt": vienna_crams("hg38")}
    for filename, prefix in S3_PREFIXES.items():
        lists[filename] = s3_bams(prefix)

    report, problems = [], []
    for filename, entries in lists.items():
        if not entries:
            problems.append(f"{filename}: the source listed no files")
            continue
        previous = read_list(os.path.join(args.previous, filename)) if args.previous else None
        if previous is None:
            report.append(f"{filename}: {len(entries)} files (no previous list to compare with)")
            continue
        added = sorted(set(entries) - set(previous))
        removed = sorted(set(previous) - set(entries))
        report.append(
            f"{filename}: {len(entries)} files, {len(added)} added, {len(removed)} removed "
            f"(previous: {len(previous)})"
        )
        report += [f"  + {sample_name(e)}  {e}" for e in added]
        report += [f"  - {sample_name(e)}  {e}" for e in removed]
        if len(entries) < (1 - MAX_SHRINK) * len(previous):
            problems.append(
                f"{filename}: shrank from {len(previous)} to {len(entries)} files, check the source"
            )

    if args.igsr:
        with_metadata = igsr_samples_with_metadata(args.igsr)
        samples = {sample_name(e) for entries in lists.values() for e in entries}
        missing = sorted(samples - with_metadata)
        report.append(
            f"samples without sex/superpopulation in {os.path.basename(args.igsr)} "
            f"(left out by the workflow): {len(missing)}"
        )
        if missing:
            report.append("  " + " ".join(missing))

    if problems:
        sys.exit("Not writing the sample lists:\n" + "\n".join(problems))
    os.makedirs(args.outdir, exist_ok=True)
    for filename, entries in lists.items():
        with open(os.path.join(args.outdir, filename), "w") as f:
            f.write("\n".join(entries) + "\n")
    with open(os.path.join(args.outdir, "changes.txt"), "w") as f:
        f.write("\n".join(report) + "\n")
    print("\n".join(report))


def get_args():
    parser = ArgumentParser(description="Refresh the 1000 Genomes ONT sample lists")
    parser.add_argument("--outdir", required=True, help="directory to write the lists to")
    parser.add_argument("--previous", help="directory with the previous lists, to report changes")
    parser.add_argument("--igsr", help="IGSR sample table, to report samples without metadata")
    return parser.parse_args()


if __name__ == "__main__":
    main()
