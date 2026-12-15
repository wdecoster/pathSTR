import datetime
import os
import sys
import pandas as pd

# The repository root holds the inputs (data/, scripts/, envs/) and the pathSTR package
repo_dir = os.path.dirname(workflow.basedir)
sys.path.insert(0, repo_dir)
# the STRchive release is pinned in one place, shared with the web app
from pathSTR.repeats import STRCHIVE_VERSION, strchive_url

# setting up paths, all can be overridden with --config key=value
# work_dir receives all outputs (VCFs, cramino, plots, zip archives)
work_dir = config.get("work_dir", f"/home/AD/wdecoster/pathSTR_work_STRchive-{STRCHIVE_VERSION}/")
strdust = config.get("strdust", "/home/AD/wdecoster/bin/STRdust-v1.7.1/STRdust")
cramino = config.get("cramino", "/home/AD/wdecoster/bin/cramino-v2.0.0/cramino")
# uv runs the web app's locked environment, used to build the database
uv = config.get("uv", "/home/AD/wdecoster/envs/uv/bin/uv")
# optional: a previous database to compare the new one with in db_report.txt
previous_db = config.get("previous_db", "")
if "extra" not in config:
    config["extra"] = ""

# Sample lists: data/sample_lists/<date>/, written by the refresh_sample_lists target.
# By default the most recent refresh is used; --config sample_list_date=YYYYMMDD picks another.
sample_lists_root = os.path.join(repo_dir, "data/sample_lists")
sample_list_date = str(config.get("sample_list_date", max(os.listdir(sample_lists_root))))
sample_lists = os.path.join(sample_lists_root, sample_list_date)
refresh_date = str(config.get("refresh_date", datetime.date.today().strftime("%Y%m%d")))

print(
    f"\nUsing STRchive {STRCHIVE_VERSION} and the sample lists of {sample_list_date}, "
    f"writing output to {work_dir}\n"
)

## setting up loci to target from STRchive
targets = {
    "hg38": os.path.join(work_dir, f"data/STRchive_{STRCHIVE_VERSION}_hg38.bed"),
    "t2t": os.path.join(work_dir, f"data/STRchive_{STRCHIVE_VERSION}_t2t.bed"),
}
os.makedirs(os.path.join(work_dir, "data"), exist_ok=True)
for build, catalog in [("hg38", "hg38"), ("t2t", "T2T-chm13")]:
    pd.read_csv(
        strchive_url(f"data/catalogs/STRchive-disease-loci.{catalog}.TRGT.bed"),
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "info"],
    ).to_csv(targets[build], sep="\t", index=False, header=False)


# setting up sample dataframes

def vienna():
    df = pd.read_table(
        os.path.join(sample_lists, "vienna_hg38.txt"),
        header=None,
        names=["filename"],
    )
    vienna_ftp = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/"
)
    df["sample"] = df["filename"].str.replace(".hg38.cram", "", regex=False)

    df["hg38_path"] = (vienna_ftp + "hg38/" + df["filename"].astype(str))
    df["t2t_path"] = (vienna_ftp + "t2t/" + df["filename"].str.replace(".hg38.", ".t2t.", regex=False).astype(str))
    df["source"] = "Noyvert/Schloissnig"
    return df.drop(columns="filename")

def gustafson(build):
    df = pd.read_table(
        os.path.join(sample_lists, f"gustafson_{build}.txt"),
        header=None,
        names=["filename"],
    )
    df["sample"] = (
        df["filename"]
        .apply(lambda x: os.path.basename(x))
        .str.split("-")
        .str[0]
        .str.split("_")
        .str[0]
        .str.replace("GM", "NA", regex=False)
    )
    buildname = {"hg38": "hg38", "chm13": "t2t"}[build]
    df[f"{buildname}_path"] = (
        "https://s3.amazonaws.com/1000g-ont/" + df["filename"].astype(str)
    )
    df["source"] = "Gustafson"
    return df.drop(columns="filename")

# GUSTAFSON
# the sample lists are written by the refresh_sample_lists target, see README
samples_vienna = vienna()
samples_gustafson_hg38 = gustafson("hg38")
samples_gustafson_t2t = gustafson("chm13")
# both tables from gustafson have sample, hg38_path/t2t_path and source columns, so can be merged directly
samples_gustafson = pd.merge(
    samples_gustafson_hg38,
    samples_gustafson_t2t,
    on=["sample", "source"],
    how="outer",
)

# SAMPLEINFO
sample_info = pd.read_table(
    os.path.join(repo_dir, "data/igsr_samples.tsv"),
    usecols=["Sample name", "Superpopulation code", "Sex"],
).set_index("Sample name")

# Samples with missing Sex or Superpopulation code are dropped
# duplicates are dropped, keeping the last one as samples from Miller are generally better covered
samples = (
    pd.concat([samples_vienna, samples_gustafson])
    .drop_duplicates(subset="sample", keep="last")
    .set_index("sample")
    .join(sample_info)
    .dropna(subset=["Sex", "Superpopulation code"])

)

print("\nSources and samples in study:")
print(samples["source"].value_counts().to_string() + "\n")

# written to the repository, as it is used with app.py --sample_info and tracked in git
sample_table = os.path.join(repo_dir, "data/pathSTR_samples.tsv")
# only rewritten when it changes: it is an input of the database, which would otherwise be
# rebuilt on every run as its modification time changes
new_table = samples.to_csv(sep="\t", index=True)
if not os.path.isfile(sample_table) or open(sample_table).read() != new_table:
    with open(sample_table, "w") as f:
        f.write(new_table)


def get_ref(wildcards):
    return {
        "hg38": "/home/AD/wdecoster/database/1KG_ONT_VIENNA_hg38.fa",
        "t2t": "/home/AD/wdecoster/database/1KG_ONT_VIENNA_t2t.fa",
    }[wildcards.build]


def get_targets(wildcards):
    return targets[wildcards.build]


def get_path(wildcards):
    return samples.loc[wildcards.sample, f"{wildcards.build}_path"]


def get_haploid_chroms(wildcards):
    if samples.loc[wildcards.sample, "Sex"] == "female":
        # all chromosomes are diploid, argument should not be used
        return ""
    else:
        return "--haploid chrX,chrY"


def get_vcfs(wildcards):
    return [
        os.path.join(
            work_dir, f"pathSTR_{wildcards.genotyper}/{wildcards.build}/{s}.vcf.gz"
        )
        for s in samples.dropna(subset=[f"{wildcards.build}_path"]).index.to_list()
    ]


rule all:
    input:
        strdust=expand(
            os.path.join(work_dir, "pathSTR_STRdust/{build}/{sample}.vcf.gz"),
            sample=samples.dropna(subset=["hg38_path"]).index,
            build=["hg38"],
        ),
        length_vs_yield=os.path.join(work_dir, "plots/yield_vs_length.html"),
        good_samples=expand(
            os.path.join(
                work_dir, "pathSTR_{genotyper}_good_samples/{build}/good_samples.txt"
            ),
            genotyper=["STRdust"],
            build=["hg38", "t2t"],
        ),
        good_samples_zip=expand(
            os.path.join(work_dir, "pathSTR_{genotyper}_{build}_good_samples.zip"),
            genotyper=["STRdust"],
            build=["hg38", "t2t"],
        ),
        sex_check=os.path.join(work_dir, "plots/sex_check.html"),
        database=os.path.join(work_dir, "pathSTR_database"),
        report=os.path.join(work_dir, "db_report.txt"),


localrules: refresh_sample_lists


rule refresh_sample_lists:
    # run on its own before a database update: snakemake -s workflow/pathSTR-1000G.smk refresh_sample_lists
    # writes data/sample_lists/<today>/ (commit it), which the next run then uses
    output:
        directory(os.path.join(sample_lists_root, refresh_date)),
    params:
        script=os.path.join(repo_dir, "scripts/refresh_sample_lists.py"),
        previous=sample_lists,
        igsr=os.path.join(repo_dir, "data/igsr_samples.tsv"),
    shell:
        "python {params.script} --outdir {output} --previous {params.previous} --igsr {params.igsr}"


rule random_repeats:
    input:
        strdust_random=expand(
            os.path.join(
                work_dir, "pathSTR_STRdust_random_repeats/hg38/{sample}.vcf.gz"
            ),
            sample=samples.index,
        ),


rule extra_repeats:
    # using --config to specify the extra repeats
    input:
        strdust_extra=expand(
            os.path.join(
                work_dir, "pathSTR_STRdust_extra_repeats/hg38/{sample}.vcf.gz"
            ),
            sample=samples.index,
        ),


# STRdust >= 1.0 requires a clustering strategy for --unphased; ward is the general choice
# and the behaviour of the earlier default. Outlier reads are reported without --find-outliers.
rule strdust_unphased:
    output:
        os.path.join(work_dir, "pathSTR_STRdust/{build}/{sample}.vcf.gz"),
    log:
        os.path.join(work_dir, "logs/pathSTR_STRdust/{build}/{sample}.log"),
    params:
        cram=get_path,
        ref=get_ref,
        targets=get_targets,
        binary=strdust,
        haploid_chroms=get_haploid_chroms,
    conda:
        os.path.join(repo_dir, "envs/samtools.yml")
    shell:
        """RUST_LOG=info {params.binary} \
        -R {params.targets} \
        --support 2 \
        --unphased ward \
        {params.haploid_chroms} \
        --somatic \
        {params.ref} \
        {params.cram} 2> {log} \
        | bgzip > {output} 2>> {log}
        # STRdust skips loci it cannot fetch reads for (e.g. a remote CRAM that does not
        # respond) and may still exit 0: fail the job so it is retried, unless every locus
        # of the catalog is in the VCF
        expected=$(wc -l < {params.targets})
        found=$(zcat {output} | grep -vc '^#' || true)
        if [ "$found" -ne "$expected" ]; then
            echo "Incomplete VCF: $found of $expected loci" >> {log}
            exit 1
        fi
        """


rule strdust_unphased_random_repeats:
    output:
        os.path.join(work_dir, "pathSTR_STRdust_random_repeats/{build}/{sample}.vcf.gz"),
    log:
        os.path.join(
            work_dir, "logs/pathSTR_STRdust_random_repeats/{build}/{sample}.log"
        ),
    params:
        cram=get_path,
        ref=get_ref,
        targets=os.path.join(repo_dir, "data/random-simple-repeats.bed"),
        binary=strdust,
    conda:
        os.path.join(repo_dir, "envs/samtools.yml")
    shell:
        """RUST_LOG=info {params.binary} \
        -R {params.targets} \
        --support 2 \
        --unphased ward \
        --somatic \
        --threads 1 \
        {params.ref} \
        {params.cram} 2> {log} \
        | bgzip > {output} 2>> {log}
        """


rule strdust_unphased_extra_repeats:
    output:
        os.path.join(work_dir, "pathSTR_STRdust_extra_repeats/{build}/{sample}.vcf.gz"),
    log:
        os.path.join(
            work_dir, "logs/pathSTR_STRdust_extra_repeats/{build}/{sample}.log"
        ),
    params:
        cram=get_path,
        ref=get_ref,
        targets=config["extra"],
        binary=strdust,
    conda:
        os.path.join(repo_dir, "envs/samtools.yml")
    shell:
        """RUST_LOG=info {params.binary} \
        -R {params.targets} \
        --support 2 \
        --unphased ward \
        --somatic \
        --threads 1 \
        {params.ref} \
        {params.cram} 2> {log} \
        | bgzip > {output} 2>> {log}
        """


rule cramino:
    output:
        os.path.join(work_dir, "cramino/{build}/{sample}.cramino"),
    log:
        os.path.join(work_dir, "logs/cramino/{build}/{sample}.log"),
    params:
        cram=get_path,
        ref=get_ref,
        binary=cramino,
    shell:
        "{params.binary} --karyotype --reference {params.ref} {params.cram} > {output} 2> {log}"


rule cramino_gather:
    input:
        expand(
            os.path.join(work_dir, "cramino/hg38/{sample}.cramino"),
            sample=samples.index,
        ),
    output:
        os.path.join(work_dir, "cramino/hg38/cramino_all.tsv"),
    log:
        os.path.join(work_dir, "logs/cramino_gather.log"),
    conda:
        os.path.join(repo_dir, "envs/pandas_plotly.yml")
    params:
        script=os.path.join(repo_dir, "scripts/cramino_gather.py"),
    shell:
        "python {params.script} -i {input} -o {output} 2> {log}"


rule plot_length_vs_yield:
    input:
        os.path.join(work_dir, "cramino/hg38/cramino_all.tsv"),
    output:
        os.path.join(work_dir, "plots/yield_vs_length.html"),
    log:
        os.path.join(work_dir, "logs/yield_vs_length.log"),
    conda:
        os.path.join(repo_dir, "envs/pandas_plotly.yml")
    params:
        script=os.path.join(repo_dir, "scripts/yield_vs_length.py"),
        sample_info=sample_table,
    shell:
        "python {params.script} -i {input} -s {params.sample_info} -o {output} 2> {log}"


# this rule uses, regardless of the build, the hg38 good samples
# this is under the assumption that the good samples are the same for both builds
# and that for every sample with a t2t path, there is also a hg38 path
# the other way around is not necessarily true
# this may eventually be a problem, but for now it avoids to rerun cramino on the same samples for another build
rule copy_good_samples:
    input:
        vcfs=get_vcfs,
        overview=os.path.join(work_dir, "cramino/hg38/cramino_all.tsv"),
    output:
        os.path.join(
            work_dir, "pathSTR_{genotyper}_good_samples/{build}/good_samples.txt"
        ),
    log:
        os.path.join(work_dir, "logs/copy_good_samples_{genotyper}_{build}.log"),
    conda:
        os.path.join(repo_dir, "envs/pandas_plotly.yml")
    params:
        script=os.path.join(repo_dir, "scripts/copy_good_samples.py"),
    shell:
        "work_dir=$(dirname {output}) ; python {params.script} -c {input.overview} -v {input.vcfs} -o $work_dir 2> {log}"


rule zip_good_samples:
    input:
        os.path.join(
            work_dir, "pathSTR_{genotyper}_good_samples/{build}/good_samples.txt"
        ),
        #doesn't actually use that file, just needs to know it has been created
    output:
        os.path.join(work_dir, "pathSTR_{genotyper}_{build}_good_samples.zip"),
    log:
        os.path.join(work_dir, "logs/zip_good_samples_{genotyper}_{build}.log"),
    shell:
        "work_dir=$(dirname {input}) && zip -r -j {output} $work_dir &> {log}"


rule fofn:
    input:
        expand(
            os.path.join(work_dir, "pathSTR_STRdust_good_samples/{build}/good_samples.txt"),
            build=["hg38", "t2t"],
        ),
    output:
        os.path.join(work_dir, "genotypes.fofn"),
    params:
        script=os.path.join(repo_dir, "scripts/prep_fofn.py"),
        good_samples=os.path.join(work_dir, "pathSTR_STRdust_good_samples"),
    shell:
        """for build in hg38 t2t; do \
            python {params.script} --vcf_dir {params.good_samples}/$build --caller STRdust --build $build; \
        done > {output}"""


rule database:
    # built with the web app's locked environment (uv.lock), as served
    input:
        fofn=os.path.join(work_dir, "genotypes.fofn"),
        sample_info=sample_table,
        archives=expand(
            os.path.join(work_dir, "pathSTR_STRdust_{build}_good_samples.zip"),
            build=["hg38", "t2t"],
        ),
    output:
        directory(os.path.join(work_dir, "pathSTR_database")),
    log:
        os.path.join(work_dir, "logs/database_creation.log"),
    params:
        uv=uv,
        repo=repo_dir,
        logdir=os.path.join(work_dir, "logs"),
    shell:
        """cd {params.logdir} && \
        {params.uv} run --frozen --project {params.repo} python {params.repo}/app.py \
            --vcf {input.fofn} --sample_info {input.sample_info} --save_db {output} --store_only --force \
            > {log} 2>&1 && \
        mkdir -p {output}/downloads && cp {input.archives} {output}/downloads/"""


rule db_report:
    input:
        os.path.join(work_dir, "pathSTR_database"),
    output:
        os.path.join(work_dir, "db_report.txt"),
    params:
        uv=uv,
        repo=repo_dir,
        script=os.path.join(repo_dir, "scripts/db_report.py"),
        previous=previous_db,
    shell:
        "{params.uv} run --frozen --project {params.repo} python -I {params.script} {input} {params.previous} > {output}"


rule plot_sex_check:
    input:
        os.path.join(work_dir, "cramino/hg38/cramino_all.tsv"),
    output:
        os.path.join(work_dir, "plots/sex_check.html"),
    log:
        os.path.join(work_dir, "logs/sex_check.log"),
    params:
        script=os.path.join(repo_dir, "scripts/sex_check.py"),
        sampleinfo=sample_table,
        minyield=32,
    conda:
        os.path.join(repo_dir, "envs/pandas_plotly.yml")
    shell:
        """python {params.script} \
        --cramino {input} \
        --sampleinfo {params.sampleinfo} \
        --minyield {params.minyield} > {output} 2> {log}"""
