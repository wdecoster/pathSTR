# This script is used to serve a Dash app with the information from STR calls of the 1000 Genomes project,
# focusing on the pathogenic STRs as genotyped by STRdust.


import pandas as pd
import pyarrow.parquet as pq
from argparse import ArgumentParser
import os
import json
import gzip
import logging
from math import floor, ceil
import sys

import dash
from dash import Dash, html, dcc, dash_table
from dash.dependencies import Input, Output, State
import dash_bootstrap_components as dbc
import dash_bio as dashbio
from flask import abort, send_from_directory

import pathSTR.parse_input as parse
from pathSTR.repeats import Repeats, MOTIF_CLASSES
import pathSTR.plot as plot
from pathSTR.version import __version__
from pathSTR.count_kmers import parse_kmers


LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}
# Upload limits: number of files per upload and the overall request size. The per-file size
# is parse.MAX_UPLOAD_BYTES, checked in the browser and again in parse.decode_upload.
MAX_UPLOAD_FILES = 20
MAX_REQUEST_BYTES = 20 * 1024 * 1024
# total repeat sequence (in bp) accepted across uploaded files; the sequence plot draws one
# point per base, so this bounds its size
MAX_UPLOADED_SEQUENCE = 2_000_000
UPLOAD_COLUMNS = [
    "chrom", "gene", "sample", "allele", "length", "ref_diff", "sequence",
    "support", "dataset", "Group", "Superpopulation", "Sex",
]


def normalize_base_path(path):
    """'/sub', 'sub/' or '/sub/' -> '/sub/'; empty or None -> '/'"""
    path = (path or "").strip("/")
    return f"/{path}/" if path else "/"


def vcf_archive_name(dataset):
    """File name of the zip archive with the VCFs of a dataset, e.g. STRdust_hg38"""
    return f"pathSTR_{dataset}_good_samples.zip"


def register_vcf_downloads(server, base_path, download_dir, datasets):
    """Serve the per-dataset zip archives of VCFs from download_dir at <base>downloads/<dataset>.zip.

    The archives are tens of MB: a plain route streams them from disk, where a Dash
    callback would base64-encode the whole file into a JSON response (slow, memory hungry,
    and long enough to hit the gunicorn worker timeout)."""

    @server.route(f"{normalize_base_path(base_path)}downloads/<dataset>.zip")
    def download_vcfs(dataset):
        if download_dir is None or dataset not in datasets:
            abort(404)
        # send_from_directory refuses paths outside download_dir and 404s on missing files
        return send_from_directory(
            os.path.abspath(download_dir), vcf_archive_name(dataset), as_attachment=True
        )


def available_vcf_archives(download_dir, datasets):
    """The datasets for which a zip archive of VCFs is present"""
    if download_dir is None:
        return set()
    return {d for d in datasets if os.path.isfile(os.path.join(download_dir, vcf_archive_name(d)))}


def rejected_uploads_message(rejected, n_files):
    """Status message for an upload with files that cannot be compared with the selected dataset.
    rejected: (filename, reason) for every such file, so all are named at once."""
    reasons = "; ".join(f"{filename}: {reason}" for filename, reason in rejected)
    if n_files == 1:
        return f"Could not use {reasons}."
    return f"Could not use {len(rejected)} of {n_files} files, so nothing was uploaded. {reasons}."


def create_app(args, *, log_to_file=True, base_path=None):
    # Hardcoded exclusion: genes that cause issues with kmer file size/memory
    EXCLUDED_GENES_KMER = {"MUC1", "PLIN4"}
    
    # Set up logging, with time stamps, to a file with max size of 10MB and simultaneously to stderr
    handlers = [logging.StreamHandler(sys.stderr)]
    if log_to_file:
        handlers.insert(0, logging.FileHandler("pathSTR-1000G-dash.log", mode="w"))
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=handlers,
    )
    logging.info("Starting pathSTR-1000G-dash")
    if args.db:
        df = pq.read_table(
            os.path.join(args.db, "main.parquet")
        ).to_pandas().sort_values("gene")
        # Read all kmer files from the kmers subdirectory
        kmers = {}
        kmers_dir = os.path.join(args.db, "kmers")
        if os.path.exists(kmers_dir):
            for filename in os.listdir(kmers_dir):
                if filename.endswith(".parquet"):
                    # Parse dataset and gene from filename: kmer_STRdust_hg38_GENE.parquet
                    parts = filename.replace(".parquet", "").split("_")
                    if len(parts) >= 4 and parts[0] == "kmer":
                        dataset = "_".join(parts[1:3])  # e.g., STRdust_hg38
                        gene = "_".join(parts[3:])      # e.g., GENE (handles genes with underscores)
                        # Skip problematic genes (hardcoded exclusion from kmer loading)
                        if gene in EXCLUDED_GENES_KMER:
                            continue
                        kmers[(dataset, gene)] = pq.read_table(
                            os.path.join(kmers_dir, filename)
                        ).to_pandas()
        stat = pq.read_table(
            os.path.join(args.db, "stat.parquet")
        ).to_pandas()
        repeats = Repeats(df=pq.read_table(
            os.path.join(args.db, "repeats.parquet")
        ).to_pandas())
        detail_df = pq.read_table(
            os.path.join(args.db, "details.parquet")
        ).to_pandas()
        
        # Read metadata from JSON file
        import json
        metadata_file = os.path.join(args.db, "metadata.json")
        if os.path.exists(metadata_file):
            with open(metadata_file, 'r') as f:
                metadata = json.load(f)
            db_version = metadata.get("version", "unknown")
            strchive_version = metadata.get("strchive_version", "NaN")
        else:
            db_version = "unknown"
            strchive_version = "NaN"
        logging.info("Finished reading pathSTR_db directory.")
    elif args.vcf and args.sample_info:
        # Check if database already exists before doing expensive parsing
        if args.save_db and os.path.exists(args.save_db) and not args.force:
            logging.warning(
                f"pathSTR_db directory {args.save_db} already exists, skipping. Use --force to overwrite."
            )
            return
        
        # read in the BED file with the STRs from STRchive
        repeats = Repeats()
        logging.info("Finished parsing repeats.")

        # parse the VCF and sample info file. The VCF argument is a FOFN with columns for vcf, build and genotyper
        df = parse.parse_input(args.vcf, args.sample_info, repeats).sort_values("gene")
        logging.info("Finished parsing VCFs.")

        # Calculate mean and standard deviation per repeat for the comparison with uploaded data
        stat = parse.stats(df)
        logging.info("Finished calculating stats.")

        # parse the kmers for each gene, keeping datasets separate
        # this results in kmers being a dictionary, with the (dataset, gene) tuple as key and the kmer df as value
        # kmer counts cannot trivially be stored in a single DataFrame, as the number and names of columns would be variable
        kmers = {
            (dataset, gene): parse_kmers(df, repeats, gene, dataset)
            for gene in df["gene"].unique()
            if gene not in EXCLUDED_GENES_KMER
            for dataset in df["dataset"].unique()
        }
        logging.info("Finished parsing kmers.")

        detail_df = parse.create_details_table(df.copy(), repeats)
        logging.info("Finished creating details table.")
        # use the date of today as the database version identifier and save it to the database as a pd.Series
        import datetime
        db_version = datetime.date.today().strftime("%Y-%m-%d")
        strchive_version = repeats.strchive_version()
        if args.save_db:
            # Create database directory structure
            os.makedirs(args.save_db, exist_ok=True)
            kmers_dir = os.path.join(args.save_db, "kmers")
            os.makedirs(kmers_dir, exist_ok=True)
            
            # Convert object columns to strings for Parquet compatibility
            # The 'support' column can have mixed types (integers from STRdust, strings from LongTR)
            # Only cast non-missing values, so NaN/None stay missing instead of becoming "nan"/"None"
            for frame in (df, detail_df):
                for col in frame.select_dtypes(include=["object"]).columns:
                    frame[col] = frame[col].map(
                        lambda x: str(x) if pd.notna(x) else None
                    )
            
            # Save main dataframes
            df.to_parquet(os.path.join(args.save_db, "main.parquet"))
            stat.to_parquet(os.path.join(args.save_db, "stat.parquet"))
            repeats.df.to_parquet(os.path.join(args.save_db, "repeats.parquet"))
            detail_df.to_parquet(os.path.join(args.save_db, "details.parquet"))
            
            # Save kmer dataframes - parquet handles wide dataframes efficiently
            for (dataset, gene), kmer_df in kmers.items():
                if not kmer_df.empty:
                    try:
                        logging.info(f"Processing kmer_{dataset}_{gene}: shape={kmer_df.shape}, n_columns={len(kmer_df.columns)}")
                        kmer_df.to_parquet(os.path.join(kmers_dir, f"kmer_{dataset}_{gene}.parquet"))
                        logging.info(f"Successfully saved kmer_{dataset}_{gene}")
                    except Exception as e:
                        logging.error(f"Failed to save kmer_{dataset}_{gene}: {e}")
                        logging.error(f"DataFrame shape={kmer_df.shape}, n_columns={len(kmer_df.columns)}")
                        raise
                else:
                    logging.info(f"Skipping empty kmer DataFrame for {dataset}_{gene}")
            
            # Save metadata as JSON
            import json
            metadata = {
                "version": db_version,
                "strchive_version": strchive_version,
                "created_date": db_version,
                "format": "parquet"
            }
            with open(os.path.join(args.save_db, "metadata.json"), 'w') as f:
                json.dump(metadata, f, indent=2)
            
            logging.info(f"Saved parsed data to {args.save_db}.")
    else:
        logging.error("Provide a database, or a fofn of VCFs and sample info file.")
        raise ValueError("Provide a database, or a fofn of VCFs and sample info file")
    if args.store_only:
        return

    num_samples = len(df["sample"].unique())
    # Create Dash app
    app = Dash(
        __name__,
        external_stylesheets=[dbc.themes.BOOTSTRAP],
        # serve under a sub path (e.g. behind a reverse proxy); routes and assets follow it
        url_base_pathname=normalize_base_path(base_path),
    )
    # Reject oversized callback requests (uploads and the stored-df round trip) before they
    # reach a callback; dcc.Upload's max_size is only enforced in the browser.
    app.server.config["MAX_CONTENT_LENGTH"] = MAX_REQUEST_BYTES
    valid_datasets = set(df["dataset"].unique())
    # zip archives of the cohort VCFs are kept with the database, in <db>/downloads
    download_dir = os.path.join(args.db, "downloads") if args.db else None
    register_vcf_downloads(app.server, base_path, download_dir, valid_datasets)
    downloadable = available_vcf_archives(download_dir, valid_datasets)
    if download_dir is not None and downloadable != valid_datasets:
        logging.warning(
            f"No VCF archive in {download_dir} for {sorted(valid_datasets - downloadable)}: "
            "the Download VCFs button is hidden for these datasets."
        )

    def get_kmers(dataset, gene):
        """kmer table for (dataset, gene); an empty table with a length column if absent"""
        kmer_df = kmers.get((dataset, gene))
        if kmer_df is None or kmer_df.empty or "length" not in kmer_df.columns:
            return pd.DataFrame(columns=["length"], dtype=float)
        return kmer_df

    # stored-df lives in the browser and is sent back with every callback, so it is untrusted:
    # bound its size and keep only the expected columns before using it
    max_uploaded_rows = MAX_UPLOAD_FILES * 2 * len(repeats.df)
    cohort_samples = set(df["sample"].unique())

    def load_uploaded(stored_df):
        """DataFrame of uploaded calls, or None if there are none. Invalid data is ignored."""
        if not stored_df:
            return None
        if not isinstance(stored_df, list) or len(stored_df) > max_uploaded_rows:
            logging.warning("Ignoring stored-df: not a list or too many rows")
            return None
        uploaded = pd.DataFrame(stored_df)
        if not set(UPLOAD_COLUMNS).issubset(uploaded.columns):
            logging.warning("Ignoring stored-df: unexpected columns")
            return None
        uploaded = uploaded[UPLOAD_COLUMNS].copy()
        for col in ["length", "ref_diff"]:
            uploaded[col] = pd.to_numeric(uploaded[col], errors="coerce")
        for col in ["chrom", "gene", "sample", "allele", "dataset"]:
            uploaded[col] = uploaded[col].astype(str)
        uploaded["sequence"] = uploaded["sequence"].where(
            uploaded["sequence"].map(lambda x: isinstance(x, str)), None
        )
        if uploaded["sequence"].str.len().sum() > MAX_UPLOADED_SEQUENCE:
            logging.warning("Ignoring stored-df: too much sequence")
            return None
        # uploads are renamed to not clash with the cohort, see store_uploaded_data; drop
        # anything that still would, as duplicate samples break pivoting
        uploaded = uploaded[~uploaded["sample"].isin(cohort_samples)].drop_duplicates(
            subset=["dataset", "gene", "sample", "allele"]
        )
        if uploaded.empty:
            return None
        for col in ["Group", "Superpopulation", "Sex"]:
            uploaded[col] = "Uploaded"
        return uploaded

    def with_uploaded(stored_df, gene=None, dataset=None):
        """The cohort calls, optionally for one gene and dataset, plus any uploaded calls"""
        uploaded = load_uploaded(stored_df)
        frames = [df, uploaded] if uploaded is not None else [df]
        if gene is not None:
            frames = [f[(f["gene"] == gene) & (f["dataset"] == dataset)] for f in frames]
        return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]

    def combined_kmers(stored_df, dataset, gene):
        kmer_df = get_kmers(dataset, gene)
        uploaded = load_uploaded(stored_df)
        if uploaded is not None:
            uploaded = parse_kmers(uploaded, repeats, gene, dataset)
            if not uploaded.empty:
                kmer_df = pd.concat([kmer_df, uploaded]).fillna(0.0)
        return kmer_df
    # Define app layout
    # every gene for the length and details tabs; the composition tab leaves out the genes
    # whose k-mers are not loaded (EXCLUDED_GENES_KMER)
    gene_options = [
        {"label": gene, "value": gene}
        for gene in sorted(df["gene"].unique().tolist())
    ]
    composition_gene_options = [
        o for o in gene_options if o["value"] not in EXCLUDED_GENES_KMER
    ]
    dataset_options = [
        {"label": dataset, "value": dataset}
        for dataset in df["dataset"].unique().tolist()
    ]
    colormaps = plot.get_colormaps()

    tabs_styles = {"height": "60px"}
    tab_style = {
        "borderBottom": "1px solid #d6d6d6",
        "padding": "6px",
        "align-items": "center",
        "vertical-align": "middle",
        "display": "flex",
        "justify-content": "center",
        "align-items": "center",
    }

    tab_selected_style = {
        "borderTop": "1px solid #d6d6d6",
        "borderBottom": "1px solid #d6d6d6",
        "fontWeight": "bold",
        "padding": "6px",
        "align-items": "center",
        "vertical-align": "middle",
        "display": "flex",
        "justify-content": "center",
        "align-items": "center",
    }

    app.layout = html.Div(
        [
            html.Div(
                [
                    html.H1(
                        "Medically-relevant tandem repeats in nanopore sequencing of control cohorts"
                    ),
                ],
                style={
                    "backgroundColor": "#f9f9f9",
                    "border": "1px solid #ddd",
                    "textAlign": "center",
                },
            ),
            # the gene last picked on the length or composition tab, see sync_gene_on_tab_switch
            dcc.Store(id="selected-gene"),
            dcc.Tabs(
                id="tabs",
                children=[
                    dcc.Tab(
                        label="Overview",
                        style=tab_style,
                        selected_style=tab_selected_style,
                        children=[
                            dbc.Container(
                                [
                                    dbc.Row(
                                        [
                                            html.H1(
                                                "Overview",
                                                style={"bottommargin": "0px"},
                                            ),
                                        ],
                                    ),
                                    dbc.Row(
                                        [
                                            html.Img(
                                                src=dash.get_asset_url(
                                                    "overview-strip.png"
                                                ),
                                                style={"width": "100%"},
                                            ),
                                            dcc.Loading(
                                                id="loading-strip-2",
                                                type="cube",
                                                children=[
                                                    html.Div(
                                                        id="strip-plot-log-container",
                                                        style={"margin": "0px"},
                                                    ),
                                                ],
                                                style={
                                                    "margin": "0px",
                                                    "height": "20vh",
                                                },
                                            ),
                                        ],
                                    ),
                                    dbc.Row(
                                        [
                                            html.Br(),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(html.H1("About"), width=2),
                                            dbc.Col(
                                                html.Div(
                                                    [
                                                        html.P(
                                                            [
                                                                "Welcome to the pathSTR web app, a tool to visualize and compare STR genotypes from nanopore sequencing in control cohorts. ",
                                                                "The STR genotypes have been obtained using ",
                                                                html.A(
                                                                    "STRdust",
                                                                    href="https://github.com/wdecoster/STRdust",
                                                                    target="_blank",
                                                                ),
                                                                " from samples of the 1000 Genomes project, sequenced on the Oxford Nanopore Technologies PromethION. "
                                                                "Please let me know if you know a suitable dataset of control individuals to add, for which long read alignments are available online. ",
                                                                "If this resource is useful to you, please cite our ",
                                                                html.A(
                                                                    "publication",
                                                                    href="https://genome.cshlp.org/content/early/2024/08/15/gr.279265.124",
                                                                    target="_blank",
                                                                ),
                                                                ", as well as the references to the underlying datasets: ",
                                                                html.A(
                                                                    "Noyvert et al. 2023",
                                                                    href="https://www.medrxiv.org/content/10.1101/2023.12.20.23300308v1",
                                                                    target="_blank",
                                                                ),
                                                                ", ",
                                                                html.A(
                                                                    "Schloissnig et al. 2024",
                                                                    href="https://www.biorxiv.org/content/10.1101/2024.04.18.590093v1",
                                                                    target="_blank",
                                                                ),
                                                                " and ",
                                                                html.A(
                                                                    "Gustafson et al. 2024",
                                                                    href="https://genome.cshlp.org/content/early/2024/10/02/gr.279273.124",
                                                                    target="_blank",
                                                                ),
                                                                ".",
                                                            ],
                                                            style={
                                                                "textAlign": "justify"
                                                            },
                                                        ),
                                                        html.P(
                                                            [
                                                                "You can upload your own VCF.gz file(s) (genotyped with STRdust) to show alongside the 1000 Genomes data for comparison. The reference genome of an uploaded VCF is recognised from its header: VCFs from hg19/GRCh37 are compared with the hg38 cohort. Uploaded files are only processed in memory and not stored on the server. Uploading data is currently limited to 100kb files, please let me know if more would be required. For genotyping with STRdust, use the --pathogenic flag. Note that as the app cannot figure out the sex of your individuals, males will show two alleles on haploid chromosomes. This is corrected for samples in the 1000 Genomes cohort. "
                                                                "The repeat coordinates and motifs used in this app are obtained from ",
                                                                html.A(
                                                                    "STRchive",
                                                                    href="https://harrietdashnow.com/STRchive/",
                                                                    target="_blank",
                                                                ),
                                                                ". Other dependencies are Python and the Dash/plotly, pandas, parquet and cyvcf2 modules for the web app, and snakemake to orchestrate the variant calling.",
                                                            ],
                                                            style={
                                                                "textAlign": "justify"
                                                            },
                                                        ),
                                                        html.P(
                                                            [
                                                                f"This web app is developed and maintained by Wouter De Coster. The hosting and deployment is arranged by Svenn D'Hert, as well as some nice layout fixes. The current app version is v{__version__}, and the database of {num_samples} individuals was generated on {db_version} based on STRchive {strchive_version}. ",
                                                                "The source code is available on ",
                                                                html.A(
                                                                    "GitHub",
                                                                    href="https://github.com/wdecoster/pathSTR",
                                                                    target="_blank",
                                                                ),
                                                                ". Feedback is welcome in the form of an ",
                                                                html.A(
                                                                    "issue on GitHub",
                                                                    href="https://github.com/wdecoster/pathSTR/issues",
                                                                    target="_blank",
                                                                ),
                                                                " or by sending me an email. The repository also contains documentation for the aSTRonaut companion script, for a more flexible visualization in the repeat composition ",
                                                                html.I("sequence"),
                                                                " mode.",
                                                            ],
                                                            style={
                                                                "textAlign": "justify"
                                                            },
                                                        ),
                                                    ],
                                                ),
                                                width=6,
                                            ),
                                        ],
                                    ),
                                    dbc.Row(
                                        [
                                            html.Br(),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H1("Options"),
                                                width=2,
                                            ),
                                            dbc.Col(
                                                [
                                                    dbc.Row(
                                                        [
                                                            dbc.Col(
                                                                html.Label(
                                                                    "Publication-ready figures:",
                                                                ),
                                                                width=2,
                                                            ),
                                                            dbc.Col(
                                                                dcc.Dropdown(
                                                                    id="publication-ready",
                                                                    options=[
                                                                        "on",
                                                                        "off",
                                                                    ],
                                                                    value="off",
                                                                    clearable=False,
                                                                ),
                                                                width=2,
                                                            ),
                                                        ],
                                                        align="center",
                                                        justify="left",
                                                    ),
                                                    dbc.Row(
                                                        [
                                                            dbc.Col(
                                                                html.Label(
                                                                    "Dynamic strip plot above [slow]:",
                                                                ),
                                                                width=2,
                                                            ),
                                                            dbc.Col(
                                                                dcc.Dropdown(
                                                                    id="strip-dynamic",
                                                                    options=[
                                                                        "on",
                                                                        "off",
                                                                    ],
                                                                    value="off",
                                                                    clearable=False,
                                                                ),
                                                                width=2,
                                                            ),
                                                        ],
                                                        align="center",
                                                    ),
                                                    dbc.Row(
                                                        [
                                                            dbc.Col(
                                                                html.Label(
                                                                    "Select dataset for pathSTR:",
                                                                ),
                                                                width=2,
                                                            ),
                                                            dbc.Col(
                                                                dcc.Dropdown(
                                                                    id="dropdown-dataset",
                                                                    options=dataset_options,
                                                                    value="STRdust_hg38",
                                                                    clearable=False,
                                                                ),
                                                                width=2,
                                                            ),
                                                        ],
                                                        align="center",
                                                    ),
                                                    dbc.Row(
                                                        [
                                                            dbc.Col(
                                                                html.Label(
                                                                    "Select output format to export figures:",
                                                                ),
                                                                width=2,
                                                            ),
                                                            dbc.Col(
                                                                dcc.Dropdown(
                                                                    id="dropdown-figure-format",
                                                                    options=[
                                                                        "png",
                                                                        "jpeg",
                                                                        "webp",
                                                                        "svg",
                                                                    ],
                                                                    value="jpeg",
                                                                    clearable=False,
                                                                ),
                                                                width=2,
                                                            ),
                                                        ],
                                                        align="center",
                                                    ),
                                                ],
                                                style={
                                                    "width": "60%",
                                                    "margin": "auto",
                                                },
                                            ),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            html.Br(),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H1("Downloads"),
                                                width=2,
                                            ),
                                            dbc.Col(
                                                [
                                                    html.Button(
                                                        "Download Data as TSV",
                                                        id="btn",
                                                        className="btn btn-primary btn-lg",
                                                    ),
                                                    # a plain link: the browser downloads the archive directly
                                                    html.A(
                                                        "Download VCFs",
                                                        id="download-zip-button",
                                                        className="btn btn-success btn-lg mx-3",
                                                        download="",
                                                    ),
                                                    dcc.Download(id="download"),
                                                ],
                                                width=6,
                                            ),
                                        ],
                                    ),
                                    dbc.Row(
                                        [
                                            html.Br(),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.H1("Repeats"),
                                                width=2,
                                            ),
                                            dbc.Col(
                                                [
                                                    html.P(
                                                        "Repeats used in this app are obtained from STRchive, genotyped for the coordinates below:"
                                                    ),
                                                    dash_table.DataTable(
                                                        id="targets-table",
                                                        style_data={
                                                            "user-select": "auto"
                                                        },
                                                        # make the datatable only take up the necessary width for the data
                                                        style_table={
                                                            "width": "auto",
                                                            "overflowX": "auto",
                                                        },
                                                        export_format="csv",
                                                        fill_width=False,
                                                    ),
                                                ],
                                                width=6,
                                            ),
                                        ],
                                    ),
                                ],
                                fluid=True,
                            ),
                        ],
                    ),
                    dcc.Tab(
                        label="Repeat length",
                        value="tab-length",
                        style=tab_style,
                        selected_style=tab_selected_style,
                        children=[
                            html.H1("Repeat length"),
                            dbc.Container(
                                children=[
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.Label("Select gene:"), width=3
                                            ),
                                            dbc.Col(
                                                dcc.Dropdown(
                                                    id="dropdown-gene-length",
                                                    options=gene_options,
                                                    value=gene_options[0]["value"],
                                                    clearable=False,
                                                ),
                                                width=3,
                                            ),
                                        ],
                                        align="center",
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.Label("Split data by:"), width=3
                                            ),
                                            dbc.Col(
                                                dcc.Dropdown(
                                                    id="violin-split",
                                                    options=["population", "sex"],
                                                    value=[""],
                                                    clearable=True,
                                                    multi=True,
                                                ),
                                                width=3,
                                            ),
                                        ],
                                        align="center",
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(html.Label("Show:"), width=3),
                                            dbc.Col(
                                                dcc.Dropdown(
                                                    id="violin-show",
                                                    options=[
                                                        {
                                                            "label": "Length relative to reference",
                                                            "value": "ref_diff",
                                                        },
                                                        {
                                                            "label": "Log-transformed length",
                                                            "value": "log",
                                                        },
                                                        {
                                                            "label": "Pathogenic cut-off",
                                                            "value": "pathlen",
                                                        },
                                                        {
                                                            "label": "Show density",
                                                            "value": "density",
                                                        },
                                                    ],
                                                    value=["density"],
                                                    multi=True,
                                                    clearable=True,
                                                ),
                                                width=3,
                                            ),
                                            dbc.Col(
                                                html.Div(
                                                    id="warning-pathogenic-length"
                                                ),
                                                width=3,
                                            ),
                                        ],
                                        align="center",
                                    ),
                                ]
                            ),
                            html.Div(dcc.Graph(id="violin-plot")),
                            html.Div(
                                dcc.Graph(
                                    id="length-scatter",
                                    style={
                                        "display": "flex",
                                        "justifyContent": "center",
                                        "alignItems": "center",
                                    },
                                ),
                                style={
                                    "justifyContent": "center",
                                    "alignItems": "center",
                                },
                            ),
                        ],
                    ),
                    dcc.Tab(
                        label="Repeat Composition",
                        value="tab-composition",
                        style=tab_style,
                        selected_style=tab_selected_style,
                        children=[
                            html.H1("Repeat Composition"),
                            dbc.Container(
                                [
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.Label(
                                                    "Select visualization mode:"
                                                ),
                                                width=3,
                                            ),
                                            dbc.Col(
                                                dcc.RadioItems(
                                                    id="kmer_mode",
                                                    options=[
                                                        {
                                                            "label": "Sequence",
                                                            "value": "sequence",
                                                        },
                                                        {
                                                            "label": "Collapsed",
                                                            "value": "collapsed",
                                                        },
                                                        {
                                                            "label": "Raw",
                                                            "value": "raw",
                                                        },
                                                    ],
                                                    value="sequence",
                                                    inline=True,
                                                    style={"display": "flex"},
                                                ),
                                                width=3,
                                            ),
                                        ],
                                        align="center",
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                html.Label("Select gene:"), width=3
                                            ),
                                            dbc.Col(
                                                dcc.Dropdown(
                                                    id="dropdown-gene-composition",
                                                    options=composition_gene_options,
                                                    value=composition_gene_options[0]["value"],
                                                    clearable=False,
                                                ),
                                                width=2,
                                            ),
                                        ],
                                        align="center",
                                    ),
                                    # STRchive's classification of the motifs at the locus
                                    dbc.Row(
                                        dbc.Col(
                                            html.Div(
                                                id="motif-classes",
                                                style={"fontSize": "14px", "marginTop": "8px"},
                                            )
                                        )
                                    ),
                                ]
                            ),
                            dbc.Container(
                                [
                                    dbc.Row(
                                        [
                                            html.Div(
                                                id="kmer-options-container",
                                                children=[
                                                    html.Div(
                                                        id="kmer-options-collapsed",
                                                        children=[
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Minimal group size:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Input(
                                                                            id="kmer-options-group-min-size",
                                                                            type="number",
                                                                            value=0,
                                                                            min=0,
                                                                            max=1000,
                                                                        ),
                                                                        width="auto",
                                                                    ),
                                                                ],
                                                                align="center",
                                                            )
                                                        ],
                                                        style={"display": "block"},
                                                    ),
                                                    html.Div(
                                                        id="kmer-options-sequence",
                                                        children=[
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Direction:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Dropdown(
                                                                            id="kmer-options-sequence-direction",
                                                                            options=[
                                                                                "left-to-right",
                                                                                "right-to-left",
                                                                            ],
                                                                            multi=False,
                                                                            value="left-to-right",
                                                                            placeholder="",
                                                                        ),
                                                                        width=2,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Colormap:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Dropdown(
                                                                            id="kmer-options-sequence-colormap",
                                                                            options=colormaps
                                                                            + [
                                                                                "default"
                                                                            ],
                                                                            multi=False,
                                                                            value="default",
                                                                            placeholder="",
                                                                        ),
                                                                        width=2,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Show pathogenic length:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Dropdown(
                                                                            id="kmer-options-sequence-pathlen",
                                                                            options=[
                                                                                "on",
                                                                                "off",
                                                                            ],
                                                                            value="off",
                                                                            clearable=False,
                                                                        ),
                                                                        width=2,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Filter by superpopulation:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Dropdown(
                                                                            id="kmer-options-sequence-superpopulation",
                                                                            options=[
                                                                                {"label": superpop, "value": superpop}
                                                                                for superpop in df["Superpopulation"].unique()
                                                                            ],
                                                                            multi=True,
                                                                            clearable=True,
                                                                        ),
                                                                        width=2,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                        ],
                                                        style={"display": "none"},
                                                    ),
                                                    html.Div(
                                                        id="kmer-options-raw",
                                                        children=[
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Kmer to sort heatmap for:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Dropdown(
                                                                            id="kmer-options-raw-sort",
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                            dbc.Row(
                                                                [
                                                                    dbc.Col(
                                                                        html.Label(
                                                                            "Number of columns to split the heatmap on:"
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                    dbc.Col(
                                                                        dcc.Input(
                                                                            id="kmer-options-raw-num-columns",
                                                                            type="number",
                                                                            value="",
                                                                        ),
                                                                        width=3,
                                                                    ),
                                                                ],
                                                                align="center",
                                                            ),
                                                        ],
                                                        style={"display": "none"},
                                                    ),
                                                ],
                                            ),
                                            dbc.Row(
                                                [
                                                    dbc.Col(
                                                        html.Label(
                                                            "Minimal repeat length [in units]:"
                                                        ),
                                                        width=3,
                                                    ),
                                                    dbc.Col(
                                                        dcc.RangeSlider(
                                                            id="repeat-len-slider",
                                                        ),
                                                        width=8,
                                                    ),
                                                ],
                                                align="center",
                                            ),
                                        ],
                                    ),
                                ],
                            ),
                            html.Div(
                                children=[
                                    html.Div(
                                        id="kmer-composition-raw-container",
                                        children=[dcc.Graph(id="kmer-composition-raw")],
                                        style={"display": "none"},
                                    ),
                                    html.Div(
                                        id="kmer-composition-sequence-container",
                                        children=[
                                            dcc.Graph(id="kmer-composition-sequence")
                                        ],
                                        style={"display": "none"},
                                    ),
                                    html.Div(
                                        id="kmer-composition-collapsed-container",
                                        children=[
                                            dcc.Graph(id="kmer-composition-collapsed")
                                        ],
                                        style={"display": "block"},
                                    ),
                                ]
                            ),
                        ],
                    ),
                    dcc.Tab(
                        label="Details per individual",
                        value="tab-details",
                        style=tab_style,
                        selected_style=tab_selected_style,
                        children=[
                            html.H1("Details per individual and repeat"),
                            dbc.Container(
                                [
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                [
                                                    html.Label("Select individual:"),
                                                    dcc.Dropdown(
                                                        id="dropdown-details-individual",
                                                        options=[
                                                            {
                                                                "label": individual,
                                                                "value": individual,
                                                            }
                                                            for individual in df[
                                                                "sample"
                                                            ].unique()
                                                        ],
                                                        value=df["sample"].unique()[0],
                                                        clearable=False,
                                                        multi=True,
                                                    ),
                                                ]
                                            ),
                                            dbc.Col(
                                                [
                                                    html.Label("Select gene:"),
                                                    dcc.Dropdown(
                                                        id="dropdown-details-gene",
                                                        options=gene_options,
                                                        value=gene_options[0]["value"],
                                                        clearable=False,
                                                    ),
                                                ]
                                            ),
                                        ]
                                    ),
                                    dbc.Row(
                                        [
                                            dbc.Col(
                                                [
                                                    dash_table.DataTable(
                                                        id="details-table",
                                                        style_cell={
                                                            "fontSize": 20,
                                                            "font-family": "arial",
                                                            "textAlign": "left",
                                                            "overflow": "hidden",
                                                            "textOverflow": "ellipsis",
                                                            "minWidth": "180px",
                                                            "width": "180px",
                                                            "maxWidth": "180px",
                                                        },
                                                        style_header={
                                                            "backgroundColor": "white",
                                                            "fontWeight": "bold",
                                                            "font-family": "sans-serif",
                                                            "fontSize": 24,
                                                        },
                                                        tooltip_duration=None,
                                                    ),
                                                ],
                                            ),
                                        ],
                                        className="py-4",
                                    ),
                                ]
                            ),
                            dbc.Button(
                                "Show in IGV",
                                id="igv-button",
                                color="primary",
                                className="mt-2",
                            ),
                            dcc.Loading(
                                id="igv-output",
                            ),
                        ],
                    ),
                    dcc.Tab(
                        label="Upload your data",
                        style=tab_style,
                        selected_style=tab_selected_style,
                        children=[
                            html.H1("Upload your data"),
                            dcc.Store(id="stored-df"),
                            dcc.Upload(
                                id="upload-data",
                                children=html.Div(
                                    [
                                        "Drag and drop or ",
                                        html.A(
                                            "click to upload VCF.gz files (hg38) with STR genotypes"
                                        ),
                                        " to show your data in the plots.",
                                    ]
                                ),
                                style={
                                    "width": "100%",
                                    "height": "60px",
                                    "lineHeight": "60px",
                                    "borderWidth": "1px",
                                    "borderStyle": "dashed",
                                    "borderRadius": "5px",
                                    "textAlign": "center",
                                    "margin": "10px",
                                },
                                multiple=True,
                                max_size=parse.MAX_UPLOAD_BYTES,
                            ),
                            html.Div(id="upload-status"),
                            dash_table.DataTable(
                                id="user-data-table",
                                sort_action="native",
                                filter_action="native",
                                row_deletable=True,
                                page_action="native",
                                page_size=50,
                                style_cell={
                                    "fontSize": 14,
                                    "font-family": "sans-serif",
                                },
                                style_header={
                                    "backgroundColor": "white",
                                    "fontWeight": "bold",
                                    "font-family": "sans-serif",
                                    "fontSize": 18,
                                },
                                style_data_conditional=[
                                    {
                                        "if": {"row_index": "odd"},
                                        "backgroundColor": "rgb(248, 248, 248)",
                                    },
                                    {
                                        "if": {
                                            "column_id": "max_z_score",
                                            "filter_query": "{max_z_score} > 3",
                                        },
                                        "fontWeight": "bold",
                                        "color": "rgb(155, 0, 0)",
                                    },
                                ],
                                export_format="xlsx",
                                export_headers="display",
                            ),
                        ],
                    ),
                ],
                style=tabs_styles,
            ),
        ]
    )

    # Define app callbacks
    # the full cohort TSV is generated once on first request, not on every click
    download_cache = {}
    @app.callback(
        Output("targets-table", "data"),
        Input("dropdown-dataset", "value"),
    )
    def update_targets_table(dataset):
        """
        Update the table with the genotyped STR targets, depending on the selected dataset and thus build
        """
        build = dataset.split("_")[1]
        return repeats.df.loc[
            repeats.df["build"] == build, ["chrom", "start", "end", "name"]
        ].to_dict("records")

    @app.callback(
        Output("download", "data"), Input("btn", "n_clicks"), prevent_initial_call=True
    )
    def generate_csv(n_clicks):
        """
        Enable users to download the data as a TSV file
        """
        if "tsv" not in download_cache:
            # gzipped, as the uncompressed table is hundreds of MB
            download_cache["tsv"] = gzip.compress(df.to_csv(sep="\t").encode(), compresslevel=6)
        return dcc.send_bytes(download_cache["tsv"], "pathSTR-1000G.tsv.gz")

    @app.callback(
        [Output("stored-df", "data"), Output("upload-status", "children")],
        Input("upload-data", "contents"),
        State("upload-data", "filename"),
        State("upload-data", "last_modified"),
        State("dropdown-dataset", "value"),
    )
    def store_uploaded_data(
        list_of_contents, list_of_filenames, list_of_dates, dataset
    ):
        """
        Process the uploaded user-VCF files
        """
        if list_of_contents is not None:
            if dataset not in valid_datasets:
                return pd.DataFrame(()).to_dict("records"), "Unknown dataset selected."
            if len(list_of_contents) > MAX_UPLOAD_FILES:
                return (
                    pd.DataFrame(()).to_dict("records"),
                    f"Too many files: please upload at most {MAX_UPLOAD_FILES} files at once.",
                )
            caller, build = dataset.split("_")
            dfs, rejected = [], []
            for content, filename in zip(list_of_contents, list_of_filenames):
                try:
                    dfs.append(parse.parse_uploaded_vcf(content, filename, repeats, build, caller))
                except parse.UploadBuildError as e:
                    rejected.append((filename, str(e)))
            if rejected:
                # all or nothing: a partial upload would quietly compare fewer samples than chosen
                return (
                    pd.DataFrame(()).to_dict("records"),
                    rejected_uploads_message(rejected, len(list_of_contents)),
                )
            for df, filename in zip(dfs, list_of_filenames):
                if df is None:
                    logging.warning(
                        f"Error parsing {filename!r}, please make sure it is a valid VCF.gz file generated by the specified genotyper"
                    )
                    # Create a dummy dataframe to communicate error
                    return (
                        (pd.DataFrame(()).to_dict("records")),
                        f"Error processing file {filename}, please make sure it is a valid VCF.gz file, generated by the specified genotyper for the STRchive STRs. Please report unsolved issues on GitHub at https://github.com/wdecoster/pathSTR/issues/.",
                    )
            # make sample names unique, among the uploads and against the cohort, as
            # duplicates break pivoting on sample
            names = unique_sample_names(
                [udf["sample"].iloc[0] for udf in dfs], cohort_samples
            )
            notes = [udf.attrs.get("note") for udf in dfs if udf.attrs.get("note")]
            dfs = [udf.assign(sample=name) for udf, name in zip(dfs, names)]
            uploaded_df = pd.concat(dfs, ignore_index=True)
            if uploaded_df["sequence"].dropna().str.len().sum() > MAX_UPLOADED_SEQUENCE:
                return (
                    pd.DataFrame(()).to_dict("records"),
                    "The uploaded files contain too much repeat sequence; please upload fewer files at once.",
                )
            plural = "s" if len(dfs) > 1 else ""
            status = f"Uploaded {len(dfs)} file{plural}"
            if notes:
                # one line per note below the status
                status = [status] + [part for note in notes for part in (html.Br(), note)]
            return uploaded_df.to_dict("records"), status
        else:
            return pd.DataFrame(()).to_dict("records"), ""

    @app.callback(
        [
            Output("violin-plot", "figure"),
            Output("warning-pathogenic-length", "children"),
        ],
        [
            Input("dropdown-gene-length", "value"),
            Input("stored-df", "data"),
            Input("violin-split", "value"),
            Input("violin-show", "value"),
            Input("publication-ready", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def update_violin(
        selected_gene, stored_df, violin_split, violin_show, publication_ready, dataset
    ):
        """
        Create repeat length violin plot
        """
        filtered_df = with_uploaded(stored_df, selected_gene, dataset)
        warning = (
            html.P(
                "Interpret the pathogenic length with caution and always take repeat composition into account.",
                style={
                    "color": "red",
                    "fontSize": 14,
                    "fontStyle": "italic",
                    "margin-left": 15,
                },
            )
            if "pathlen" in violin_show
            else ""
        )
        return (
            plot.violin_plot(
                filtered_df,
                repeats=repeats,  # show optionally the pathogenic length
                selected_gene=selected_gene,
                dataset=dataset,
                violin_options=violin_show + violin_split,
                publication_ready=publication_ready == "on",
            ),
            warning,
        )

    ## the text in the upload data field should be adapted based on the selected dataset in About
    @app.callback(
        Output("upload-data", "children"),
        Input("dropdown-dataset", "value"),
    )
    def update_upload_data_text(dataset):
        return [
            "Drag and drop or ",
            html.A(
                "click",
                href="#",
            ),
            f" to upload {dataset} VCF.gz files to show your data in the plots",
        ]

    @app.callback(
        Output("length-scatter", "figure"),
        [
            Input("dropdown-gene-length", "value"),
            Input("stored-df", "data"),
            Input("violin-split", "value"),
            Input("violin-show", "value"),
            Input("publication-ready", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def update_length_scatter(
        selected_gene, stored_df, violin_split, violin_show, publication_ready, dataset
    ):
        """
        Create repeat length scatter plot
        """
        filtered_df = with_uploaded(stored_df, selected_gene, dataset)
        return plot.length_scatter(
            filtered_df,
            selected_gene,
            path_length=repeats.pathogenic_min_length(
                selected_gene, dataset
            ),  # optional
            violin_options=violin_show + violin_split,
            publication_ready=publication_ready == "on",
        )

    # Create a callback that changes the visibility of the kmer options and kmer-plots based on the mode
    @app.callback(
        [
            Output("kmer-options-raw", "style"),
            Output("kmer-options-sequence", "style"),
            Output("kmer-options-collapsed", "style"),
            Output("kmer-composition-raw-container", "style"),
            Output("kmer-composition-sequence-container", "style"),
            Output("kmer-composition-collapsed-container", "style"),
        ],
        Input("kmer_mode", "value"),
    )
    def show_kmer_options(mode):
        """
        Show the corret kmer options and correct plot based on the selected mode
        I get it, this is rather awful
        """
        if mode == "raw":
            return (
                {"display": "block"},
                {"display": "none"},
                {"display": "none"},
                {
                    "display": "flex",
                    "justifyContent": "center",
                    "alignItems": "center",
                },
                {"display": "none"},
                {"display": "none"},
            )
        elif mode == "sequence":
            return (
                {"display": "none"},
                {"display": "block"},
                {"display": "none"},
                {"display": "none"},
                {"display": "flex", "justifyContent": "center", "alignItems": "center"},
                {"display": "none"},
            )
        else:
            return (
                {"display": "none"},
                {"display": "none"},
                {"display": "block"},
                {"display": "none"},
                {"display": "none"},
                {"display": "flex", "justifyContent": "center", "alignItems": "center"},
            )

    ## keep the gene selection of the length, composition and details tabs in sync, lazily:
    ## remember the gene last picked on any of them, and only set another tab's dropdown
    ## when that tab is opened. Syncing immediately would redraw the hidden tab's plots on
    ## every pick (the composition sequence plot takes up to seconds for some genes).
    ## No cycle: the store is only read as State by the callback that sets the dropdowns.
    app.clientside_callback(
        """
        function(lengthGene, compositionGene, detailsGene) {
            const source = dash_clientside.callback_context.triggered[0].prop_id.split(".")[0];
            if (source === "dropdown-gene-composition") { return compositionGene; }
            if (source === "dropdown-details-gene") { return detailsGene; }
            return lengthGene;
        }
        """,
        Output("selected-gene", "data"),
        Input("dropdown-gene-length", "value"),
        Input("dropdown-gene-composition", "value"),
        Input("dropdown-details-gene", "value"),
        prevent_initial_call=True,
    )

    # genes missing from the composition dropdown are not carried over to it
    app.clientside_callback(
        """
        function sync_gene_on_tab_switch(tab, gene, lengthGene, compositionGene, detailsGene) {
            const nu = dash_clientside.no_update;
            const excluded = %s;
            if (!gene) { return [nu, nu, nu]; }
            if (tab === "tab-length" && lengthGene !== gene) { return [gene, nu, nu]; }
            if (tab === "tab-composition" && compositionGene !== gene && !excluded.includes(gene)) {
                return [nu, gene, nu];
            }
            if (tab === "tab-details" && detailsGene !== gene) { return [nu, nu, gene]; }
            return [nu, nu, nu];
        }
        """
        % json.dumps(sorted(EXCLUDED_GENES_KMER)),
        Output("dropdown-gene-length", "value"),
        Output("dropdown-gene-composition", "value"),
        Output("dropdown-details-gene", "value"),
        Input("tabs", "value"),
        State("selected-gene", "data"),
        State("dropdown-gene-length", "value"),
        State("dropdown-gene-composition", "value"),
        State("dropdown-details-gene", "value"),
        prevent_initial_call=True,
    )

    ## changing the dropdown-gene-composition should clear the kmer-options-raw-sort values
    @app.callback(
        Output("kmer-options-raw-sort", "value"),
        Input("dropdown-gene-composition", "value"),
    )
    def clear_kmer_sort(selected_gene):
        return None

    @app.callback(
        [
            Output("kmer-options-raw-sort", "options"),
        ],
        [
            Input("dropdown-gene-composition", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def specify_kmers_to_sort_on(selected_gene, dataset):
        """
        Return the options for the kmer dropdown in the raw mode
        """
        return ([i for i in get_kmers(dataset, selected_gene).columns if i != "length"],)

    @app.callback(
        Output("kmer-composition-raw", "figure"),
        [
            Input("kmer_mode", "value"),
            Input("dropdown-gene-composition", "value"),
            Input("repeat-len-slider", "value"),
            Input("stored-df", "data"),
            Input("kmer-options-raw-sort", "value"),
            Input("kmer-options-raw-num-columns", "value"),
            State("publication-ready", "value"),
            Input("dropdown-dataset", "value"),
        ],
        suppress_callback_exceptions=True,
    )
    def update_kmer_composition_raw(
        kmer_mode,
        selected_gene,
        length_range,
        stored_df,
        raw_sort,
        num_columns,
        publication_ready,
        dataset,
    ):
        """
        Create a kmer composition plot
        :param kmer_mode: mode to show the kmer composition plot in (raw, collapsed or sequence)
        :param selected_gene: gene to show the kmer composition for
        :param length_range: minimal and maximal length of the repeats to show
        :param stored_df: uploaded data
        :param raw_sort: column to sort the raw kmer composition on
        :param publication_ready: whether to show a publication-ready plot
        :param dataset: dataset to show the kmer composition for
        """
        if kmer_mode == "raw":
            kmer_df = combined_kmers(stored_df, dataset, selected_gene)
            if kmer_df.empty:
                return plot.empty_figure(f"No sequence data available for {selected_gene}")
            return plot.kmer_plot_raw(
                kmer_df,
                selected_gene=selected_gene,
                length_range=length_range,
                sort=raw_sort,
                num_columns=num_columns,
                publication_ready=publication_ready == "on",
            )
        else:
            return dash.no_update

    @app.callback(
        Output("kmer-composition-collapsed", "figure"),
        [
            Input("kmer_mode", "value"),
            Input("dropdown-gene-composition", "value"),
            Input("repeat-len-slider", "value"),
            Input("stored-df", "data"),
            Input("kmer-options-group-min-size", "value"),
            State("publication-ready", "value"),
            Input("dropdown-dataset", "value"),
        ],
        suppress_callback_exceptions=True,
    )
    def update_kmer_composition_collapsed(
        kmer_mode,
        selected_gene,
        length_range,
        stored_df,
        collapsed_group_min_size,
        publication_ready,
        dataset,
    ):
        """
        Create a kmer composition plot
        :param kmer_mode: mode to show the kmer composition plot in (raw, collapsed or sequence)
        :param selected_gene: gene to show the kmer composition for
        :param length_range: minimal and maximal length of the repeats to show
        :param stored_df: uploaded data
        :param collapsed_group_min_size: minimal group size to show in the collapsed mode
        :param publication_ready: whether to show a publication-ready plot
        :param dataset: dataset to show the kmer composition for
        """
        if kmer_mode == "collapsed":
            kmer_df = combined_kmers(stored_df, dataset, selected_gene)
            if kmer_df.empty:
                return plot.empty_figure(f"No sequence data available for {selected_gene}")
            return plot.kmer_plot_collapsed(
                kmer_df,
                selected_gene=selected_gene,
                length_range=length_range,
                min_group_size=collapsed_group_min_size,
                publication_ready=publication_ready == "on",
            )
        else:
            return dash.no_update

    @app.callback(
        Output("kmer-composition-sequence", "figure"),
        [
            Input("kmer_mode", "value"),
            Input("dropdown-gene-composition", "value"),
            Input("repeat-len-slider", "value"),
            Input("stored-df", "data"),
            Input("kmer-options-sequence-direction", "value"),
            Input("kmer-options-sequence-colormap", "value"),
            Input("kmer-options-sequence-pathlen", "value"),
            State("publication-ready", "value"),
            Input("dropdown-dataset", "value"),
            Input("kmer-options-sequence-superpopulation", "value"),
        ],
        suppress_callback_exceptions=True,
    )
    def update_kmer_composition_sequence(
        kmer_mode,
        selected_gene,
        length_range,
        stored_df,
        sequence_direction,
        sequence_colormap,
        show_pathogenic_length,
        publication_ready,
        dataset,
        superpopulation_filter,
    ):
        """
        Create a kmer composition plot
        :param kmer_mode: mode to show the kmer composition plot in (raw, collapsed or sequence)
        :param selected_gene: gene to show the kmer composition for
        :param length_range: minimal and maximal length of the repeats to show
        :param stored_df: uploaded data
        :param sequence_direction: direction to show the sequence kmer composition in
        :param publication_ready: whether to show a publication-ready plot
        :param dataset: dataset to show the kmer composition for
        :param superpopulation_filter: superpopulation to filter the data by
        """
        if kmer_mode == "sequence":
            kmer_df = combined_kmers(stored_df, dataset, selected_gene)
            if kmer_df.empty:
                return plot.empty_figure(f"No sequence data available for {selected_gene}")
            filtered_df = with_uploaded(stored_df, selected_gene, dataset)
            if superpopulation_filter:
                # uploaded samples are always shown
                filtered_df = filtered_df[
                    filtered_df["Superpopulation"].isin(superpopulation_filter)
                    | (filtered_df["Group"] == "Uploaded")
                ]
            # pathogenic length is in units of the motif length, so has to be converted to basepairs for this plot
            pathogenic_length = (
                repeats.pathogenic_min_length(selected_gene, dataset)
                * repeats.motif_length(selected_gene, dataset)
                if show_pathogenic_length == "on"
                else None
            )
            return plot.kmer_plot_sequence(
                kmer_df,
                repeat_df=filtered_df,
                selected_gene=selected_gene,
                motifs=repeats.motifs(selected_gene, dataset),
                motif_classes=repeats.motif_classes(selected_gene, dataset),
                pathogenic_length=pathogenic_length,
                length_range=length_range,
                direction=sequence_direction,
                publication_ready=publication_ready == "on",
                colormap=sequence_colormap,
            )
        else:
            return dash.no_update

    @app.callback(
        Output("motif-classes", "children"),
        Input("dropdown-gene-composition", "value"),
        Input("dropdown-dataset", "value"),
    )
    def update_motif_classes(selected_gene, dataset):
        """STRchive's motifs of the selected locus, per class"""
        try:
            lists = repeats.motif_class_lists(selected_gene, dataset)
        except KeyError:
            return None
        return motif_classes_text(lists, repeats.strchive_version())

    @app.callback(
        Output("repeat-len-slider", "min"),
        Output("repeat-len-slider", "max"),
        Output("repeat-len-slider", "value"),
        Input("dropdown-gene-composition", "value"),
        Input("dropdown-dataset", "value"),
        Input("stored-df", "data"),
    )
    def update_slider_range(selected_gene, dataset, stored_df):
        """
        Set the slider to the minimal and maximal length of the repeat, uploaded alleles included
        The value has to be set too: without it, the slider has a single handle since Dash 4
        """
        lengths = combined_kmers(stored_df, dataset, selected_gene)["length"].dropna()
        if lengths.empty:
            return 0, 1, [0, 1]
        shortest, longest = floor(lengths.min()), ceil(lengths.max())
        return shortest, longest, [shortest, longest]

    @app.callback(
        Output("strip-plot-log-container", "children"),
        [
            Input("stored-df", "data"),
            Input("strip-dynamic", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def update_stripplot(stored_df, dynamic, dataset):
        """
        Create a strip plot of the repeat lengths
        By default, only a static image is shown
        If the dynamic checkbox is checked, the plot is updated with the uploaded data
        This makes the app quite a bit faster
        """
        if dynamic == "on":
            strip_df = with_uploaded(stored_df)
            return dcc.Graph(
                id="strip-plot-log",
                figure=plot.create_strip_plot(
                    strip_df[strip_df["dataset"] == dataset], log=True
                ),
            )
        else:
            return dash.no_update

    @app.callback(
        [
            Output("details-table", "data"),
            Output("details-table", "columns"),
            Output("details-table", "tooltip_data"),
        ],
        [
            Input("dropdown-details-individual", "value"),
            Input("dropdown-details-gene", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def update_details_table(individuals, gene, dataset):
        """
        Update the details table based on the selected individual and gene
        """
        if not individuals:
            return (
                dash.no_update,
                dash.no_update,
                dash.no_update,
            )
        # if only one individual is selected, it is not a list
        if isinstance(individuals, str):
            individuals = [individuals]

        details_table = (
            detail_df[
                (detail_df["dataset"] == dataset)
                & (detail_df["gene"] == gene)
                & (detail_df.index.isin(individuals))
            ]
            .drop(columns=["dataset", "gene"], level=0)
            .transpose()
        )
        # convert the multi-index to a single column (with empty name)
        details_table.insert(
            0, "", [f"{j}:{i}" if j else i for i, j in details_table.index]
        )
        columns = [({"name": c, "id": c}) for c in details_table.columns]
        details = details_table.to_dict("records")
        tooltip_data = [
            {
                column: {"value": str(value), "type": "markdown"}
                for column, value in row.items()
            }
            for row in details
        ]
        return details, columns, tooltip_data

    @app.callback(
        Output("igv-output", "children"),
        Input("igv-button", "n_clicks"),
        [
            State("dropdown-details-individual", "value"),
            State("dropdown-details-gene", "value"),
            Input("dropdown-dataset", "value"),
        ],
    )
    def return_igv(n_clicks, individuals, gene, dataset):
        """
        When the button is clicked, show the IGV plot for the selected individual and gene
        """
        if n_clicks is not None:
            if not individuals:
                return html.Div()
            if isinstance(individuals, str):
                individuals = [individuals]
            chrom, start, end = repeats.coords(gene, dataset)
            build = dataset.split("_")[1]
            tracks = [make_igv_alignment_track(individual, build) for individual in individuals]
            tracks = [t for t in tracks if t is not None]
            if not tracks:
                return html.P("No alignments are available for the selected individual(s).")
            return html.Div(
                [
                    dashbio.Igv(
                        id="igv",
                        genome="hg38_1kg" if build == "hg38" else "hs1",
                        locus=f"{chrom}:{start-25}-{end+25}",
                        tracks=tracks,
                    )
                ]
            )

    def make_igv_alignment_track(individual, build):
        # use the df to get the hg38 url from the individual (sample)
        if not build == "hg38":
            sys.stderr.write("Only hg38 alignments are supported - FIXME\n")
        paths = df.loc[df["sample"] == individual, "hg38_path"].values
        hg38_path = paths[0] if len(paths) else None
        # missing paths are None in new databases and the string "nan" in older ones
        if not isinstance(hg38_path, str) or hg38_path in ("nan", "None", ""):
            return None
        alignment_type = hg38_path.split(".")[-1]
        index_extension = "crai" if alignment_type == "cram" else "bai"
        return {
            "name": individual,
            "type": "alignment",
            "url": hg38_path,
            "indexURL": f"{hg38_path}.{index_extension}",
            "height": 300,
            "format": alignment_type,
            "showSoftClips": True,
            "showInsertionText": True,
            "showDeletionText": True,
            "colorBy": "strand",
        }

    @app.callback(
        Output("download-zip-button", "href"),
        Output("download-zip-button", "style"),
        Input("dropdown-dataset", "value"),
    )
    def update_download_link(dataset):
        """Point the Download VCFs button at the archive of the selected dataset, hidden if absent"""
        if dataset not in downloadable:
            return None, {"display": "none"}
        return app.get_relative_path(f"/downloads/{dataset}.zip"), {}

    @app.callback(
        Output("user-data-table", "data"),
        Output("user-data-table", "columns"),
        Input("stored-df", "data"),
        State("dropdown-dataset", "value"),
    )
    def update_table(data, dataset):
        uploaded = load_uploaded(data)
        if uploaded is None:
            return (
                dash.no_update,
                dash.no_update,
            )  # Don't update the table if no data is uploaded
        user_df = (
            uploaded
            .drop(columns=["chrom", "sequence", "Superpopulation", "Group", "Sex"])
            .set_index("gene", drop=False)
            .join(stat.loc[dataset])
        )
        # Calculate z-scores for the uploaded data
        user_df["z_score"] = (
            (user_df["length"] - user_df["mean"]) / user_df["std"]
        ).round(1)
        # pivot the data to show a row per gene and sample - not per allele
        user_df = user_df.pivot(
            index=["gene", "sample"],
            columns=["allele"],
            values=["length", "z_score", "mean", "std"],
        )
        # Flatten the multi-index columns
        user_df.columns = [
            "_".join([str(v) for v in c]) for c in user_df.columns.to_flat_index()
        ]

        # Calculate a max z-score per row for ease of sorting
        user_df["max_z_score"] = user_df[["z_score_Allele1", "z_score_Allele2"]].max(
            axis=1
        )
        # drop duplicated mean and std columns and rename remaining
        user_df = user_df.drop(columns=["mean_Allele2", "std_Allele2"]).rename(
            columns={
                "mean_Allele1": "1000G mean",
                "std_Allele1": "1000G std",
            }
        )
        # reorder the columns
        user_df = user_df.reset_index().rename(
            columns={
                "sample": "individual",
            }
        )[
            [
                "individual",
                "gene",
                "length_Allele1",
                "z_score_Allele1",
                "length_Allele2",
                "z_score_Allele2",
                "max_z_score",
                "1000G mean",
                "1000G std",
            ]
        ]
        # make numeric columns numeric in the datatable
        columns = [
            (
                {"name": c, "id": c, "deletable": True}
                if c in ["individual", "gene"]
                else {"name": c, "id": c, "deletable": True, "type": "numeric"}
            )
            for c in user_df.columns
        ]

        return user_df.to_dict("records"), columns

    # make a callback for EACH graph to update the output format based on the dropdown dropdown-figure-format
    @app.callback(
        Output("violin-plot", "config"),
        Output("length-scatter", "config"),
        Output("kmer-composition-raw", "config"),
        Output("kmer-composition-sequence", "config"),
        Output("kmer-composition-collapsed", "config"),
        Input("dropdown-figure-format", "value"),
    )
    def update_output_format(format):
        return (
            {"toImageButtonOptions": {"format": format, "filename": "pathSTR_violin"}},
            {"toImageButtonOptions": {"format": format, "filename": "pathSTR_scatter"}},
            {"toImageButtonOptions": {"format": format, "filename": "pathSTR_raw"}},
            {
                "toImageButtonOptions": {
                    "format": format,
                    "filename": "pathSTR_sequence",
                }
            },
            {
                "toImageButtonOptions": {
                    "format": format,
                    "filename": "pathSTR_collapsed",
                }
            },
        )

    app.title = "pathSTR"
    return app


# at most this many motifs of unknown significance are listed; the rest are on hover
MAX_UNKNOWN_SHOWN = 3


def motif_classes_text(lists, version):
    """
    The motifs of a locus as STRchive classes them, as a line of Dash components. Motifs
    are in reference orientation, as the sequences in the plots; for genes on the minus
    strand, the gene orientation (as often used in the literature) is added on hover.
    """
    if not lists or not any(lists.get(c) for c in MOTIF_CLASSES):
        return None
    minus = lists.get("strand") == "-"
    parts = []
    for c in MOTIF_CLASSES:
        motifs = lists.get(c) or []
        if not motifs:
            continue
        gene = lists.get(f"{c}_gene") or []
        if c == "unknown" and len(motifs) > MAX_UNKNOWN_SHOWN:
            shown = html.Span(
                f"{len(motifs)} motifs",
                title=", ".join(motifs) + (f"\nGene orientation: {', '.join(gene)}" if minus and gene else ""),
                style={"textDecoration": "underline dotted", "cursor": "help"},
            )
        else:
            text = ", ".join(motifs)
            shown = (
                html.Span(
                    text,
                    title=f"Gene orientation: {', '.join(gene)}",
                    style={"textDecoration": "underline dotted", "cursor": "help"},
                )
                if minus and gene
                else html.Span(text)
            )
        parts.append(html.Span([html.B(f"{c}: "), shown]))
    line = [f"Motifs according to STRchive {version} (reference orientation): "]
    for i, part in enumerate(parts):
        if i:
            line.append(" · ")
        line.append(part)
    return html.Div(
        [
            html.Div(line),
            html.Div(
                "These classify motifs, not alleles: whether an allele is pathogenic also "
                "depends on its length and the arrangement of its motifs.",
                style={"fontSize": "12px", "color": "#666"},
            ),
        ]
    )


def unique_sample_names(names, taken):
    """Names for uploaded samples such that none repeats or matches a cohort sample in taken"""
    used = set(taken)
    unique = []
    for name in names:
        new = f"{name}_uploaded" if name in taken else name
        base, i = new, 1
        while new in used:
            i += 1
            new = f"{base}_{i}"
        used.add(new)
        unique.append(new)
    return unique


def get_args(argv=None):
    parser = ArgumentParser(description="Get STRs from VCF")
    parser.add_argument(
        "--vcf",
        help="Fofn of Input VCF(s) with a column for build and genotyper, without header",
    )
    parser.add_argument(
        "--sample_info",
        help="Sample info file created by the workflow (pathSTR_samples.tsv)",
    )
    parser.add_argument("--db", help="Input is in one pathSTR_db file")
    parser.add_argument("--save_db", help="Save the parsed data to a pathSTR_db file")
    parser.add_argument(
        "--store_only",
        help="Only store the parsed data and do not start the Dash app",
        action="store_true",
    )
    parser.add_argument(
        "--force", help="Overwrite the existing pathSTR_db file", action="store_true"
    )
    parser.add_argument(
        "--debug",
        help="Run the app in debug mode",
        action="store_true",
    )
    parser.add_argument(
        "--host", help="Host IP used to serve the application", default="127.0.0.1"
    )
    parser.add_argument(
        "--port", help="Port used to serve the application", default=8050, type=int
    )
    return parser.parse_args(argv)


def create_wsgi_app():
    database = os.environ.get("PATHSTR_DB", "/data/pathSTR_database")
    app = create_app(
        get_args(["--db", database]),
        log_to_file=False,
        base_path=os.environ.get("APP_BASE_PATH"),
    )
    return app.server


def main():
    args = get_args()
    if args.debug and args.host not in LOOPBACK_HOSTS:
        # the Werkzeug debugger allows code execution; never expose it on the network
        sys.exit(f"Refusing to run with --debug on non-loopback host {args.host}")
    app = create_app(args)
    if app is not None:
        app.run(host=args.host, port=args.port, debug=args.debug)


if __name__ == "__main__":
    main()
