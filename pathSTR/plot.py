import sys
import plotly.express as px
from pathSTR.count_kmers import parse_kmers
from pathSTR.repeats import motif_class_label
from pathSTR.segment import (
    base_labels,
    hover_labels,
    locus_units,
    mixed_periods,
    motif_spelling,
)
from collections import Counter
from plotly.subplots import make_subplots
from math import ceil, log10
import plotly.graph_objects as go
import plotly


def violin_plot(
    filtered_df,
    repeats,
    selected_gene,
    dataset,
    violin_options=None,
    publication_ready=False,
):
    if "population" in violin_options:
        x_val = "Superpopulation"
    elif "sex" in violin_options:
        x_val = "Sex"
    else:
        x_val = "gene"

    if "density" in violin_options:
        fig = px.violin(
            filtered_df.reset_index(drop=True),
            x=x_val,
            y="ref_diff" if "ref_diff" in violin_options else "length",
            color="Sex" if "sex" in violin_options else "Group",
            log_y="log" in violin_options,
            points="all",
            hover_data=["sample"],
        )
        fig.update_traces(spanmode="hard", marker=dict(size=3))
    else:
        fig = px.strip(
            filtered_df.reset_index(drop=True),
            x=x_val,
            y="ref_diff" if "ref_diff" in violin_options else "length",
            color="Sex" if "sex" in violin_options else "Group",
            log_y="log" in violin_options,
            hover_data=["sample"],
        )
        fig.update_traces(marker=dict(size=3))
    fig.update_layout(
        xaxis_title="",
        yaxis_title=(
            "Repeat length [log(units)]"
            if "log" in violin_options
            else "Repeat length [units]"
        ),
        title_text=f"Length distribution of the <i>{selected_gene}</i> repeat",
    )
    if "sex" in violin_options and "population" in violin_options:
        # if both sex and population are to be shown, violins are split on population and colored by sex
        fig.update_layout(legend_title_text="Sex")
    else:
        fig.update_layout(showlegend=False)
    if "pathlen" in violin_options:
        # path length has to be corrected for the reference length
        # pathogenic length is in motif units, so the reflen has to be converted to motif units too
        path_length = (
            repeats.pathogenic_min_length(selected_gene, dataset)
            - repeats.reflen(selected_gene, dataset, unit="units")
            if "ref_diff" in violin_options
            else repeats.pathogenic_min_length(selected_gene, dataset)
        )
        # if path_length is larger than the current y-axis, extend the y-axis
        if path_length > filtered_df["length"].max():
            if "log" in violin_options:
                fig.update_layout(yaxis_range=[0, log10(ceil(path_length * 1.1))])
            else:
                fig.update_layout(yaxis_range=[1, ceil(path_length * 1.1)])
        fig.add_hline(y=path_length, line_dash="dot", line_color="red")
    if publication_ready:
        fig.update_layout(
            font=dict(size=24),
            legend=dict(
                title_font=dict(size=20),
                font=dict(size=20),
            ),
            plot_bgcolor="white",
            width=800,
            height=800,
        )
        fig.update_traces(marker=dict(size=8, opacity=0.8))
    return fig


def length_scatter(
    filtered_df,
    selected_gene,
    path_length=None,
    violin_options=None,
    publication_ready=False,
):
    pivot_df = filtered_df.pivot(
        index="sample",
        columns="allele",
        values=["length", "ref_diff", "Sex", "Superpopulation", "Group"],
    )
    pivot_df.columns = [
        "_".join([str(v) for v in c]) for c in pivot_df.columns.to_flat_index()
    ]
    pivot_df = (
        pivot_df.drop(
            columns=["Sex_Allele2", "Superpopulation_Allele2", "Group_Allele2"]
        )
        .rename(
            columns={
                "Sex_Allele1": "Sex",
                "Superpopulation_Allele1": "Superpopulation",
                "Group_Allele1": "Group",
            }
        )
        .reset_index()
        .astype(  # cast object to float to avoid futurewarning with fillna causing a downcast
            {
                "length_Allele1": "float64",
                "length_Allele2": "float64",
                "ref_diff_Allele1": "float64",
                "ref_diff_Allele2": "float64",
            }
        )
        .fillna(  # fill NaNs with 0 for the scatter plot of males on chrX
            {
                "ref_diff_Allele1": 0,
                "ref_diff_Allele2": 0,
                "length_Allele1": 0,
                "length_Allele2": 0,
            }
        )
    )
    lengths = pivot_df[["length_Allele1", "length_Allele2"]]
    ref_diffs = pivot_df[["ref_diff_Allele1", "ref_diff_Allele2"]]
    pivot_df["longest_allele"] = lengths.max(axis=1)
    pivot_df["shortest_allele"] = lengths.min(axis=1)
    pivot_df["ref_diff_longest"] = ref_diffs.max(axis=1)
    pivot_df["ref_diff_shortest"] = ref_diffs.min(axis=1)
    fig = go.Figure()
    if "density" in violin_options:
        fig.add_histogram2dcontour(
            x=(
                pivot_df["ref_diff_longest"]
                if "ref_diff" in violin_options
                else pivot_df["longest_allele"]
            ),
            y=(
                pivot_df["ref_diff_shortest"]
                if "ref_diff" in violin_options
                else pivot_df["shortest_allele"]
            ),
            xaxis="x",
            yaxis="y",
            colorscale=[(0, "white"), (1, "darkblue")],
            showscale=False,
        )
    scatters = px.scatter(
        pivot_df.reset_index(drop=True),
        x="ref_diff_longest" if "ref_diff" in violin_options else "longest_allele",
        y=("ref_diff_shortest" if "ref_diff" in violin_options else "shortest_allele"),
        color="Sex" if "sex" in violin_options else "Group",
        symbol="Superpopulation" if "population" in violin_options else None,
        log_x="log" in violin_options,
        log_y="log" in violin_options,
        hover_data=[
            "sample",
            "longest_allele",
            "shortest_allele",
            "ref_diff_longest",
            "ref_diff_shortest",
        ],
        title=f"Lengths per allele of <i>{selected_gene}</i> repeat",
    )["data"]
    for s in scatters:
        fig.add_trace(s)
    for trace in fig.data:
        if type(trace) == plotly.graph_objs.scatter:
            trace.marker.update(dict(size=10, opacity=0.6))
    if "pathlen" in violin_options:
        # if path_length is larger than the current y-axis, extend the y-axis
        if path_length > filtered_df["length"].max():
            if "log" in violin_options:
                fig.update_layout(yaxis_range=[0, log10(ceil(path_length * 1.1))])
                fig.update_layout(xaxis_range=[0, log10(ceil(path_length * 1.1))])
            else:
                fig.update_layout(yaxis_range=[1, ceil(path_length * 1.1)])
                fig.update_layout(xaxis_range=[1, ceil(path_length * 1.1)])
        fig.add_hline(y=path_length, line_dash="dot", line_color="red")
        fig.add_vline(x=path_length, line_dash="dot", line_color="red")
    else:
        if "log" in violin_options:
            fig.update_layout(
                xaxis_range=[0, log10(ceil(filtered_df["length"].max() * 1.1))]
            )
            fig.update_layout(
                yaxis_range=[0, log10(ceil(filtered_df["length"].max() * 1.1))]
            )
    if (
        pivot_df["Group"].nunique() > 1
        or "sex" in violin_options
        or "population" in violin_options
    ):
        fig.update_layout(legend_title_text="Group")
    else:
        fig.update_layout(showlegend=False)

    fig.update_layout(
        height=1000,
        width=1000,
        xaxis_title="Repeat length longer allele [units]",
        yaxis_title="Repeat length shorter allele [units]",
        plot_bgcolor="rgba(0, 0, 0, 0)",
        title=f"Lengths per allele of the <i>{selected_gene}</i> repeat",
    )

    if publication_ready:
        fig.update_layout(
            font=dict(size=24),
            legend=dict(
                title_font=dict(size=20),
                font=dict(size=20),
            ),
            plot_bgcolor="white",
            width=800,
            height=800,
        )
        for trace in fig.data:
            if type(trace) == plotly.graph_objs.scatter:
                trace.marker.update(dict(size=12, opacity=0.8))
    return fig


def create_strip_plot(strip_df, log=False):
    fig = px.strip(
        strip_df.reset_index(drop=True),
        x="gene",
        y="length",
        color="Group",
        stripmode="overlay",
        hover_data=["sample"],
    )
    if log:
        fig.update_layout(yaxis_type="log")
        fig.update_layout(xaxis_title="", yaxis_title="Repeat length [log(units)]")
    else:
        fig.update_layout(xaxis_title="", yaxis_title="Repeat length [units]")
    fig.update_traces(marker=dict(size=2, opacity=0.7))
    if strip_df["Group"].nunique() > 1:
        fig.update_layout(legend_title_text="Group")
    else:
        fig.update_layout(showlegend=False)
    fig.update_layout(
        plot_bgcolor="rgba(0, 0, 0, 0)",
    )
    return fig


def kmer_plot_raw(
    kmer_df,
    selected_gene,
    length_range=None,
    sort=None,
    num_columns=0,
    publication_ready=False,
):
    """
    Create a heatmap of the kmer counts per allele and per sample

    """
    if length_range:
        min_length = length_range[0]
        max_length = length_range[1]
        kmer_df = kmer_df[
            kmer_df["length"].between(min_length, max_length, inclusive="both")
        ].drop(columns=["length"])
    else:
        kmer_df = kmer_df.drop(columns=["length"])
    # sorting the columns based on their total frequency
    kmer_frequency_sorted = (
        kmer_df.sum(axis="index").sort_values(ascending=False).index.to_list()
    )
    kmer_df = kmer_df[kmer_frequency_sorted]

    if sort:
        # in the raw mode, the kmer_options indicates the kmer(s) to sort the rows on
        kmer_df = kmer_df.sort_values(by=sort, ascending=False)
    min_seen_kmer = 0.98 * len(kmer_df.index)
    # only keep columns that are not < 0.01 for too many samples
    mask1 = (kmer_df < 0.01).sum(axis=0) < (min_seen_kmer)
    # but keep also columns that are above 0.1 for at least one sample
    mask2 = (kmer_df > 0.1).sum(axis=0) > 0

    kmer_df = kmer_df.loc[:, mask1 | mask2]

    # the plot takes up a terrible lot of vertical space, so try splitting it up in <columns> columns
    # this however could be a problem on a small screen
    # maybe add another slider to select the number of columns
    # num_columns comes from a free-form input: bound it to avoid huge subplot grids
    max_columns = max(1, ceil(len(kmer_df) / 500))
    try:
        columns = int(num_columns) if num_columns else max_columns
    except (TypeError, ValueError):
        columns = max_columns
    columns = min(max(columns, 1), max_columns, 20)
    fig = make_subplots(rows=1, cols=columns)
    batch_num = ceil(len(kmer_df) / columns)
    for i in range(0, columns):
        fig.add_trace(
            px.imshow(
                kmer_df[i * batch_num : (i + 1) * batch_num][::-1],
                labels=dict(
                    x="kmers",
                    y="identifier",
                    color="Frequency",
                ),
                color_continuous_scale=[(0, "white"), (1, "darkblue")],
            ).data[0],
            row=1,
            col=i + 1,
        )
    # make the axis labels a bit smaller
    fig.update_xaxes(tickfont_size=8, tickangle=45, side="top")
    fig.update_yaxes(tickfont_size=8)

    height = 6000 if columns > 1 else len(kmer_df) * 12

    fig.update_layout(
        dict(
            title_text=f"<i>k</i>-mer frequency for the <i>{selected_gene}</i> repeat",
            plot_bgcolor="rgba(0, 0, 0, 0)",
            paper_bgcolor="rgba(0, 0, 0, 0)",
            height=height,
            width=height / 4,
        )
    )
    fig.update_coloraxes(colorscale="Blues")
    if publication_ready:
        fig.update_layout(
            font=dict(size=16),
            legend=dict(
                title_font=dict(size=16),
                font=dict(size=16),
            ),
            plot_bgcolor="white",
            width=800,
            height=800,
        )
    return fig


def kmer_plot_collapsed(
    kmer_df,
    selected_gene,
    length_range=None,
    min_group_size=0,
    publication_ready=False,
):
    if length_range:
        min_length = length_range[0]
        max_length = length_range[1]
        kmer_df = kmer_df[
            kmer_df["length"].between(min_length, max_length, inclusive="both")
        ].drop(columns=["length"])
    else:
        kmer_df = kmer_df.drop(columns=["length"])
    # sorting the columns based on their total frequency
    kmer_frequency_sorted = (
        kmer_df.sum(axis="index").sort_values(ascending=False).index.to_list()
    )
    kmer_df = kmer_df[kmer_frequency_sorted]
    # kmers are thrown out faster
    min_seen_kmer = 0.90 * len(kmer_df.index)
    # only keep columns that are not < 0.01 for too many samples
    mask1 = (kmer_df < 0.05).sum(axis=0) < (min_seen_kmer)
    # but keep also columns that are above 0.1 for at least 5 samples
    mask2 = (kmer_df > 0.1).sum(axis=0) > 5

    kmer_df = kmer_df.loc[:, mask1 | mask2]

    # round every kmer count to the nearest 0.1
    kmer_df = (kmer_df * 10).round() / 10
    # group all samples together that have identical kmers numbers
    collapsed = (
        kmer_df.reset_index()
        .groupby(kmer_df.columns.to_list())["identifier"]
        .apply(",".join)
        .reset_index()
    )
    collapsed["count"] = collapsed["identifier"].apply(lambda x: len(x.split(",")))
    collapsed = collapsed[collapsed["count"] > min_group_size]

    collapsed = collapsed.sort_values(by="count", ascending=False).reset_index(
        drop=True
    )
    # create a heatmap with a marginal bar chart to indicate the number of carriers
    fig = make_subplots(
        rows=1,
        cols=2,
        column_widths=[0.8, 0.2],
        shared_yaxes=True,
        subplot_titles=("<i>k</i>-mer frequency", "Number of carriers"),
    )

    fig.add_trace(
        px.imshow(
            collapsed.drop(columns=["identifier", "count"]),
            labels=dict(x="kmers", y="group", color="Frequency"),
            color_continuous_scale="Blues",
        ).data[0],
        row=1,
        col=1,
    )
    fig.add_trace(
        px.bar(
            x=collapsed["count"][::-1],
            y=collapsed.index[::-1],
            orientation="h",
        ).data[0],
        row=1,
        col=2,
    )

    # make the axis labels a bit smaller
    fig.update_xaxes(tickfont_size=8, tickangle=-45)
    fig.update_yaxes(visible=False, showticklabels=False)
    fig.update_layout(
        {
            "title_text": f"<i>k</i>-mer frequency for the <i>{selected_gene}</i> repeat",
            "plot_bgcolor": "white",
            "paper_bgcolor": "white",
            "height": 1200,
            "width": 1200,
        }
    )

    fig["layout"]["xaxis2"].update(title="Number of carriers")
    fig.update_coloraxes(colorscale=[(0, "white"), (1, "darkblue")])
    if publication_ready:
        fig.update_layout(
            font=dict(size=20),
            legend=dict(
                title_font=dict(size=20),
                font=dict(size=20),
            ),
            plot_bgcolor="white",
            width=800,
            height=800,
        )
        # increase font size of axis labels
        fig.update_xaxes(tickfont_size=16)
    return fig


def kmer_plot_sequence(
    kmer_df,
    repeat_df,
    selected_gene,
    pathogenic_length=None,
    length_range=None,
    direction="left-to-right",
    publication_ready=False,
    colormap="default",
    motifs=None,
    motif_classes=None,
):
    """
    Plot the repeat sequence of every allele, base by base, colored by k-mer, or for loci
    whose catalog motifs have lengths that divide each other (GOLGA8A, CNBP; see
    pathSTR.segment.mixed_periods) by the repeat unit of the tandem run each base is in.
    motif_classes (see pathSTR.repeats.classify_motifs): STRchive's classes of the motifs,
    added to their labels in the legend and on hover, e.g. "AAGGG (pathogenic)"
    """
    kwargs = dict(
        pathogenic_length=pathogenic_length,
        length_range=length_range,
        direction=direction,
        publication_ready=publication_ready,
        colormap=colormap,
        # a locus with a single classified motif (HTT's CAG, "pathogenic, reference") gains
        # nothing from labels: only label when they tell motifs apart
        motif_classes=motif_classes if motif_classes and len(motif_classes) > 1 else None,
    )
    if motifs is not None and mixed_periods(motifs):
        return _sequence_plot_runs(repeat_df, selected_gene, motifs=motifs, **kwargs)
    return _sequence_plot_kmers(kmer_df, repeat_df, selected_gene, **kwargs)


def _sequence_plot_kmers(
    kmer_df,
    repeat_df,
    selected_gene,
    pathogenic_length=None,
    length_range=None,
    direction="left-to-right",
    publication_ready=False,
    colormap="default",
    motif_classes=None,
):
    """
    Create plots of kmers found in the repeat sequences.
    The mode can be "raw", "collapsed" or "sequence"
    raw: plot the heatmap of per repeat and per allele kmers - but that is a whole lot of data
    collapsed: group similar samples together and plot the heatmap with a marginal histogram
    sequences: plot the sequence of the 10 most frequent kmers in the order that they're found
    optionally the minimum expansion length can be set to filter out alleles of short repeats

    :param kmer_df: the dataframe with the kmer counts
    :param mode: the mode of the plot, either "raw", "collapsed" or "sequence"
    :param min_length: the minimum length of the repeat to be included in the plot
    :param sort_by: the kmer to sort the rows on (only for mode="raw")
    """
    if length_range:
        min_length = length_range[0]
        max_length = length_range[1]
        kmer_df = kmer_df[
            kmer_df["length"].between(min_length, max_length, inclusive="both")
        ].drop(columns=["length"])
    else:
        kmer_df = kmer_df.drop(columns=["length"])
    # sorting the columns based on their total frequency
    kmer_frequency_sorted = (
        kmer_df.sum(axis="index").sort_values(ascending=False).index.to_list()
    )
    kmer_df = kmer_df[kmer_frequency_sorted]

    # using only the 10 most frequent kmers by limiting kmer_df to the first 10 columns
    # assign a color to each kmer
    if colormap == "default":
        colors = [
            "rgb(31, 119, 180)",
            "rgb(255, 127, 14)",
            "rgb(44, 160, 44)",
            "rgb(214, 39, 40)",
            "rgb(148, 103, 189)",
            "rgb(140, 86, 75)",
            "rgb(227, 119, 194)",
            # black instead of the default grey (127, 127, 127), which looks like "other"
            "rgb(0, 0, 0)",
            "rgb(188, 189, 34)",
            "rgb(23, 190, 207)",
        ]
    else:
        colors = vars(px.colors.qualitative)[colormap]
        if not colors[0].startswith("rgb"):
            colors = [hex_to_rgb(c) for c in colors]
    kmer_dict = {k: c for k, c in zip(kmer_df.columns[:10], colors)}
    inverse_dict = {v: k for k, v in kmer_dict.items()}
    inverse_dict["rgb(128, 128, 128)"] = "other"

    # for the alt sequence of every individual,
    # plot the order of the 10 most frequent kmers, with others in grey
    if length_range:
        min_length, max_length = length_range
        repeat_df = (
            repeat_df[
                repeat_df["length"].between(min_length, max_length, inclusive="both")
            ]
            .sort_values(by="length", ascending=False)
            .dropna(subset=["sequence"])
        )
    else:
        repeat_df = repeat_df.sort_values(by="length", ascending=False).dropna(
            subset=["sequence"]
        )
    # Filter out rows where sequence is the string "None" or empty
    repeat_df = repeat_df[
        (repeat_df["sequence"] != "None") &
        (repeat_df["sequence"] != "nan") &
        (repeat_df["sequence"] != "") & 
        (repeat_df["sequence"].notna())
    ]
    # draw a scatter plot showing for each sample and allele the order of the kmers in the sequence
    # replace in the sequence from frequent to less frequent the kmers with their color
    repeat_df["seq_colored"] = repeat_df["sequence"].str.upper()
    for k, c in kmer_dict.items():
        repeat_df["seq_colored"] = repeat_df["seq_colored"].str.replace(
            k.upper(), f"{c};" * len(k), regex=False
        )
    # replace the remaining characters (other nucleotides, N, ...) with grey; the color
    # tokens only contain lowercase "rgb", digits, parentheses, commas, spaces and ";"
    repeat_df["seq_colored"] = repeat_df["seq_colored"].str.replace(
        r"[^rgb0-9(), ;]", "rgb(128, 128, 128);", regex=True
    )
    # remove the last semicolon
    repeat_df["seq_colored"] = repeat_df["seq_colored"].str.rstrip(";")
    # split the seq_colored into a list
    repeat_df["seq_colored"] = repeat_df["seq_colored"].str.split(";")
    # on hover, grey bases show the stretch of grey bases they are in
    repeat_df["hover"] = [
        _grey_stretches(colors, seq, inverse_dict)
        for colors, seq in zip(repeat_df["seq_colored"], repeat_df["sequence"])
    ]
    if direction == "right-to-left":
        # in the sequence mode, the kmer_options indicates the alignment of the plot relative to the x-axis
        # reverse the list of colors
        repeat_df["seq_colored"] = repeat_df["seq_colored"].apply(lambda x: x[::-1])
        repeat_df["hover"] = repeat_df["hover"].apply(lambda x: x[::-1])
    # add a range column to the dataframe, to enumerate the nucleotides
    repeat_df["range"] = repeat_df["seq_colored"].apply(lambda x: list(range(len(x))))
    repeat_df["identifier"] = repeat_df["sample"] + "_" + repeat_df["allele"]
    # explode the seq_colored and range columns for plotting
    # (without the sequence column: repeating every allele's sequence for each of its bases
    # took most of the time for loci with long alleles, such as RFC1)
    repeat_colors = repeat_df[["identifier", "seq_colored", "hover", "range"]].explode(
        ["seq_colored", "hover", "range"]
    )
    # convert colors back to kmers
    repeat_colors["kmer"] = repeat_colors["seq_colored"].apply(
        lambda x: inverse_dict[x]
    )
    repeat_colors["kmer"] = _with_motif_classes(repeat_colors["kmer"], motif_classes)

    fig = px.scatter(
        repeat_colors.reset_index(drop=True),
        x="range",
        y="identifier",
        color="kmer",
        color_discrete_sequence=repeat_colors["seq_colored"].unique(),
        hover_data=["kmer", "hover"],
        labels={
            "range": "Nucleotide position in repeat",
            "identifier": "Sample/allele",
            "hover": "sequence",
        },
        category_orders={"identifier": repeat_df["identifier"].tolist()[::-1]},
        title=f"Sequence of <i>{selected_gene}</i> repeat",
    )
    fig.update_traces(marker=dict(size=3))
    # make the y axis labels a bit smaller
    fig.update_yaxes(tickfont_size=8)
    if pathogenic_length:
        fig.add_vline(x=pathogenic_length, line_dash="dot", line_color="red")
    if direction == "right-to-left":
        fig.update_layout(xaxis_autorange="reversed")
    # set the height of the plot depending on the number of samples
    fig.update_layout(
        height=get_height(len(repeat_df)),
        width=get_width(repeat_df["sequence"].apply(lambda x: len(x)).max()),
    )
    # change the size of the dots in the legend
    fig.update_layout(
        legend={"itemsizing": "constant"},
        plot_bgcolor="white",
        paper_bgcolor="white",
        legend_title_text="<i>k</i>-mer",
    )
    if publication_ready:
        fig.update_layout(
            font=dict(size=24),
            legend=dict(
                title_font=dict(size=20),
                font=dict(size=20),
            ),
        )
        # making some assumptions on what publication-ready could mean, to be revisited if needed
        fig.update_yaxes(showticklabels=False)
        # move the legend inside the figure area to the top right of the plot
        fig.update_layout(
            legend=dict(
                x=0.9,
                y=1,
                traceorder="normal",
            )
        )
    return fig


def _with_motif_classes(labels, motif_classes):
    """A column of k-mers or units, with STRchive's classes added to the labels"""
    if not motif_classes:
        return labels
    mapping = {u: motif_class_label(u, motif_classes) for u in labels.unique()}
    return labels.map(mapping)


def _grey_stretches(colors, seq, inverse_dict, max_length=12):
    """
    Per base: its k-mer, or for grey bases the stretch of grey bases it is in (lowercase,
    shortened to max_length), so bases that are not among the colored k-mers can be read
    """
    grey = "rgb(128, 128, 128)"
    labels = [inverse_dict[c] for c in colors]
    i = 0
    while i < len(colors):
        if colors[i] != grey:
            i += 1
            continue
        j = i
        while j < len(colors) and colors[j] == grey:
            j += 1
        stretch = seq[i:j].lower()
        stretch = stretch if len(stretch) <= max_length else stretch[:max_length] + "…"
        labels[i:j] = [stretch] * (j - i)
        i = j
    return labels


# share of bases a unit that is not a catalog motif needs to get its own color
MIN_COLOR_FRACTION = 0.01
# ...or a share of a single allele, with at least this many bases: rare units that are
# well supported in a few individuals, or just one (e.g. an ACGGG expansion in RFC1)
MIN_ALLELE_FRACTION = 0.1
MIN_ALLELE_BASES = 20


def _sequence_plot_runs(
    repeat_df,
    selected_gene,
    pathogenic_length=None,
    length_range=None,
    direction="left-to-right",
    publication_ready=False,
    colormap="default",
    motifs=None,
    motif_classes=None,
):
    """
    Plot the repeat sequence of every allele, base by base, colored by the repeat unit of
    the tandem run each base is in (see pathSTR.segment). Every run gets its own period, so
    loci mixing motifs of different lengths (e.g. GOLGA8A, CNBP) are not cut into k-mers of
    one size. Catalog motifs and units covering at least MIN_COLOR_FRACTION of the bases get
    a color (at most as many as there are colors, most bases first), the rest is grey.
    Optionally only alleles with a length within length_range are shown.

    :param repeat_df: the alleles, with sample, allele, length and sequence columns
    :param motifs: the catalog motifs of the locus, used to spell units as the catalog does
    :param length_range: the minimum and maximum length of the alleles to show
    :param direction: left-to-right or right-to-left
    """
    if colormap == "default":
        colors = [
            "rgb(31, 119, 180)",
            "rgb(255, 127, 14)",
            "rgb(44, 160, 44)",
            "rgb(214, 39, 40)",
            "rgb(148, 103, 189)",
            "rgb(140, 86, 75)",
            "rgb(227, 119, 194)",
            # black instead of the default grey (127, 127, 127), which looks like "other"
            "rgb(0, 0, 0)",
            "rgb(188, 189, 34)",
            "rgb(23, 190, 207)",
        ]
    else:
        colors = vars(px.colors.qualitative)[colormap]
        if not colors[0].startswith("rgb"):
            colors = [hex_to_rgb(c) for c in colors]
    other_color = "rgb(128, 128, 128)"

    if length_range:
        min_length, max_length = length_range
        repeat_df = repeat_df[
            repeat_df["length"].between(min_length, max_length, inclusive="both")
        ]
    repeat_df = repeat_df.sort_values(by="length", ascending=False)
    # drop alleles without a sequence (missing, or the strings "None"/"nan")
    repeat_df = repeat_df[
        repeat_df["sequence"].notna()
        & ~repeat_df["sequence"].astype(str).isin(["None", "nan", ""])
    ].copy()

    # one label per base: the unit of the run the base is in, None outside any run
    spelling = motif_spelling(motifs if motifs is not None else [])
    # units common at this locus also get their short runs labelled (e.g. (T)5 in GOLGA8A)
    common = locus_units(repeat_df["sequence"], spelling, MIN_COLOR_FRACTION)
    repeat_df["unit"] = repeat_df["sequence"].apply(
        lambda s: base_labels(s, spelling, common)
    )
    # colored are, like the double mask of the k-mer heatmaps: catalog motifs and units
    # frequent in the cohort (most bases first), then units prominent in at least one allele
    # (most bases in one allele first, so expansions go before short alleles), as far as
    # there are colors
    coverage = Counter()
    allele_bases = {}
    for labels in repeat_df["unit"]:
        counts = Counter(u for u in labels if u is not None)
        coverage.update(counts)
        for u, n in counts.items():
            if n >= MIN_ALLELE_BASES and n / len(labels) >= MIN_ALLELE_FRACTION:
                allele_bases[u] = max(allele_bases.get(u, 0), n)
    total = sum(len(labels) for labels in repeat_df["unit"]) or 1
    catalog = set(spelling.values())
    cohort = [
        u
        for u, n in coverage.most_common()
        if u in catalog or n / total >= MIN_COLOR_FRACTION
    ]
    in_alleles = sorted(
        (u for u in allele_bases if u not in cohort), key=lambda u: -allele_bases[u]
    )
    top = (cohort + in_alleles)[: len(colors)]
    # on hover, every base shows its unit, also when grey: outside runs, the stretch itself
    repeat_df["unit"] = repeat_df["sequence"].apply(
        lambda s: hover_labels(s, spelling, common)
    )
    color_map = {u: c for u, c in zip(top, colors)}
    color_map["other"] = other_color
    if direction == "right-to-left":
        # the x-axis is reversed below, so the bases are listed from the end of the repeat
        repeat_df["unit"] = repeat_df["unit"].apply(lambda x: x[::-1])
    repeat_df["range"] = repeat_df["unit"].apply(lambda x: list(range(len(x))))
    repeat_df["identifier"] = repeat_df["sample"] + "_" + repeat_df["allele"]
    repeat_colors = repeat_df[["identifier", "unit", "range"]].explode(["unit", "range"])
    repeat_colors["motif"] = repeat_colors["unit"].where(
        repeat_colors["unit"].isin(top), "other"
    )
    # the legend and hover say which units STRchive classes as pathogenic, benign, ...
    labels = {u: motif_class_label(u, motif_classes) for u in top}
    repeat_colors["motif"] = repeat_colors["motif"].map(lambda u: labels.get(u, u))
    color_map = {labels.get(u, u): c for u, c in color_map.items()}

    fig = px.scatter(
        repeat_colors.reset_index(drop=True),
        x="range",
        y="identifier",
        color="motif",
        color_discrete_map=color_map,
        hover_data=["unit"],
        labels={
            "range": "Nucleotide position in repeat",
            "identifier": "Sample/allele",
        },
        category_orders={
            "identifier": repeat_df["identifier"].tolist()[::-1],
            "motif": [labels[u] for u in top] + ["other"],
        },
        title=f"Sequence of <i>{selected_gene}</i> repeat",
    )
    fig.update_traces(marker=dict(size=3))
    # make the y axis labels a bit smaller
    fig.update_yaxes(tickfont_size=8)
    if pathogenic_length:
        fig.add_vline(x=pathogenic_length, line_dash="dot", line_color="red")
    if direction == "right-to-left":
        fig.update_layout(xaxis_autorange="reversed")
    # set the height of the plot depending on the number of samples
    fig.update_layout(
        height=get_height(len(repeat_df)),
        width=get_width(repeat_df["sequence"].apply(lambda x: len(x)).max()),
    )
    # change the size of the dots in the legend
    fig.update_layout(
        legend={"itemsizing": "constant"},
        plot_bgcolor="white",
        paper_bgcolor="white",
        legend_title_text="Repeat unit",
    )
    if publication_ready:
        fig.update_layout(
            font=dict(size=24),
            legend=dict(
                title_font=dict(size=20),
                font=dict(size=20),
            ),
        )
        # making some assumptions on what publication-ready could mean, to be revisited if needed
        fig.update_yaxes(showticklabels=False)
        # move the legend inside the figure area to the top right of the plot
        fig.update_layout(
            legend=dict(
                x=0.9,
                y=1,
                traceorder="normal",
            )
        )
    return fig


def get_width(longest_allele):
    """
    Return the width of the plot based on the length of the longest allele
    The width is constrained between 800 and 1600, and dynamic between those values
    """
    max_length = longest_allele * 10
    if max_length > 1600:
        return 1600
    elif max_length < 800:
        return 800
    else:
        return max_length


def get_height(num_samples):
    """
    Return the height of the plot based on the number of samples
    """
    return max(50, num_samples)


def get_colormaps():
    """
    Return the available colormaps in plotly.express
    This is a bit of a hack, as I couldn't find a way to explicitly get the available colormaps
    If other things like swatches are added to the px.colors.qualitative module, this will create a nonsensical option
    However, this is also how plotly does it internally.
    I also eliminate the grey color, as that one is used for the "other" category
    This does not exclude that there are very similar greys
    """
    return [
        k
        for (k, v) in vars(px.colors.qualitative).items()
        if not k.startswith("_")
        and not k == "swatches"
        and not "rgb(128, 128, 128)" in v
    ]


def hex_to_rgb(hex):
    hex = hex.lstrip("#")
    tup = tuple(int(hex[i : i + 2], 16) for i in (0, 2, 4))
    return f"rgb({tup[0]}, {tup[1]}, {tup[2]})"


def empty_figure(message):
    """An empty figure showing a message, e.g. when no data is available"""
    fig = go.Figure()
    fig.update_layout(
        xaxis={"visible": False},
        yaxis={"visible": False},
        annotations=[
            {
                "text": message,
                "xref": "paper",
                "yref": "paper",
                "showarrow": False,
                "font": {"size": 16},
            }
        ],
        plot_bgcolor="white",
    )
    return fig
