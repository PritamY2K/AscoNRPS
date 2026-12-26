"""
AscoNRPS v1.0
Interactive Functional Evidence Visualization Engine

Step 18-F4-C1

Read-only computational evidence visualization.
No new functional assignments.
"""

import pandas as pd
import plotly.graph_objects as go

from functional_evidence_analytics_v1 import (
    FunctionalAnalytics,
    SUPPORTED,
    REVIEW
)


BACKGROUND = "#FAF8F2"
TEXT = "#30243E"
GREEN = "#526846"
GOLD = "#C5A05B"

PALETTE = [
    "#526846",
    "#BA914D",
    "#517E9C",
    "#927AA7",
    "#60978C",
    "#B46E56",
    "#A3657B",
    "#777777"
]

FAMILY_ORDER = [
    "NRPS_CANDIDATE",
    "AAR_LIKE_CANDIDATE",
    "NRPS_LIKE_CANDIDATE",
    "PKS_NRPS_HYBRID_CANDIDATE",
    "PARTIAL_NRPS_REVIEW",
    "MIXED_PKS_A_REVIEW",
    "NRPS_PKS_HYBRID_CANDIDATE",
    "COMPLEX_HYBRID_REVIEW"
]

FAMILY_COLORS = dict(
    zip(FAMILY_ORDER, PALETTE)
)

DISPOSITION_COLORS = {
    SUPPORTED: GREEN,
    REVIEW: GOLD
}

FLAG_LABELS = {
    "ALIGNMENT_QC_REVIEW":
        "Alignment QC review",

    "HISTORICAL_FAMILY_REVIEW":
        "Historical family review",

    "INTENSIVE_EVIDENCE_REVIEW":
        "Intensive evidence review",

    "NO_RESOLVED_A_PCP_UNIT":
        "No resolved A-PCP unit",

    "PARENT_ARCHITECTURE_REVIEW":
        "Parent architecture review"
}


def display_label(value):

    if value in FLAG_LABELS:
        return FLAG_LABELS[value]

    if value == SUPPORTED:
        return "Architecture-supported provisional prediction"

    if value == REVIEW:
        return "Provisional prediction requiring review"

    replacements = {
        "NRPS_CANDIDATE": "NRPS candidate",
        "AAR_LIKE_CANDIDATE": "AAR-like candidate",
        "NRPS_LIKE_CANDIDATE": "NRPS-like candidate",
        "PKS_NRPS_HYBRID_CANDIDATE": "PKS–NRPS hybrid candidate",
        "NRPS_PKS_HYBRID_CANDIDATE": "NRPS–PKS hybrid candidate",
        "PARTIAL_NRPS_REVIEW": "Partial NRPS review",
        "MIXED_PKS_A_REVIEW": "Mixed PKS–A review",
        "COMPLEX_HYBRID_REVIEW": "Complex hybrid review",
        "SINGLE_HISTORICAL_PARENT_FAMILY": "Single historical family",
        "MULTIPLE_HISTORICAL_PARENT_FAMILIES": "Multiple historical families"
    }

    return replacements.get(
        value,
        str(value).replace("_", " ")
    )


def apply_theme(
    fig,
    title,
    caption,
    height=550,
    metadata=None
):

    fig.update_layout(
        template="plotly_white",
        title=dict(
            text=title,
            x=0.02,
            xanchor="left",
            font=dict(size=20)
        ),
        paper_bgcolor=BACKGROUND,
        plot_bgcolor=BACKGROUND,
        font=dict(
            family="Arial",
            color=TEXT,
            size=13
        ),
        height=height,
        margin=dict(
            l=40,
            r=35,
            t=80,
            b=145
        ),
        legend=dict(
            orientation="h",
            yanchor="top",
            y=-0.15
        ),
        hoverlabel=dict(
            bgcolor="white",
            font_color=TEXT
        ),
        meta=metadata or {}
    )

    fig.add_annotation(
        text=caption,
        x=0,
        y=-0.30,
        xref="paper",
        yref="paper",
        xanchor="left",
        align="left",
        showarrow=False,
        font=dict(size=11, color=GREEN)
    )

    return fig


def classification_figure(
    engine,
    field="reported_family",
    unit="occurrence",
    percentage=False
):

    table = engine.classification_distribution(
        field,
        unit=unit
    )

    value_field = (
        "percent_of_population"
        if percentage
        else "records"
    )

    labels = [
        display_label(value)
        for value in table["category"]
    ]

    colors = [
        FAMILY_COLORS.get(
            value,
            DISPOSITION_COLORS.get(value, GREEN)
        )
        for value in table["category"]
    ]

    custom = table[
        [
            "category",
            "records",
            "denominator",
            "percent_of_population"
        ]
    ].to_numpy()

    x_title = (
        "Percentage of catalogue population (%)"
        if percentage
        else (
            "Original A-domain occurrences"
            if unit == "occurrence"
            else "Distinct sequences within category"
        )
    )

    fig = go.Figure(
        go.Bar(
            x=table[value_field].tolist(),
            y=labels,
            orientation="h",
            marker_color=colors,
            customdata=custom,
            hovertemplate=(
                "%{customdata[0]}"
                "<br>Records: %{customdata[1]:,}"
                "<br>Population: %{customdata[2]:,}"
                "<br>Percentage: %{customdata[3]:.4f}%"
                "<extra></extra>"
            )
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        title=x_title,
        rangemode="tozero"
    )

    denominator = int(
        table["denominator"].iloc[0]
    )

    caption = (
        f"Catalogue population: {denominator:,}. "
        "Historical computational evidence only."
    )

    if unit == "sequence_membership":

        caption += (
            "<br>Categories may overlap; "
            "percentages need not sum to 100%."
        )

    return apply_theme(
        fig,
        display_label(field),
        caption,
        height=max(520, len(table) * 35 + 240),
        metadata={
            "figure_type": "classification",
            "source_field": field,
            "counting_unit": unit,
            "denominator": denominator,
            "category_memberships":
                int(table["records"].sum()),
            "percentage_mode": percentage
        }
    )


def family_disposition_figure(
    engine,
    percentage=False
):

    table = engine.evidence_crosstab(
        "reported_family",
        "annotation_disposition"
    )

    table = table.reindex(
        index=FAMILY_ORDER,
        columns=[SUPPORTED, REVIEW],
        fill_value=0
    )

    totals = table.sum(axis=1)

    fig = go.Figure()

    for category in [SUPPORTED, REVIEW]:

        counts = table[category]

        proportions = (
            100 * counts.div(totals)
            .fillna(0)
        )

        values = (
            proportions if percentage else counts
        )

        fig.add_trace(
            go.Bar(
                x=values.tolist(),
                y=[
                    display_label(value)
                    for value in table.index
                ],
                orientation="h",
                name=display_label(category),
                marker_color=DISPOSITION_COLORS[category],
                customdata=list(
                    zip(
                        counts.tolist(),
                        totals.tolist(),
                        proportions.tolist()
                    )
                ),
                hovertemplate=(
                    "%{y}"
                    "<br>Occurrences: %{customdata[0]:,}"
                    "<br>Family total: %{customdata[1]:,}"
                    "<br>Within-family: %{customdata[2]:.2f}%"
                    "<extra>%{fullData.name}</extra>"
                )
            )
        )

    fig.update_layout(barmode="stack")

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        title=(
            "Within-family percentage (%)"
            if percentage
            else "A-domain occurrences"
        ),
        range=[0, 100] if percentage else None,
        rangemode="tozero"
    )

    return apply_theme(
        fig,
        "Historical family and annotation disposition",
        "Denominator: original occurrences within each family."
        "<br>Architecture support does not establish biochemical function.",
        height=650,
        metadata={
            "figure_type": "family_disposition",
            "counting_unit": "occurrence",
            "total_occurrences": int(totals.sum()),
            "percentage_mode": percentage
        }
    )


def taxonomic_figure(
    engine,
    taxon="fungal_class",
    field="reported_family",
    unit="occurrence",
    percentage=False,
    top_n=15
):

    if (
        top_n is not None
        and (
            not isinstance(top_n, int)
            or top_n < 1
        )
    ):

        raise RuntimeError(
            "top_n must be a positive integer or None"
        )

    table = engine.taxonomic_distribution(
        taxon=taxon,
        field=field,
        unit=unit
    )

    populations = (
        table.groupby("taxon")
        ["taxon_population"].first()
        .reset_index()
        .sort_values(
            ["taxon_population", "taxon"],
            ascending=[False, True]
        )
    )

    if top_n is not None:

        populations = populations.head(top_n)

    taxa = populations["taxon"].tolist()

    selected = table[
        table["taxon"].isin(taxa)
    ].copy()

    counts = selected.pivot(
        index="taxon",
        columns="category",
        values="records"
    ).reindex(taxa).fillna(0)

    denominators = populations.set_index(
        "taxon"
    )["taxon_population"].reindex(taxa)

    percentages = (
        counts.div(denominators, axis=0)
        .mul(100)
    )

    categories = defaultdict_order = sorted(
        counts.columns.tolist()
    )

    if field == "reported_family":

        categories = [
            k for k in FAMILY_ORDER
            if k in counts.columns
        ] + [
            k for k in defaultdict_order
            if k not in FAMILY_ORDER
        ]

    fig = go.Figure()

    for index, category in enumerate(categories):

        counts_i = counts[category]
        perc_i = percentages[category]

        values = (
            perc_i if percentage else counts_i
        )

        color = FAMILY_COLORS.get(
            category,
            DISPOSITION_COLORS.get(
                category,
                PALETTE[index % len(PALETTE)]
            )
        )

        fig.add_trace(
            go.Bar(
                x=values.tolist(),
                y=taxa,
                orientation="h",
                name=display_label(category),
                marker_color=color,
                customdata=list(
                    zip(
                        counts_i.tolist(),
                        denominators.tolist(),
                        perc_i.tolist()
                    )
                ),
                hovertemplate=(
                    "%{y}"
                    "<br>Records: %{customdata[0]:,.0f}"
                    "<br>Taxon population: %{customdata[1]:,}"
                    "<br>Within-taxon: %{customdata[2]:.2f}%"
                    "<extra>%{fullData.name}</extra>"
                )
            )
        )

    fig.update_layout(
        barmode=(
            "stack"
            if unit == "occurrence"
            else "group"
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        title=(
            "Within-taxon percentage (%)"
            if percentage
            else (
                "A-domain occurrences"
                if unit == "occurrence"
                else "Distinct sequences within taxon and category"
            )
        ),
        rangemode="tozero",
        range=[0, 100] if percentage else None
    )

    caption = (
        f"Displaying {len(taxa)} of "
        f"{table['taxon'].nunique()} taxa."
    )

    if unit == "sequence_membership":

        caption += (
            "<br>Sequence memberships may overlap "
            "across taxa and categories. "
            "Grouped bars are not additive."
        )

    else:

        caption += (
            "<br>Descriptive occurrence counts; "
            "not normalized by sampled genomes."
        )

    row_height = (
        max(42, 10 * len(categories))
        if unit == "sequence_membership"
        else 35
    )

    return apply_theme(
        fig,
        f"{display_label(taxon)}: "
        f"{display_label(field)}",
        caption,
        height=max(600, len(taxa) * row_height + 270),
        metadata={
            "figure_type": "taxonomic_distribution",
            "taxonomic_level": taxon,
            "classification_field": field,
            "counting_unit": unit,
            "displayed_taxa": len(taxa),
            "available_taxa":
                int(table["taxon"].nunique()),
            "displayed_memberships":
                int(selected["records"].sum()),
            "total_memberships":
                int(table["records"].sum()),
            "percentage_mode": percentage
        }
    )


def review_flag_frequency_figure(engine):

    table = engine.flag_frequency()

    fig = go.Figure(
        go.Bar(
            x=table["occurrences"].tolist(),
            y=[
                display_label(x)
                for x in table["review_flag"]
            ],
            orientation="h",
            marker_color=[
                GREEN if x == "(No recorded review flags)"
                else GOLD
                for x in table["review_flag"]
            ],
            customdata=table[
                ["review_flag", "percent_of_occurrences"]
            ].to_numpy(),
            hovertemplate=(
                "%{customdata[0]}"
                "<br>Occurrences: %{x:,}"
                "<br>Catalogue population: %{customdata[1]:.2f}%"
                "<extra></extra>"
            )
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        title="Original A-domain occurrences",
        rangemode="tozero"
    )

    return apply_theme(
        fig,
        "Individual review flag frequencies",
        "Review flags are nonexclusive and must not be summed."
        "<br>Absence of recorded flags is not experimental validation.",
        height=550,
        metadata={
            "figure_type": "review_flag_frequency",
            "denominator": engine.total_occurrences,
            "overlapping_categories": True
        }
    )


def review_flag_combination_figure(engine):

    table = engine.flag_combinations()

    identifiers = [
        f"C{i:02d}"
        for i in range(1, len(table) + 1)
    ]

    fig = go.Figure(
        go.Bar(
            x=table["occurrences"].tolist(),
            y=identifiers,
            orientation="h",
            marker_color=GREEN,
            customdata=table[
                ["flag_combination", "percentage"]
            ].to_numpy(),
            hovertemplate=(
                "%{y}"
                "<br>%{customdata[0]}"
                "<br>Occurrences: %{x:,}"
                "<br>Percentage: %{customdata[1]:.2f}%"
                "<extra></extra>"
            )
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        title="Exact flag combination"
    )

    fig.update_xaxes(
        title="Original A-domain occurrences",
        rangemode="tozero"
    )

    return apply_theme(
        fig,
        "Exact review flag combinations",
        "Each occurrence belongs to one exact flag combination."
        "<br>Hover over a bar to inspect its constituent flags.",
        height=max(650, len(table) * 30 + 240),
        metadata={
            "figure_type": "review_flag_combinations",
            "total_occurrences":
                int(table["occurrences"].sum()),
            "combination_count": len(table),
            "overlapping_categories": False
        }
    )


def review_flag_cooccurrence_figure(
    engine,
    percentage=False
):

    matrix = engine.flag_cooccurrence()

    labels = [
        display_label(flag)
        for flag in matrix.index
    ]

    if percentage:

        denominators = pd.Series(
            matrix.to_numpy().diagonal(),
            index=matrix.index
        )

        z = matrix.div(
            denominators,
            axis=0
        ).mul(100)

    else:

        z = matrix

    fig = go.Figure(
        go.Heatmap(
            x=labels,
            y=labels,
            z=z.to_numpy(),
            customdata=matrix.to_numpy(),
            colorscale=[
                [0, "#FAF8F2"],
                [0.5, "#A9B798"],
                [1, "#526846"]
            ],
            zmin=0,
            zmax=100 if percentage else None,
            texttemplate=(
                "%{z:.1f}%"
                if percentage
                else "%{z:,.0f}"
            ),
            colorbar=dict(
                title="Percent" if percentage
                else "Occurrences"
            ),
            hovertemplate=(
                "Row: %{y}<br>Column: %{x}"
                "<br>Shared occurrences: %{customdata:,}"
                "<br>Displayed value: %{z:.2f}"
                "<extra></extra>"
            )
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        tickangle=-30,
        automargin=True
    )

    caption = (
        "Percentage of occurrences carrying each row flag "
        "that also carry the column flag."
        if percentage
        else "Diagonal: individual flag frequencies. "
             "Off-diagonal: shared occurrences."
    )

    fig = apply_theme(
        fig,
        "Review flag co-occurrence",
        caption,
        height=700,
        metadata={
            "figure_type": "review_flag_cooccurrence",
            "percentage_mode": percentage,
            "matrix_size": len(matrix),
            "denominator": engine.total_occurrences
        }
    )

    fig.update_layout(
        margin=dict(l=80, r=80, t=85, b=220)
    )

    return fig


def architecture_qc_disposition_figure(engine):

    table = engine.architecture_qc_disposition()

    table["context"] = (
        table[
            "historical_parent_architecture_confidence"
        ]
        + " | QC: "
        + table["historical_alignment_qc"]
    )

    pivot = table.pivot_table(
        index="context",
        columns="annotation_disposition",
        values="occurrences",
        aggfunc="sum",
        fill_value=0
    ).reindex(
        columns=[SUPPORTED, REVIEW],
        fill_value=0
    )

    fig = go.Figure()

    for disposition in [SUPPORTED, REVIEW]:

        fig.add_trace(
            go.Bar(
                x=pivot[disposition].tolist(),
                y=[
                    display_label(x)
                    for x in pivot.index
                ],
                orientation="h",
                marker_color=DISPOSITION_COLORS[
                    disposition
                ],
                name=display_label(disposition),
                hovertemplate=(
                    "%{y}<br>Occurrences: %{x:,}"
                    "<extra>%{fullData.name}</extra>"
                )
            )
        )

    fig.update_layout(barmode="stack")

    fig.update_yaxes(automargin=True)

    fig.update_xaxes(
        title="Original A-domain occurrences",
        rangemode="tozero"
    )

    return apply_theme(
        fig,
        "Architecture confidence, alignment QC and disposition",
        "Alignment QC PASS alone does not establish functional support.",
        height=620,
        metadata={
            "figure_type": "architecture_qc_disposition",
            "total_occurrences":
                int(pivot.to_numpy().sum())
        }
    )


def sequence_context_figure(engine):

    table = engine.sequence_context_distribution()

    fig = go.Figure(
        go.Bar(
            x=table["records"].tolist(),
            y=[
                display_label(x)
                for x in table["category"]
            ],
            orientation="h",
            marker_color=[GREEN, GOLD],
            customdata=table[
                ["category", "percentage", "denominator"]
            ].to_numpy(),
            hovertemplate=(
                "%{y}<br>Unique sequences: %{x:,}"
                "<br>Percentage: %{customdata[1]:.4f}%"
                "<br>Denominator: %{customdata[2]:,}"
                "<extra></extra>"
            )
        )
    )

    fig.update_yaxes(
        autorange="reversed",
        automargin=True
    )

    fig.update_xaxes(
        title="Unique nonredundant sequences",
        rangemode="tozero"
    )

    return apply_theme(
        fig,
        "Nonredundant sequence family context",
        "Multiple historical family contexts do not prove "
        "biochemical multifunctionality.",
        height=440,
        metadata={
            "figure_type": "sequence_context",
            "total_sequences": engine.total_sequences
        }
    )


def comparator_information_figure(engine):

    return classification_figure(
        engine,
        field="comparator_information_status",
        unit="occurrence"
    )

