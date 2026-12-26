"""
AscoNRPS Step 18-F5-D1

Integrated functional-evolutionary visualization engine.

All scientific data are retrieved through the validated
IntegratedEvidenceEngine.

No database writes or classification changes.
"""

import pandas as pd
import plotly.graph_objects as go


BACKGROUND = "#FAF8F2"
TEXT = "#30243E"
GREEN = "#526846"
GOLD = "#C5A05B"
GRAY = "#B9B9B2"
PURPLE = "#807399"

COLORSCALE = [
    [0.00, "#FAF8F2"],
    [0.20, "#E2E9D7"],
    [0.40, "#BACDA6"],
    [0.60, "#8FA87A"],
    [0.80, "#526846"],
    [1.00, "#30452E"]
]

PALETTE = [
    "#526846",
    "#807399",
    "#B78949",
    "#537C9C",
    "#559B91",
    "#AA657F",
    "#B9A34D",
    "#819F63",
    "#BB8166",
    "#777777",
    "#698F9E",
    "#A39B85",
    "#736B87",
    "#4E7772",
    "#8B7555"
]

FAMILY_COLORS = {
    "NRPS_CANDIDATE": "#526846",
    "AAR_LIKE_CANDIDATE": "#537C9C",
    "NRPS_LIKE_CANDIDATE": "#807399",
    "PKS_NRPS_HYBRID_CANDIDATE": "#B78949",
    "NRPS_PKS_HYBRID_CANDIDATE": "#559B91",
    "PARTIAL_NRPS_REVIEW": "#AA657F",
    "MIXED_PKS_A_REVIEW": "#B9A34D",
    "COMPLEX_HYBRID_REVIEW": "#777777"
}

SUBFAMILY_COLORS = {
    "SF00": "#B9B9B2",
    "SF01": "#537C9C",
    "SF02": "#AA657F",
    "SF03": "#559B91",
    "SF04": "#B78949",
    "SF05": "#807399",
    "SF06": "#BB8166",
    "SF07": "#698F9E",
    "SF08": "#819F63",
    "SF09": "#526846",
    "SF10": "#8B7555"
}

FIELD_LABELS = {
    "reported_family":
        "Historical functional family",
    "historical_domain_family":
        "Historical domain family",
    "historical_parent_family":
        "Historical parent family",
    "sequence_provisional_subfamily":
        "Provisional evolutionary subfamily",
    "nearest_historical_label":
        "Nearest historical label",
    "representative_database_candidate":
        "Conservative database candidate",
    "representative_placement_candidate":
        "Phylogenetic placement candidate",
    "representative_release_evidence_tier":
        "Evolutionary evidence tier",
    "representative_reference_readiness":
        "Reference readiness",
    "annotation_disposition":
        "Functional annotation disposition",
    "historical_alignment_qc":
        "Historical alignment QC",
    "fungal_class":
        "Fungal class",
    "species":
        "Species",
    "tree_c_evidence_available":
        "Tree C evidence",
    "three_tree_evidence_available":
        "Three-tree evidence record",
    "three_tree_concordance_tier":
        "Three-tree concordance tier"
}

CATEGORY_LABELS = {
    "NRPS_CANDIDATE":
        "NRPS candidate",
    "AAR_LIKE_CANDIDATE":
        "AAR-like candidate",
    "NRPS_LIKE_CANDIDATE":
        "NRPS-like candidate",
    "PKS_NRPS_HYBRID_CANDIDATE":
        "PKS–NRPS hybrid candidate",
    "NRPS_PKS_HYBRID_CANDIDATE":
        "NRPS–PKS hybrid candidate",
    "PARTIAL_NRPS_REVIEW":
        "Partial NRPS — review",
    "MIXED_PKS_A_REVIEW":
        "Mixed PKS-A — review",
    "COMPLEX_HYBRID_REVIEW":
        "Complex hybrid — review",
    "ARCHITECTURE_SUPPORTED_PROVISIONAL_PREDICTION":
        "Architecture-supported provisional prediction",
    "PROVISIONAL_PREDICTION_REVIEW_REQUIRED":
        "Provisional prediction — review required",
    "SF00":
        "SF00 — unresolved",
    "READY_FOR_PROVISIONAL_SCORING":
        "Ready for provisional scoring",
    "COMPARATOR_OR_UNRESOLVED":
        "Comparator or unresolved",
    "ADDITIONAL_PHYLOGENETIC_REVIEW":
        "Additional phylogenetic review",
    "CALIBRATION_LIMITED":
        "Calibration limited",
    "NOT_ASSESSED":
        "Not assessed"
}

UNIT_LABELS = {
    "occurrence": "A-domain occurrences",
    "sequence_membership":
        "Nonredundant sequence-category memberships",
    "unique_sequence":
        "Unique nonredundant sequences"
}


def require(condition, message):

    if not condition:

        raise RuntimeError(message)


def field_label(field):

    return FIELD_LABELS.get(
        field,
        field.replace("_", " ").capitalize()
    )


def category_label(value):

    value = str(value)

    return CATEGORY_LABELS.get(
        value,
        value
    )


def category_color(value, index=0):

    value = str(value)

    if value in FAMILY_COLORS:

        return FAMILY_COLORS[value]

    if value in SUBFAMILY_COLORS:

        return SUBFAMILY_COLORS[value]

    return PALETTE[index % len(PALETTE)]


def rgba(hex_color, alpha=0.32):

    value = hex_color.lstrip("#")

    r, g, b = (
        int(value[i:i + 2], 16)
        for i in (0, 2, 4)
    )

    return f"rgba({r},{g},{b},{alpha})"


def natural_category_order(labels):

    def key(value):

        value = str(value)

        if value.startswith("SF") and value[2:].isdigit():

            return (0, int(value[2:]), "")

        if value.startswith("E") and value[1:].isdigit():

            return (1, int(value[1:]), "")

        if value.startswith("T") and value[1:].isdigit():

            return (2, int(value[1:]), "")

        return (3, 0, value)

    return sorted(labels, key=key)


def base_layout(fig, title, height=650):

    fig.update_layout(
        title=dict(
            text=title,
            x=0.02
        ),
        paper_bgcolor=BACKGROUND,
        plot_bgcolor=BACKGROUND,
        font=dict(
            family="Arial",
            size=13,
            color=TEXT
        ),
        height=height,
        margin=dict(
            l=35,
            r=35,
            t=85,
            b=45
        )
    )

    return fig


def empty_figure(title, reason="No matching records"):

    fig = go.Figure()

    fig.add_annotation(
        text=reason,
        x=0.5,
        y=0.5,
        xref="paper",
        yref="paper",
        showarrow=False,
        font=dict(size=18, color=GREEN)
    )

    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)

    base_layout(fig, title, height=380)

    fig.update_layout(
        meta={"status": "EMPTY"}
    )

    return fig


def prepare_association(
    engine,
    row_field,
    column_field,
    unit="occurrence",
    identifier=None,
    filters=None,
    review_flag=None
):

    require(
        row_field != column_field,
        "Association fields must be different."
    )

    require(
        unit in ("occurrence", "sequence_membership"),
        "Unsupported association counting unit."
    )

    counts, percentages, meta = engine.association(
        row_field=row_field,
        column_field=column_field,
        unit=unit,
        identifier=identifier,
        filters=filters,
        review_flag=review_flag
    )

    if counts.empty:

        return counts, percentages, meta

    ordered_rows = counts.sum(axis=1).sort_values(
        ascending=False,
        kind="stable"
    ).index.tolist()

    ordered_columns = natural_category_order(
        counts.columns.tolist()
    )

    counts = counts.reindex(
        index=ordered_rows,
        columns=ordered_columns
    )

    percentages = percentages.reindex(
        index=ordered_rows,
        columns=ordered_columns
    )

    require(
        counts.shape == percentages.shape,
        "Count/percentage matrix mismatch."
    )

    require(
        not counts.isna().any().any(),
        "Unexpected missing association count."
    )

    require(
        (counts >= 0).all().all(),
        "Negative association count."
    )

    require(
        not percentages.isna().any().any(),
        "Unexpected missing percentage."
    )

    require(
        (
            (percentages >= 0) &
            (percentages <= 100.00000001)
        ).all().all(),
        "Association percentage outside range."
    )

    return counts, percentages, meta


def association_heatmap(
    engine,
    row_field="reported_family",
    column_field="sequence_provisional_subfamily",
    unit="occurrence",
    mode="count",
    identifier=None,
    filters=None,
    review_flag=None
):

    require(
        mode in ("count", "percentage"),
        "Unsupported heatmap display mode."
    )

    counts, percentages, source_meta = (
        prepare_association(
            engine,
            row_field,
            column_field,
            unit,
            identifier,
            filters,
            review_flag
        )
    )

    title = (
        f"{field_label(row_field)}"
        f" versus {field_label(column_field)}"
    )

    if counts.empty:

        return empty_figure(title)

    if mode == "count":

        values = counts

        display_text = [
            [f"{int(v):,}" for v in row]
            for row in values.to_numpy()
        ]

        colorbar_title = "Count"

        maximum = max(
            1,
            int(counts.to_numpy().max())
        )

    else:

        values = percentages

        display_text = [
            [f"{float(v):.1f}%" for v in row]
            for row in values.to_numpy()
        ]

        colorbar_title = "Within row (%)"
        maximum = 100

    customdata = [
        [
            [
                int(counts.iloc[i, j]),
                float(percentages.iloc[i, j])
            ]
            for j in range(counts.shape[1])
        ]
        for i in range(counts.shape[0])
    ]

    x_labels = [
        category_label(v)
        for v in counts.columns
    ]

    y_labels = [
        category_label(v)
        for v in counts.index
    ]

    fig = go.Figure(
        go.Heatmap(
            z=values.to_numpy().tolist(),
            x=x_labels,
            y=y_labels,
            text=display_text,
            texttemplate="%{text}",
            customdata=customdata,
            colorscale=COLORSCALE,
            zmin=0,
            zmax=maximum,
            xgap=2,
            ygap=2,
            colorbar=dict(
                title=colorbar_title
            ),
            hovertemplate=(
                "%{y}<br>"
                "%{x}<br>"
                "Count: %{customdata[0]:,}<br>"
                "Within-row percentage: "
                "%{customdata[1]:.4f}%"
                "<extra></extra>"
            )
        )
    )

    # Adaptive cell text contrast for legibility.

    fig.data[0].texttemplate = None

    for i, row in enumerate(values.to_numpy()):

        for j, value in enumerate(row):

            color = (
                "#FFFFFF"
                if float(value) / maximum >= 0.65
                else TEXT
            )

            fig.add_annotation(
                x=x_labels[j],
                y=y_labels[i],
                text=display_text[i][j],
                showarrow=False,
                font=dict(
                    size=12,
                    color=color
                )
            )

    base_layout(
        fig,
        title,
        height=max(580, 45 * len(y_labels) + 220)
    )

    fig.update_xaxes(
        title=field_label(column_field),
        tickangle=-25,
        automargin=True
    )

    fig.update_yaxes(
        title=field_label(row_field),
        autorange="reversed",
        automargin=True
    )

    fig.update_layout(
        meta={
            "status": "AVAILABLE",
            "mode": mode,
            "counting_unit": unit,
            "row_field": row_field,
            "column_field": column_field,
            "row_categories": [
                str(v) for v in counts.index
            ],
            "column_categories": [
                str(v) for v in counts.columns
            ],
            "matrix_total": int(
                counts.to_numpy().sum()
            ),
            "matching_occurrences": int(
                source_meta["matching_occurrences"]
            ),
            "unique_sequences": int(
                source_meta["unique_sequences"]
            ),
            "potentially_nonexclusive":
                unit == "sequence_membership"
        }
    )

    return fig


def association_sankey(
    engine,
    row_field="reported_family",
    column_field="sequence_provisional_subfamily",
    unit="occurrence",
    identifier=None,
    filters=None,
    review_flag=None
):

    counts, percentages, source_meta = (
        prepare_association(
            engine,
            row_field,
            column_field,
            unit,
            identifier,
            filters,
            review_flag
        )
    )

    title = (
        f"{field_label(row_field)}"
        f" ↔ {field_label(column_field)}"
    )

    if counts.empty:

        return empty_figure(title)

    rows = counts.index.tolist()
    columns = counts.columns.tolist()

    # Separate node namespaces prevent collisions
    # when both fields contain the same labels.

    labels = [
        f"{category_label(v)} ({int(counts.loc[v].sum()):,})"
        for v in rows
    ]

    labels += [
        f"{category_label(v)} ({int(counts[v].sum()):,})"
        for v in columns
    ]

    row_colors = [
        category_color(v, i)
        for i, v in enumerate(rows)
    ]

    column_colors = [
        category_color(v, i)
        for i, v in enumerate(columns)
    ]

    sources = []
    targets = []
    values = []
    link_colors = []
    customdata = []

    for i, row in enumerate(rows):

        for j, column in enumerate(columns):

            count = int(counts.loc[row, column])

            if count == 0:

                continue

            sources.append(i)

            targets.append(
                len(rows) + j
            )

            values.append(count)

            link_colors.append(
                rgba(row_colors[i])
            )

            customdata.append([
                str(row),
                str(column),
                float(
                    percentages.loc[row, column]
                )
            ])

    trace = go.Sankey(
        arrangement="snap",
        node=dict(
            label=labels,
            color=row_colors + column_colors,
            pad=20,
            thickness=20,
            line=dict(
                color=BACKGROUND,
                width=0.5
            )
        ),
        link=dict(
            source=sources,
            target=targets,
            value=values,
            color=link_colors,
            customdata=customdata,
            hovertemplate=(
                "%{customdata[0]} → "
                "%{customdata[1]}<br>"
                "Count: %{value:,}<br>"
                "Within-source percentage: "
                "%{customdata[2]:.4f}%"
                "<extra></extra>"
            )
        )
    )

    fig = go.Figure(trace)

    base_layout(
        fig,
        title,
        height=max(
            650,
            50 * max(len(rows), len(columns)) + 150
        )
    )

    fig.update_layout(
        meta={
            "status": "AVAILABLE",
            "counting_unit": unit,
            "row_field": row_field,
            "column_field": column_field,
            "row_categories": [
                str(v) for v in rows
            ],
            "column_categories": [
                str(v) for v in columns
            ],
            "link_total": int(sum(values)),
            "nonzero_links": len(values),
            "matching_occurrences": int(
                source_meta["matching_occurrences"]
            ),
            "unique_sequences": int(
                source_meta["unique_sequences"]
            ),
            "potentially_nonexclusive":
                unit == "sequence_membership",
            "interpretation":
                "Categorical association, not evolutionary flow"
        }
    )

    return fig


def phylogenetic_coverage_figure(
    engine,
    unit="unique_sequence",
    mode="count",
    identifier=None,
    filters=None,
    review_flag=None
):

    require(
        unit in ("occurrence", "unique_sequence"),
        "Unsupported coverage counting unit."
    )

    require(
        mode in ("count", "percentage"),
        "Unsupported coverage display mode."
    )

    coverage = engine.evolutionary_coverage(
        identifier=identifier,
        filters=filters,
        review_flag=review_flag
    )

    title = "Phylogenetic evidence availability"

    data = coverage.loc[
        coverage["counting_unit"] == unit
    ].copy()

    if data.empty or data["records"].sum() == 0:

        return empty_figure(title)

    fields = [
        "tree_c_evidence_available",
        "three_tree_evidence_available"
    ]

    labels = [
        field_label(f)
        for f in fields
    ]

    statuses = data["status"].astype(str).unique()

    status_order = [
        s for s in ("YES", "NO")
        if s in statuses
    ]

    status_order += sorted(
        s for s in statuses
        if s not in status_order
    )

    fig = go.Figure()

    for status in status_order:

        counts = []
        percentages = []
        denominators = []

        for field in fields:

            group = data.loc[
                data["evidence_field"] == field
            ]

            matched = group.loc[
                group["status"].astype(str) == status
            ]

            require(
                len(matched) <= 1,
                "Duplicate coverage category."
            )

            count = (
                int(matched["records"].iloc[0])
                if len(matched)
                else 0
            )

            percent = (
                float(matched["percentage"].iloc[0])
                if len(matched)
                else 0.0
            )

            denominator = (
                int(group["denominator"].iloc[0])
                if len(group)
                else 0
            )

            counts.append(count)
            percentages.append(percent)
            denominators.append(denominator)

        values = (
            percentages
            if mode == "percentage"
            else counts
        )

        color = {
            "YES": GREEN,
            "NO": GRAY
        }.get(status, GOLD)

        status_label = {
            "YES": "Available",
            "NO": "Not available"
        }.get(status, status)

        fig.add_trace(
            go.Bar(
                name=status_label,
                x=labels,
                y=values,
                marker_color=color,
                text=[
                    (
                        f"{v:.2f}%"
                        if mode == "percentage"
                        else f"{int(v):,}"
                    )
                    for v in values
                ],
                textposition="auto",
                customdata=list(
                    zip(
                        counts,
                        percentages,
                        denominators
                    )
                ),
                hovertemplate=(
                    "%{x}<br>"
                    "Records: %{customdata[0]:,}<br>"
                    "Percentage: %{customdata[1]:.4f}%<br>"
                    "Denominator: %{customdata[2]:,}"
                    "<extra></extra>"
                )
            )
        )

    base_layout(fig, title, height=500)

    fig.update_layout(
        barmode="stack",
        legend=dict(
            orientation="h",
            y=1.04
        ),
        meta={
            "status": "AVAILABLE",
            "counting_unit": unit,
            "mode": mode,
            "evidence_fields": fields,
            "interpretation":
                "Availability is not validation or concordance."
        }
    )

    fig.update_yaxes(
        title=(
            "Percentage"
            if mode == "percentage"
            else UNIT_LABELS[unit]
        ),
        range=(
            [0, 100]
            if mode == "percentage"
            else None
        ),
        ticksuffix=(
            "%"
            if mode == "percentage"
            else None
        )
    )

    return fig
