"""
AscoNRPS comparative architecture visualization.

Historical and refined computational evidence is displayed
on a shared amino acid coordinate scale.

Coordinate differences do not imply biological validation.
"""

import re
from collections import Counter
from html import escape

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from architecture_view_v1 import (
    DOMAIN_COLORS,
    OTHER_COLOR,
    assign_domain_lanes
)


COLORS = {
    **DOMAIN_COLORS,
    "CP": "#927351"
}

PATTERN = re.compile(
    r"^([^:;\s]+)\s*:\s*(\d+)\s*-\s*(\d+)$"
)


def parse_coordinates(value, protein_length):

    protein_length = int(protein_length)

    if not value or protein_length < 1:
        raise ValueError(
            "Missing coordinate architecture"
        )

    regions = []

    for token in str(value).split(";"):

        match = PATTERN.fullmatch(
            token.strip()
        )

        if match is None:

            raise ValueError(
                f"Unsupported coordinate token: {token}"
            )

        symbol, start, end = match.groups()

        start = int(start)
        end = int(end)

        if not 1 <= start <= end <= protein_length:

            raise ValueError(
                f"Invalid coordinates: {token}"
            )

        regions.append(
            (symbol, start, end)
        )

    return regions


def compare_coordinates(historical, refined):

    historical_counts = Counter(historical)
    refined_counts = Counter(refined)

    shared = historical_counts & refined_counts

    historical_only = (
        historical_counts - refined_counts
    )

    refined_only = (
        refined_counts - historical_counts
    )

    return {
        "shared": sum(shared.values()),
        "historical_only": sum(
            historical_only.values()
        ),
        "refined_only": sum(
            refined_only.values()
        ),
        "coordinates_identical": (
            historical_counts == refined_counts
        )
    }


def prepare_layer(
    regions,
    other_regions,
    protein_length,
    layer
):

    available = Counter(other_regions)
    records = []

    for i, region in enumerate(regions, 1):

        symbol, start, end = region

        identical = available[region] > 0

        if identical:
            available[region] -= 1

        records.append({
            "domain_id": f"{layer}_{i}",
            "refined_symbol": symbol,
            "start": start,
            "end": end,
            "domain_length_aa": end - start + 1,
            "exact_other_layer": identical
        })

    return assign_domain_lanes(
        records,
        protein_length
    )


def build_comparative_figure(
    historical_coordinates,
    refined_coordinates,
    protein_length
):

    protein_length = int(protein_length)

    historical = parse_coordinates(
        historical_coordinates,
        protein_length
    )

    refined = parse_coordinates(
        refined_coordinates,
        protein_length
    )

    comparison = compare_coordinates(
        historical,
        refined
    )

    historical_domains, historical_lanes = (
        prepare_layer(
            historical,
            refined,
            protein_length,
            "HISTORICAL"
        )
    )

    refined_domains, refined_lanes = (
        prepare_layer(
            refined,
            historical,
            protein_length,
            "REFINED"
        )
    )

    number_of_lanes = (
        historical_lanes + refined_lanes
    )

    fig = make_subplots(
        rows=2,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.16,
        row_heights=[
            historical_lanes / number_of_lanes,
            refined_lanes / number_of_lanes
        ],
        subplot_titles=(
            "Historical architecture",
            "Refined architecture"
        )
    )

    legend_seen = set()

    layers = [
        (
            1,
            "Historical",
            historical_domains,
            historical_lanes
        ),
        (
            2,
            "Refined",
            refined_domains,
            refined_lanes
        )
    ]

    for row, layer, domains, lanes in layers:

        for lane in range(lanes):

            fig.add_shape(
                type="line",
                x0=0.5,
                x1=protein_length + 0.5,
                y0=lane,
                y1=lane,
                line=dict(
                    color="#B9B9B0",
                    width=2
                ),
                layer="below",
                row=row,
                col=1
            )

        for domain in domains:

            symbol = domain["refined_symbol"]
            start = domain["start"]
            end = domain["end"]
            length = domain["plot_length"]

            identical = domain[
                "exact_other_layer"
            ]

            status = (
                "Exact region in both layers"
                if identical
                else "No exact counterpart in other layer"
            )

            border_color = (
                "#FFFFFF"
                if identical
                else "#B34736"
            )

            hover = (
                f"<b>{escape(symbol)}</b><br>"
                f"Evidence layer: {layer}<br>"
                f"Start: {start:,} aa<br>"
                f"End: {end:,} aa<br>"
                f"Length: {length:,} aa<br>"
                f"Comparison: {status}"
                "<extra></extra>"
            )

            fig.add_trace(
                go.Bar(
                    x=[length],
                    y=[domain["lane"]],
                    base=[start - 0.5],
                    orientation="h",
                    width=0.55,
                    name=symbol,
                    marker=dict(
                        color=COLORS.get(
                            symbol,
                            OTHER_COLOR
                        ),
                        line=dict(
                            color=border_color,
                            width=(
                                0.8 if identical
                                else 2.5
                            )
                        )
                    ),
                    text=[symbol],
                    textposition="inside",
                    insidetextanchor="middle",
                    textfont=dict(
                        color="white",
                        size=11
                    ),
                    hovertemplate=hover,
                    legendgroup=symbol,
                    showlegend=(
                        symbol not in legend_seen
                    )
                ),
                row=row,
                col=1
            )

            legend_seen.add(symbol)

        fig.update_yaxes(
            range=[lanes - 0.4, -0.6],
            visible=False,
            fixedrange=True,
            row=row,
            col=1
        )

        fig.update_xaxes(
            range=[
                0.5,
                protein_length + 0.5
            ],
            tickformat=",d",
            gridcolor="#E3E1D7",
            showgrid=True,
            zeroline=False,
            row=row,
            col=1
        )

    fig.update_xaxes(
        title_text="Protein amino acid coordinate",
        row=2,
        col=1
    )

    fig.update_layout(
        barmode="overlay",
        height=max(
            420,
            260 + 60 * number_of_lanes
        ),
        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",
        font=dict(
            color="#30243E",
            family="Arial",
            size=12
        ),
        margin=dict(
            l=25,
            r=25,
            t=95,
            b=60
        ),
        legend=dict(
            orientation="h",
            x=0,
            y=1.20
        ),
        hoverlabel=dict(
            bgcolor="#FFFFFF",
            font_color="#30243E"
        ),
        dragmode="zoom",
        uniformtext=dict(
            minsize=9,
            mode="hide"
        )
    )

    return fig, comparison
