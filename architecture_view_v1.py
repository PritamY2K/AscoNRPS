"""
AscoNRPS interactive protein architecture viewer.

Displays existing computational domain evidence.
Does not generate or modify biological annotations.
"""

from html import escape

import plotly.graph_objects as go


DOMAIN_COLORS = {
    "A": "#597D43",
    "C": "#54799C",
    "PCP": "#A45D7B",
    "CAL": "#B49A46",
    "KS": "#806BA0",
    "AT": "#BF854B",
    "ACP": "#4D9593",
    "TE": "#B65C50",
    "E": "#7766B5",
    "MT": "#438B79",
    "R": "#975F43",
    "KR": "#548AA5",
    "DH": "#AA794D",
    "ER": "#687F94",
    "TD": "#916B83"
}

OTHER_COLOR = "#747B83"


def clean_text(value):
    if value is None:
        return "Not recorded"

    return escape(str(value))


def assign_domain_lanes(records, protein_length):

    protein_length = int(protein_length)

    if protein_length < 1:
        raise ValueError("Invalid protein length")

    normalized = []

    for record in records:

        row = dict(record)

        start = int(row["start"])
        end = int(row["end"])

        if not 1 <= start <= end <= protein_length:
            raise ValueError(
                "Invalid domain coordinates: "
                f'{row["domain_id"]} '
                f"{start}-{end}"
            )

        expected_length = end - start + 1

        if int(row["domain_length_aa"]) != expected_length:
            raise ValueError(
                "Domain length mismatch: "
                f'{row["domain_id"]}'
            )

        row["start"] = start
        row["end"] = end
        row["plot_length"] = expected_length

        normalized.append(row)

    normalized.sort(
        key=lambda x: (
            x["start"],
            x["end"],
            str(x["domain_id"])
        )
    )

    lane_ends = []

    for row in normalized:

        for lane, previous_end in enumerate(lane_ends):

            if row["start"] > previous_end:

                row["lane"] = lane
                lane_ends[lane] = row["end"]
                break

        else:

            row["lane"] = len(lane_ends)
            lane_ends.append(row["end"])

    return normalized, len(lane_ends)


def build_architecture_figure(
    records,
    protein_length
):

    protein_length = int(protein_length)

    domains, number_of_lanes = assign_domain_lanes(
        records,
        protein_length
    )

    fig = go.Figure()

    for lane in range(number_of_lanes):

        fig.add_shape(
            type="line",
            x0=0.5,
            x1=protein_length + 0.5,
            y0=lane,
            y1=lane,
            line=dict(
                color="#B9B9B0",
                width=3
            ),
            layer="below"
        )

    legend_seen = set()

    for domain in domains:

        symbol = str(
            domain["refined_symbol"]
        ).strip()

        if not symbol:
            symbol = "Other"

        color = DOMAIN_COLORS.get(
            symbol,
            OTHER_COLOR
        )

        start = domain["start"]
        end = domain["end"]
        length = domain["plot_length"]

        hover = (
            f"<b>{clean_text(symbol)}</b><br>"
            f"Domain ID: "
            f'{clean_text(domain["domain_id"])}<br>'
            f"Start: {start:,} aa<br>"
            f"End: {end:,} aa<br>"
            f"Length: {length:,} aa<br>"
            f"Domain group: "
            f'{clean_text(domain.get("domain_group"))}<br>'
            f"Supporting profiles: "
            f'{clean_text(domain.get("supporting_profiles"))}<br>'
            f"HMM coverage (%): "
            f'{clean_text(domain.get("representative_hmm_coverage_pct"))}<br>'
            f"Region origin: "
            f'{clean_text(domain.get("region_origin"))}<br>'
            f"Review flags: "
            f'{clean_text(domain.get("review_flags"))}'
        )

        fig.add_trace(
            go.Bar(
                x=[length],
                y=[domain["lane"]],
                base=[start - 0.5],
                orientation="h",
                width=0.60,
                name=symbol,
                marker=dict(
                    color=color,
                    line=dict(
                        color="#FFFFFF",
                        width=0.8
                    )
                ),
                text=[
                    symbol
                    if length / protein_length >= 0.025
                    else ""
                ],
                textposition="inside",
                insidetextanchor="middle",
                textfont=dict(
                    color="white",
                    size=12
                ),
                hovertemplate=hover + "<extra></extra>",
                legendgroup=symbol,
                showlegend=symbol not in legend_seen
            )
        )

        legend_seen.add(symbol)

    fig.update_layout(
        barmode="overlay",
        height=max(
            270,
            185 + number_of_lanes * 65
        ),
        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",
        font=dict(
            color="#30243E",
            family="Arial",
            size=12
        ),
        margin=dict(
            l=15,
            r=15,
            t=20,
            b=60
        ),
        hoverlabel=dict(
            bgcolor="#FFFFFF",
            font_color="#30243E"
        ),
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.03,
            xanchor="left",
            x=0
        ),
        dragmode="zoom"
    )

    fig.update_xaxes(
        title="Protein amino acid coordinate",
        range=[0.5, protein_length + 0.5],
        tickformat=",d",
        showgrid=True,
        gridcolor="#E3E1D7",
        zeroline=False
    )

    fig.update_yaxes(
        visible=False,
        range=[
            max(number_of_lanes - 0.4, 0.6),
            -0.6
        ],
        fixedrange=True
    )

    return fig
