"""
AscoNRPS putative A-PCP unit visualization engine.

Visualizes existing recorded associations.
Does not infer new biosynthetic modules.
"""

from html import escape

import plotly.graph_objects as go


A_COLOR = "#597D43"
PCP_COLOR = "#A45D7B"


def validate_unit(unit, protein_length):

    protein_length = int(protein_length)

    a_start = int(unit["a_start"])
    a_end = int(unit["a_end"])

    pcp_start = int(unit["pcp_start"])
    pcp_end = int(unit["pcp_end"])

    if not 1 <= a_start <= a_end <= protein_length:

        raise ValueError(
            "Invalid A-domain coordinates: "
            + str(unit["refined_unit_id"])
        )

    if not 1 <= pcp_start <= pcp_end <= protein_length:

        raise ValueError(
            "Invalid PCP-domain coordinates: "
            + str(unit["refined_unit_id"])
        )

    return {
        "a_start": a_start,
        "a_end": a_end,
        "pcp_start": pcp_start,
        "pcp_end": pcp_end
    }


def clean(value):

    if value is None:
        return "Not recorded"

    return escape(str(value))


def build_putative_unit_figure(
    unit_records,
    protein_length
):

    protein_length = int(protein_length)

    if protein_length < 1:
        raise ValueError("Invalid protein length")

    units = sorted(
        unit_records,
        key=lambda x: (
            int(x["a_start"]),
            int(x["pcp_start"]),
            str(x["refined_unit_id"])
        )
    )

    fig = go.Figure()

    for i, unit in enumerate(units):

        coordinates = validate_unit(
            unit,
            protein_length
        )

        a_start = coordinates["a_start"]
        a_end = coordinates["a_end"]

        pcp_start = coordinates["pcp_start"]
        pcp_end = coordinates["pcp_end"]

        overlap = (
            a_start <= pcp_end
            and pcp_start <= a_end
        )

        a_y = i - 0.15 if overlap else i
        pcp_y = i + 0.15 if overlap else i

        width = 0.24 if overlap else 0.50

        fig.add_shape(
            type="line",
            x0=0.5,
            x1=protein_length + 0.5,
            y0=i,
            y1=i,
            line=dict(
                color="#D1D2C9",
                width=1
            ),
            layer="below"
        )

        fig.add_shape(
            type="line",
            x0=a_end + 0.5,
            x1=pcp_start - 0.5,
            y0=a_y,
            y1=pcp_y,
            line=dict(
                color="#526846",
                width=2,
                dash="dot"
            ),
            layer="below"
        )

        shared_hover = (
            f'Unit ID: {clean(unit["refined_unit_id"])}<br>'
            f'Confidence: {clean(unit.get("unit_confidence"))}<br>'
            f'Pair origin: {clean(unit.get("pair_origin"))}<br>'
            f'Recorded gap: {clean(unit.get("gap_aa"))} aa<br>'
            f'CAL regions skipped: '
            f'{clean(unit.get("skipped_cal_regions"))}<br>'
            f'Review flags: '
            f'{clean(unit.get("unit_review_flags"))}<br>'
            f'Link status: {clean(unit.get("link_status"))}<br>'
            f'Functional validation: '
            f'{clean(unit.get("functional_validation"))}'
        )

        domains = [
            (
                "A",
                a_start,
                a_end,
                a_y,
                A_COLOR,
                unit.get("a_core_domain_id")
            ),
            (
                "PCP",
                pcp_start,
                pcp_end,
                pcp_y,
                PCP_COLOR,
                unit.get("pcp_core_domain_id")
            )
        ]

        for symbol, start, end, y, color, core_id in domains:

            length = end - start + 1

            hover = (
                f"<b>{symbol} domain</b><br>"
                f"Core-domain ID: {clean(core_id)}<br>"
                f"Start: {start:,} aa<br>"
                f"End: {end:,} aa<br>"
                f"Length: {length:,} aa<br>"
                + shared_hover
                + "<extra></extra>"
            )

            fig.add_trace(
                go.Bar(
                    x=[length],
                    y=[y],
                    base=[start - 0.5],
                    orientation="h",
                    width=width,
                    name=symbol,
                    marker=dict(
                        color=color,
                        line=dict(
                            color="white",
                            width=0.8
                        )
                    ),
                    text=[symbol],
                    textposition="inside",
                    textfont=dict(
                        color="white",
                        size=11
                    ),
                    hovertemplate=hover,
                    legendgroup=symbol,
                    showlegend=(i == 0)
                )
            )

    fig.update_layout(
        barmode="overlay",
        height=max(
            280,
            150 + 48 * len(units)
        ),
        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",
        font=dict(
            color="#30243E",
            family="Arial",
            size=12
        ),
        margin=dict(
            l=95,
            r=20,
            t=45,
            b=65
        ),
        legend=dict(
            orientation="h",
            x=0,
            y=1.08
        ),
        dragmode="zoom",
        uniformtext=dict(
            minsize=9,
            mode="hide"
        ),
        hoverlabel=dict(
            bgcolor="#FFFFFF",
            font_color="#30243E"
        )
    )

    fig.update_xaxes(
        title="Protein amino acid coordinate",
        range=[
            0.5,
            protein_length + 0.5
        ],
        tickformat=",d",
        gridcolor="#E3E1D7",
        zeroline=False
    )

    fig.update_yaxes(
        tickmode="array",
        tickvals=list(range(len(units))),
        ticktext=[
            f"Putative U{i+1}"
            for i in range(len(units))
        ],
        range=[
            max(len(units) - 0.4, 0.6),
            -0.6
        ],
        fixedrange=True
    )

    return fig
