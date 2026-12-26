"""
AscoNRPS interactive phylogenetic placement viewer.

Preserves stored LWR evidence while displaying
validated numerical values on a common 0–1 scale.
"""

import pandas as pd
import plotly.graph_objects as go

from evolutionary_query_v1 import (
    prepare_placement_display
)


TREE_COLORS = {
    "Tree A": "#8876A0",
    "Tree B": "#526846",
    "Tree C": "#BF8546"
}


def build_placement_figure(record):

    display = prepare_placement_display(record)

    identifier = str(
        record["nonredundant_a_id"]
    )

    fig = go.Figure()

    positions = {
        "Tree A": 2,
        "Tree B": 1,
        "Tree C": 0
    }

    for row in display.to_dict("records"):

        tree = row["tree"]
        y = positions[tree]
        color = TREE_COLORS[tree]

        score = row["display_lwr"]
        label = row["internal_subfamily"]
        status = row["numerical_status"]

        if score is None or pd.isna(score):

            message = (
                "LWR not available"
                if status == "MISSING"
                else "LWR excluded from numerical display"
            )

            fig.add_annotation(
                x=0.50,
                y=y,
                xref="x",
                yref="y",
                text=message,
                showarrow=False,
                font={
                    "size": 12,
                    "color": "#807B76"
                }
            )

            continue

        score = float(score)

        if not 0.0 <= score <= 1.0:

            raise ValueError(
                "Invalid placement display score."
            )

        if label is None or pd.isna(label):

            label = "Not reported"

        fig.add_trace(
            go.Scatter(
                x=[0.0, score],
                y=[y, y],
                mode="lines",
                line={
                    "color": color,
                    "width": 13
                },
                opacity=0.65,
                hoverinfo="skip",
                showlegend=False
            )
        )

        fig.add_trace(
            go.Scatter(
                x=[score],
                y=[y],
                name=tree,
                mode="markers",
                marker={
                    "size": 12,
                    "color": color,
                    "line": {
                        "color": "#FAF8F2",
                        "width": 1
                    }
                },
                customdata=[[
                    str(label),
                    row["raw_lwr"],
                    status
                ]],
                hovertemplate=(
                    "<b>" + tree + "</b><br>"
                    "Internal subfamily: "
                    "%{customdata[0]}<br>"
                    "Original view LWR: "
                    "%{customdata[1]}<br>"
                    "Display LWR: %{x:.6f}<br>"
                    "Numerical status: "
                    "%{customdata[2]}"
                    "<extra></extra>"
                ),
                cliponaxis=False,
                showlegend=False
            )
        )

    fig.update_layout(
        title={
            "text": identifier,
            "font": {
                "size": 18,
                "color": "#30243E"
            },
            "x": 0.02
        },

        height=310,

        margin={
            "l": 100,
            "r": 35,
            "t": 55,
            "b": 55
        },

        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",

        font={
            "color": "#30243E",
            "size": 12
        },

        xaxis={
            "title": (
                "Internal likelihood weight ratio"
            ),
            "range": [0, 1],
            "tickvals": [
                0, 0.25, 0.5, 0.75, 1
            ],
            "tickformat": ".2f",
            "showgrid": True,
            "gridcolor": "#DEDCD4",
            "zeroline": False,
            "fixedrange": False
        },

        yaxis={
            "range": [-0.5, 2.5],
            "tickvals": [2, 1, 0],
            "ticktext": [
                "Tree A",
                "Tree B",
                "Tree C"
            ],
            "showgrid": False,
            "zeroline": False,
            "fixedrange": True
        },

        hovermode="closest",
        dragmode="zoom"
    )

    return fig, display
