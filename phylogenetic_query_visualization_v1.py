from collections import Counter
import math

import plotly.graph_objects as go

from phylogenetic_tree_geometry_v1 import (
    TREES,
    require,
    make_reference_figure
)

from phylogenetic_query_placement_v1 import (
    fetch_query_placements,
    reference_geometry
)


BEST_COLOR = "#D05249"
ALTERNATIVE_COLOR = "#D6A047"


# ----------------------------------------------------
# Select placement records for display
# ----------------------------------------------------

def select_placements(
    result,
    top_n=5,
    minimum_lwr=0.0
):

    require(
        top_n is None
        or (
            isinstance(top_n, int)
            and top_n >= 1
        ),
        "Invalid placement display limit"
    )

    require(
        0.0 <= minimum_lwr <= 1.0,
        "Invalid minimum LWR"
    )

    eligible = [
        p for p in result["placements"]
        if p["lwr"] >= minimum_lwr
    ]

    eligible.sort(
        key=lambda p: (
            -p["lwr"],
            p["edge_id"]
        )
    )

    if top_n is None or len(eligible) <= top_n:

        selected = eligible

    else:

        # Include all ties at the display cutoff.

        cutoff = eligible[top_n - 1]["lwr"]

        selected = [
            p for p in eligible
            if p["lwr"] >= cutoff
        ]

    drawable = [
        p for p in selected
        if p["geometry_status"]
        != "OUTSIDE_REFERENCE_EDGE"
    ]

    unavailable = [
        p for p in selected
        if p["geometry_status"]
        == "OUTSIDE_REFERENCE_EDGE"
    ]

    return selected, drawable, unavailable


# ----------------------------------------------------
# Add actual attachment markers to the reference tree
# ----------------------------------------------------

def add_placement_trace(
    fig,
    query_id,
    placements,
    layout,
    name,
    color,
    symbol
):

    if not placements:
        return

    coordinate_key = (
        "rectangular_coordinates"
        if layout == "Rectangular"
        else "circular_coordinates"
    )

    coordinates = [
        p[coordinate_key]
        for p in placements
    ]

    require(
        all(c is not None for c in coordinates),
        "Missing attachment coordinate"
    )

    customdata = []

    for p in placements:

        customdata.append([
            query_id,
            p["tree_id"],
            p["edge_id"],
            p["source_row"]["like_weight_ratio"],
            p["source_row"]["likelihood"],
            p["historical_subfamily"],
            p["edge_category"],
            p["raw_distal_length"],
            p["raw_pendant_length"],
            p["reference_branch_length"],
            p["geometry_status"]
        ])

    fig.add_trace(go.Scatter(
        x=[c[0] for c in coordinates],
        y=[c[1] for c in coordinates],

        mode="markers",

        marker=dict(
            color=color,
            symbol=symbol,

            # Weight-dependent display size.
            # Minimum size retains visibility
            # of low-LWR alternatives.

            size=[
                7 + 13 * math.sqrt(p["lwr"])
                for p in placements
            ],

            opacity=0.9,

            line=dict(
                color="#FFFFFF",
                width=1.2
            )
        ),

        name=name,

        customdata=customdata,

        hovertemplate=(
            "<b>%{customdata[0]}</b>"
            "<br>Reference: %{customdata[1]}"
            "<br>Placement edge: %{customdata[2]}"
            "<br>Individual LWR: %{customdata[3]}"
            "<br>Log likelihood: %{customdata[4]}"
            "<br>Historical group: %{customdata[5]}"
            "<br>Edge category: %{customdata[6]}"
            "<br>Distal length: %{customdata[7]}"
            "<br>Pendant length: %{customdata[8]}"
            "<br>Reference branch: %{customdata[9]}"
            "<br>Geometry: %{customdata[10]}"
            "<extra></extra>"
        )
    ))


# ----------------------------------------------------
# Construct complete query placement figure
# ----------------------------------------------------

def make_query_figure(
    query_id,
    tree_id,
    layout="Circular",
    top_n=5,
    minimum_lwr=0.0,
    show_labels=False
):

    require(
        tree_id in TREES,
        f"Unknown reference tree: {tree_id}"
    )

    require(
        layout in (
            "Rectangular",
            "Circular"
        ),
        f"Unknown tree layout: {layout}"
    )

    geometry = reference_geometry(tree_id)

    fig = make_reference_figure(
        geometry,
        layout=layout,
        show_labels=show_labels
    )

    result = fetch_query_placements(
        query_id,
        tree_id
    )

    selected, drawable, unavailable = (
        select_placements(
            result,
            top_n=top_n,
            minimum_lwr=minimum_lwr
        )
    )

    best_edge_ids = set(
        result.get("best_edge_ids", [])
    )

    best = [
        p for p in drawable
        if p["edge_id"] in best_edge_ids
    ]

    alternatives = [
        p for p in drawable
        if p["edge_id"] not in best_edge_ids
    ]

    # Alternatives first, then highest-weight
    # placements, so the best marker is on top.

    add_placement_trace(
        fig,
        query_id,
        alternatives,
        layout,
        "Alternative query placements",
        ALTERNATIVE_COLOR,
        "circle"
    )

    add_placement_trace(
        fig,
        query_id,
        best,
        layout,
        "Highest-LWR query placement",
        BEST_COLOR,
        "diamond"
    )

    displayed_lwr = math.fsum(
        p["lwr"] for p in drawable
    )

    retained_lwr = result.get(
        "retained_lwr_sum"
    )

    selected_lwr = (
        math.fsum(p["lwr"] for p in selected)
        if result["status"] == "AVAILABLE"
        else None
    )

    if result["status"] != "AVAILABLE":
        displayed_lwr = None

    summary = {
        "query_id": query_id,
        "tree_id": tree_id,
        "layout": layout,
        "status": result["status"],
        "retained_placements":
            len(result["placements"]),
        "selected_placements":
            len(selected),
        "displayed_placements":
            len(drawable),
        "highest_LWR_edges":
            result.get("best_edge_ids", []),
        "highest_LWR":
            result.get("best_lwr"),
        "retained_LWR_sum":
            retained_lwr,
        "selected_LWR_sum":
            selected_lwr,
        "displayed_LWR_sum":
            displayed_lwr,
        "unavailable_coordinates":
            len(unavailable),
        "display_omitted_rows":
            len(result["placements"]) - len(drawable),
        "geometry_status_counts":
            dict(Counter(
                p["geometry_status"]
                for p in result["placements"]
            ))
    }

    fig.update_layout(
        title=(
            f"AscoNRPS | {tree_id} | {query_id}"
        ),

        margin=dict(
            l=30,
            r=40,
            t=85,
            b=100
        ),

        legend=dict(
            orientation="h",
            yanchor="top",
            y=-0.10,
            xanchor="left",
            x=0
        )
    )

    if result["status"] == "UNKNOWN_QUERY":

        message = (
            "Unknown nonredundant A-domain identifier."
        )

    elif (
        result["status"]
        == "NO_PRIMARY_PLACEMENT"
    ):

        message = (
            "No primary placement is available "
            "for this query and reference tree."
        )

    elif not drawable:

        message = (
            "No drawable placements satisfy "
            "the selected display settings."
        )

    else:

        message = (
            f"Displayed placements: {len(drawable)}"
            f"/{len(result['placements'])}"
            f" | Displayed LWR mass: "
            f"{displayed_lwr:.8f}"
            f" | Retained LWR sum: "
            f"{retained_lwr:.10f}"
        )

    fig.add_annotation(
        xref="paper",
        yref="paper",
        x=0,
        y=-0.035,
        text=message,
        showarrow=False,
        xanchor="left",
        font=dict(
            size=12,
            color="#526846"
        )
    )

    return fig, summary, result


# ----------------------------------------------------
# Convert complete raw placement evidence into
# a tabular representation for inspection/export
# ----------------------------------------------------

def placement_table(result):

    return [
        {
            "Query_ID": result["query_id"],
            "Tree_ID": result["tree_id"],
            "Edge_ID": p["edge_id"],
            "Individual_LWR": p["lwr"],
            "Raw_LWR":
                p["source_row"]["like_weight_ratio"],
            "Raw_log_likelihood":
                p["source_row"]["likelihood"],
            "Historical_group":
                p["historical_subfamily"],
            "Edge_category":
                p["edge_category"],
            "Raw_distal_length":
                p["raw_distal_length"],
            "Raw_pendant_length":
                p["raw_pendant_length"],
            "Reference_branch_length":
                p["reference_branch_length"],
            "Geometry_status":
                p["geometry_status"],
            "Highest_LWR_edge":
                p["edge_id"] in result.get(
                    "best_edge_ids", []
                )
        }
        for p in result["placements"]
    ]

