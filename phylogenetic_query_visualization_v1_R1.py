import math
from collections import Counter

from phylogenetic_tree_geometry_v1 import (
    TREES,
    require,
    make_reference_figure
)

from phylogenetic_query_placement_v1 import (
    fetch_query_placements,
    reference_geometry
)

from phylogenetic_query_visualization_v1 import (
    add_placement_trace,
    placement_table,
    BEST_COLOR,
    ALTERNATIVE_COLOR
)


# ----------------------------------------------------
# Revised display selection policy
# ----------------------------------------------------

def select_placements(
    result,
    top_n=5,
    minimum_lwr=0.0,
    include_zero_weight=False
):

    require(
        top_n is None
        or (
            isinstance(top_n, int)
            and top_n >= 1
        ),
        "Invalid display limit"
    )

    require(
        0.0 <= minimum_lwr <= 1.0,
        "Invalid minimum LWR"
    )

    require(
        not include_zero_weight
        or top_n is None,
        "Zero-weight display requires All mode"
    )

    eligible = [
        p for p in result["placements"]
        if p["lwr"] >= minimum_lwr
        and (
            include_zero_weight
            or p["lwr"] > 0.0
        )
    ]

    eligible.sort(
        key=lambda p: (
            -p["lwr"],
            p["edge_id"]
        )
    )

    selected = (
        eligible
        if top_n is None
        else eligible[:top_n]
    )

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
# Revised interactive query figure
# ----------------------------------------------------

def make_query_figure(
    query_id,
    tree_id,
    layout="Circular",
    top_n=5,
    minimum_lwr=0.0,
    show_labels=False,
    include_zero_weight=False
):

    require(
        tree_id in TREES,
        "Invalid reference tree"
    )

    require(
        layout in (
            "Rectangular",
            "Circular"
        ),
        "Invalid layout"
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
            minimum_lwr=minimum_lwr,
            include_zero_weight=include_zero_weight
        )
    )

    best_ids = set(
        result.get("best_edge_ids", [])
    )

    best = [
        p for p in drawable
        if p["edge_id"] in best_ids
    ]

    alternatives = [
        p for p in drawable
        if p["edge_id"] not in best_ids
    ]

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

    available = (
        result["status"] == "AVAILABLE"
    )

    displayed_lwr = (
        math.fsum(
            p["lwr"]
            for p in drawable
        )
        if available
        else None
    )

    selected_ids = {
        p["edge_id"]
        for p in selected
    }

    cutoff_ties_omitted = 0

    if selected and top_n is not None:

        cutoff = selected[-1]["lwr"]

        cutoff_ties_omitted = sum(
            p["lwr"] == cutoff
            and p["lwr"] > 0.0
            and p["edge_id"] not in selected_ids
            for p in result["placements"]
        )

    summary = {
        "display_revision": "R1",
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
            result.get("retained_lwr_sum"),

        "selected_LWR_sum":
            math.fsum(
                p["lwr"] for p in selected
            ) if available else None,

        "displayed_LWR_sum":
            displayed_lwr,

        "include_zero_weight":
            include_zero_weight,

        "zero_weight_retained":
            sum(
                p["lwr"] == 0.0
                for p in result["placements"]
            ),

        "zero_weight_displayed":
            sum(
                p["lwr"] == 0.0
                for p in drawable
            ),

        "cutoff_ties_omitted":
            cutoff_ties_omitted,

        "unavailable_coordinates":
            len(unavailable),

        "display_omitted_rows":
            len(result["placements"])
            - len(drawable),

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
            b=115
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

        message = "Unknown A-domain identifier."

    elif (
        result["status"]
        == "NO_PRIMARY_PLACEMENT"
    ):

        message = (
            "No primary placement available "
            "for this reference tree."
        )

    elif not drawable:

        message = (
            "No placements satisfy "
            "the current display settings."
        )

    else:

        message = (
            f"Displayed: {len(drawable)}"
            f"/{len(result['placements'])}"
            f" | Displayed LWR mass: "
            f"{displayed_lwr:.8f}"
        )

    if cutoff_ties_omitted:

        message += (
            f" | Equal-weight ties omitted: "
            f"{cutoff_ties_omitted}"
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

