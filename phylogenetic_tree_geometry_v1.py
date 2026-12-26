from pathlib import Path
from contextlib import closing
from collections import defaultdict
from io import StringIO

import hashlib
import sqlite3
import math
import re

from Bio import Phylo
import plotly.graph_objects as go


from asconrps_release_config import PORTABLE_DB, PLACEMENT_DB, ANNOTATION_DB

EXPECTED_HASHES = {
    PORTABLE_DB:
        "228b459d8fdee5ac353c14f088237b61a062409fb73d3523c0d904cf6207642b",

    PLACEMENT_DB:
        "772c8b10433a5554dd3fe711f89d072808ad17133c501b704fe305e06b7c19b5",

    ANNOTATION_DB:
        "745a7e60489120d8b0c8316a2043a5bab15e195a5bd8084c4bb49ced60d3df5d"
}

TREES = ("Tree_A", "Tree_B", "Tree_C")

PALETTE = {
    "SF00": "#A7A49A",
    "SF01": "#527FA3",
    "SF02": "#9D6580",
    "SF03": "#5C9E91",
    "SF04": "#B68C50",
    "SF05": "#8876A0",
    "SF06": "#BD795B",
    "SF07": "#719EAE",
    "SF08": "#7A9E58",
    "SF09": "#526846",
    "SF10": "#9B7942",
    "OG": "#737373",
    "BAC": "#424242"
}

BACKGROUND = "#FAF8F2"
TEXT_COLOR = "#30243E"
CONNECTOR_COLOR = "#B8B5AE"

TOLERANCE = 1e-9


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):

    digest = hashlib.sha256()

    with path.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b""
        ):
            digest.update(chunk)

    return digest.hexdigest()


def verify_databases():

    for path, expected in EXPECTED_HASHES.items():

        require(
            path.is_file(),
            f"Missing database: {path}"
        )

        require(
            sha(path) == expected,
            f"Database checksum mismatch: {path}"
        )

        for suffix in (
            "-wal", "-shm", "-journal"
        ):

            require(
                not Path(str(path) + suffix).exists(),
                f"Unexpected SQLite sidecar: {path}{suffix}"
            )


def readonly(path):

    for suffix in ("-wal", "-shm", "-journal"):

        require(
            not Path(str(path) + suffix).exists(),
            f"Unexpected SQLite sidecar: {path}{suffix}"
        )

    con = sqlite3.connect(
        path.resolve().as_uri()
        + "?mode=ro&immutable=1",
        uri=True
    )

    con.row_factory = sqlite3.Row
    con.execute("PRAGMA query_only=ON")

    return con


# ----------------------------------------------------
# Load authentic reference tree and annotations
# ----------------------------------------------------

def load_reference(tree_id):

    require(
        tree_id in TREES,
        f"Unknown reference tree: {tree_id}"
    )

    with closing(readonly(PLACEMENT_DB)) as con:

        record = con.execute(
            """
            SELECT tree_id,
                   original_newick,
                   embedded_edge_newick,
                   embedded_tree_sha256,
                   reference_tip_count,
                   reference_edge_count
            FROM reference_tree
            WHERE tree_id = ?
            """,
            (tree_id,)
        ).fetchone()

    require(
        record is not None,
        f"Missing reference tree: {tree_id}"
    )

    record = dict(record)

    with closing(readonly(ANNOTATION_DB)) as con:

        panel = con.execute(
            """
            SELECT embedded_tree_sha256
            FROM reference_panel
            WHERE tree_id = ?
            """,
            (tree_id,)
        ).fetchone()

        require(
            panel is not None
            and panel[0]
            == record["embedded_tree_sha256"],
            f"Annotation/tree fingerprint mismatch: {tree_id}"
        )

        tip_rows = con.execute(
            """
            SELECT t.*,
                   r.phylogenetic_readiness,
                   r.final_label_approved
            FROM tree_tip m
            JOIN reference_tip t
              ON t.tip_id = m.tip_id
            JOIN reference_readiness r
              ON r.historical_label
                 = t.candidate_subfamily
            WHERE m.tree_id = ?
            ORDER BY t.tip_id
            """,
            (tree_id,)
        ).fetchall()

        edge_rows = con.execute(
            """
            SELECT *
            FROM reference_edge
            WHERE tree_id = ?
            ORDER BY edge_id
            """,
            (tree_id,)
        ).fetchall()

    tips = {
        row["tip_id"]: dict(row)
        for row in tip_rows
    }

    edge_annotations = {
        row["edge_id"]: dict(row)
        for row in edge_rows
    }

    require(
        len(tips) == record["reference_tip_count"] == 203,
        "Unexpected reference tip population"
    )

    require(
        len(edge_annotations)
        == record["reference_edge_count"]
        == 403,
        "Unexpected reference edge population"
    )

    tagged_newick = re.sub(
        r"\{(\d+)\}",
        r"[EDGE_\1]",
        record["embedded_edge_newick"]
    )

    tree = Phylo.read(
        StringIO(tagged_newick),
        "newick"
    )

    observed_tips = [
        tip.name
        for tip in tree.get_terminals()
    ]

    require(
        len(observed_tips)
        == len(set(observed_tips))
        == 203
        and set(observed_tips) == set(tips),
        "Reference tip identity mismatch"
    )

    return tree, record, tips, edge_annotations


# ----------------------------------------------------
# Build exact reference-tree geometry
# ----------------------------------------------------

def build_geometry(tree_id):

    tree, record, tip_annotations, edge_annotations = (
        load_reference(tree_id)
    )

    root = tree.root
    leaves = tree.get_terminals()

    leaf_index = {
        node: index
        for index, node in enumerate(leaves)
    }

    nodes = list(
        tree.find_clades(order="preorder")
    )

    node_ids = {
        node: index
        for index, node in enumerate(nodes)
    }

    coordinates = {}
    edges = {}
    connectors = []
    tips = []

    # Calculate root-to-node branch distances.

    def visit(node, depth):

        coordinates[node] = {
            "node_id": node_ids[node],
            "depth": depth
        }

        for child in node.clades:

            require(
                child.branch_length is not None,
                "Missing reference branch length"
            )

            length = float(child.branch_length)

            require(
                math.isfinite(length)
                and length >= 0,
                "Invalid reference branch length"
            )

            visit(
                child,
                depth + length
            )

    visit(root, 0.0)

    # Determine terminal ordering and internal
    # vertical positions.

    def assign_y(node):

        if node.is_terminal():

            y = float(leaf_index[node])

        else:

            child_y = [
                assign_y(child)
                for child in node.clades
            ]

            y = (
                min(child_y)
                + max(child_y)
            ) / 2.0

        coordinates[node]["y"] = y

        coordinates[node]["angle"] = (
            2.0 * math.pi * y / len(leaves)
        )

        return y

    assign_y(root)

    require(
        not re.fullmatch(
            r"EDGE_\d+",
            str(root.comment or "")
        ),
        "Unexpected numbered root edge"
    )

    for parent in nodes:

        p = coordinates[parent]

        if parent.clades:

            child_y = [
                coordinates[child]["y"]
                for child in parent.clades
            ]

            connectors.append({
                "depth": p["depth"],
                "y_min": min(child_y),
                "y_max": max(child_y),
                "angle_min":
                    2 * math.pi
                    * min(child_y) / len(leaves),
                "angle_max":
                    2 * math.pi
                    * max(child_y) / len(leaves)
            })

        for child in parent.clades:

            c = coordinates[child]

            match = re.fullmatch(
                r"EDGE_(\d+)",
                str(child.comment or "")
            )

            require(
                match is not None,
                "Unnumbered reference branch"
            )

            edge_id = int(match.group(1))

            require(
                edge_id not in edges,
                f"Duplicate reference edge: {edge_id}"
            )

            require(
                edge_id in edge_annotations,
                f"Missing edge annotation: {edge_id}"
            )

            ann = edge_annotations[edge_id]

            branch_length = float(child.branch_length)

            require(
                abs(
                    branch_length
                    - float(ann["source_branch_length"])
                ) <= TOLERANCE,
                f"Branch length mismatch: {edge_id}"
            )

            edges[edge_id] = {
                "tree_id": tree_id,
                "edge_id": edge_id,
                "parent_node": p["node_id"],
                "child_node": c["node_id"],
                "parent_depth": p["depth"],
                "child_depth": c["depth"],
                "branch_length": branch_length,
                "y": c["y"],
                "angle": c["angle"],
                "edge_category": ann["edge_category"],
                "historical_subfamily":
                    ann["historical_subfamily"],
                "terminal_edge": child.is_terminal(),
                "child_tip":
                    child.name
                    if child.is_terminal()
                    else None
            }

    require(
        set(edges) == set(edge_annotations),
        "Reference edge population mismatch"
    )

    for terminal in leaves:

        coords = coordinates[terminal]

        annotation = tip_annotations[terminal.name]

        # Independently validate cumulative branch length.
        expected_depth = float(
            tree.distance(root, terminal)
        )

        require(
            abs(
                coords["depth"] - expected_depth
            ) <= TOLERANCE,
            f"Root-to-tip distance mismatch: {terminal.name}"
        )

        tips.append({
            **annotation,
            **coords
        })

    return {
        "tree_id": tree_id,
        "tree_sha256": record["embedded_tree_sha256"],
        "edges": edges,
        "tips": tips,
        "connectors": connectors,
        "tip_count": len(tips),
        "edge_count": len(edges),
        "node_count": len(nodes),
        "total_branch_length": math.fsum(
            e["branch_length"]
            for e in edges.values()
        ),
        "maximum_depth": max(
            t["depth"] for t in tips
        )
    }


# ----------------------------------------------------
# Coordinate transformations
# ----------------------------------------------------

def polar_to_cartesian(radius, angle):

    return (
        radius * math.cos(angle),
        radius * math.sin(angle)
    )


def edge_coordinates(edge, layout):

    start = edge["parent_depth"]
    end = edge["child_depth"]

    if layout == "Rectangular":

        return (
            (start, edge["y"]),
            (end, edge["y"])
        )

    require(
        layout == "Circular",
        f"Unknown tree layout: {layout}"
    )

    return (
        polar_to_cartesian(
            start,
            edge["angle"]
        ),
        polar_to_cartesian(
            end,
            edge["angle"]
        )
    )


# ----------------------------------------------------
# Construct a Plotly reference-tree phylogram
# ----------------------------------------------------

def make_reference_figure(
    geometry,
    layout="Rectangular",
    show_labels=False
):

    require(
        layout in ("Rectangular", "Circular"),
        f"Unknown layout: {layout}"
    )

    fig = go.Figure()

    # Draw topology connectors separately.
    # Their lengths are graphical, not evolutionary.

    connector_x = []
    connector_y = []

    for connector in geometry["connectors"]:

        radius = connector["depth"]

        if layout == "Rectangular":

            connector_x.extend([
                radius,
                radius,
                None
            ])

            connector_y.extend([
                connector["y_min"],
                connector["y_max"],
                None
            ])

        else:

            start = connector["angle_min"]
            end = connector["angle_max"]

            steps = max(
                2,
                math.ceil(
                    abs(end - start) / 0.025
                ) + 1
            )

            for i in range(steps):

                angle = start + (
                    end - start
                ) * i / (steps - 1)

                x, y = polar_to_cartesian(
                    radius,
                    angle
                )

                connector_x.append(x)
                connector_y.append(y)

            connector_x.append(None)
            connector_y.append(None)

    fig.add_trace(go.Scatter(
        x=connector_x,
        y=connector_y,
        mode="lines",
        line=dict(
            color=CONNECTOR_COLOR,
            width=1
        ),
        hoverinfo="skip",
        showlegend=False,
        name="Topology connectors"
    ))

    # True numbered edges.
    # Historical group colours do not indicate confidence.

    grouped = defaultdict(
        lambda: {"x": [], "y": []}
    )

    hover_x = []
    hover_y = []
    hover_data = []

    for edge_id, edge in sorted(
        geometry["edges"].items()
    ):

        a, b = edge_coordinates(edge, layout)

        category = edge["edge_category"]
        label = edge["historical_subfamily"]

        if category == "BACKBONE":
            color = "#A7A49A"
        else:
            color = PALETTE.get(
                label,
                "#737373"
            )

        dash = (
            "dash"
            if category == "BOUNDARY"
            else "solid"
        )

        group = grouped[(color, dash)]

        group["x"].extend([
            a[0], b[0], None
        ])

        group["y"].extend([
            a[1], b[1], None
        ])

        hover_x.append(
            (a[0] + b[0]) / 2
        )

        hover_y.append(
            (a[1] + b[1]) / 2
        )

        hover_data.append([
            edge_id,
            category,
            label,
            edge["branch_length"],
            edge["terminal_edge"],
            edge["child_tip"] or ""
        ])

    for (color, dash), group in grouped.items():

        fig.add_trace(go.Scatter(
            x=group["x"],
            y=group["y"],
            mode="lines",
            line=dict(
                color=color,
                width=1.6,
                dash=dash
            ),
            showlegend=False,
            hoverinfo="skip"
        ))

    # Hover targets for individual numbered edges.

    fig.add_trace(go.Scatter(
        x=hover_x,
        y=hover_y,
        mode="markers",
        marker=dict(
            size=8,
            color="rgba(100,100,100,0.08)"
        ),
        customdata=hover_data,
        hovertemplate=(
            "Reference edge: %{customdata[0]}"
            "<br>Source category: %{customdata[1]}"
            "<br>Historical group: %{customdata[2]}"
            "<br>Branch length: %{customdata[3]:.10g}"
            "<br>Terminal edge: %{customdata[4]}"
            "<br>Child tip: %{customdata[5]}"
            "<extra></extra>"
        ),
        name="Numbered reference edges",
        showlegend=False
    ))

    # Render the true reference tips.

    tip_groups = defaultdict(list)

    for tip in geometry["tips"]:

        tip_groups[
            tip["candidate_subfamily"]
        ].append(tip)

    for label, group in sorted(
        tip_groups.items()
    ):

        positions = []

        for tip in group:

            if layout == "Rectangular":

                position = (
                    tip["depth"],
                    tip["y"]
                )

            else:

                position = polar_to_cartesian(
                    tip["depth"],
                    tip["angle"]
                )

            positions.append(position)

        customdata = [
            [
                tip["tip_id"],
                tip["historical_reference_id"],
                tip["candidate_subfamily"],
                tip["source_parent_identifier"],
                tip["source_collection"],
                tip["reference_label_status"],
                tip["phylogenetic_readiness"],
                tip["final_label_approved"]
            ]
            for tip in group
        ]

        fig.add_trace(go.Scatter(
            x=[p[0] for p in positions],
            y=[p[1] for p in positions],
            mode=(
                "markers+text"
                if show_labels
                else "markers"
            ),
            text=[
                tip["tip_id"]
                for tip in group
            ],
            textposition="middle right",
            textfont=dict(size=9),
            marker=dict(
                color=PALETTE.get(
                    label,
                    "#737373"
                ),
                size=6
            ),
            name=f"{label} ({len(group)})",
            customdata=customdata,
            hovertemplate=(
                "<b>%{customdata[0]}</b>"
                "<br>Historical ID: %{customdata[1]}"
                "<br>Historical group: %{customdata[2]}"
                "<br>Source parent: %{customdata[3]}"
                "<br>Collection: %{customdata[4]}"
                "<br>Label status: %{customdata[5]}"
                "<br>Readiness: %{customdata[6]}"
                "<br>Final approval: %{customdata[7]}"
                "<extra></extra>"
            )
        ))

    title = (
        f"AscoNRPS | {geometry['tree_id']} "
        f"| {layout} phylogram"
    )

    fig.update_layout(
        title=title,
        paper_bgcolor=BACKGROUND,
        plot_bgcolor=BACKGROUND,
        font=dict(color=TEXT_COLOR),
        height=(
            1500
            if layout == "Rectangular"
            else 850
        ),
        margin=dict(
            l=30, r=30,
            t=80, b=70
        ),
        legend_title_text=(
            "Historical reference groups"
        ),
        hovermode="closest",
        dragmode="zoom"
    )

    if layout == "Rectangular":

        fig.update_xaxes(
            title_text=(
                "Cumulative reference branch length"
            ),
            showgrid=True,
            gridcolor="#E5E0D8",
            zeroline=False
        )

        fig.update_yaxes(
            showticklabels=False,
            showgrid=False,
            zeroline=False,
            autorange="reversed"
        )

    else:

        fig.update_xaxes(
            showgrid=False,
            showticklabels=False,
            zeroline=False
        )

        fig.update_yaxes(
            showgrid=False,
            showticklabels=False,
            zeroline=False,
            scaleanchor="x",
            scaleratio=1
        )

    fig.add_annotation(
        xref="paper",
        yref="paper",
        x=0,
        y=1.025,
        text=(
            "203 reference tips | 403 numbered edges "
            "| Provisional historical annotations"
        ),
        showarrow=False,
        xanchor="left",
        font=dict(
            size=12,
            color="#777166"
        )
    )

    return fig

