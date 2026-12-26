from contextlib import closing
from collections import Counter
from functools import lru_cache

import hashlib
import json
import math
import zlib

from phylogenetic_tree_geometry_v1 import (
    PORTABLE_DB,
    PLACEMENT_DB,
    TREES,
    require,
    readonly,
    build_geometry,
    polar_to_cartesian
)


DISPLAY_TOLERANCE = 1e-9

REQUIRED_FIELDS = (
    "edge_num",
    "likelihood",
    "like_weight_ratio",
    "distal_length",
    "pendant_length"
)


# ----------------------------------------------------
# Cache the validated reference geometries
# ----------------------------------------------------

@lru_cache(maxsize=3)
def reference_geometry(tree_id):

    require(
        tree_id in TREES,
        f"Unknown reference tree: {tree_id}"
    )

    return build_geometry(tree_id)


# ----------------------------------------------------
# Validate nonredundant A-domain identity
# ----------------------------------------------------

def query_exists(query_id):

    with closing(readonly(PORTABLE_DB)) as con:

        record = con.execute(
            """
            SELECT 1
            FROM nonredundant_domain_sequence
            WHERE nonredundant_A_id = ?
            """,
            (query_id,)
        ).fetchone()

    return record is not None


# ----------------------------------------------------
# Obtain original jplace field definitions
# ----------------------------------------------------

@lru_cache(maxsize=3)
def placement_fields(tree_id):

    require(
        tree_id in TREES,
        f"Unknown reference tree: {tree_id}"
    )

    with closing(readonly(PLACEMENT_DB)) as con:

        row = con.execute(
            """
            SELECT placement_fields_json
            FROM reference_tree
            WHERE tree_id = ?
            """,
            (tree_id,)
        ).fetchone()

    require(
        row is not None,
        f"Missing reference field definitions: {tree_id}"
    )

    fields = json.loads(row[0])

    require(
        isinstance(fields, list)
        and len(fields) == len(set(fields)),
        "Invalid placement field definitions"
    )

    require(
        set(REQUIRED_FIELDS).issubset(fields),
        "Required jplace fields missing"
    )

    return tuple(fields)


# ----------------------------------------------------
# Decode compressed primary placement evidence
# ----------------------------------------------------

def decode_payload(record, fields):

    payload = zlib.decompress(
        record["placement_payload_zlib"]
    )

    observed_sha256 = hashlib.sha256(
        payload
    ).hexdigest()

    require(
        observed_sha256
        == record["placement_payload_sha256"],
        f"Placement checksum mismatch: "
        f"{record['tree_id']}/{record['query_id']}"
    )

    rows = json.loads(
        payload.decode("utf-8")
    )

    require(
        isinstance(rows, list)
        and len(rows)
        == record["placement_row_count"]
        and len(rows) > 0,
        "Placement payload population mismatch"
    )

    for row in rows:

        require(
            isinstance(row, list)
            and len(row) == len(fields),
            "Malformed primary placement row"
        )

    return rows


# ----------------------------------------------------
# Convert source placement to graphical coordinates
# ----------------------------------------------------

def attachment_geometry(
    geometry,
    source_row
):

    edge_id = source_row["edge_num"]

    require(
        isinstance(edge_id, int)
        and not isinstance(edge_id, bool),
        "Invalid edge identifier type"
    )

    require(
        edge_id in geometry["edges"],
        f"Unknown placement edge: {edge_id}"
    )

    edge = geometry["edges"][edge_id]

    likelihood = float(
        source_row["likelihood"]
    )

    lwr = float(
        source_row["like_weight_ratio"]
    )

    distal = float(
        source_row["distal_length"]
    )

    pendant = float(
        source_row["pendant_length"]
    )

    require(
        all(
            math.isfinite(value)
            for value in (
                likelihood, lwr, distal, pendant
            )
        ),
        "Nonfinite primary placement value"
    )

    require(
        0.0 <= lwr <= 1.0,
        "Invalid individual placement LWR"
    )

    require(
        pendant >= 0.0,
        "Negative pendant length"
    )

    branch = edge["branch_length"]

    # Never modify the source numerical value.

    if 0.0 <= distal <= branch:

        display_distal = distal
        status = "EXACT_IN_RANGE"

    elif (
        -DISPLAY_TOLERANCE <= distal < 0.0
    ):

        display_distal = 0.0
        status = "LOWER_ENDPOINT_DISPLAY_NORMALIZED"

    elif (
        branch < distal
        <= branch + DISPLAY_TOLERANCE
    ):

        display_distal = branch
        status = "UPPER_ENDPOINT_DISPLAY_NORMALIZED"

    else:

        # Out-of-range coordinates are retained
        # but no exact point is fabricated.

        display_distal = None
        status = "OUTSIDE_REFERENCE_EDGE"

    if display_distal is None:

        attachment_depth = None
        rectangular = None
        circular = None

    else:

        attachment_depth = (
            edge["child_depth"]
            - display_distal
        )

        # Compensate only for arithmetic rounding
        # in the calculated graphical coordinate.

        attachment_depth = min(
            edge["child_depth"],
            max(
                edge["parent_depth"],
                attachment_depth
            )
        )

        rectangular = (
            attachment_depth,
            edge["y"]
        )

        circular = polar_to_cartesian(
            attachment_depth,
            edge["angle"]
        )

    return {
        "tree_id": geometry["tree_id"],
        "edge_id": edge_id,
        "edge_category": edge["edge_category"],
        "historical_subfamily":
            edge["historical_subfamily"],
        "terminal_edge": edge["terminal_edge"],
        "child_tip": edge["child_tip"],
        "source_row": dict(source_row),
        "likelihood": likelihood,
        "lwr": lwr,
        "raw_distal_length": source_row["distal_length"],
        "raw_pendant_length": source_row["pendant_length"],
        "reference_branch_length": branch,
        "display_distal_length": display_distal,
        "attachment_depth": attachment_depth,
        "rectangular_coordinates": rectangular,
        "circular_coordinates": circular,
        "pendant_length": pendant,
        "geometry_status": status
    }


# ----------------------------------------------------
# Retrieve all placements for a selected query
# ----------------------------------------------------

def fetch_query_placements(
    query_id,
    tree_id
):

    require(
        tree_id in TREES,
        f"Unknown reference tree: {tree_id}"
    )

    if not query_exists(query_id):

        return {
            "query_id": query_id,
            "tree_id": tree_id,
            "status": "UNKNOWN_QUERY",
            "placements": []
        }

    with closing(readonly(PLACEMENT_DB)) as con:

        row = con.execute(
            """
            SELECT *
            FROM query_placement
            WHERE tree_id = ?
              AND query_id = ?
            """,
            (tree_id, query_id)
        ).fetchone()

    if row is None:

        return {
            "query_id": query_id,
            "tree_id": tree_id,
            "status": "NO_PRIMARY_PLACEMENT",
            "placements": []
        }

    record = dict(row)

    fields = placement_fields(tree_id)

    payload_rows = decode_payload(
        record,
        fields
    )

    geometry = reference_geometry(tree_id)

    placements = []

    for raw_row in payload_rows:

        source = dict(
            zip(fields, raw_row)
        )

        placement = attachment_geometry(
            geometry,
            source
        )

        placements.append(placement)

    # Preserve ties, rather than arbitrarily
    # claiming there is a unique best placement.

    best_lwr = max(
        p["lwr"] for p in placements
    )

    best_placements = [
        p for p in placements
        if p["lwr"] == best_lwr
    ]

    # Display sorting does not alter source records.

    placements.sort(
        key=lambda p: (
            -p["lwr"],
            p["edge_id"]
        )
    )

    retained_sum = math.fsum(
        p["lwr"] for p in placements
    )

    return {
        "query_id": query_id,
        "tree_id": tree_id,
        "status": "AVAILABLE",
        "placement_count": len(placements),
        "best_lwr": best_lwr,
        "best_edge_ids": [
            p["edge_id"]
            for p in best_placements
        ],
        "best_edge_tie_count": len(best_placements),
        "retained_lwr_sum": retained_sum,
        "geometry_status_counts": dict(
            Counter(
                p["geometry_status"]
                for p in placements
            )
        ),
        "placements": placements
    }


# ----------------------------------------------------
# Independently verify plotted attachment distances
# ----------------------------------------------------

def verify_attachment(placement, geometry):

    if (
        placement["geometry_status"]
        == "OUTSIDE_REFERENCE_EDGE"
    ):

        require(
            placement["rectangular_coordinates"]
            is None
            and placement["circular_coordinates"]
            is None,
            "Out-of-range placement was fabricated"
        )

        return

    edge = geometry["edges"][
        placement["edge_id"]
    ]

    x, y = placement["rectangular_coordinates"]

    require(
        edge["parent_depth"] - DISPLAY_TOLERANCE
        <= x
        <= edge["child_depth"] + DISPLAY_TOLERANCE,
        "Attachment outside rectangular reference edge"
    )

    require(
        abs(y - edge["y"])
        <= DISPLAY_TOLERANCE,
        "Rectangular attachment track mismatch"
    )

    expected_distal = placement[
        "display_distal_length"
    ]

    require(
        abs(
            edge["child_depth"] - x
            - expected_distal
        ) <= DISPLAY_TOLERANCE,
        "Distal attachment coordinate mismatch"
    )

    cx, cy = placement[
        "circular_coordinates"
    ]

    distal_x, distal_y = polar_to_cartesian(
        edge["child_depth"],
        edge["angle"]
    )

    proximal_x, proximal_y = polar_to_cartesian(
        edge["parent_depth"],
        edge["angle"]
    )

    circular_distal = math.hypot(
        distal_x - cx,
        distal_y - cy
    )

    circular_proximal = math.hypot(
        cx - proximal_x,
        cy - proximal_y
    )

    require(
        abs(
            circular_distal - expected_distal
        ) <= DISPLAY_TOLERANCE,
        "Circular distal coordinate mismatch"
    )

    require(
        abs(
            circular_distal
            + circular_proximal
            - edge["branch_length"]
        ) <= DISPLAY_TOLERANCE,
        "Circular attachment outside reference edge"
    )

