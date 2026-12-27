from pathlib import Path
from contextlib import closing
from decimal import Decimal
from io import BytesIO, StringIO
import csv
import hashlib
import json
import re
import sqlite3
import zipfile
import zlib

from phylogenetic_query_visualization_v1_R1 import (
    make_query_figure
)

from asconrps_release_config import PORTABLE_DB, PLACEMENT_DB, ANNOTATION_DB

DATABASE_HASHES = {
    "portable_database":
        "228b459d8fdee5ac353c14f088237b61a062409fb73d3523c0d904cf6207642b",
    "placement_index":
        "772c8b10433a5554dd3fe711f89d072808ad17133c501b704fe305e06b7c19b5",
    "reference_annotation":
        "745a7e60489120d8b0c8316a2043a5bab15e195a5bd8084c4bb49ced60d3df5d"
}

TREES = ("Tree_A", "Tree_B", "Tree_C")

NUMBER = re.compile(
    r"-?(?:0|[1-9][0-9]*)"
    r"(?:\.[0-9]+)?"
    r"(?:[eE][+-]?[0-9]+)?"
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha_file(path):

    h = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b""
        ):
            h.update(chunk)

    return h.hexdigest()


def readonly(path):

    require(path.is_file(), f"Missing database: {path}")

    for suffix in ("-wal", "-shm", "-journal"):
        require(
            not Path(str(path) + suffix).exists(),
            f"Unexpected SQLite sidecar: {path}"
        )

    con = sqlite3.connect(
        path.resolve().as_uri() +
        "?mode=ro&immutable=1",
        uri=True
    )

    con.row_factory = sqlite3.Row
    con.execute("PRAGMA query_only=ON")

    return con


def verify_sources():

    sources = {
        "portable_database": PORTABLE_DB,
        "placement_index": PLACEMENT_DB,
        "reference_annotation": ANNOTATION_DB
    }

    for label, path in sources.items():

        with closing(readonly(path)):
            pass

        require(
            sha_file(path) == DATABASE_HASHES[label],
            f"Checksum mismatch: {label}"
        )

    return True


def number_token(value):

    require(
        type(value) in (str, int),
        f"Unexpected numerical token type: {type(value)}"
    )

    token = str(value)

    require(
        NUMBER.fullmatch(token) is not None,
        f"Invalid JSON numerical token: {token}"
    )

    require(
        Decimal(token).is_finite(),
        "Non-finite numerical value"
    )

    return token


def reject_constant(value):
    raise ValueError(f"Invalid numeric constant: {value}")


def retrieve_primary_evidence(query_id, tree_id):

    require(
        tree_id in TREES,
        "Invalid reference tree"
    )

    require(
        re.fullmatch(
            r"ASC_NR_A_[0-9]+",
            query_id
        ) is not None,
        "Invalid query identifier format"
    )

    with closing(readonly(PORTABLE_DB)) as con:

        known = con.execute(
            """
            SELECT 1
            FROM nonredundant_domain_sequence
            WHERE nonredundant_A_id = ?
            """,
            (query_id,)
        ).fetchone()

    require(
        known is not None,
        "Unknown nonredundant A-domain identifier"
    )

    with closing(readonly(PLACEMENT_DB)) as con:

        tree = con.execute(
            """
            SELECT *
            FROM reference_tree
            WHERE tree_id = ?
            """,
            (tree_id,)
        ).fetchone()

        record = con.execute(
            """
            SELECT *
            FROM query_placement
            WHERE tree_id = ?
              AND query_id = ?
            """,
            (tree_id, query_id)
        ).fetchone()

        require(
            tree is not None,
            "Reference tree unavailable"
        )

        source = None

        if record is not None:

            source = con.execute(
                """
                SELECT *
                FROM placement_source
                WHERE tree_id = ?
                  AND batch_id = ?
                """,
                (tree_id, record["batch_id"])
            ).fetchone()

            require(
                source is not None,
                "Primary placement provenance unavailable"
            )

    fields = json.loads(
        tree["placement_fields_json"]
    )

    require(
        len(fields) == len(set(fields)),
        "Duplicated placement fields"
    )

    required = {
        "edge_num",
        "likelihood",
        "like_weight_ratio",
        "distal_length",
        "pendant_length"
    }

    require(
        required.issubset(fields),
        "Required placement fields unavailable"
    )

    if record is None:
        return tree, fields, [], None, None

    raw = zlib.decompress(
        record["placement_payload_zlib"]
    )

    require(
        sha_bytes(raw) ==
        record["placement_payload_sha256"],
        "Primary payload checksum mismatch"
    )

    rows = json.loads(
        raw,
        parse_float=str,
        parse_constant=reject_constant
    )

    require(
        isinstance(rows, list),
        "Unexpected primary payload structure"
    )

    require(
        len(rows) == record["placement_row_count"],
        "Placement row count mismatch"
    )

    edge_position = fields.index("edge_num")
    weight_position = fields.index(
        "like_weight_ratio"
    )

    edges = {
        int(x)
        for x in re.findall(
            r"\{([0-9]+)\}",
            tree["embedded_edge_newick"]
        )
    }

    require(
        len(edges) == tree["reference_edge_count"],
        "Reference edge population mismatch"
    )

    tokens = []

    for row in rows:

        require(
            isinstance(row, list)
            and len(row) == len(fields),
            "Placement field count mismatch"
        )

        converted = [
            number_token(value)
            for value in row
        ]

        edge_token = converted[edge_position]

        require(
            re.fullmatch(r"[0-9]+", edge_token),
            "Noninteger placement edge"
        )

        require(
            int(edge_token) in edges,
            "Unknown reference edge"
        )

        weight = Decimal(
            converted[weight_position]
        )

        require(
            Decimal(0) <= weight <= Decimal(1),
            "Invalid individual placement LWR"
        )

        tokens.append(converted)

    return tree, fields, tokens, record, source


def make_placement_tsv(query_id, tree_id, fields, rows):

    buffer = StringIO(newline="")

    writer = csv.writer(
        buffer,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow(
        ["query_id", "tree_id"] + list(fields)
    )

    for row in rows:
        writer.writerow(
            [query_id, tree_id] + row
        )

    content = buffer.getvalue()

    observed = list(
        csv.reader(
            StringIO(content),
            delimiter="\t"
        )
    )

    expected = [
        ["query_id", "tree_id"] + list(fields)
    ] + [
        [query_id, tree_id] + row
        for row in rows
    ]

    require(
        observed == expected,
        "TSV exact readback failed"
    )

    return content.encode("utf-8")


def make_jplace(
    query_id,
    tree,
    fields,
    rows,
    provenance
):

    require(
        bool(rows),
        "Cannot create jplace without placement evidence"
    )

    # Preserve original decimal tokens as JSON numbers.
    # No float conversions or score renormalization.

    raw_rows = ",\n".join(
        "[" + ",".join(row) + "]"
        for row in rows
    )

    content = (
        "{\n"
        '"tree":' +
        json.dumps(tree["embedded_edge_newick"]) +
        ',\n"placements":[{"p":[\n' +
        raw_rows +
        '\n],"n":' +
        json.dumps([query_id]) +
        '}],\n"metadata":' +
        json.dumps(provenance, sort_keys=True) +
        ',\n"version":3,\n"fields":' +
        json.dumps(fields) +
        "\n}\n"
    )

    parsed = json.loads(
        content,
        parse_float=Decimal
    )

    require(
        parsed["tree"] ==
        tree["embedded_edge_newick"],
        "jplace tree readback mismatch"
    )

    require(
        parsed["fields"] == fields,
        "jplace field order mismatch"
    )

    require(
        parsed["placements"][0]["n"] ==
        [query_id],
        "jplace query identity mismatch"
    )

    observed = parsed["placements"][0]["p"]

    expected = [
        [Decimal(value) for value in row]
        for row in rows
    ]

    require(
        observed == expected,
        "jplace numerical readback mismatch"
    )

    return content.encode("utf-8")


def build_query_exports(
    query_id,
    tree_id,
    layout="Circular",
    top_n=5,
    minimum_lwr=0.0,
    show_labels=False,
    include_zero_weight=False
):

    tree, fields, rows, record, source = (
        retrieve_primary_evidence(
            query_id,
            tree_id
        )
    )

    fig, summary, result = make_query_figure(
        query_id=query_id,
        tree_id=tree_id,
        layout=layout,
        top_n=top_n,
        minimum_lwr=minimum_lwr,
        show_labels=show_labels,
        include_zero_weight=include_zero_weight
    )

    require(
        len(result["placements"]) == len(rows),
        "Viewer and primary export population mismatch"
    )

    position = fields.index("like_weight_ratio")

    weights = [
        Decimal(row[position])
        for row in rows
    ]

    provenance = {
        "release": "AscoNRPS v1.0",
        "query_id": query_id,
        "reference_tree": tree_id,
        "source_database_SHA256": DATABASE_HASHES,
        "public_redistribution_approved": False,
        'public_source_dataset_status': 'PUBLISHED',
        'public_source_dataset_doi': '10.5281/zenodo.25678462',
        'redistribution_notice': 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.',
        "final_evolutionary_label_approved": False,
        "annotation_status": "PROVISIONAL",
        "export_scope":
            "COMPLETE_RETAINED_SINGLE_QUERY_EVIDENCE"
    }

    if source is not None:

        provenance.update({
            "source_batch": record["batch_id"],
            "source_file_SHA256":
                source["source_sha256"],
            "source_payload_SHA256":
                record["placement_payload_sha256"]
        })

    status = (
        "AVAILABLE"
        if record is not None
        else "NO_PRIMARY_PLACEMENT"
    )

    metadata = {
        **provenance,
        "placement_status": status,
        "reference_tip_count":
            tree["reference_tip_count"],
        "reference_edge_count":
            tree["reference_edge_count"],
        "retained_placement_rows": len(rows),
        "positive_weight_rows":
            sum(x > 0 for x in weights),
        "zero_weight_rows":
            sum(x == 0 for x in weights),
        "raw_retained_lwr_sum":
            str(sum(weights, Decimal(0)))
            if rows else None,
        "display_settings": {
            "layout": layout,
            "top_n": top_n,
            "minimum_lwr": minimum_lwr,
            "show_labels": show_labels,
            "include_zero_weight":
                include_zero_weight
        },
        "displayed_placements":
            summary["displayed_placements"],
        "raw_scores_renormalized": False,
        "database_modified": False
    }

    prefix = (
        f"{tree_id}_{query_id}_"
        f"{layout.lower()}"
    )

    files = {}

    files[f"{prefix}.html"] = fig.to_html(
        full_html=True,
        include_plotlyjs=True,
        config={
            "responsive": True,
            "scrollZoom": True,
            "displaylogo": False
        }
    ).encode("utf-8")

    files[f"{tree_id}_reference.nwk"] = (
        tree["original_newick"].encode("utf-8")
    )

    files[f"{tree_id}_numbered_reference.nwk"] = (
        tree["embedded_edge_newick"].encode("utf-8")
    )

    if rows:

        files[f"{tree_id}_{query_id}.tsv"] = (
            make_placement_tsv(
                query_id,
                tree_id,
                fields,
                rows
            )
        )

        files[f"{tree_id}_{query_id}.jplace"] = (
            make_jplace(
                query_id,
                tree,
                fields,
                rows,
                provenance
            )
        )

    files["export_metadata.json"] = (
        json.dumps(
            metadata,
            indent=2,
            default=str
        ) + "\n"
    ).encode("utf-8")

    manifest = "".join(
        f"{sha_bytes(content)}  {name}\n"
        for name, content in sorted(files.items())
    )

    files["SHA256SUMS.txt"] = (
        manifest.encode("utf-8")
    )

    buffer = BytesIO()

    with zipfile.ZipFile(
        buffer,
        mode="w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=6
    ) as archive:

        for name, content in files.items():
            archive.writestr(name, content)

    return files, buffer.getvalue(), metadata
