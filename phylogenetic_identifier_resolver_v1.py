"""
AscoNRPS v1.0
Universal phylogenetic identifier resolution engine.

Read-only exact identifier matching.
No scientific classifications or database modifications.
"""

from pathlib import Path
from functools import lru_cache
from hashlib import sha256
from contextlib import closing

import os
import sqlite3


EXPECTED_DATABASE_SHA256 = (
    "228b459d8fdee5ac353c14f088237b61a"
    "062409fb73d3523c0d904cf6207642b"
)


def file_sha256(path):

    digest = sha256()

    with path.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b""
        ):

            digest.update(chunk)

    return digest.hexdigest()


@lru_cache(maxsize=1)

def locate_database():

    from asconrps_release_config import PORTABLE_DB

    path = PORTABLE_DB

    if not path.is_file():
        raise RuntimeError(
            "Protected portable database missing."
        )

    for suffix in ("-wal", "-shm", "-journal"):

        if Path(str(path) + suffix).exists():
            raise RuntimeError(
                "Unexpected SQLite sidecar."
            )

    if file_sha256(path) != EXPECTED_DATABASE_SHA256:
        raise RuntimeError(
            "Portable database checksum mismatch."
        )

    return path


def open_readonly():

    path = locate_database()

    connection = sqlite3.connect(
        path.as_uri() + "?mode=ro",
        uri=True
    )

    connection.row_factory = sqlite3.Row

    connection.execute(
        "PRAGMA query_only = ON"
    )

    return connection


def resolve_identifier(identifier):

    identifier = str(identifier).strip()

    if not identifier:

        return []

    sql = """
    SELECT
        original_domain_id,
        nonredundant_a_id,
        protein_key,
        substr(
            protein_key,
            instr(protein_key, '|') + 1
        ) AS protein_accession,
        gene_id,
        assembly,
        species,
        "class" AS fungal_class,
        original_start,
        original_end,
        original_end - original_start + 1
            AS domain_length_aa
    FROM domain_functional_search
    WHERE
        original_domain_id = ?
        OR nonredundant_a_id = ?
        OR protein_key = ?
        OR gene_id = ?
        OR substr(
            protein_key,
            instr(protein_key, '|') + 1
        ) = ?
    ORDER BY
        protein_key,
        original_start,
        original_end,
        original_domain_id
    """

    parameters = (identifier,) * 5

    with closing(open_readonly()) as connection:

        rows = connection.execute(
            sql,
            parameters
        ).fetchall()

    return [
        dict(row)
        for row in rows
    ]
