"""
AscoNRPS Step 18-F6-B2

Authentic A-domain FASTA export engine.
All scientific source sequences are preserved.
"""

from pathlib import Path
from hashlib import sha256
from contextlib import closing
from datetime import datetime, timezone
from collections import Counter

import sqlite3
import json
import pandas as pd

from functional_evolutionary_export_v1 import (
    retrieve_export_records,
    dataframe_to_bytes,
    sha_bytes
)


from asconrps_release_config import PORTABLE_DB as PORTABLE_DATABASE

EXPECTED_DATABASE_SHA256 = (
    "228b459d8fdee5ac353c14f088237b61a0"
    "62409fb73d3523c0d904cf6207642b"
)

FASTA_WIDTH = 60


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def file_sha256(path):

    digest = sha256()

    with path.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(8 * 1024 * 1024),
            b""
        ):

            digest.update(chunk)

    return digest.hexdigest()


class AuthenticSequenceSource:

    def __init__(
        self,
        database=PORTABLE_DATABASE
    ):

        self.database = Path(database)

        require(
            self.database.is_file(),
            "Protected sequence database not found"
        )

        require(
            file_sha256(self.database)
            == EXPECTED_DATABASE_SHA256,
            "Portable database checksum mismatch"
        )

        self.original = {}

        self.nonredundant = {}

        uri = (
            self.database.resolve().as_uri()
            + "?mode=ro"
        )

        with closing(
            sqlite3.connect(uri, uri=True)
        ) as connection:

            connection.row_factory = sqlite3.Row

            connection.execute(
                "PRAGMA query_only = ON"
            )

            for row in connection.execute("""
                SELECT *
                FROM nonredundant_domain_sequence
            """):

                record = dict(row)

                sequence_id = record[
                    "nonredundant_A_id"
                ]

                self.validate_sequence(record)

                require(
                    sequence_id not in self.nonredundant,
                    "Duplicate nonredundant identifier"
                )

                self.nonredundant[
                    sequence_id
                ] = record

            for row in connection.execute("""
                SELECT *
                FROM original_domain_sequence
            """):

                record = dict(row)

                original_id = record[
                    "original_domain_id"
                ]

                sequence_id = record[
                    "nonredundant_A_id"
                ]

                self.validate_sequence(record)

                require(
                    original_id not in self.original,
                    "Duplicate original domain identifier"
                )

                require(
                    sequence_id in self.nonredundant,
                    "Missing nonredundant sequence"
                )

                representative = self.nonredundant[
                    sequence_id
                ]

                require(
                    record["sequence"]
                    == representative["sequence"],
                    "Original-representative sequence mismatch"
                )

                self.original[
                    original_id
                ] = record

        require(
            len(self.original) == 15887,
            "Original sequence population mismatch"
        )

        require(
            len(self.nonredundant) == 15571,
            "Nonredundant population mismatch"
        )


    @staticmethod
    def validate_sequence(record):

        sequence = record["sequence"]

        require(
            isinstance(sequence, str)
            and bool(sequence),
            "Missing amino acid sequence"
        )

        require(
            not any(
                char.isspace()
                for char in sequence
            ),
            "Unexpected sequence whitespace"
        )

        require(
            len(sequence)
            == int(record["sequence_length"]),
            "Sequence length mismatch"
        )

        require(
            sha_bytes(sequence.encode("ascii"))
            == record["sequence_sha256"],
            "Sequence checksum mismatch"
        )


def make_fasta_record(
    sequence_id,
    sequence
):

    require(
        bool(sequence_id)
        and not any(
            c.isspace()
            for c in sequence_id
        )
        and ">" not in sequence_id,
        "Invalid FASTA identifier"
    )

    lines = [f">{sequence_id}"]

    for start in range(
        0,
        len(sequence),
        FASTA_WIDTH
    ):

        lines.append(
            sequence[start:start + FASTA_WIDTH]
        )

    return "\n".join(lines) + "\n"


def build_fasta_exports(
    engine,
    source,
    scope="occurrence",
    occurrence_context="matching",
    identifier=None,
    filters=None,
    review_flag=None
):

    require(
        scope in {"occurrence", "sequence"},
        "Invalid FASTA scope"
    )

    require(
        occurrence_context in {
            "matching", "complete"
        },
        "Invalid occurrence context"
    )

    criteria = {

        "identifier": identifier,

        "filters": filters,

        "review_flag": review_flag
    }

    matching = retrieve_export_records(
        engine,
        scope="occurrence",
        **criteria
    )

    selected_ids = set(
        matching["nonredundant_a_id"]
    )

    if scope == "sequence":

        selected = retrieve_export_records(
            engine,
            scope="sequence",
            **criteria
        )

        require(
            set(selected["nonredundant_a_id"])
            == selected_ids,
            "Sequence-occurrence selection mismatch"
        )

    complete_catalogue = (
        retrieve_export_records(
            engine,
            scope="occurrence"
        )
    )

    complete = complete_catalogue.loc[
        complete_catalogue[
            "nonredundant_a_id"
        ].isin(selected_ids)
    ].copy()

    matching_ids = set(
        matching["original_domain_id"]
    )

    complete["matches_submitted_search"] = (
        complete["original_domain_id"]
        .isin(matching_ids)
    )

    require(
        matching_ids.issubset(
            set(
                complete["original_domain_id"]
            )
        ),
        "Incomplete occurrence context"
    )

    matching_counts = Counter(
        matching["nonredundant_a_id"]
    )

    complete_counts = Counter(
        complete["nonredundant_a_id"]
    )

    # Validate evidence identities against authentic sequences.

    for row in complete.itertuples(
        index=False
    ):

        original = source.original[
            row.original_domain_id
        ]

        require(
            original["nonredundant_A_id"]
            == row.nonredundant_a_id,
            "Nonredundant identity mismatch"
        )

        require(
            original["protein_key"]
            == row.protein_key,
            "Parent protein identity mismatch"
        )

        require(
            int(original["original_start"])
            == int(row.original_start)
            and
            int(original["original_end"])
            == int(row.original_end),
            "Coordinate identity mismatch"
        )

        require(
            original["sequence_sha256"]
            == row.sequence_sha256,
            "Evidence-sequence checksum mismatch"
        )

        require(
            int(original["sequence_length"])
            == int(row.domain_length_aa),
            "Evidence-sequence length mismatch"
        )

    if scope == "occurrence":

        chosen = (
            matching
            if occurrence_context == "matching"
            else complete
        )

        export_ids = sorted(
            chosen["original_domain_id"]
        )

        registry = source.original

    else:

        export_ids = sorted(selected_ids)

        registry = source.nonredundant

    fasta_records = []

    manifest = []

    additional_symbols = Counter()

    for export_id in export_ids:

        record = registry[export_id]

        sequence = record["sequence"]

        sequence_id = record[
            "nonredundant_A_id"
        ]

        source.validate_sequence(record)

        fasta_records.append(
            make_fasta_record(
                export_id,
                sequence
            )
        )

        additional_symbols.update(

            symbol

            for symbol in sequence

            if symbol not in
            "ACDEFGHIKLMNPQRSTVWY"
        )

        manifest.append({

            "fasta_id": export_id,

            "nonredundant_a_id": sequence_id,

            "sequence_length": len(sequence),

            "sequence_sha256":
                record["sequence_sha256"],

            "matching_occurrences":
                matching_counts[sequence_id],

            "complete_occurrences":
                complete_counts[sequence_id]
        })

    manifest_columns = [

        "fasta_id",

        "nonredundant_a_id",

        "sequence_length",

        "sequence_sha256",

        "matching_occurrences",

        "complete_occurrences"
    ]

    manifest_df = pd.DataFrame(
        manifest,
        columns=manifest_columns
    )

    fasta_name = (
        f"AscoNRPS_{scope}_{occurrence_context}.faa"
    )

    files = {

        fasta_name:
            "".join(fasta_records).encode("ascii"),

        "sequence_manifest.tsv":
            dataframe_to_bytes(
                manifest_df,
                "\t"
            ),

        "matching_occurrences.tsv":
            dataframe_to_bytes(
                matching,
                "\t"
            ),

        "complete_occurrence_context.tsv":
            dataframe_to_bytes(
                complete,
                "\t"
            )
    }

    metadata = {

        "stage": "18-F6-B2",

        "export_engine_version": "1.0",

        "created_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "portable_database_sha256":
            EXPECTED_DATABASE_SHA256,

        "scope": scope,

        "occurrence_context": occurrence_context,

        "search_criteria": criteria,

        "fasta_records": len(export_ids),

        "matching_occurrences": len(matching),

        "complete_context_occurrences":
            len(complete),

        "unique_sequences": len(selected_ids),

        "fasta_line_width": FASTA_WIDTH,

        "additional_amino_acid_symbols":
            dict(additional_symbols),

        "source_sequences_modified": False,

        "sequence_checksums_verified": True,

        "empty_result": len(export_ids) == 0,

        "new_functional_labels_assigned": 0,

        "new_evolutionary_labels_approved": 0,

        "public_redistribution_approved": False,
        'public_source_dataset_status': 'PUBLISHED',
        'public_source_dataset_doi': '10.5281/zenodo.25678462',
        'redistribution_notice': 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.',

        "scientific_status": (
            "Provisional computational evidence; "
            "sequence identity does not establish "
            "functional equivalence."
        ),

        "file_checksums": {

            name: sha_bytes(content)

            for name, content in files.items()
        }
    }

    files["fasta_export_metadata.json"] = (
        json.dumps(
            metadata,
            indent=2
        ) + "\n"
    ).encode("utf-8")

    files["SHA256SUMS.txt"] = (
        "\n".join(

            f"{sha_bytes(content)}  {name}"

            for name, content
            in sorted(files.items())

        ) + "\n"

    ).encode("utf-8")

    return files, metadata
