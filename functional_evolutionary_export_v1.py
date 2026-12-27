"""
AscoNRPS Step 18-F6-A1

Integrated functional-evolutionary
tabular evidence export engine.

Read-only scientific evidence.
No new functional or evolutionary labels.
"""

from datetime import datetime, timezone
from hashlib import sha256
import json

import pandas as pd


PAGE_SIZE = 1000

VALID_SCOPES = {
    "occurrence",
    "sequence"
}


def require(condition, message):

    if not condition:

        raise RuntimeError(message)


def sha_bytes(data):

    return sha256(data).hexdigest()


def retrieve_export_records(
    engine,
    scope="occurrence",
    identifier=None,
    filters=None,
    review_flag=None
):

    require(
        scope in VALID_SCOPES,
        f"Invalid export scope: {scope}"
    )

    criteria = {
        "identifier": identifier,
        "filters": (
            dict(filters)
            if filters is not None
            else None
        ),
        "review_flag": review_flag
    }

    if scope == "occurrence":

        count_function = (
            engine.count_occurrences
        )

        search_function = (
            engine.search_occurrences
        )

        identity_column = (
            "original_domain_id"
        )

    else:

        count_function = (
            engine.count_sequences
        )

        search_function = (
            engine.search_sequences
        )

        identity_column = (
            "nonredundant_a_id"
        )

    expected = int(
        count_function(**criteria)
    )

    require(
        expected >= 0,
        "Invalid expected record population"
    )

    pages = []

    if expected == 0:

        records = search_function(
            **criteria,
            limit=PAGE_SIZE,
            offset=0
        )

        require(
            isinstance(records, pd.DataFrame),
            "Query did not return a DataFrame"
        )

        require(
            records.empty,
            "Unexpected records in empty result"
        )

    else:

        for offset in range(
            0,
            expected,
            PAGE_SIZE
        ):

            page = search_function(
                **criteria,
                limit=PAGE_SIZE,
                offset=offset
            )

            require(
                isinstance(page, pd.DataFrame),
                "Query did not return a DataFrame"
            )

            expected_page_size = min(
                PAGE_SIZE,
                expected - offset
            )

            require(
                len(page) == expected_page_size,
                (
                    "Unexpected export page size "
                    f"at offset {offset}"
                )
            )

            pages.append(page)

        records = pd.concat(
            pages,
            ignore_index=True
        )

    require(
        len(records) == expected,
        "Export population mismatch"
    )

    if expected:

        require(
            identity_column in records.columns,
            (
                "Missing identity column: "
                f"{identity_column}"
            )
        )

        require(
            records[identity_column].notna().all(),
            "Missing scientific identifier"
        )

        require(
            records[
                identity_column
            ].is_unique,
            "Duplicate scientific identifiers"
        )

    return records


def dataframe_to_bytes(
    records,
    separator
):

    return records.to_csv(
        index=False,
        sep=separator,
        lineterminator="\n",
        na_rep=""
    ).encode("utf-8")


def build_tabular_exports(
    engine,
    scope="occurrence",
    identifier=None,
    filters=None,
    review_flag=None
):

    records = retrieve_export_records(
        engine=engine,
        scope=scope,
        identifier=identifier,
        filters=filters,
        review_flag=review_flag
    )

    prefix = (
        f"AscoNRPS_integrated_{scope}"
    )

    files = {

        f"{prefix}.csv":
            dataframe_to_bytes(
                records,
                ","
            ),

        f"{prefix}.tsv":
            dataframe_to_bytes(
                records,
                "\t"
            )
    }

    metadata = {

        "export_engine_version": "1.0",

        "stage": "18-F6-A1",

        "created_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "scope": scope,

        "search_criteria": {

            "identifier": identifier,

            "filters": filters,

            "review_flag": review_flag
        },

        "record_count": len(records),

        "columns": [
            str(column)
            for column in records.columns
        ],

        "complete_filtered_population": True,

        "application_page_limit_applied": False,

        "missing_value_policy": (
            "Missing values and empty strings "
            "may both appear as empty tabular cells."
        ),

        "scientific_status": (
            "Provisional computational evidence; "
            "not experimental functional confirmation."
        ),

        "new_functional_labels_assigned": 0,

        "new_evolutionary_labels_approved": 0,

        "public_redistribution_approved": False,
        'public_source_dataset_status': 'PUBLISHED',
        'public_source_dataset_doi': '10.5281/zenodo.25678462',
        'redistribution_notice': 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.',

        "file_checksums": {

            name: sha_bytes(content)

            for name, content in files.items()
        }
    }

    files["export_metadata.json"] = (
        json.dumps(
            metadata,
            indent=2,
            ensure_ascii=False
        ) + "\n"
    ).encode("utf-8")

    checksums = "\n".join(

        f"{sha_bytes(content)}  {name}"

        for name, content in sorted(
            files.items()
        )
    )

    files["SHA256SUMS.txt"] = (
        checksums + "\n"
    ).encode("utf-8")

    return files, metadata
