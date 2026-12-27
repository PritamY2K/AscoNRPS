"""
AscoNRPS Step 18-F6-D1-B

Unified scientific export package.

Combines validated scientific evidence,
authentic FASTA and analytical outputs.
"""

from io import BytesIO
from pathlib import PurePosixPath
from datetime import datetime, timezone
from importlib.metadata import version
import platform
import json
import zipfile

from phylogenetic_query_export_v1 import (
    verify_sources
)

from functional_evolutionary_export_v1 import (
    retrieve_export_records,
    build_tabular_exports,
    sha_bytes
)

from functional_evolutionary_fasta_export_v1 import (
    build_fasta_exports
)

from functional_evolutionary_analytics_export_v1 import (
    build_association_exports,
    build_coverage_exports,
    json_safe
)


SOURCE_SHA256 = {

    "AscoNRPS_portable_v1.0.sqlite":
        "228b459d8fdee5ac353c14f088237b61a062409fb73d3523c0d904cf6207642b",

    "AscoNRPS_phylogenetic_placement_v1.0.sqlite":
        "772c8b10433a5554dd3fe711f89d072808ad17133c501b704fe305e06b7c19b5",

    "AscoNRPS_reference_annotation_v1.0.sqlite":
        "745a7e60489120d8b0c8316a2043a5bab15e195a5bd8084c4bb49ced60d3df5d"
}


def require(condition, message):

    if not condition:

        raise RuntimeError(message)


def json_bytes(data):

    return (

        json.dumps(
            json_safe(data),
            indent=2,
            ensure_ascii=False,
            allow_nan=False
        ) + "\n"

    ).encode("utf-8")


def add_component(
    package_files,
    prefix,
    component_files
):

    for name, content in component_files.items():

        path = PurePosixPath(name)

        require(
            not path.is_absolute()
            and ".." not in path.parts
            and "\\" not in name,
            "Unsafe package member name"
        )

        target = f"{prefix}/{name}"

        require(
            target not in package_files,
            "Duplicate package member"
        )

        require(
            isinstance(content, bytes),
            "Invalid package content"
        )

        package_files[target] = content


def encode_zip(files):

    buffer = BytesIO()

    with zipfile.ZipFile(

        buffer,

        mode="w",

        compression=zipfile.ZIP_DEFLATED,

        compresslevel=6

    ) as archive:

        for name, content in sorted(
            files.items()
        ):

            archive.writestr(
                name,
                content
            )

    return buffer.getvalue()


def verify_package(package):

    with zipfile.ZipFile(
        BytesIO(package)
    ) as archive:

        require(
            archive.testzip() is None,
            "ZIP integrity failure"
        )

        names = archive.namelist()

        require(
            len(names) == len(set(names)),
            "Duplicate archive entries"
        )

        manifest = json.loads(
            archive.read(
                "package_manifest.json"
            )
        )

        expected = set(
            manifest["files"]
        ) | {

            "package_manifest.json",

            "SHA256SUMS.txt"
        }

        require(
            expected == set(names),
            "Package member population mismatch"
        )

        for name, value in (
            manifest["files"].items()
        ):

            content = archive.read(name)

            require(
                len(content)
                == value["bytes"],
                f"File size mismatch: {name}"
            )

            require(
                sha_bytes(content)
                == value["sha256"],
                f"Checksum mismatch: {name}"
            )

        verified = set()

        for line in (

            archive.read("SHA256SUMS.txt")

            .decode("utf-8")

            .splitlines()
        ):

            digest, name = line.split(
                "  ", 1
            )

            require(
                name not in verified,
                "Duplicate checksum entry"
            )

            require(
                sha_bytes(
                    archive.read(name)
                ) == digest,
                "Package checksum mismatch"
            )

            verified.add(name)

        require(
            verified == set(names) - {
                "SHA256SUMS.txt"
            },
            "Incomplete package checksum coverage"
        )

    return manifest


def build_scientific_package(
    engine,
    source,
    scope="occurrence",
    occurrence_context="matching",
    identifier=None,
    filters=None,
    review_flag=None,
    analytics=None,
    include_static=False
):

    require(
        bool(verify_sources()),
        "Protected database verification failed"
    )

    criteria = {

        "identifier": identifier,

        "filters": filters,

        "review_flag": review_flag
    }

    files = {}

    tabular, tabular_meta = (
        build_tabular_exports(

            engine,

            scope=scope,

            **criteria
        )
    )

    add_component(
        files,
        "tabular",
        tabular
    )

    selected_records = retrieve_export_records(

        engine,

        scope=scope,

        **criteria
    )

    require(
        len(selected_records)
        == tabular_meta["record_count"],
        "Tabular population mismatch"
    )

    # Preserve null values separately from
    # genuinely empty strings where available
    # in the query-engine output.

    data_records = [

        {

            str(key): json_safe(value)

            for key, value in row.items()
        }

        for row in selected_records.to_dict(
            orient="records"
        )
    ]

    files["tabular/evidence_records.json"] = (
        json_bytes(data_records)
    )

    fasta, fasta_meta = build_fasta_exports(

        engine,

        source,

        scope=scope,

        occurrence_context=occurrence_context,

        **criteria
    )

    add_component(
        files,
        "sequences",
        fasta
    )

    if scope == "occurrence":

        require(
            tabular_meta["record_count"]
            == fasta_meta["matching_occurrences"],
            "Tabular-FASTA occurrence mismatch"
        )

        if occurrence_context == "matching":

            require(
                tabular_meta["record_count"]
                == fasta_meta["fasta_records"],
                "Matching FASTA population mismatch"
            )

    else:

        require(
            tabular_meta["record_count"]
            == fasta_meta["unique_sequences"]
            == fasta_meta["fasta_records"],
            "Tabular-FASTA sequence mismatch"
        )

    analytics_meta = None

    if analytics is not None:

        options = dict(analytics)

        kind = options.pop(
            "kind",
            None
        )

        if kind == "association":

            allowed = {

                "row_field",

                "column_field",

                "unit",

                "mode",

                "visualization"
            }

            require(
                set(options).issubset(allowed),
                "Invalid association export parameters"
            )

            analytical_files, analytics_meta = (
                build_association_exports(

                    engine,

                    include_static=include_static,

                    **criteria,

                    **options
                )
            )

        elif kind == "coverage":

            require(
                set(options).issubset(
                    {"unit", "mode"}
                ),
                "Invalid coverage export parameters"
            )

            analytical_files, analytics_meta = (
                build_coverage_exports(

                    engine,

                    include_static=include_static,

                    **criteria,

                    **options
                )
            )

        else:

            raise RuntimeError(
                "Unknown analytical export type"
            )

        add_component(
            files,
            "analytics",
            analytical_files
        )

    files["README.txt"] = (
        "AscoNRPS scientific evidence export\n"
        "Database version: 1.0\n\n"
        "This package contains provisional "
        "computational scientific evidence.\n"
        "It does not establish experimentally "
        "confirmed biological function.\n\n"
        "Tabular evidence follows the submitted "
        "search criteria.\n"
        "Complete occurrence context may include "
        "additional occurrences outside the filters.\n"
        "Sequence memberships may be nonexclusive.\n"
        "SF00 denotes unresolved classification.\n"
        "Missing phylogenetic evidence must not "
        "be interpreted as zero placement weight.\n\n"
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution.\n"
    ).encode("utf-8")

    require(
        bool(verify_sources()),
        "Final source database verification failed"
    )

    manifest = {

        "package_version": "1.0",

        "database_version": "1.0",

        "stage": "18-F6-D1-B",

        "created_utc": datetime.now(
            timezone.utc
        ).isoformat(),

        "search_criteria": criteria,

        "scope": scope,

        "occurrence_context":
            occurrence_context,

        "source_database_sha256":
            SOURCE_SHA256,

        "protected_sources_verified": True,

        "matching_occurrences":
            fasta_meta["matching_occurrences"],

        "unique_sequences":
            fasta_meta["unique_sequences"],

        "complete_context_occurrences":
            fasta_meta["complete_context_occurrences"],

        "tabular_records":
            tabular_meta["record_count"],

        "fasta_records":
            fasta_meta["fasta_records"],

        "analytics":
            analytics_meta,

        "software": {

            "python": platform.python_version(),

            "pandas": version("pandas"),

            "plotly": version("plotly")
        },

        "new_functional_labels_assigned": 0,

        "new_evolutionary_labels_approved": 0,

        "public_redistribution_approved": False,
        'public_source_dataset_status': 'PUBLISHED',
        'public_source_dataset_doi': '10.5281/zenodo.25678462',
        'redistribution_notice': 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.',

        "files": {

            name: {

                "bytes": len(content),

                "sha256": sha_bytes(content)
            }

            for name, content in sorted(
                files.items()
            )
        }
    }

    files["package_manifest.json"] = (
        json_bytes(manifest)
    )

    files["SHA256SUMS.txt"] = (

        "\n".join(

            f"{sha_bytes(content)}  {name}"

            for name, content in sorted(
                files.items()
            )

        ) + "\n"

    ).encode("utf-8")

    package = encode_zip(files)

    verify_package(package)

    return package, manifest
