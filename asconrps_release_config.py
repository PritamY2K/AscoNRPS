
"""Portable database configuration for AscoNRPS."""

from pathlib import Path
import os

DATA = Path(__file__).resolve().parent / "data"


def database_path(variable, filename):

    return Path(
        os.environ.get(
            variable,
            str(DATA / filename)
        )
    ).expanduser().resolve()


PORTABLE_DB = database_path(
    "ASCONRPS_PORTABLE_DB",
    "AscoNRPS_portable_v1.0.sqlite"
)

PLACEMENT_DB = database_path(
    "ASCONRPS_PLACEMENT_DB",
    "AscoNRPS_phylogenetic_placement_v1.0.sqlite"
)

ANNOTATION_DB = database_path(
    "ASCONRPS_ANNOTATION_DB",
    "AscoNRPS_reference_annotation_v1.0.sqlite"
)
