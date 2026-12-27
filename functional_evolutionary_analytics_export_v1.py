"""
AscoNRPS Step 18-F6-C1

Scientific association matrices and
publication-quality figure exports.

Uses validated scientific query and
visualization engines without relabeling.
"""

from datetime import datetime, timezone
from collections.abc import Mapping

import json
import math
import pandas as pd
import numpy as np

from functional_evolutionary_export_v1 import (
    sha_bytes
)

from functional_evolutionary_visualization_v1 import (
    association_heatmap,
    association_sankey,
    phylogenetic_coverage_figure
)


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def json_safe(value):

    if isinstance(value, Mapping):

        return {

            str(key): json_safe(item)

            for key, item in value.items()
        }

    if isinstance(value, pd.DataFrame):

        return json_safe(
            value.to_dict(orient="split")
        )

    if isinstance(value, pd.Series):

        return json_safe(
            value.to_dict()
        )

    if isinstance(
        value,
        (list, tuple, np.ndarray)
    ):

        return [
            json_safe(item)
            for item in value
        ]

    if isinstance(value, np.generic):

        return json_safe(value.item())

    if value is pd.NA or value is pd.NaT:

        return None

    if isinstance(value, float):

        if not math.isfinite(value):

            return None

    return value


def table_bytes(
    dataframe,
    separator,
    include_index=False
):

    return dataframe.to_csv(
        sep=separator,
        index=include_index,
        lineterminator="\n",
        na_rep=""
    ).encode("utf-8")


def render_figure_exports(
    figure,
    prefix,
    include_static=True,
    width=1600,
    height=1000,
    scale=2
):

    require(
        width > 0 and height > 0,
        "Invalid figure dimensions"
    )

    require(
        scale > 0,
        "Invalid image scale"
    )

    files = {

        f"{prefix}.html":

            figure.to_html(
                full_html=True,
                include_plotlyjs=True
            ).encode("utf-8"),

        f"{prefix}.plotly.json":

            figure.to_json().encode("utf-8")
    }

    if include_static:

        files[f"{prefix}.png"] = (
            figure.to_image(
                format="png",
                width=width,
                height=height,
                scale=scale
            )
        )

        files[f"{prefix}.svg"] = (
            figure.to_image(
                format="svg",
                width=width,
                height=height
            )
        )

    return files


def finalize_exports(
    files,
    metadata
):

    metadata = json_safe(metadata)

    metadata["created_utc"] = (
        datetime.now(
            timezone.utc
        ).isoformat()
    )

    metadata["new_functional_labels_assigned"] = 0

    metadata["new_evolutionary_labels_approved"] = 0

    metadata["public_redistribution_approved"] = False
    metadata['public_source_dataset_status'] = 'PUBLISHED'
    metadata['public_source_dataset_doi'] = '10.5281/zenodo.25678462'
    metadata['redistribution_notice'] = 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.'

    metadata["file_checksums"] = {

        name: sha_bytes(content)

        for name, content in files.items()
    }

    files["analytics_export_metadata.json"] = (
        json.dumps(
            metadata,
            indent=2,
            ensure_ascii=False,
            allow_nan=False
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


def build_association_exports(
    engine,
    row_field,
    column_field,
    unit="occurrence",
    mode="count",
    visualization="heatmap",
    identifier=None,
    filters=None,
    review_flag=None,
    include_static=True
):

    require(
        unit in {
            "occurrence",
            "sequence_membership"
        },
        "Invalid association counting unit"
    )

    require(
        mode in {
            "count",
            "percentage"
        },
        "Invalid matrix display mode"
    )

    require(
        visualization in {
            "heatmap",
            "sankey"
        },
        "Invalid association visualization"
    )

    require(
        not (
            visualization == "sankey"
            and mode != "count"
        ),
        "Sankey exports require count mode"
    )

    criteria = {

        "identifier": identifier,

        "filters": filters,

        "review_flag": review_flag
    }

    counts, percentages, association_metadata = (
        engine.association(
            row_field,
            column_field,
            unit=unit,
            **criteria
        )
    )

    require(
        isinstance(counts, pd.DataFrame)
        and isinstance(percentages, pd.DataFrame),
        "Association engine returned invalid tables"
    )

    require(
        counts.index.equals(
            percentages.index
        )
        and counts.columns.equals(
            percentages.columns
        ),
        "Count-percentage axis mismatch"
    )

    if visualization == "heatmap":

        figure = association_heatmap(
            engine,
            row_field=row_field,
            column_field=column_field,
            unit=unit,
            mode=mode,
            **criteria
        )

    else:

        figure = association_sankey(
            engine,
            row_field=row_field,
            column_field=column_field,
            unit=unit,
            **criteria
        )

    files = {

        "association_counts.csv":

            table_bytes(
                counts,
                ",",
                include_index=True
            ),

        "association_counts.tsv":

            table_bytes(
                counts,
                "\t",
                include_index=True
            ),

        "association_percentages.csv":

            table_bytes(
                percentages,
                ",",
                include_index=True
            ),

        "association_percentages.tsv":

            table_bytes(
                percentages,
                "\t",
                include_index=True
            )
    }

    prefix = (
        f"association_{visualization}_{mode}"
    )

    files.update(
        render_figure_exports(
            figure,
            prefix,
            include_static=include_static
        )
    )

    metadata = {

        "stage": "18-F6-C1",

        "export_type": "association",

        "row_field": row_field,

        "column_field": column_field,

        "counting_unit": unit,

        "display_mode": mode,

        "visualization": visualization,

        "search_criteria": criteria,

        "matrix_shape": list(counts.shape),

        "matrix_cell_population":
            int(counts.to_numpy().sum()),

        "original_association_metadata":
            association_metadata,

        "static_exports_included":
            include_static,

        "png_pixel_dimensions":
            [3200, 2000] if include_static else None,

        "svg_canvas_dimensions":
            [1600, 1000] if include_static else None,

        "scientific_status": (
            "Provisional computational evidence. "
            "Sequence memberships may be "
            "nonexclusive. Association does not "
            "establish biological function."
        )
    }

    return finalize_exports(
        files,
        metadata
    )


def build_coverage_exports(
    engine,
    unit="unique_sequence",
    mode="count",
    identifier=None,
    filters=None,
    review_flag=None,
    include_static=True
):

    require(
        unit in {
            "unique_sequence",
            "occurrence"
        },
        "Invalid coverage counting unit"
    )

    require(
        mode in {"count", "percentage"},
        "Invalid coverage display mode"
    )

    criteria = {

        "identifier": identifier,

        "filters": filters,

        "review_flag": review_flag
    }

    complete = engine.evolutionary_coverage(
        **criteria
    )

    require(
        isinstance(complete, pd.DataFrame),
        "Invalid coverage data"
    )

    selected = complete.loc[

        complete["counting_unit"] == unit

    ].copy()

    figure = phylogenetic_coverage_figure(
        engine,
        unit=unit,
        mode=mode,
        **criteria
    )

    files = {

        "phylogenetic_coverage_complete.tsv":

            table_bytes(
                complete,
                "\t"
            ),

        "phylogenetic_coverage_selected.tsv":

            table_bytes(
                selected,
                "\t"
            ),

        "phylogenetic_coverage_selected.csv":

            table_bytes(
                selected,
                ","
            )
    }

    files.update(
        render_figure_exports(
            figure,
            f"phylogenetic_coverage_{unit}_{mode}",
            include_static=include_static
        )
    )

    metadata = {

        "stage": "18-F6-C1",

        "export_type": "phylogenetic_coverage",

        "counting_unit": unit,

        "display_mode": mode,

        "search_criteria": criteria,

        "selected_table_rows": len(selected),

        "complete_table_rows": len(complete),

        "static_exports_included":
            include_static,

        "scientific_status": (
            "Three-tree evidence records and "
            "available primary Tree C placements "
            "are distinct evidence categories. "
            "Missing evidence must not be "
            "interpreted as zero placement weight."
        )
    }

    return finalize_exports(
        files,
        metadata
    )
