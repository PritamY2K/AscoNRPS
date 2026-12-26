"""
AscoNRPS v1.0
Publication-quality phylogenetic figure export engine.

Generates high-resolution PNG and vector SVG images
without modifying the original interactive figure
or protected scientific databases.
"""

from io import BytesIO

from PIL import Image

import xml.etree.ElementTree as ET

import plotly.graph_objects as go


EXPORT_ENGINE_VERSION = "1.0"


def require(condition, message):

    if not condition:

        raise RuntimeError(message)


def make_static_figures(fig, layout):

    require(
        layout in ("Circular", "Rectangular"),
        "Unsupported tree layout"
    )

    # Preserve original interactive figure.

    original = fig.to_json()

    export_fig = go.Figure(fig)

    # Configure publication dimensions.

    if layout == "Circular":

        width = 1400
        height = 1300

    else:

        width = 1400
        height = 2000

    scale = 2

    export_fig.update_layout(

        width=width,

        height=height,

        autosize=False,

        margin=dict(
            l=75,
            r=75,
            t=110,
            b=190
        )
    )

    # ------------------------------------------------
    # Generate high-resolution PNG.
    # ------------------------------------------------

    png = export_fig.to_image(

        format="png",

        width=width,

        height=height,

        scale=scale

    )

    with Image.open(BytesIO(png)) as image:

        require(
            image.format == "PNG",
            "Incorrect PNG image format"
        )

        require(
            image.size == (
                width * scale,
                height * scale
            ),
            "PNG dimension mismatch"
        )

        image.verify()

    # ------------------------------------------------
    # Generate vector SVG.
    # ------------------------------------------------

    svg = export_fig.to_image(

        format="svg",

        width=width,

        height=height

    )

    root = ET.fromstring(svg)

    require(
        root.tag.endswith("svg"),
        "Invalid SVG document"
    )

    # ------------------------------------------------
    # Inventory SVG graphical elements.
    # ------------------------------------------------

    paths = [

        node

        for node in root.iter()

        if node.tag.split("}")[-1] == "path"

    ]

    markers = [

        node

        for node in paths

        if "point" in
        node.attrib.get("class", "").split()

    ]

    branch_paths = [

        node

        for node in paths

        if "js-line" in
        node.attrib.get("class", "").split()

    ]

    raster_images = [

        node

        for node in root.iter()

        if node.tag.split("}")[-1] == "image"

    ]

    require(
        len(branch_paths) > 0,
        "No rendered tree branch paths found"
    )

    require(
        len(markers) >= 203,
        "Insufficient rendered marker population"
    )

    require(
        len(raster_images) == 0,
        "Unexpected raster content inside SVG"
    )

    # ------------------------------------------------
    # Verify original figure immutability.
    # ------------------------------------------------

    require(

        fig.to_json() == original,

        "Original interactive figure modified"

    )

    metadata = {

        "export_engine_version":
            EXPORT_ENGINE_VERSION,

        "layout":
            layout,

        "png_width_pixels":
            width * scale,

        "png_height_pixels":
            height * scale,

        "png_file_bytes":
            len(png),

        "svg_width":
            width,

        "svg_height":
            height,

        "svg_file_bytes":
            len(svg),

        "svg_path_elements":
            len(paths),

        "svg_marker_elements":
            len(markers),

        "svg_branch_path_elements":
            len(branch_paths),

        "svg_raster_images":
            len(raster_images),

        "original_figure_modified":
            False

    }

    return png, svg, metadata
