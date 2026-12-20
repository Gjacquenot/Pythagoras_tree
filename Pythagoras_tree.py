"""Create a Pythagoras tree in SVG (and optionally PNG) format.

The Pythagoras tree is a plane fractal constructed from squares.
Requires numpy, and matplotlib for the colormaps and the PNG output.

Get started with: ``python Pythagoras_tree.py --help``
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Sequence
from math import atan2, ceil, pi, sqrt
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.colors import Colormap, rgb2hex
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

__all__ = [
    "get_list_of_colormaps",
    "is_colormap",
    "main",
    "pythagor_tree_plot",
    "pythagor_tree_write2svg",
    "pythagoras_tree",
]

#: Colormaps suggested in the command line help. Any matplotlib colormap works.
SUGGESTED_COLORMAPS = (
    "autumn",
    "bone",
    "cool",
    "copper",
    "flag",
    "gray",
    "hot",
    "hsv",
    "jet",
    "pink",
    "prism",
    "spring",
    "summer",
    "winter",
)

_SVG_PIXELS_PER_UNIT = 100


def pythagoras_tree(ratio: float = 1.0, nb_levels: int = 12) -> np.ndarray:
    """Compute a Pythagoras tree.

    The Pythagoras tree is a plane fractal constructed from squares.
    It is named after Pythagoras because each triple of touching squares
    encloses a right triangle, in a configuration traditionally used to
    depict the Pythagorean theorem.
    https://en.wikipedia.org/wiki/Pythagoras_tree_(fractal)

    Args:
        ratio: Relative length (> 0) of one side of the right-angled
            triangle, the other side being one. Use 1 for a symmetric tree.
        nb_levels: Level of recursion (>= 0).

    Returns:
        An array with ``2 ** (nb_levels + 1) - 1`` rows and 5 columns.
        Each row describes one square:

        - columns 0 and 1: bottom-left position of the square,
        - column 2: orientation angle of the square (radians),
        - column 3: size of the square,
        - column 4: level of recursion of the square.

        The first row is the root of the tree, always ``[0, -1, 0, 1, 0]``.
        The square at row ``i`` has its two children at rows ``2 * i + 1``
        and ``2 * i + 2``.
    """
    if ratio <= 0:
        raise ValueError("ratio has to be greater than zero")
    if int(nb_levels) != float(nb_levels):
        raise ValueError("The number of levels has to be an integer")
    nb_levels = int(nb_levels)
    if nb_levels < 0:
        raise ValueError("The number of levels has to be non-negative")

    c_d = sqrt(1.0 + ratio**2)
    # Normalized lengths of the two children
    c_1 = 1.0 / c_d
    c_2 = ratio / c_d
    # Translation pattern
    tr_pat = np.array(
        [[0.0, 1.0 / (1.0 + ratio**2)], [1.0, 1.0 + ratio / (1.0 + ratio**2)]]
    )
    # Rotation angles of the two children
    alpha1 = atan2(ratio, 1.0)
    alpha2 = alpha1 - pi / 2.0

    nb_elements = 2 ** (nb_levels + 1) - 1
    pt_array = np.zeros((nb_elements, 5))
    pt_array[0, :4] = [0.0, -1.0, 0.0, 1.0]

    # Level of each square: row i belongs to level floor(log2(i + 1))
    for level in range(nb_levels + 1):
        pt_array[2**level - 1 : 2 ** (level + 1) - 1, 4] = level

    def mat_rot(angle_rad: float) -> np.ndarray:
        c_a, s_a = np.cos(angle_rad), np.sin(angle_rad)
        return np.array([[c_a, -s_a], [s_a, c_a]])

    # Position and size of each square with respect to its parent
    for i in range(1, nb_elements, 2):
        x_p, y_p, theta_p, size_p, _ = pt_array[(i - 1) // 2]
        t_m = size_p * mat_rot(theta_p) @ tr_pat
        t_x = t_m[0, :] + x_p
        t_y = t_m[1, :] + y_p
        theta1 = (theta_p + alpha1) % (2.0 * pi)
        theta2 = (theta_p + alpha2) % (2.0 * pi)
        pt_array[i, :4] = [t_x[0], t_y[0], theta1, size_p * c_1]
        pt_array[i + 1, :4] = [t_x[1], t_y[1], theta2, size_p * c_2]
    return pt_array


def _bounds(pt_array: np.ndarray) -> tuple[float, float, float, float]:
    """Return a bounding box ``(min_x, max_x, min_y, max_y)`` of the tree."""
    margin = pt_array[-1, 3] + 0.1
    diag = sqrt(2) * pt_array[:, 3]
    return (
        float(np.min(pt_array[:, 0] - diag) - margin),
        float(np.max(pt_array[:, 0] + diag) + margin),
        float(np.min(pt_array[:, 1]) - margin),
        float(np.max(pt_array[:, 1] + diag) + margin),
    )


def _get_colormap(colormap_name: str) -> Colormap:
    return mpl.colormaps[colormap_name]


def default_filename(
    ratio: float, nb_levels: int, colormap_name: str, extension: str
) -> str:
    """Return the default file name of an image of the tree."""
    ratio_str = str(ratio).replace(".", "_")
    return f"Pythagoras_tree_{ratio_str}__{nb_levels}__{colormap_name}.{extension}"


_SVG_METADATA = """\
\t<title>Pythagoras tree</title>
\t<metadata>
\t\t<rdf:RDF>
\t\t\t<cc:Work
\t\t\t\trdf:about="">
\t\t\t\t<dc:format>image/svg+xml</dc:format>
\t\t\t\t<dc:type
\t\t\t\t\trdf:resource="http://purl.org/dc/dcmitype/StillImage"/>
\t\t\t\t<dc:title>Pythagoras tree</dc:title>
\t\t\t\t<dc:creator>
\t\t\t\t\t<cc:Agent>
\t\t\t\t\t\t<dc:title>Guillaume Jacquenot</dc:title>
\t\t\t\t\t</cc:Agent>
\t\t\t\t</dc:creator>
\t\t\t\t<cc:license
\t\t\t\t\t\trdf:resource="http://creativecommons.org/licenses/by-nc-sa/3.0/"/>
\t\t\t</cc:Work>
\t\t\t<cc:License
\t\t\t\trdf:about="http://creativecommons.org/licenses/by-nc-sa/3.0/">
\t\t\t\t<cc:permits
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#Reproduction"/>
\t\t\t\t<cc:permits
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#Distribution"/>
\t\t\t\t<cc:requires
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#Notice"/>
\t\t\t\t<cc:requires
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#Attribution"/>
\t\t\t\t<cc:prohibits
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#CommercialUse"/>
\t\t\t\t<cc:permits
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#DerivativeWorks"/>
\t\t\t\t<cc:requires
\t\t\t\t\trdf:resource="http://creativecommons.org/ns#ShareAlike"/>
\t\t\t</cc:License>
\t\t</rdf:RDF>
\t</metadata>
"""


def _svg_write_metadata(write: Callable[[str], object]) -> None:
    write(_SVG_METADATA)


def pythagor_tree_write2svg(
    pt_array: np.ndarray,
    ratio: float = 0.8,
    nb_levels: int = 12,
    colormap_name: str = "summer",
    output_filename: str | Path | None = None,
    display_metadata: bool = True,
) -> Path:
    """Write a vectorial (SVG) image of the tree.

    When ``output_filename`` is not given, the file name is generated from
    ``ratio``, ``nb_levels`` and ``colormap_name`` and the file is written
    in the current folder.

    Returns:
        The path of the written file.
    """
    nb_pixels = _SVG_PIXELS_PER_UNIT
    min_x, max_x, min_y, max_y = _bounds(pt_array)
    colormap = _get_colormap(colormap_name)
    fig_w = ceil(nb_pixels * (max_x - min_x))
    fig_h = ceil(nb_pixels * (max_y - min_y))
    if output_filename is None:
        output_filename = default_filename(ratio, nb_levels, colormap_name, "svg")
    path = Path(output_filename)

    with path.open("w", encoding="utf-8") as fid:
        write = fid.write
        write('<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n')
        if not display_metadata:
            write('<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN"\n')
            write('  "http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">\n')
        write(f'<svg width="{fig_w}" height="{fig_h}" version="1.1"\n')
        if display_metadata:
            write('\txmlns:dc="http://purl.org/dc/elements/1.1/"\n')
            write('\txmlns:cc="http://creativecommons.org/ns#"\n')
            write('\txmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"\n')
        write('\txmlns:svg="http://www.w3.org/2000/svg"\n')
        write('\txmlns="http://www.w3.org/2000/svg"\n')
        write('\txmlns:xlink="http://www.w3.org/1999/xlink">\n')
        if display_metadata:
            _svg_write_metadata(write)
        write("\t<defs>\n")
        write(f'\t\t<rect width="{nb_pixels}" height="{nb_pixels}" \n')
        write('\t\t\tx="0" y="0"\n')
        write('\t\t\tstyle="fill-opacity:1;stroke:#00d900;stroke-opacity:1"\n')
        write('\t\t\tid="squa"\n')
        write("\t\t/>\n")
        write("\t</defs>\n")
        write(
            f'\t<g transform="translate({round(nb_pixels * max_x)} '
            f'{round(nb_pixels * max_y)}) rotate(180) " >\n'
        )
        for level in range(nb_levels + 1):
            color = rgb2hex(colormap(1.0 - level / (nb_levels + 1)))
            write(f'\t\t<g style="fill:{color};" >\n')
            for k in range(2**level - 1, 2 ** (level + 1) - 1):
                x_k, y_k, theta_k, size_k, _ = pt_array[k]
                write(
                    '\t\t\t<use xlink:href="#squa" '
                    f'transform="translate({nb_pixels * x_k:+010.5f} '
                    f"{nb_pixels * y_k:+010.5f}) "
                    f'rotate({theta_k * 180 / pi:3.1f}) scale({size_k:8.6f})" />\n'
                )
            write("\t\t</g>\n")
        write("\t</g>\n")
        write("</svg>\n")
    return path


def pythagor_tree_plot(
    pt_array: np.ndarray,
    colormap_name: str = "summer",
    output_filename: str | Path = "lm.png",
    dpi: int = 300,
) -> Path:
    """Write a raster (PNG) image of the tree with matplotlib.

    Returns:
        The path of the written file.
    """
    colormap = _get_colormap(colormap_name)
    nb_levels = pt_array[-1, 4]
    fig = Figure()
    axis = fig.subplots()
    for x_i, y_i, theta_i, size_i, level_i in pt_array:
        axis.add_patch(
            Rectangle(
                (x_i, y_i),
                size_i,
                size_i,
                angle=theta_i * 180.0 / pi,
                edgecolor="none",
                facecolor=colormap(1.0 - level_i / (nb_levels + 1)),
            )
        )
    min_x, max_x, min_y, max_y = _bounds(pt_array)
    axis.set_xlim(min_x, max_x)
    axis.set_ylim(min_y, max_y)
    axis.set_aspect("equal", adjustable="box")
    axis.axis("off")
    path = Path(output_filename)
    fig.savefig(path, bbox_inches="tight", dpi=dpi)
    return path


def get_list_of_colormaps() -> list[str]:
    """Return the list of available colormaps."""
    return sorted(mpl.colormaps)


def is_colormap(cmap: str) -> bool:
    """Return True if ``cmap`` is a valid colormap name."""
    return cmap in mpl.colormaps


def _colormap_type(value: str) -> str:
    if not is_colormap(value):
        raise argparse.ArgumentTypeError(
            f"invalid colormap {value!r}; suggested values are: "
            + ", ".join(SUGGESTED_COLORMAPS)
        )
    return value


def _positive_float(value: str) -> float:
    number = float(value)
    if number <= 0:
        raise argparse.ArgumentTypeError(f"{value} is not strictly positive")
    return number


def _non_negative_int(value: str) -> int:
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError(f"{value} is negative")
    return number


def build_parser() -> argparse.ArgumentParser:
    """Return the command line parser."""
    parser = argparse.ArgumentParser(
        description="This script creates a SVG image of a Pythagoras tree, "
        "a plane fractal constructed from squares."
    )
    parser.add_argument(
        "-r",
        "--ratio",
        type=_positive_float,
        default=1.0,
        help="r (r > 0) is the relative length of one of the sides of the "
        "right-angled triangle. The second side of the right angle is taken "
        "to be one. To have a symmetric tree, r has to be 1.",
    )
    parser.add_argument(
        "-l",
        "--level",
        type=_non_negative_int,
        default=10,
        help="n is the level of recursion. The number of elements of the "
        "tree is equal to 2**(n+1)-1. A reasonable number for n is 10.",
    )
    parser.add_argument(
        "-p",
        "--plot",
        action="store_true",
        help="Also export the tree as a PNG image with matplotlib.",
    )
    parser.add_argument(
        "-c",
        "--colormap",
        type=_colormap_type,
        default="summer",
        help="Matplotlib colormap used to color the different levels of the "
        "tree. Any matplotlib colormap is accepted, e.g. "
        + " ".join(SUGGESTED_COLORMAPS),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path(),
        help="Folder where the images are written (default: current folder).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """Command line entry point."""
    args = build_parser().parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Each row of the array represents a single square of the tree
    pt_array = pythagoras_tree(ratio=args.ratio, nb_levels=args.level)

    if args.plot:
        pythagor_tree_plot(
            pt_array,
            colormap_name=args.colormap,
            output_filename=args.output_dir
            / default_filename(args.ratio, args.level, args.colormap, "png"),
        )

    pythagor_tree_write2svg(
        pt_array,
        args.ratio,
        args.level,
        args.colormap,
        output_filename=args.output_dir
        / default_filename(args.ratio, args.level, args.colormap, "svg"),
    )


if __name__ == "__main__":
    main()
