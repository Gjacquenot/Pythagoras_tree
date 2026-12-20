"""Tests for Pythagoras_tree.py."""

import xml.etree.ElementTree as ET
from math import pi, sqrt

import numpy as np
import pytest

import Pythagoras_tree as pt


@pytest.mark.parametrize("nb_levels", [0, 1, 5])
def test_shape_and_levels(nb_levels):
    tree = pt.pythagoras_tree(1.0, nb_levels)
    assert tree.shape == (2 ** (nb_levels + 1) - 1, 5)
    expected_levels = np.floor(np.log2(np.arange(1, tree.shape[0] + 1)))
    np.testing.assert_array_equal(tree[:, 4], expected_levels)


def test_root_square():
    tree = pt.pythagoras_tree(0.7, 3)
    np.testing.assert_allclose(tree[0], [0.0, -1.0, 0.0, 1.0, 0.0])


@pytest.mark.parametrize("ratio", [0.5, 1.0, 2.0])
def test_children_satisfy_pythagorean_theorem(ratio):
    tree = pt.pythagoras_tree(ratio, 4)
    for i in range(tree.shape[0] // 2):
        parent, left, right = tree[i, 3], tree[2 * i + 1, 3], tree[2 * i + 2, 3]
        assert left**2 + right**2 == pytest.approx(parent**2)
        assert right / left == pytest.approx(ratio)


def test_symmetric_tree_first_children():
    tree = pt.pythagoras_tree(1.0, 1)
    np.testing.assert_allclose(tree[1, 2], pi / 4)
    np.testing.assert_allclose(tree[2, 2], 2 * pi - pi / 4)
    np.testing.assert_allclose(tree[1:, 3], [1 / sqrt(2)] * 2)


@pytest.mark.parametrize(
    ("ratio", "nb_levels"), [(0.0, 2), (-1.0, 2), (1.0, 2.5), (1.0, -1)]
)
def test_invalid_inputs(ratio, nb_levels):
    with pytest.raises(ValueError):
        pt.pythagoras_tree(ratio, nb_levels)


def test_colormaps():
    assert pt.is_colormap("summer")
    assert not pt.is_colormap("not-a-colormap")
    assert set(pt.SUGGESTED_COLORMAPS) <= set(pt.get_list_of_colormaps())


def test_write_svg(tmp_path):
    nb_levels = 3
    tree = pt.pythagoras_tree(1.0, nb_levels)
    path = pt.pythagor_tree_write2svg(
        tree, 1.0, nb_levels, "winter", output_filename=tmp_path / "tree.svg"
    )
    root = ET.parse(path).getroot()
    uses = root.findall(".//{http://www.w3.org/2000/svg}use")
    assert len(uses) == tree.shape[0]


def test_write_png(tmp_path):
    tree = pt.pythagoras_tree(1.0, 3)
    path = pt.pythagor_tree_plot(tree, "autumn", tmp_path / "tree.png", dpi=50)
    assert path.read_bytes().startswith(b"\x89PNG")


def test_main(tmp_path):
    pt.main(["-r", "0.8", "-l", "4", "-c", "spring", "-p", "-o", str(tmp_path)])
    assert (tmp_path / "Pythagoras_tree_0_8__4__spring.svg").is_file()
    assert (tmp_path / "Pythagoras_tree_0_8__4__spring.png").is_file()


@pytest.mark.parametrize("argv", [["-c", "nope"], ["-r", "0"], ["-l", "-2"]])
def test_main_rejects_bad_arguments(argv, capsys):
    with pytest.raises(SystemExit):
        pt.main(argv)
