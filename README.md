Pythagoras Tree
===============

[![CI](https://github.com/gjacquenot/pythagoras_tree/actions/workflows/ci.yml/badge.svg)](https://github.com/gjacquenot/pythagoras_tree/actions/workflows/ci.yml)

This repository contains scripts to create SVG and PNG images of
a [Pythagoras tree](https://en.wikipedia.org/wiki/Pythagoras_tree_%28fractal%29),
a plane fractal constructed from squares.

A Python and a MatLab scripts are available to generate these SVG and PNG images.

Installation
------------

The Python script requires Python 3.10 or later, with numpy and matplotlib.

    pip install -r requirements.txt

or install it as a package, which also provides a `pythagoras-tree` command:

    pip install .

Usage
-----

Below are some examples of command lines for the Python script

    python Pythagoras_tree.py --help
    python Pythagoras_tree.py --ratio 1.0 --level 5
    python Pythagoras_tree.py --ratio 1.0 --level 6
    python Pythagoras_tree.py --ratio 1.0 --level 12
    python Pythagoras_tree.py --ratio 1.0 --level 5 -c summer
    python Pythagoras_tree.py --ratio 1.0 --level 5 -c spring
    python Pythagoras_tree.py --ratio 1.0 --level 5 -c autumn
    python Pythagoras_tree.py --ratio 1.0 --level 5 -c winter
    python Pythagoras_tree.py --ratio 0.8 --level 10 --plot --output-dir images

`--plot` also exports a PNG image, and `-c` accepts any matplotlib colormap.

The presented image was generated with the following instruction

    python Pythagoras_tree.py --ratio 1.0 --level 13 -c summer

![Alt text](https://upload.wikimedia.org/wikipedia/commons/8/88/Pythagoras_tree_1_1_13_Summer.svg)

Development
-----------

    pip install -e ".[dev]"
    ruff check . && ruff format --check .
    pytest

Linting and tests run on GitHub Actions for every push and pull request.
