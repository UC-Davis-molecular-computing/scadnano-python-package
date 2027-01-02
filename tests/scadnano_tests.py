import copy
import dataclasses
import os
import pathlib
import sys
import tempfile
import tomllib
import unittest
import re
import io
import itertools
import contextlib
import json
import math
import random
from typing import Iterable, Union, Dict, Any

import openpyxl  # type: ignore

import scadnano as sc
import scadnano.scadnano as sc_internal
import scadnano.origami_rectangle as rect
import scadnano.modifications as mod

from scadnano.scadnano import _convert_design_to_oxdna_system


def strand_matching(strands: Iterable[sc.Strand], helix: int, forward: bool, start: int, end: int) -> sc.Strand:
    """
    Finds strand whose first bound domain matches the given parameters.
    """
    return next(
        s
        for s in strands
        if s.first_bound_domain().helix == helix
        and s.first_bound_domain().forward == forward
        and s.first_bound_domain().start == start
        and s.first_bound_domain().end == end
    )


def remove_whitespace(sequence: str) -> str:
    sequence = re.sub(r"\s*", "", sequence)
    return sequence


class TestVersion(unittest.TestCase):
    """
    The version is declared once, as ``version`` under ``[project]`` in pyproject.toml.
    ``sc.__version__`` does not read that file: it reads the metadata of the *installed*
    distribution, which pip writes once at install time. An editable install keeps the
    source live but not that metadata, so bumping the version without reinstalling leaves
    ``sc.__version__`` reporting the previous value -- which then gets written into the
    "version" field of every .sc file produced. This test turns that silent staleness into
    an immediate, self-explanatory failure.
    """

    def test_version_matches_pyproject(self) -> None:
        # Tests are run from the repository root; outside a checkout there is nothing to
        # compare against, and the installed metadata is authoritative by definition.
        pyproject = pathlib.Path("pyproject.toml")
        if not pyproject.is_file():
            self.skipTest("not running from a source checkout")

        declared = tomllib.loads(pyproject.read_text(encoding="utf-8"))["project"]["version"]
        self.assertEqual(
            declared,
            sc.__version__,
            f"pyproject.toml declares version {declared}, but the installed scadnano "
            f"distribution reports {sc.__version__}. If you just bumped the version, "
            f"reinstall so the metadata catches up: pip install -e .[tests]",
        )


class TestCreateStrandChainedMethods(unittest.TestCase):
    # tests methods for creating strands using chained method notation as in this issue:
    # https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/85

    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=100) for _ in range(6)]
        self.design_6helix: sc.Design = sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_strand__loopouts_with_labels(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.loopout(1, 8)
        sb.with_domain_label("loop0")
        sb.to(5)
        sb.with_domain_label("dom1")
        sb.cross(2)
        sb.to(10)
        sb.with_domain_label("dom2")
        sb.loopout(3, 12)
        sb.with_domain_label("loop1")
        sb.to(5)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Loopout(8, label="loop0"),
                sc.Domain(1, False, 5, 10, label="dom1"),
                sc.Domain(2, True, 5, 10, label="dom2"),
                sc.Loopout(12, label="loop1"),
                sc.Domain(3, False, 5, 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__loopouts_with_labels_and_colors_to_json(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.loopout(1, 8)
        sb.with_domain_color(sc.Color(10, 10, 10))
        sb.with_domain_label("loop0")
        sb.to(5)
        sb.with_domain_label("dom1")
        sb.with_domain_color(sc.Color(20, 20, 20))
        sb.cross(2)
        sb.to(10)
        sb.with_domain_label("dom2")
        sb.loopout(3, 12)
        sb.with_domain_label("loop1")
        sb.to(5)
        sb.with_color(sc.Color(30, 30, 30))
        design_json_map = design.to_json_serializable(suppress_indent=False)
        design_from_json = sc.Design.from_scadnano_json_map(design_json_map)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Loopout(8, label="loop0", color=sc.Color(10, 10, 10)),
                sc.Domain(1, False, 5, 10, label="dom1", color=sc.Color(20, 20, 20)),
                sc.Domain(2, True, 5, 10, label="dom2"),
                sc.Loopout(12, label="loop1"),
                sc.Domain(3, False, 5, 10),
            ],
            color=sc.Color(30, 30, 30),
        )
        self.assertEqual(1, len(design_from_json.strands))
        self.assertEqual(expected_strand, design_from_json.strands[0])
        self.assertEqual(expected_strand.color, sc.Color(30, 30, 30))

    def test_strand__3p_extension(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)

        sb.extension_3p(5)
        sb.with_domain_color(sc.Color(10, 10, 10))

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Extension(num_bases=5, color=sc.Color(10, 10, 10)),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__5p_extension(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)
        sb.to(10)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Extension(5),
                sc.Domain(0, True, 0, 10),
            ]
        )

        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__update_to_after_5p_extension_ok(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)

        sb.to(10)
        sb.update_to(15)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Extension(5),
                sc.Domain(0, True, 0, 15),
            ]
        )

        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__move_after_5p_extension_ok(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)

        sb.move(15)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Extension(5),
                sc.Domain(0, True, 0, 15),
            ]
        )

        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__to_after_3p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(5)

        with self.assertRaises(sc.IllegalDesignError):
            sb.to(15)

    def test_strand__move_after_3p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.move(10)
        sb.extension_3p(5)

        with self.assertRaises(sc.IllegalDesignError):
            sb.move(5)

    def test_strand__cross_after_5p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)

        with self.assertRaises(sc.IllegalDesignError):
            sb.cross(1)

    def test_strand__cross_after_3p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(5)
        sb.extension_3p(5)

        with self.assertRaises(sc.IllegalDesignError):
            sb.cross(1)

    def test_strand__extension_3p_after_loopout_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.loopout(1, 3)

        with self.assertRaises(sc.IllegalDesignError):
            sb.extension_3p(5)

    def test_strand__extension_3p_after_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(4)

        with self.assertRaises(sc.IllegalDesignError):
            sb.extension_3p(5)

    def test_strand__update_to_after_3p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(4)

        with self.assertRaises(sc.IllegalDesignError):
            sb.update_to(15)

    def test_strand__as_circular_with_3p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(4)

        with self.assertRaises(sc.IllegalDesignError):
            sb.as_circular()

    def test_strand__as_circular_with_5p_extension_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(4)
        sb.to(10)

        with self.assertRaises(sc.IllegalDesignError):
            sb.as_circular()

    def test_strand__extension_3p_on_circular_strand_should_raise_error(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.as_circular()

        with self.assertRaises(sc.IllegalDesignError):
            sb.extension_3p(4)

    def test_strand__extension_3p_with_label(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(5)
        sb.with_domain_label("ext1")

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Extension(5, label="ext1"),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__extension_5p_with_label(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)
        sb.with_domain_label("ext1")
        sb.to(10)

        expected_strand: sc.Strand = sc.Strand([sc.Extension(5, label="ext1"), sc.Domain(0, True, 0, 10)])

    def test_strand__with_sequence_on_3p_extension(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(5)
        sb.with_sequence("A" * 10 + "G" * 5)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10, dna_sequence="A" * 10),
                sc.Extension(5, dna_sequence="G" * 5),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__with_sequence_on_5p_extension(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.extension_5p(5)
        sb.to(10)
        sb.with_sequence("C" * 5 + "T" * 10)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Extension(5, dna_sequence="C" * 5),
                sc.Domain(0, True, 0, 10, dna_sequence="T" * 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__with_domain_sequence_on_extension(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(5)
        sb.with_domain_sequence("G" * 5)

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10, dna_sequence="?" * 10),
                sc.Extension(5, dna_sequence="G" * 5),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__extension_with_name(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.extension_3p(5)
        sb.with_domain_name("ext1")

        expected_strand: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Extension(5, name="ext1"),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__with_relative_offset(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0).to(10)

        sb.extension_3p(5, display_length=1.4, display_angle=30)

        expected_strand: sc.Strand = sc.Strand(
            [sc.Domain(0, True, 0, 10), sc.Extension(5, display_length=1.4, display_angle=30)]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_strand__0_0_to_10_cross_1_to_5(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.cross(1)
        sb.to(5)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 5, 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__0_0_to_10_cross_1_to_5__reverse(self) -> None:
        design = self.design_6helix
        design.draw_strand(1, 5).to(10).cross(0).to(0)
        expected_strand = sc.Strand(
            [
                sc.Domain(1, True, 5, 10),
                sc.Domain(0, False, 0, 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__h0_off0_to_off10_cross_h1_to_off5_loopout_length3_h2_to_off15(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.cross(1)
        sb.to(5)
        sb.loopout(2, 3)
        sb.to(15)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 5, 10),
                sc.Loopout(3),
                sc.Domain(2, True, 5, 15),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(1, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__two_forward_paranemic_crossovers(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 0).to(10).cross(1).to(15).cross(2).to(20)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, True, 10, 15),
                sc.Domain(2, True, 15, 20),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(1, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__two_reverse_paranemic_crossovers(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 20).to(10).cross(1).to(5).cross(2).to(0)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, False, 10, 20),
                sc.Domain(1, False, 5, 10),
                sc.Domain(2, False, 0, 5),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(1, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__multiple_strands(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 0).to(10).cross(1).to(0)
        design.draw_strand(0, 20).to(10).cross(1).to(20)
        expected_strand0 = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 0, 10),
            ]
        )
        expected_strand1 = sc.Strand(
            [
                sc.Domain(0, False, 10, 20),
                sc.Domain(1, True, 10, 20),
            ]
        )
        self.assertEqual(2, len(design.strands))
        self.assertEqual(expected_strand0, design.strands[0])
        self.assertEqual(expected_strand1, design.strands[1])
        self.assertEqual(2, len(design.helices[0].domains))
        self.assertEqual(2, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__multiple_strands_other_order(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 20).to(10).cross(1).to(20)
        design.draw_strand(0, 0).to(10).cross(1).to(0)
        expected_strand0 = sc.Strand(
            [
                sc.Domain(0, False, 10, 20),
                sc.Domain(1, True, 10, 20),
            ]
        )
        expected_strand1 = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 0, 10),
            ]
        )
        self.assertEqual(2, len(design.strands))
        self.assertEqual(expected_strand0, design.strands[0])
        self.assertEqual(expected_strand1, design.strands[1])
        self.assertEqual(2, len(design.helices[0].domains))
        self.assertEqual(2, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__multiple_strands_overlap_no_error(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 0).to(10).cross(1).to(0).as_scaffold().with_modification_internal(
            5, mod.cy3_int, warn_no_dna=False
        )
        design.draw_strand(0, 10).to(0).cross(1).to(10).with_modification_5p(mod.biotin_5p)
        expected_strand0 = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 0, 10),
            ],
            is_scaffold=True,
        )
        expected_strand1 = sc.Strand(
            [
                sc.Domain(0, False, 0, 10),
                sc.Domain(1, True, 0, 10),
            ]
        )

        expected_strand0.set_modification_internal(5, mod.cy3_int, warn_on_no_dna=False)
        expected_strand1.set_modification_5p(mod.biotin_5p)

        self.assertEqual(2, len(design.strands))

        self.assertEqual(expected_strand0, design.strands[0])
        self.assertEqual(None, design.strands[0].modification_5p)
        self.assertEqual(None, design.strands[0].modification_3p)
        self.assertDictEqual({5: mod.cy3_int}, design.strands[0].modifications_int)

        self.assertEqual(expected_strand1, design.strands[1])
        self.assertEqual(mod.biotin_5p, design.strands[1].modification_5p)
        self.assertEqual(None, design.strands[1].modification_3p)
        self.assertDictEqual({}, design.strands[1].modifications_int)

        self.assertEqual(2, len(design.helices[0].domains))
        self.assertEqual(2, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__multiple_strands_overlap_error(self) -> None:
        design = self.design_6helix
        design.draw_strand(0, 0).to(10).cross(1).to(0)
        with self.assertRaises(sc.IllegalDesignError):
            design.draw_strand(0, 2).to(8)

    def test_strand__call_to_twice_legally(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.cross(1)
        sb.to(5)
        sb.to(0)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 5, 10),
                sc.Domain(1, False, 0, 5),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(2, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__call_update_to_twice_legally(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.cross(1)
        sb.update_to(5)
        sb.update_to(0)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 0, 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__call_to_then_update_to_legally(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.cross(1)
        sb.to(5)
        sb.update_to(0)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 10),
                sc.Domain(1, False, 0, 10),
            ]
        )
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])
        self.assertEqual(1, len(design.helices[0].domains))
        self.assertEqual(1, len(design.helices[1].domains))
        self.assertEqual(0, len(design.helices[2].domains))
        self.assertEqual(0, len(design.helices[3].domains))
        self.assertEqual(0, len(design.helices[4].domains))
        self.assertEqual(0, len(design.helices[5].domains))

    def test_strand__call_to_twice_increase_decrease_forward(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 0)
        sb.to(10)
        with self.assertRaises(sc.IllegalDesignError):
            sb.to(5)

    def test_strand__call_to_twice_decrease_increase_reverse(self) -> None:
        design = self.design_6helix
        sb = design.draw_strand(0, 10)
        sb.to(0)
        with self.assertRaises(sc.IllegalDesignError):
            sb.to(5)


class TestCreateHelix(unittest.TestCase):
    def test_helix_constructor_no_max_offset_with_major_ticks(self) -> None:
        # tests bug where an exception is raised if major ticks is defined but not max_offset
        sc.Helix(major_ticks=[0, 5, 10])


class TestM13(unittest.TestCase):
    def test_p7249(self) -> None:
        p7249 = sc.m13()
        self.assertEqual("TTCCCTTCCTTTCTCG", p7249[:16])
        self.assertEqual(7249, len(p7249))
        p7249 = sc.m13(rotation=0)
        self.assertEqual("AATGCTACTACTATTA", p7249[:16])
        self.assertEqual(7249, len(p7249))

    def test_p7560(self) -> None:
        p7560 = sc.m13(rotation=0, variant=sc.M13Variant.p7560)
        self.assertEqual("AGCTTGGCACTGGCCG", p7560[:16])
        self.assertEqual(7560, len(p7560))

    def test_p8064(self) -> None:
        p8064 = sc.m13(rotation=0, variant=sc.M13Variant.p8064)
        self.assertEqual("GGCAATGACCTGATAG", p8064[:16])
        self.assertEqual(8064, len(p8064))


class TestModifications(unittest.TestCase):
    def test_to_json__names_unique_for_modifications_raises_no_error(self) -> None:
        helices = [sc.Helix(max_offset=100)]
        design: sc.Design = sc.Design(helices=helices, strands=[], grid=sc.square)
        name = "mod_name"
        design.draw_strand(0, 0).move(5).with_modification_5p(
            sc.Modification5Prime(display_text=name, vendor_code=name)
        )
        design.draw_strand(0, 5).move(5).with_modification_3p(
            sc.Modification3Prime(display_text=name, vendor_code=name + "3")
        )
        design.to_json(True)

    def test_to_json__names_not_unique_for_modifications_5p_raises_error(self) -> None:
        helices = [sc.Helix(max_offset=100)]
        design: sc.Design = sc.Design(helices=helices, strands=[], grid=sc.square)
        code1 = "mod_code1"
        code2 = "mod_code2"
        design.draw_strand(0, 0).move(5).with_modification_5p(
            sc.Modification5Prime(display_text=code1, vendor_code=code1)
        )
        design.draw_strand(0, 5).move(5).with_modification_5p(
            sc.Modification5Prime(display_text=code2, vendor_code=code1)
        )
        with self.assertRaises(sc.IllegalDesignError):
            design.to_json(False)

    def test_mod_illegal_exceptions_raised(self) -> None:
        strand = sc.Strand(domains=[sc.Domain(0, True, 0, 5)], dna_sequence="AATGC")
        strand.set_modification_internal(2, mod.biotin_int)
        with self.assertRaises(sc.IllegalDesignError):
            strand.set_modification_internal(1, mod.biotin_int)

        # biotin3_1 = mod.Biotin(location=sc.ModLocation.prime3)
        # biotin3_2 = mod.Biotin(location=sc.ModLocation.prime3)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[biotin3_1, biotin3_2])
        #
        # biotin_i_1 = mod.Biotin(location=sc.ModLocation.internal, offset=2)
        # biotin_i_2 = mod.Biotin(location=sc.ModLocation.internal, offset=2)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[biotin_i_1, biotin_i_2])
        #
        # biotin_i_small = mod.Biotin(location=sc.ModLocation.internal, offset=-1)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[biotin_i_small])
        #     seq = strand.vendor_dna_sequence()
        #
        # biotin_i_large = mod.Biotin(location=sc.ModLocation.internal, offset=10)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[biotin_i_small])
        #     seq = strand.vendor_dna_sequence()
        #
        # biotin_i_offset_not_T = mod.Biotin(location=sc.ModLocation.internal, offset=0)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[biotin_i_offset_not_T])
        #     seq = strand.vendor_dna_sequence()
        #
        # cy3I_offset_off_end = mod.Cy3(location=sc.ModLocation.internal, offset=4)
        # with self.assertRaises(sc.IllegalDesignError):
        #     strand = sc.Strand(domains=[sc.Substrand(0, True, 0, 5)], dna_sequence='AATGC',
        #                        modifications=[cy3I_offset_off_end])
        #     seq = strand.vendor_dna_sequence()

    def test_Cy3(self) -> None:
        cy3_5 = mod.cy3_5p
        self.assertEqual(r"/5Cy3/", cy3_5.vendor_code)
        self.assertEqual("Cy3", cy3_5.display_text)
        cy3_3 = mod.cy3_3p
        self.assertEqual(r"/3Cy3Sp/", cy3_3.vendor_code)
        self.assertEqual("Cy3", cy3_3.display_text)
        # cy3_i1 = mod.Cy3(location=sc.ModLocation.internal, offset=1)
        cy3_i1 = mod.cy3_int
        self.assertEqual(r"/iCy3/", cy3_i1.vendor_code)
        self.assertEqual("Cy3", cy3_i1.display_text)
        # cy3_i2 = mod.Cy3(location=sc.ModLocation.internal, offset=3)
        cy3_i2 = mod.cy3_int
        self.assertEqual(r"/iCy3/", cy3_i2.vendor_code)
        self.assertEqual("Cy3", cy3_i2.display_text)

        strand5 = sc.Strand(domains=[sc.Domain(0, True, 0, 5)], dna_sequence="ATTGC", modification_5p=cy3_5)
        strand3 = sc.Strand(domains=[sc.Domain(1, True, 0, 5)], dna_sequence="ATTGC", modification_3p=cy3_3)
        strand_i = sc.Strand(
            domains=[sc.Domain(2, True, 0, 5)], dna_sequence="ATTGC", modifications_int={1: cy3_i1, 3: cy3_i2}
        )
        strand53 = sc.Strand(
            domains=[sc.Domain(3, True, 0, 5)], dna_sequence="ATTGC", modification_5p=cy3_5, modification_3p=cy3_3
        )
        strand53_i = sc.Strand(
            domains=[sc.Domain(4, True, 0, 5)],
            dna_sequence="ATTGC",
            modification_5p=cy3_5,
            modification_3p=cy3_3,
            modifications_int={1: cy3_i1, 3: cy3_i2},
        )

        self.assertEqual(r"/5Cy3/ATTGC", strand5.vendor_dna_sequence())
        self.assertEqual(r"ATTGC/3Cy3Sp/", strand3.vendor_dna_sequence())
        self.assertEqual(r"/5Cy3/ATTGC/3Cy3Sp/", strand53.vendor_dna_sequence())
        self.assertEqual(r"AT/iCy3/TG/iCy3/C", strand_i.vendor_dna_sequence())
        self.assertEqual(r"/5Cy3/AT/iCy3/TG/iCy3/C/3Cy3Sp/", strand53_i.vendor_dna_sequence())

    def test_biotin(self) -> None:
        biotin5 = mod.biotin_5p
        self.assertEqual(r"/5Biosg/", biotin5.vendor_code)
        self.assertEqual("B", biotin5.display_text)
        biotin3 = mod.biotin_3p
        self.assertEqual(r"/3Bio/", biotin3.vendor_code)
        self.assertEqual("B", biotin3.display_text)
        # biotin_i_1 = mod.Biotin(location=sc.ModLocation.internal, offset=1)
        biotin_i_1 = mod.biotin_int
        self.assertEqual(r"/iBiodT/", biotin_i_1.vendor_code)
        self.assertEqual("B", biotin_i_1.display_text)
        # biotin_i_2 = mod.Biotin(location=sc.ModLocation.internal, offset=2)
        biotin_i_2 = mod.biotin_int
        self.assertEqual(r"/iBiodT/", biotin_i_2.vendor_code)
        self.assertEqual("B", biotin_i_2.display_text)

        strand5 = sc.Strand(domains=[sc.Domain(0, True, 0, 5)], dna_sequence="ATTGC", modification_5p=biotin5)
        strand3 = sc.Strand(domains=[sc.Domain(1, True, 0, 5)], dna_sequence="ATTGC", modification_3p=biotin3)
        strand_i = sc.Strand(
            domains=[sc.Domain(2, True, 0, 5)], dna_sequence="ATTGC", modifications_int={1: biotin_i_1, 2: biotin_i_2}
        )
        strand53 = sc.Strand(
            domains=[sc.Domain(3, True, 0, 5)], dna_sequence="ATTGC", modification_5p=biotin5, modification_3p=biotin3
        )
        strand53i = sc.Strand(
            domains=[sc.Domain(4, True, 0, 5)],
            dna_sequence="ATTGC",
            modification_5p=biotin5,
            modification_3p=biotin3,
            modifications_int={1: biotin_i_1, 2: biotin_i_2},
        )
        self.assertEqual(r"/5Biosg/ATTGC", strand5.vendor_dna_sequence())
        self.assertEqual(r"ATTGC/3Bio/", strand3.vendor_dna_sequence())
        self.assertEqual(r"A/iBiodT//iBiodT/GC", strand_i.vendor_dna_sequence())
        self.assertEqual(r"/5Biosg/ATTGC/3Bio/", strand53.vendor_dna_sequence())
        self.assertEqual(r"/5Biosg/A/iBiodT//iBiodT/GC/3Bio/", strand53i.vendor_dna_sequence())

    def test_to_json_serializable(self) -> None:
        biotin5 = mod.biotin_5p
        biotin5 = dataclasses.replace(biotin5, connector_length=6)
        self.assertEqual(r"/5Biosg/", biotin5.vendor_code)
        self.assertEqual("B", biotin5.display_text)
        self.assertEqual(6, biotin5.connector_length)
        biotin3 = mod.biotin_3p
        self.assertEqual(r"/3Bio/", biotin3.vendor_code)
        self.assertEqual("B", biotin3.display_text)
        # biotin_i_1 = mod.Biotin(location=sc.ModLocation.internal, offset=1)
        biotin_i_1 = mod.biotin_int
        self.assertEqual(r"/iBiodT/", biotin_i_1.vendor_code)
        self.assertEqual("B", biotin_i_1.display_text)
        # biotin_i_2 = mod.Biotin(location=sc.ModLocation.internal, offset=2)
        biotin_i_2 = mod.biotin_int
        self.assertEqual(r"/iBiodT/", biotin_i_2.vendor_code)
        self.assertEqual("B", biotin_i_2.display_text)

        strand5 = sc.Strand(domains=[sc.Domain(0, True, 0, 5)], dna_sequence="ATTGC", modification_5p=biotin5)
        strand3 = sc.Strand(domains=[sc.Domain(1, True, 0, 5)], dna_sequence="ATTGC", modification_3p=biotin3)
        strand_i = sc.Strand(
            domains=[sc.Domain(2, True, 0, 5)], dna_sequence="ATTGC", modifications_int={1: biotin_i_1, 2: biotin_i_2}
        )
        strand53 = sc.Strand(
            domains=[sc.Domain(3, True, 0, 5)], dna_sequence="ATTGC", modification_5p=biotin5, modification_3p=biotin3
        )
        strand53_i = sc.Strand(
            domains=[sc.Domain(4, True, 0, 5)],
            dna_sequence="ATTGC",
            modification_5p=biotin5,
            modification_3p=biotin3,
            modifications_int={1: biotin_i_1, 2: biotin_i_2},
        )

        strands = [strand5, strand3, strand_i, strand53, strand53_i]
        design = sc.Design(strands=strands, grid=sc.square)

        # print(design.to_json())

        json_dict = design.to_json_serializable(suppress_indent=False)
        self.assertTrue(sc.design_modifications_5p_key in json_dict)
        self.assertTrue(sc.design_modifications_3p_key in json_dict)
        self.assertTrue(sc.design_modifications_int_key in json_dict)
        mods_5p_dict = json_dict[sc.design_modifications_5p_key]
        self.assertTrue(r"/5Biosg/" in mods_5p_dict)
        mods_3p_dict = json_dict[sc.design_modifications_3p_key]
        self.assertTrue(r"/3Bio/" in mods_3p_dict)
        mods_int_dict = json_dict[sc.design_modifications_int_key]
        self.assertTrue(r"/iBiodT/" in mods_int_dict)

        biotin5_json = mods_5p_dict[r"/5Biosg/"]
        self.assertEqual("/5Biosg/", biotin5_json[sc.mod_vendor_code_key])
        self.assertEqual("B", biotin5_json[sc.mod_display_text_key])
        self.assertEqual(6, biotin5_json[sc.mod_connector_length_key])

        biotin3_json = mods_3p_dict[r"/3Bio/"]
        self.assertEqual("/3Bio/", biotin3_json[sc.mod_vendor_code_key])
        self.assertEqual("B", biotin3_json[sc.mod_display_text_key])
        self.assertNotIn(sc.mod_connector_length_key, biotin3_json)

        strand5_mod5_json = json_dict[sc.strands_key][0][sc.modification_5p_key]
        strand3_mod3_json = json_dict[sc.strands_key][1][sc.modification_3p_key]
        self.assertEqual("/5Biosg/", strand5_mod5_json)
        self.assertEqual("/3Bio/", strand3_mod3_json)

        strand_i_mods_int_json = json_dict[sc.strands_key][2][sc.modifications_int_key]
        self.assertDictEqual({"1": "/iBiodT/", "2": "/iBiodT/"}, strand_i_mods_int_json)

        strand53_mod5_json = json_dict[sc.strands_key][3][sc.modification_5p_key]
        strand53_mod3_json = json_dict[sc.strands_key][3][sc.modification_3p_key]
        self.assertEqual("/5Biosg/", strand53_mod5_json)
        self.assertEqual("/3Bio/", strand53_mod3_json)

        strand53_i_mod5_json = json_dict[sc.strands_key][4][sc.modification_5p_key]
        strand53_i_mod3_json = json_dict[sc.strands_key][4][sc.modification_3p_key]
        strand53_i_mods_int_json = json_dict[sc.strands_key][4][sc.modifications_int_key]
        self.assertEqual("/5Biosg/", strand53_i_mod5_json)
        self.assertEqual("/3Bio/", strand53_i_mod3_json)
        self.assertDictEqual({"1": "/iBiodT/", "2": "/iBiodT/"}, strand53_i_mods_int_json)


class TestSetStartEndPreservesDNA(unittest.TestCase):
    """
    Tests that changing the start or end of a domain keeps the DNA and internal modifications of the
    rest of the strand at their offsets (issue #371).
    """

    @staticmethod
    def design(forward: bool, sequence: str | None = "ACGTTGCA") -> sc.Design:
        # domain from 4 to 12
        design = sc.Design(helices=[sc.Helix(max_offset=30) for _ in range(3)], grid=sc.square)
        builder = design.draw_strand(0, 4 if forward else 12).move(8 if forward else -8)
        if sequence is not None:
            builder.with_sequence(sequence)
        return design

    def check(self, design: sc.Design, expected: str) -> None:
        strand = design.strands[0]
        self.assertEqual(expected, strand.dna_sequence)
        self.assertEqual(len(expected), strand.dna_length())
        sc.Design.from_scadnano_json_str(design.to_json())

    def test_no_insertions_or_deletions(self) -> None:
        for forward, method, offset, expected in [
            (True, "set_end", 10, "ACGTTG"),
            (True, "set_end", 14, "ACGTTGCA??"),
            (True, "set_start", 6, "GTTGCA"),
            (True, "set_start", 2, "??ACGTTGCA"),
            (False, "set_end", 10, "GTTGCA"),
            (False, "set_end", 14, "??ACGTTGCA"),
            (False, "set_start", 6, "ACGTTG"),
            (False, "set_start", 2, "ACGTTGCA??"),
        ]:
            with self.subTest(forward=forward, method=method, offset=offset):
                design = self.design(forward)
                getattr(design, method)(design.strands[0].domains[0], offset)
                self.check(design, expected)

    def test_insertions_and_deletions(self) -> None:
        # offset:              4 5   6 7 8 9 10  11
        # forward, 5' to 3':   A CGT - T G C AAC G
        for forward in [True, False]:
            with self.subTest(forward=forward):
                sequence = "ACGTTGCAACG" if forward else "GCAACGTTGCA"
                design = self.design(forward, None)
                domain = design.strands[0].bound_domains()[0]
                domain.deletions = [6]
                domain.insertions = [(5, 2), (10, 2)]
                design.strands[0].set_dna_sequence(sequence)
                design.set_end(domain, 10)
                self.assertEqual(([6], [(5, 2)]), (domain.deletions, domain.insertions))
                self.check(design, "ACGTTGC" if forward else "CGTTGCA")
                design.set_start(domain, 7)
                self.assertEqual(([], []), (domain.deletions, domain.insertions))
                self.check(design, "TGC" if forward else "CGT")

    def test_without_dna_removes_insertions_and_deletions_outside(self) -> None:
        design = self.design(True, None)
        domain = design.strands[0].bound_domains()[0]
        domain.deletions = [5, 10]
        domain.insertions = [(6, 1), (11, 2)]
        design.set_end(domain, 9)
        self.assertEqual(([5], [(6, 1)]), (domain.deletions, domain.insertions))
        self.assertEqual(5, domain.dna_length())
        self.assertIsNone(design.strands[0].dna_sequence)
        design.to_oxdna_format()

    def test_internal_modifications(self) -> None:
        mods = [sc.ModificationInternal(display_text=text, vendor_code=f"/i{text}/") for text in "ABCD"]
        design = sc.Design(helices=[sc.Helix(max_offset=30) for _ in range(3)], grid=sc.square)
        design.draw_strand(0, 4).move(8).cross(1).move(-8).cross(2).move(8).with_sequence("ACGTTGCA" * 3)
        strand = design.strands[0]
        for idx, mod in zip([1, 9, 14, 20], mods):
            strand.set_modification_internal(idx, mod)
        # reverse domain on helix 1, whose bases have indices 8 to 15 at offsets 11 to 4
        domain = strand.bound_domains()[1]
        design.set_end(domain, 10)  # removes indices 8 and 9
        self.assertEqual({1: mods[0], 12: mods[2], 18: mods[3]}, strand.modifications_int)
        self.check(design, "ACGTTGCA" + "GTTGCA" + "ACGTTGCA")
        design.set_start(domain, 1)  # adds 3 bases at the 3' end of the domain
        self.assertEqual({1: mods[0], 12: mods[2], 21: mods[3]}, strand.modifications_int)
        self.check(design, "ACGTTGCA" + "GTTGCA???" + "ACGTTGCA")

    def test_domain_methods_and_update_to(self) -> None:
        design = self.design(True)
        design.strands[0].bound_domains()[0].set_end(9)
        self.check(design, "ACGTT")

        design = sc.Design(helices=[sc.Helix(max_offset=30)], grid=sc.square)
        design.draw_strand(0, 4).move(8).with_sequence("ACGTTGCA").update_to(14)
        self.check(design, "ACGTTGCA??")

        domain = sc.Domain(helix=0, forward=True, start=0, end=8, deletions=[2, 6])  # not in a strand
        domain.set_end(5)
        self.assertEqual((0, 5, [2]), (domain.start, domain.end, domain.deletions))

    def test_copy_of_domain_does_not_change_strand(self) -> None:
        design = self.design(True)
        strand = design.strands[0]
        mod = sc.ModificationInternal(display_text="B", vendor_code="/iB/")
        strand.set_modification_internal(6, mod)
        domain = copy.copy(strand.bound_domains()[0])
        domain.set_end(9)
        domain.set_end(8)
        self.assertEqual("ACGT", domain.dna_sequence)
        self.assertEqual({6: mod}, strand.modifications_int)
        self.check(design, "ACGTTGCA")

    def test_illegal_end_leaves_domain_unchanged(self) -> None:
        design = self.design(True)
        domain = design.strands[0].bound_domains()[0]
        with self.assertRaises(sc.StrandError):
            design.set_end(domain, 4)
        with self.assertRaises(sc.StrandError):
            design.set_start(domain, 12)
        with self.assertRaises(ValueError):
            sc.Domain(helix=0, forward=True, start=0, end=8).set_end(0)
        self.assertEqual((4, 12), (domain.start, domain.end))
        self.check(design, "ACGTTGCA")


class TestMoveStrandOffsets(unittest.TestCase):
    def test_insertions_and_deletions_are_moved(self) -> None:
        # issue #378
        mod = sc.ModificationInternal(display_text="B", vendor_code="/iB/")
        for delta in [5, 1, -4]:
            with self.subTest(delta=delta):
                design = sc.Design(helices=[sc.Helix(max_offset=40) for _ in range(2)], grid=sc.square)
                builder = design.draw_strand(0, 4).move(8).with_deletions([6]).with_insertions([(8, 2)])
                builder.cross(1).move(-8).with_deletions([11]).with_insertions([(4, 1)])
                sequence = "ACGTTGCAA" + "CCGGTTAA"
                strand = design.strands[0]
                strand.set_dna_sequence(sequence)
                strand.set_modification_internal(3, mod)
                design.move_strand_offsets(delta)
                self.assertListEqual(
                    [
                        (4 + delta, 12 + delta, [6 + delta], [(8 + delta, 2)]),
                        (4 + delta, 12 + delta, [11 + delta], [(4 + delta, 1)]),
                    ],
                    [(d.start, d.end, d.deletions, d.insertions) for d in strand.bound_domains()],
                )
                self.assertEqual(sequence, strand.dna_sequence)
                self.assertEqual({3: mod}, strand.modifications_int)

    def test_export_after_moving_deletion_without_dna(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=40)], grid=sc.square)
        design.draw_strand(0, 4).move(8).with_deletions([6])
        design.move_strand_offsets(5)
        design.to_oxdna_format()
        design.to_oxview_format()


def cadnano_v2_design(
    strand_type: str,
    path: list[tuple[int, int]],
    circular: bool = False,
    skips: Iterable[tuple[int, int]] = (),
    loops: Iterable[tuple[int, int, int]] = (),
) -> dict:
    """
    cadnano v2 design with two helices, and one strand that visits the given (helix, offset) pairs. `skips` are
    pairs (helix, offset) and `loops` are triples (helix, offset, length)
    """
    num_bases = 32
    vstrands: list[dict] = []
    for num in range(2):
        vstrand: dict = {"num": num, "row": num, "col": 0, "stap_colors": [], "scafLoop": [], "stapLoop": []}
        for key in ["scaf", "stap"]:
            vstrand[key] = [[-1, -1, -1, -1] for _ in range(num_bases)]
        for key in ["skip", "loop"]:
            vstrand[key] = [0] * num_bases
        vstrands.append(vstrand)
    for i, (helix, offset) in enumerate(path):
        if i > 0 or circular:
            vstrands[helix][strand_type][offset][:2] = path[i - 1]
        if i < len(path) - 1 or circular:
            vstrands[helix][strand_type][offset][2:] = path[(i + 1) % len(path)]
    for helix, offset in skips:
        vstrands[helix]["skip"][offset] = -1
    for helix, offset, length in loops:
        vstrands[helix]["loop"][offset] = length
    return {"name": "test", "vstrands": vstrands}


class TestImportCadnanoV2(unittest.TestCase):
    """
    Tests the import feature to cadnano v2 (see misc/cadnano-format-specs/v2.txt).
    """

    folder = "cadnano_v2_import"
    input_path = os.path.join("tests_inputs", folder)
    # This variable is used for writing out files, which can be useful for debugging
    output_path = os.path.join("tests_outputs", folder)

    def test_32_helix_rectangle(self) -> None:
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename="test_32_helix_rectangle.json")
        self.assertEqual(35, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"test_32_helix_rectangle.{sc.default_scadnano_file_extension}"
        )

    def test_helices_order(self) -> None:
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename="test_helices_order.json")
        self.assertEqual(11, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"test_helices_order.{sc.default_scadnano_file_extension}"
        )

    def test_helices_order2(self) -> None:
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename="test_helices_order2.json")
        self.assertEqual(35, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"test_helices_order2.{sc.default_scadnano_file_extension}"
        )

    def test_huge_hex(self) -> None:
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename="test_huge_hex.json")
        self.assertEqual(26, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"test_huge_hex.{sc.default_scadnano_file_extension}"
        )

    def test_Science09_prot120_98_v3(self) -> None:
        file_name = "test_Science09_prot120_98_v3"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(19, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        # design.write_scadnano_file(directory=self.output_path,
        #                            filename=f'{file_name}.{sc.default_scadnano_file_extension}')

    def test_Nature09_monolith(self) -> None:
        file_name = "test_Nature09_monolith"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(60, len(design.helices))
        # Verify snippets of the design
        self.assertEqual(4, len(design.strands_starting_on_helix(53)))
        self.assertEqual(5, len(design.strands_starting_on_helix(42)))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"{file_name}.{sc.default_scadnano_file_extension}"
        )

    def test_circular_auto_staple(self) -> None:
        file_name = "test_circular_auto_staple"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(8, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"{file_name}.{sc.default_scadnano_file_extension}"
        )

    def test_circular_auto_staple_hex(self) -> None:
        file_name = "test_circular_auto_staple_hex"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(6, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"{file_name}.{sc.default_scadnano_file_extension}"
        )

    def test_paranemic_crossover(self) -> None:
        file_name = "test_crossover_to_same_helix"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(1, len(design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"{file_name}.{sc.default_scadnano_file_extension}"
        )

    def test_same_helix_crossover(self) -> None:
        file_name = "test_paranemic_crossover"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(4, len(design.helices))

    def check_strand(self, json_dict: dict, circular: bool, *expected_domains: sc.Domain) -> None:
        design = sc.Design.from_cadnano_v2(json_dict=json_dict)
        self.assertEqual(1, len(design.strands))
        self.assertEqual(circular, design.strands[0].circular)
        self.assertListEqual(list(expected_domains), design.strands[0].domains)

    def test_insertions_deletions_at_both_ends_of_domains(self) -> None:
        path = [(0, offset) for offset in range(4, 12)] + [(1, offset) for offset in range(11, 3, -1)]
        self.check_strand(
            cadnano_v2_design("scaf", path, skips=[(0, 4), (0, 11)], loops=[(1, 4, 2), (1, 11, 3)]),
            False,
            sc.Domain(0, True, 4, 12, deletions=[4, 11]),
            sc.Domain(1, False, 4, 12, insertions=[(4, 2), (11, 3)]),
        )

    def test_insertions_deletions_in_circular_strands(self) -> None:
        forward = [(1, offset) for offset in range(4, 12)]
        reverse = [(0, offset) for offset in range(11, 3, -1)]
        self.check_strand(
            cadnano_v2_design(
                "stap", reverse + forward, circular=True, skips=[(0, 4), (0, 8), (1, 8)], loops=[(0, 6, 1), (0, 11, 2)]
            ),
            True,
            sc.Domain(0, False, 4, 12, deletions=[4, 8], insertions=[(6, 1), (11, 2)]),
            sc.Domain(1, True, 4, 12, deletions=[8]),
        )

    def test_circular_strand_on_one_helix(self) -> None:
        offsets = range(4, 12)
        for forward in [True, False]:
            with self.subTest(forward=forward):
                path = [(0, offset) for offset in (offsets if forward else reversed(offsets))]
                self.check_strand(
                    cadnano_v2_design("scaf" if forward else "stap", path, circular=True, skips=[(0, 11)]),
                    True,
                    sc.Domain(0, forward, 4, 12, deletions=[11]),
                )

    def test_circular_strand_with_nonadjacent_domains_on_one_helix(self) -> None:
        for forward in [True, False]:
            with self.subTest(forward=forward):
                left, right = list(range(4, 8)), list(range(12, 16))
                offsets = left + right if forward else left[::-1] + right[::-1]
                json_dict = cadnano_v2_design(
                    "scaf" if forward else "stap", [(0, offset) for offset in offsets], circular=True
                )
                self.check_strand(json_dict, True, sc.Domain(0, forward, 4, 8), sc.Domain(0, forward, 12, 16))

    def test_import_then_export_keeps_everything(self) -> None:
        # includes files with paranemic crossovers (issue #308)
        # and with insertions and deletions at ends of domains (issue #373)
        for filename in sorted(os.listdir(self.input_path)):
            with self.subTest(filename=filename):
                with open(os.path.join(self.input_path, filename)) as file:
                    expected = json.load(file)
                design = sc.Design.from_cadnano_v2(json_dict=expected)
                exported = design.to_cadnano_v2_serializable()
                self.assertEqual(len(expected["vstrands"]), len(exported["vstrands"]))
                for expected_helix, exported_helix in zip(expected["vstrands"], exported["vstrands"]):
                    for key in ["num", "row", "col", "scaf", "stap", "skip", "loop"]:
                        self.assertEqual(expected_helix[key], exported_helix[key])
                self.assertEqual(design.to_json(), sc.Design.from_cadnano_v2(json_dict=exported).to_json())

    def test_2_stape_2_helix_origami_deletions_insertions(self) -> None:
        file_name = "test_2_stape_2_helix_origami_deletions_insertions"
        design = sc.Design.from_cadnano_v2(directory=self.input_path, filename=file_name + ".json")
        self.assertEqual(2, len(design.helices))
        self.assertEqual(design.grid, sc.Grid.square)
        self.assertEqual(2, len(design.helices))
        output_helix_0 = design.helices[0]
        output_helix_1 = design.helices[1]
        self.assertEqual(output_helix_0.grid_position, (0, 0))
        self.assertEqual(output_helix_1.grid_position, (0, 1))
        self.assertEqual(3, len(design.strands))

        # left staple
        stap_left_ss1 = sc.Domain(helix=1, forward=True, start=0, end=16, deletions=[12], insertions=[(6, 3)])
        stap_left_ss0 = sc.Domain(helix=0, forward=False, start=0, end=16, deletions=[11, 12], insertions=[(6, 1)])
        stap_left = sc.Strand(domains=[stap_left_ss1, stap_left_ss0])
        self.assertIn(stap_left, design.strands)

        # right staple
        stap_right_ss0 = sc.Domain(helix=0, forward=False, start=16, end=32, deletions=[24], insertions=[(18, 2)])
        stap_right_ss1 = sc.Domain(helix=1, forward=True, start=16, end=32, deletions=[24], insertions=[(18, 4)])
        stap_right = sc.Strand(domains=[stap_right_ss0, stap_right_ss1])
        self.assertIn(stap_right, design.strands)

        # scaffold
        scaf_ss1_left = sc.Domain(helix=1, forward=False, start=0, end=16, deletions=[12], insertions=[(6, 3)])
        scaf_ss0 = sc.Domain(
            helix=0, forward=True, start=0, end=32, deletions=[11, 12, 24], insertions=[(6, 1), (18, 2)]
        )
        # loopout = sc.Loopout(length=3) No loopout in cadnano
        scaf_ss1_right = sc.Domain(helix=1, forward=False, start=16, end=32, deletions=[24], insertions=[(18, 4)])
        scaf = sc.Strand(domains=[scaf_ss1_left, scaf_ss0, scaf_ss1_right], is_scaffold=True)
        self.assertIn(scaf, design.strands)

        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        design.write_scadnano_file(
            directory=self.output_path, filename=f"{file_name}.{sc.default_scadnano_file_extension}"
        )

    def test_circular_strands_keep_color(self) -> None:
        for is_scaffold in (False, True):
            for start in range(6, 23):  # where the strand starts determines where the export writes its color
                with self.subTest(is_scaffold=is_scaffold, start=start):
                    color = sc.Color(170, 0, 187)
                    design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)], grid=sc.square)
                    # cadnano scaffolds go forward on even helices, and here staples go the other way
                    first, second = (24, 4) if is_scaffold else (4, 24)
                    strand_builder = design.draw_strand(0, start).to(first).cross(1).to(second).cross(0).to(start)
                    strand_builder.as_circular().with_color(color)
                    design.strands[0].is_scaffold = is_scaffold
                    imported = sc.Design.from_cadnano_v2(json_dict=json.loads(design.to_cadnano_v2_json()))
                    self.assertEqual(1, len(imported.strands))
                    self.assertTrue(imported.strands[0].circular)
                    self.assertEqual(color, imported.strands[0].color)

    def test_scaffold_colors(self) -> None:
        color = sc.Color(255, 0, 0)
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(3)], grid=sc.square)
        design.draw_strand(0, 0).move(16).cross(1).move(-16).as_scaffold().with_color(color)
        design.draw_strand(2, 0).move(16).as_scaffold().with_color(sc.default_scaffold_color)
        exported = design.to_cadnano_v2_serializable()
        self.assertEqual([[0, 0xFF0000]], exported["vstrands"][0]["scaf_colors"])
        self.assertNotIn("scaf_colors", exported["vstrands"][2])
        imported = sc.Design.from_cadnano_v2(json_dict=exported)
        self.assertEqual([color, sc.default_scaffold_color], [strand.color for strand in imported.strands])


class TestExportDNASequences(unittest.TestCase):
    def setUp(self) -> None:
        r""" Removing scaffold from this design:
    0        8        16       24       32       40       48       56       64       72       80       88      96
0   +------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------- -------] <------- -------- -------- -------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
1  \[------- -------+ +------> [------+ +------- -------- -------> [------+ +------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
                                      | |               | |               | |
2   +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------+ +------] <------- -------- -------+ +------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
3  \[------- -------+ +------> [------+ +------- -------- -------> [------+ +------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
                                      | |               | |               | |
4   +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------+ +------] <------- -------- -------+ +------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
5  \[------- -------+ +------> [------- -------- -------- -------> [------- -------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------] <------- -------- -------- -------- -------- -------+

gives this (removed scaffold to make it easier for me to visually track the strands)

    0        8        16       24       32       40       48       56       64       72       80       88      96
0   <-------A-------+ +-------D--------D-------] <-------G--------G--------G-------] <------+ +-------P-------]
                    | |                                                                     | |
1   [-------A-------+ +------> [------+ +-------H--------H-------> [------+ +-------M-------+ +-------P------->
                                      | |                                 | |
2   <-------B-------+ +-------E-------+ +------] <-------I--------I-------+ +------] <------+ +-------Q-------]
                    | |                                                                     | |
3   [-------B-------+ +------> [------+ +-------J--------J-------> [------+ +-------N-------+ +-------Q------->
                                      | |                                 | |
4   <-------C-------+ +-------F-------+ +------] <-------K--------K-------+ +------] <------+ +-------R-------]
                    | |                                                                     | |
5   [-------C-------+ +------> [-------L--------L--------L-------> [-------O--------O-------+ +-------R------->

We give the strands simple single-letter names to help test they appear in the correct order in the output.

row major 5':                    DGPAEIHMQBFKJNRCLO
col major 5':                    ABCEFLDHJIKOGMNPQR
row major 3':                    AGMDHPBINEJQCKOFLR
col major 3':                    ABCDEFGIKHJLMNOPQR
row major 5' or 3':              ADGMPEHIBNQFJKCORL
col major 5' or 3':              ABCDEFLHJGIKOMNPQR
row major top-left domain start: ADGMPEHIBNQFJKCORL
col major top-left domain start: ABCDEFLHJGIKMNOPQR
        """
        helices = [sc.Helix(max_offset=100) for _ in range(6)]
        self.design_6h: sc.Design = sc.Design(helices=helices, strands=[], grid=sc.square)
        d = self.design_6h

        d.draw_strand(1, 0).move(16).cross(0).move(-16).with_name("A")
        d.draw_strand(3, 0).move(16).cross(2).move(-16).with_name("B")
        d.draw_strand(5, 0).move(16).cross(4).move(-16).with_name("C")

        d.draw_strand(0, 40).move(-24).cross(1).move(8).with_name("D")

        d.draw_strand(1, 24).move(8).cross(2).move(-16).cross(3).move(8).with_name("E")
        d.draw_strand(3, 24).move(8).cross(4).move(-16).cross(5).move(8).with_name("F")

        d.draw_strand(0, 72).move(-32).with_name("G")

        d.draw_strand(2, 40).move(-8).cross(1).move(24).with_name("H")
        d.draw_strand(1, 56).move(8).cross(2).move(-24).with_name("I")

        d.draw_strand(4, 40).move(-8).cross(3).move(24).with_name("J")
        d.draw_strand(3, 56).move(8).cross(4).move(-24).with_name("K")

        d.draw_strand(5, 24).move(32).with_name("L")

        d.draw_strand(2, 72).move(-8).cross(1).move(16).cross(0).move(-8).with_name("M")
        d.draw_strand(4, 72).move(-8).cross(3).move(16).cross(2).move(-8).with_name("N")

        d.draw_strand(5, 56).move(24).cross(4).move(-8).with_name("O")

        d.draw_strand(0, 96).move(-16).cross(1).move(16).with_name("P")
        d.draw_strand(2, 96).move(-16).cross(3).move(16).with_name("Q")
        d.draw_strand(4, 96).move(-16).cross(5).move(16).with_name("R")

        for strand in d.strands:
            d.assign_dna(strand, "A" * 32, assign_complement=False)

    @staticmethod
    def _get_names_idt(design: sc.Design, key: sc.KeyFunction[sc.Strand]) -> str:
        # call design.to_idt_bulk_input_format with given key functions,
        # get IDT names of strands exported, and return them joined into a single string
        idt_str = design.to_idt_bulk_input_format(key=key)
        idt_lines = idt_str.split("\n")
        names = []
        for line in idt_lines:
            name = line.split(",")[0]
            names.append(name)
        names_joined = "".join(names)
        return names_joined

    def test_domain_delimiters(self) -> None:
        helices = [sc.Helix(max_offset=100) for _ in range(6)]
        design = sc.Design(helices=helices, strands=[], grid=sc.square)
        strand_name = "s1"
        (
            design.draw_strand(0, 0)
            .move(5)
            .with_domain_sequence("AAAAA")
            .cross(1)
            .move(-5)
            .with_domain_sequence("CCCCC")
            .cross(2)
            .move(5)
            .with_domain_sequence("GGGGG")
            .with_name(strand_name)
        )
        idt_content = design.to_idt_bulk_input_format(delimiter=",", domain_delimiter=" ")
        self.assertEqual(f"{strand_name},AAAAA CCCCC GGGGG,25nm,STD", idt_content)

    def test_domain_delimiters_modifications(self) -> None:
        strand_name = "s1"
        mod_5 = sc.Modification5Prime(display_text="B", vendor_code="/5Biosg/")
        mod_3 = sc.Modification3Prime(display_text="Cy3", vendor_code="/3Cy3Sp/")
        mod_i = sc.ModificationInternal(display_text="B", vendor_code="/iBiodT/", allowed_bases={"T"})

        helices = [sc.Helix(max_offset=100) for _ in range(6)]
        design = sc.Design(helices=helices, strands=[], grid=sc.square)

        (
            design.draw_strand(0, 0)
            .move(5)
            .with_domain_sequence("AAAAA")
            .cross(1)
            .move(-5)
            .with_domain_sequence("CCCCT")
            .cross(2)
            .move(5)
            .with_domain_sequence("GGGGG")
            .with_name(strand_name)
            .with_modification_5p(mod_5)
            .with_modification_internal(9, mod_i)
            .with_modification_3p(mod_3)
        )

        strand = design.strands[0]
        strand_idt_dna_sequence = strand.vendor_dna_sequence(domain_delimiter=" ")
        self.assertEqual("/5Biosg/ AAAAA CCCC/iBiodT/ GGGGG /3Cy3Sp/", strand_idt_dna_sequence)

        idt_content = design.to_idt_bulk_input_format(delimiter=";", domain_delimiter=" ")
        self.assertEqual(f"{strand_name};/5Biosg/ AAAAA CCCC/iBiodT/ GGGGG /3Cy3Sp/;25nm;STD", idt_content)

    def test_domain_delimiters_internal_nonbase_modifications(self) -> None:
        strand_name = "s1"
        mod_i = sc.ModificationInternal(display_text="9C", vendor_code="/iSp9/")

        helices = [sc.Helix(max_offset=100) for _ in range(6)]
        design = sc.Design(helices=helices, strands=[], grid=sc.square)

        (
            design.draw_strand(0, 0)
            .move(5)
            .with_domain_sequence("AAAAA")
            .cross(1)
            .move(-5)
            .with_domain_sequence("CCCCT")
            .cross(2)
            .move(5)
            .with_domain_sequence("GGGGG")
            .with_name(strand_name)
            .with_modification_internal(8, mod_i)
        )

        strand = design.strands[0]
        strand_idt_dna_sequence = strand.vendor_dna_sequence(domain_delimiter=" ")
        self.assertEqual("AAAAA CCCC/iSp9/T GGGGG", strand_idt_dna_sequence)

        idt_content = design.to_idt_bulk_input_format(delimiter=";", domain_delimiter=" ")
        self.assertEqual(f"{strand_name};AAAAA CCCC/iSp9/T GGGGG;25nm;STD", idt_content)

    def test_to_idt_bulk_input_format__row_major_5p(self) -> None:
        key = sc.strand_order_key_function(column_major=False, strand_order=sc.StrandOrder.five_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("DGPAEIHMQBFKJNRCLO", names_joined)

    def test_to_idt_bulk_input_format__col_major_5p(self) -> None:
        key = sc.strand_order_key_function(column_major=True, strand_order=sc.StrandOrder.five_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ABCEFLDHJIKOGMNPQR", names_joined)

    def test_to_idt_bulk_input_format__row_major_3p(self) -> None:
        key = sc.strand_order_key_function(column_major=False, strand_order=sc.StrandOrder.three_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("AGMDHPBINEJQCKOFLR", names_joined)

    def test_to_idt_bulk_input_format__col_major_3p(self) -> None:
        key = sc.strand_order_key_function(column_major=True, strand_order=sc.StrandOrder.three_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ABCDEFGIKHJLMNOPQR", names_joined)

    def test_to_idt_bulk_input_format__row_major_5p_or_3p(self) -> None:
        key = sc.strand_order_key_function(column_major=False, strand_order=sc.StrandOrder.five_or_three_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ADGMPEHIBNQFJKCORL", names_joined)

    def test_to_idt_bulk_input_format__col_major_5p_or_3p(self) -> None:
        key = sc.strand_order_key_function(column_major=True, strand_order=sc.StrandOrder.five_or_three_prime)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ABCDEFLHJGIKOMNPQR", names_joined)

    def test_to_idt_bulk_input_format__row_major_top_left_domain_start(self) -> None:
        key = sc.strand_order_key_function(column_major=False, strand_order=sc.StrandOrder.top_left_domain)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ADGMPEHIBNQFJKCORL", names_joined)

    def test_to_idt_bulk_input_format__col_major_top_left_domain_start(self) -> None:
        key = sc.strand_order_key_function(column_major=True, strand_order=sc.StrandOrder.top_left_domain)
        names_joined = self._get_names_idt(self.design_6h, key)
        self.assertEqual("ABCDEFLHJGIKMNOPQR", names_joined)

    def test_to_idt_bulk_input_format__duplicate_names_same_sequence(self) -> None:
        length = 8
        helices = [sc.Helix(max_offset=length)]
        ss1_r = sc.Domain(0, True, 0, 4)
        ss2_r = sc.Domain(0, True, 4, 8)
        ss_l = sc.Domain(0, False, 0, 4)

        s1_r = sc.Strand([ss1_r], vendor_fields=sc.VendorFields(), name="s1_r")
        s2_r = sc.Strand([ss2_r], vendor_fields=sc.VendorFields(), name="s1_r")
        s_l = sc.Strand([ss_l], vendor_fields=sc.VendorFields(), name="s_l")

        strands = [s1_r, s2_r, s_l]

        design = sc.Design(helices=helices, strands=strands, grid=sc.square)

        design.assign_dna(s_l, "AGTT")
        design.assign_dna(s2_r, "AACT")

        # should not raise exception
        design.to_idt_bulk_input_format()

    def test_to_idt_bulk_input_format__duplicate_names_different_sequences(self) -> None:
        ss1_r = sc.Domain(0, True, 0, 4)
        ss2_r = sc.Domain(0, True, 4, 8)
        ss_l = sc.Domain(0, False, 0, 4)

        s1_r = sc.Strand([ss1_r], vendor_fields=sc.VendorFields(), name="s1_r")
        s2_r = sc.Strand([ss2_r], vendor_fields=sc.VendorFields(), name="s1_r")
        s_l = sc.Strand([ss_l], vendor_fields=sc.VendorFields(), name="s_l")

        strands = [s1_r, s2_r, s_l]

        design = sc.Design(strands=strands, grid=sc.square)

        design.assign_dna(s_l, "AGTT")
        design.assign_dna(s2_r, "GGGG")

        with self.assertRaises(sc.IllegalDesignError):
            design.to_idt_bulk_input_format()

    def test_to_idt_bulk_input_format__duplicate_names_different_scales(self) -> None:
        ss1_r = sc.Domain(0, True, 0, 4)
        ss2_r = sc.Domain(0, True, 4, 8)
        ss_l = sc.Domain(0, False, 0, 4)

        s1_r = sc.Strand([ss1_r], vendor_fields=sc.VendorFields(scale="25nm"), name="s1_r")
        s2_r = sc.Strand([ss2_r], vendor_fields=sc.VendorFields(scale="100nm"), name="s1_r")
        s_l = sc.Strand([ss_l], vendor_fields=sc.VendorFields(), name="s_l")

        strands = [s1_r, s2_r, s_l]

        design = sc.Design(strands=strands, grid=sc.square)

        design.assign_dna(s_l, "AGTT")
        design.assign_dna(s2_r, "AACT")

        with self.assertRaises(sc.IllegalDesignError):
            design.to_idt_bulk_input_format()

    # https://stackoverflow.com/a/46307456/5339430
    # @mock.patch('sys.stdout', new_callable=io.StringIO)
    def test_to_idt_bulk_input_format__duplicate_names_different_purifications(self) -> None:
        ss1_r = sc.Domain(0, True, 0, 4)
        ss2_r = sc.Domain(0, True, 4, 8)
        ss_l = sc.Domain(0, False, 0, 4)

        s1_r = sc.Strand([ss1_r], vendor_fields=sc.VendorFields(purification="STD"), name="s1_r")
        s2_r = sc.Strand([ss2_r], vendor_fields=sc.VendorFields(purification="HPLC"), name="s1_r")
        s_l = sc.Strand([ss_l], vendor_fields=sc.VendorFields(), name="s_l")

        strands = [s1_r, s2_r, s_l]

        design = sc.Design(strands=strands, grid=sc.square)

        design.assign_dna(s_l, "AGTT")
        design.assign_dna(s2_r, "AACT")

        with self.assertRaises(sc.IllegalDesignError):
            design.to_idt_bulk_input_format(warn_duplicate_name=True)
        # printed = mock_print.getvalue()
        # self.assertIn('two strands with same IDT name', printed)
        # self.assertIn('s1_r', printed)

    def test_write_idt_plate_excel_file(self) -> None:
        strand_len = 10

        # add 10 strands in excess of 3 plates
        for plate_type in [sc.PlateType.wells96, sc.PlateType.wells384]:
            num_strands = 3 * plate_type.num_wells_per_plate() + 10
            filename = f"tests/test_excel_export_{plate_type.num_wells_per_plate()}.xlsx"
            max_offset = num_strands * strand_len
            helices = [sc.Helix(max_offset=max_offset) for _ in range(1)]
            design = sc.Design(helices=helices, strands=[], grid=sc.square)
            for strand_idx in range(num_strands):
                design.draw_strand(0, strand_len * strand_idx).move(strand_len).with_name(f"s{strand_idx}")
                design.strands[-1].set_dna_sequence("T" * strand_len)

            design.write_idt_plate_excel_file(filename=filename, plate_type=plate_type)

            book = openpyxl.load_workbook(filename=filename)
            self.assertEqual(4, len(book.worksheets))
            for plate in range(4):
                sheet = book.worksheets[plate]
                self.assertEqual(3, sheet.max_column)

                if plate == 2:  # penultimate plate
                    expected_wells = plate_type.num_wells_per_plate() - plate_type.min_wells_per_plate() + 10
                elif plate == 3:  # last plate
                    expected_wells = plate_type.min_wells_per_plate()
                else:
                    expected_wells = plate_type.num_wells_per_plate()

                self.assertEqual(expected_wells + 1, sheet.max_row)

            try:
                os.remove(filename)
            except PermissionError:
                print(f'could not remove file "{filename}" due to permission error')

    def test_export_dna_sequences_extension_5p(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).extension_5p(3).move(5).with_sequence("TTT" + "AAAAA").with_name("strand")
        contents = design.to_idt_bulk_input_format()
        self.assertEqual("strand,TTTAAAAA,25nm,STD", contents)

    def test_export_dna_sequences_extension_3p(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(5).extension_3p(3).with_sequence("AAAAA" + "TTT").with_name("strand")
        contents = design.to_idt_bulk_input_format()
        self.assertEqual("strand,AAAAATTT,25nm,STD", contents)

    def test_export_dna_sequences_loopout(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(5).loopout(1, 3).move(-5).with_sequence("AAAAA" + "TTT" + "AAAAA").with_name(
            "strand"
        )
        contents = design.to_idt_bulk_input_format()
        self.assertEqual("strand,AAAAATTTAAAAA,25nm,STD", contents)

    def test_write_idt_plate_excel_file_full_plates(self) -> None:
        """There should be no empty plate after the last one if the strands exactly fill the plates."""
        for plate_type, num_strands, expected in [
            (sc.PlateType.wells96, 95, [95]),
            (sc.PlateType.wells96, 96, [96]),
            (sc.PlateType.wells96, 97, [73, 24]),
            (sc.PlateType.wells96, 192, [96, 96]),
            (sc.PlateType.wells384, 384, [384]),
        ]:
            with self.subTest(num_strands=num_strands), tempfile.TemporaryDirectory() as directory:
                strands = [
                    sc.Strand([sc.Domain(0, True, 2 * i, 2 * i + 2)], dna_sequence="AC", name=f"s{i}")
                    for i in range(num_strands)
                ]
                design = sc.Design(helices=[sc.Helix(max_offset=2 * num_strands)], grid=sc.square, strands=strands)
                design.write_idt_plate_excel_file(
                    directory=directory,
                    filename="plates.xlsx",
                    only_strands_with_vendor_fields=False,
                    plate_type=plate_type,
                )
                with open(os.path.join(directory, "plates.xlsx"), "rb") as file:
                    book = openpyxl.load_workbook(file)
                    self.assertEqual(expected, [sheet.max_row - 1 for sheet in book.worksheets])


class TestWriteIdtPlateExcelFilePlateNames(unittest.TestCase):
    """
    Tests the interaction of the parameters `raise_exception_if_plate_name_long` and `use_default_plates`
    of :py:meth:`scadnano.Design.write_idt_plate_excel_file`.

    Each plate becomes one worksheet, named after the plate, and Excel silently truncates a worksheet name
    longer than :py:data:`scadnano.excel_sheet_name_max_length` characters, so a long
    :py:data:`scadnano.VendorFields.plate` name would otherwise be corrupted without the user noticing.
    """

    strand_len = 10
    dna_sequence = "T" * strand_len
    header_row = ["Well Position", "Name", "Sequence"]

    def setUp(self) -> None:
        self.max_len = sc.excel_sheet_name_max_length
        tmpdir = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmpdir.cleanup)
        self.filename = os.path.join(tmpdir.name, "plates.xlsx")

    @classmethod
    def design_with_plates(cls, plates_and_wells: list[tuple[str, str]]) -> sc.Design:
        """
        Design with one strand per (plate, well) pair given, the strand at index i being named ``si``.
        """
        max_offset = cls.strand_len * len(plates_and_wells)
        design = sc.Design(helices=[sc.Helix(max_offset=max_offset)], strands=[], grid=sc.square)
        for idx, (plate, well) in enumerate(plates_and_wells):
            design.draw_strand(0, cls.strand_len * idx).move(cls.strand_len).with_name(f"s{idx}").with_sequence(
                cls.dna_sequence
            ).with_vendor_fields(plate=plate, well=well)
        return design

    def load_sheets(self) -> list[tuple[str, list[list[Any]]]]:
        """
        Contents of the written file as a list of (worksheet name, rows) pairs, in worksheet order.
        """
        book = openpyxl.load_workbook(filename=self.filename)
        return [(sheet.title, [[cell.value for cell in row] for row in sheet.iter_rows()]) for sheet in book.worksheets]

    def sheet_names(self) -> list[str]:
        return [name for name, _ in self.load_sheets()]

    def strand_row(self, well: str, name: str) -> list[Any]:
        return [well, name, self.dna_sequence]

    def test_excel_sheet_name_max_length(self) -> None:
        # the tests below build plate names relative to this constant; 31 is the limit Excel itself imposes
        self.assertEqual(31, sc.excel_sheet_name_max_length)

    #################################################
    # raise_exception_if_plate_name_long=False requires use_default_plates=False

    def test_raise_false_with_default_plates_true_rejected(self) -> None:
        design = self.design_with_plates([("plate_a", "A1")])
        with self.assertRaises(ValueError) as cm:
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=True,
                raise_exception_if_plate_name_long=False,
            )
        msg = str(cm.exception)
        self.assertIn("raise_exception_if_plate_name_long", msg)
        self.assertIn("use_default_plates", msg)
        self.assertFalse(os.path.exists(self.filename))

    def test_raise_false_with_default_plates_omitted_rejected(self) -> None:
        # use_default_plates defaults to True, so omitting it is the same as passing True
        design = self.design_with_plates([("plate_a", "A1")])
        with self.assertRaises(ValueError):
            design.write_idt_plate_excel_file(filename=self.filename, raise_exception_if_plate_name_long=False)
        self.assertFalse(os.path.exists(self.filename))

    #################################################
    # use_default_plates=True: plates are named plate1, plate2, ..., so no plate name can be too long

    def test_default_plates_ignore_long_plate_names(self) -> None:
        long_name = "L" * (self.max_len + 9)
        design = self.design_with_plates([(long_name, "A1"), (long_name, "A2")])
        design.write_idt_plate_excel_file(
            filename=self.filename,
            use_default_plates=True,
            warn_using_default_plates=False,
            raise_exception_if_plate_name_long=True,
        )
        # the explicit plate names are discarded in favor of default plate/well addressing
        self.assertEqual(
            [("plate1", [self.header_row, self.strand_row("A1", "s0"), self.strand_row("B1", "s1")])],
            self.load_sheets(),
        )

    def test_default_plates_with_only_strands_with_vendor_fields_false(self) -> None:
        # this is the default combination of parameters, so it must be accepted
        design = self.design_with_plates([("plate_a", "A1"), ("plate_a", "A2")])
        design.write_idt_plate_excel_file(
            filename=self.filename,
            use_default_plates=True,
            only_strands_with_vendor_fields=False,
            warn_using_default_plates=False,
            raise_exception_if_plate_name_long=True,
        )
        self.assertEqual(["plate1"], self.sheet_names())

    #################################################
    # use_default_plates=False, raise_exception_if_plate_name_long=True

    def test_explicit_plates_short_names_unchanged(self) -> None:
        design = self.design_with_plates([("plate_c", "A1"), ("plate_a", "A1"), ("plate_b", "A1"), ("plate_a", "A2")])
        design.write_idt_plate_excel_file(
            filename=self.filename,
            use_default_plates=False,
            only_strands_with_vendor_fields=True,
            raise_exception_if_plate_name_long=True,
        )
        self.assertEqual(
            [
                ("plate_a", [self.header_row, self.strand_row("A1", "s1"), self.strand_row("A2", "s3")]),
                ("plate_b", [self.header_row, self.strand_row("A1", "s2")]),
                ("plate_c", [self.header_row, self.strand_row("A1", "s0")]),
            ],
            self.load_sheets(),
        )

    def test_explicit_plates_long_name_raises(self) -> None:
        long_name = "targ_1995_larg_frag_newM13_shrt_int_adps"  # the example from issue #348
        self.assertGreater(len(long_name), self.max_len)
        design = self.design_with_plates([(long_name, "A1"), ("plate_a", "A1")])
        with self.assertRaises(ValueError) as cm:
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=True,
            )
        msg = str(cm.exception)
        self.assertIn(long_name, msg)
        self.assertIn(str(self.max_len), msg)
        self.assertIn("raise_exception_if_plate_name_long=False", msg)
        # nothing is written, rather than a file missing the offending plate
        self.assertFalse(os.path.exists(self.filename))

    def test_explicit_plates_long_name_raises_by_default(self) -> None:
        # raise_exception_if_plate_name_long defaults to True
        design = self.design_with_plates([("P" * (self.max_len + 1), "A1")])
        with self.assertRaises(ValueError):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
            )
        self.assertFalse(os.path.exists(self.filename))

    def test_explicit_plates_name_of_exactly_max_length_allowed(self) -> None:
        name = "P" * self.max_len
        design = self.design_with_plates([(name, "A1")])
        design.write_idt_plate_excel_file(
            filename=self.filename,
            use_default_plates=False,
            only_strands_with_vendor_fields=True,
            raise_exception_if_plate_name_long=True,
        )
        self.assertEqual([(name, [self.header_row, self.strand_row("A1", "s0")])], self.load_sheets())

    def test_explicit_plates_name_one_over_max_length_raises(self) -> None:
        name = "P" * (self.max_len + 1)
        design = self.design_with_plates([(name, "A1")])
        with self.assertRaises(ValueError):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=True,
            )

    def test_long_plate_name_only_on_unexported_scaffold_does_not_raise(self) -> None:
        # the length check applies to the strands actually exported, not to every strand in the design
        long_name = "S" * (self.max_len + 5)
        design = sc.Design(helices=[sc.Helix(max_offset=2 * self.strand_len)], strands=[], grid=sc.square)
        design.draw_strand(0, 0).move(self.strand_len).with_name("scaf").with_sequence(
            self.dna_sequence
        ).with_vendor_fields(plate=long_name, well="A1").as_scaffold()
        design.draw_strand(0, self.strand_len).move(self.strand_len).with_name("s0").with_sequence(
            self.dna_sequence
        ).with_vendor_fields(plate="plate_a", well="A1")

        design.write_idt_plate_excel_file(
            filename=self.filename,
            use_default_plates=False,
            only_strands_with_vendor_fields=True,
            raise_exception_if_plate_name_long=True,
        )
        self.assertEqual([("plate_a", [self.header_row, self.strand_row("A1", "s0")])], self.load_sheets())

        # but exporting the scaffold brings its long plate name into the scope of the check
        with self.assertRaises(ValueError):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                export_scaffold=True,
                raise_exception_if_plate_name_long=True,
            )

    #################################################
    # use_default_plates=False, raise_exception_if_plate_name_long=False

    def test_explicit_plates_long_name_truncated(self) -> None:
        long_name = "targ_1995_larg_frag_newM13_shrt_int_adps"  # the example from issue #348
        truncated_name = long_name[: self.max_len]
        design = self.design_with_plates([(long_name, "A1"), (long_name, "A2"), ("plate_a", "A1")])

        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=False,
            )

        # worksheets are ordered by the original plate names, but named by the truncated ones
        self.assertEqual(
            [
                ("plate_a", [self.header_row, self.strand_row("A1", "s2")]),
                # the strands on the long-named plate must survive the truncation of its name
                (truncated_name, [self.header_row, self.strand_row("A1", "s0"), self.strand_row("A2", "s1")]),
            ],
            self.load_sheets(),
        )
        for name in self.sheet_names():
            self.assertLessEqual(len(name), self.max_len)

        # the warning names the plate both as it was and as it will appear in the file
        warning = printed.getvalue()
        self.assertIn(long_name, warning)
        self.assertIn(truncated_name, warning)
        self.assertIn(str(self.max_len), warning)

    def test_explicit_plates_short_names_not_truncated_and_no_warning(self) -> None:
        design = self.design_with_plates([("plate_a", "A1"), ("P" * self.max_len, "A1")])
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=False,
            )
        self.assertEqual(["P" * self.max_len, "plate_a"], self.sheet_names())
        self.assertEqual("", printed.getvalue())

    #################################################
    # two plate names that are identical in their first excel_sheet_name_max_length characters would name
    # the same sheet, which is an error however raise_exception_if_plate_name_long is set

    def test_explicit_plates_two_long_names_colliding_after_truncation_raises(self) -> None:
        shared_prefix = "targ_1995_larg_frag_newM13_shrt"
        self.assertEqual(self.max_len, len(shared_prefix))
        long_name1 = shared_prefix + "_int_adps"
        long_name2 = shared_prefix + "_ext_adps"
        design = self.design_with_plates([(long_name1, "A1"), (long_name2, "A1"), ("plate_a", "A1")])

        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            with self.assertRaises(ValueError) as cm:
                design.write_idt_plate_excel_file(
                    filename=self.filename,
                    use_default_plates=False,
                    only_strands_with_vendor_fields=True,
                    raise_exception_if_plate_name_long=False,
                )
        msg = str(cm.exception)
        self.assertIn(long_name1, msg)
        self.assertIn(long_name2, msg)
        self.assertIn(shared_prefix, msg)
        self.assertFalse(os.path.exists(self.filename))
        # no truncation warning is printed for a file that is then rejected anyway
        self.assertEqual("", printed.getvalue())

    def test_explicit_plates_long_name_colliding_with_short_name_raises(self) -> None:
        # the shorter name is not truncated at all, but the longer one truncates onto it
        short_name = "targ_1995_larg_frag_newM13_shrt"
        self.assertEqual(self.max_len, len(short_name))
        long_name = short_name + "_int_adps"
        design = self.design_with_plates([(short_name, "A1"), (long_name, "A1")])

        with self.assertRaises(ValueError) as cm:
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=False,
            )
        msg = str(cm.exception)
        self.assertIn(short_name, msg)
        self.assertIn(long_name, msg)
        self.assertFalse(os.path.exists(self.filename))

    def test_explicit_plates_colliding_names_raise_for_being_long_when_raise_true(self) -> None:
        # with raise_exception_if_plate_name_long=True the names are rejected for their length, before
        # there is any truncation for them to collide under
        shared_prefix = "P" * self.max_len
        design = self.design_with_plates([(shared_prefix + "1", "A1"), (shared_prefix + "2", "A1")])
        with self.assertRaises(ValueError) as cm:
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=True,
            )
        self.assertIn("raise_exception_if_plate_name_long=False", str(cm.exception))

    def test_explicit_plates_long_names_differing_before_truncation_do_not_collide(self) -> None:
        # the names differ in their last character before the cutoff, so truncating them keeps them distinct
        name1 = "P" * (self.max_len - 1) + "1" + "X" * 9
        name2 = "P" * (self.max_len - 1) + "2" + "X" * 9
        design = self.design_with_plates([(name1, "A1"), (name2, "A1")])
        with contextlib.redirect_stdout(io.StringIO()):
            design.write_idt_plate_excel_file(
                filename=self.filename,
                use_default_plates=False,
                only_strands_with_vendor_fields=True,
                raise_exception_if_plate_name_long=False,
            )
        self.assertEqual([name1[: self.max_len], name2[: self.max_len]], self.sheet_names())
        self.assertEqual(
            [
                (name1[: self.max_len], [self.header_row, self.strand_row("A1", "s0")]),
                (name2[: self.max_len], [self.header_row, self.strand_row("A1", "s1")]),
            ],
            self.load_sheets(),
        )


class TestAutostaple(unittest.TestCase):
    # issues #386, #387, #388

    @staticmethod
    def pair(
        position0: tuple[int, int] = (4, 4),
        position1: tuple[int, int] = (4, 5),
        grid: sc.Grid = sc.square,
        min_offset: int = 0,
    ) -> sc.Design:
        # Scaffold goes forward on helix 0. If helix 1 is below it on the square grid (the default), then the
        # possible staple crossovers are at offsets 24, 56, 88, 120.
        helices = [
            sc.Helix(min_offset=min_offset, max_offset=128, grid_position=position)
            for position in (position0, position1)
        ]
        return sc.Design(helices=helices, grid=grid)

    def staples(self, design: sc.Design) -> list[str]:
        # autostaples and returns each staple as its domains from 5' to 3', e.g., "1>24-56 0<24-56"
        # circular ones start with "o" and are rotated to start at the alphabetically first domain
        design.autostaple()
        sc.Design.from_scadnano_json_str(design.to_json())  # raises exception if not legal
        staples = []
        for strand in design.strands:
            if strand.is_scaffold:
                continue
            domains = [f"{d.helix}{'>' if d.forward else '<'}{d.start}-{d.end}" for d in strand.bound_domains()]
            self.assertEqual(len(strand.domains), len(domains))
            if strand.circular:
                first = domains.index(min(domains))
                domains = ["o"] + domains[first:] + domains[:first]
            staples.append(" ".join(domains))
        return sorted(staples)

    def assert_complementary(self, design: sc.Design) -> None:
        for helix in design.helices.values():
            sequences = []
            for is_scaffold in (True, False):
                domains = sorted(
                    (d for d in helix.domains if d.strand().is_scaffold == is_scaffold), key=lambda d: d.start
                )
                sequences.append("".join(d.dna_sequence if d.forward else d.dna_sequence[::-1] for d in domains))
            self.assertEqual(sequences[1], sc.wc(sequences[0])[::-1])

    def test_square_grid(self) -> None:
        design = self.pair()
        design.draw_strand(0, 0).to(64).cross(1).to(0).as_scaffold()
        self.assertEqual(["0<56-64 1>56-64", "1>0-24 0<0-24", "o 0<24-56 1>24-56"], self.staples(design))

    def test_crossovers_depend_on_direction_to_neighbor(self) -> None:
        for grid, position1, expected in [
            (sc.square, (5, 4), [32, 64, 96]),
            (sc.square, (4, 5), [24, 56, 88, 120]),
            (sc.square, (3, 4), [16, 48, 80, 112]),
            (sc.square, (4, 3), [8, 40, 72, 104]),
            (sc.square, (5, 5), []),
            (sc.honeycomb, (5, 4), [7, 28, 49, 70, 91, 112]),
            (sc.honeycomb, (4, 3), [14, 35, 56, 77, 98, 119]),
            (sc.honeycomb, (3, 4), [21, 42, 63, 84, 105, 126]),
            (sc.honeycomb, (4, 5), []),
        ]:
            with self.subTest(grid=grid, position1=position1):
                design = self.pair(position1=position1, grid=grid)
                design.draw_strand(0, 0).to(128).as_scaffold()
                design.draw_strand(1, 128).to(0).as_scaffold()
                design.autostaple()
                starts = sorted(d.start for d in design.helices[0].domains if not d.strand().is_scaffold)
                self.assertEqual([0] + expected, starts)

    def test_scaffold_ends_at_staple_crossover(self) -> None:
        # used to raise an exception for 24 and 25
        for end, expected in [
            (24, ["1>0-24 0<0-24"]),
            (25, ["0<0-25", "1>0-25"]),
            (26, ["0<0-26", "1>0-26"]),
            (27, ["0<24-27 1>24-27", "1>0-24 0<0-24"]),
        ]:
            with self.subTest(end=end):
                design = self.pair()
                design.draw_strand(0, 0).to(end).cross(1).to(0).as_scaffold()
                self.assertEqual(expected, self.staples(design))

    def test_left_end_of_scaffold_is_not_a_crossover(self) -> None:
        # offset 19 is where a crossover of the scaffold would be too close to the possible staple crossover at 24
        for left in [18, 19, 20]:
            with self.subTest(left=left):
                design = self.pair()
                design.draw_strand(0, left).to(64).as_scaffold()
                design.draw_strand(1, 64).to(left).as_scaffold()
                self.assertIn(f"1>{left}-24 0<{left}-24", self.staples(design))
        design = self.pair()
        design.draw_strand(1, 64).to(19).cross(0).to(64).as_scaffold()
        self.assertEqual(["0<56-64 1>56-64", "1>19-56 0<19-56"], self.staples(design))

    def test_has_crossover_at(self) -> None:
        design = self.pair()
        design.draw_strand(0, 10).extension_5p(3).to(20).cross(1).to(10).loopout(0, 5, offset=30).to(40).as_scaffold()
        first, second, third = design.strands[0].bound_domains()
        offsets = [[i for i in range(50) if domain.has_crossover_at(i)] for domain in (first, second, third)]
        self.assertEqual([[19], [10, 19], [30]], offsets)

    def test_insertions_deletions_and_dna(self) -> None:
        design = self.pair()
        builder = design.draw_strand(0, 0).to(64).with_deletions(20).with_insertions((30, 2))
        builder.cross(1).to(0).with_deletions(40).with_insertions((10, 1)).as_scaffold()
        sequence = "".join("ACGT"[(i * i + i // 4) % 4] for i in range(129))
        builder.with_sequence(sequence)
        design.autostaple()
        domains = [d for strand in design.strands if not strand.is_scaffold for d in strand.bound_domains()]
        self.assertCountEqual([(0, 20), (1, 40)], [(d.helix, deletion) for d in domains for deletion in d.deletions])
        self.assertCountEqual(
            [(0, (30, 2)), (1, (10, 1))], [(d.helix, insertion) for d in domains for insertion in d.insertions]
        )
        self.assert_complementary(design)
        self.assertEqual(sequence, design.strands[0].dna_sequence)

    def test_dna_at_negative_offsets(self) -> None:
        design = self.pair(min_offset=-64)
        design.draw_strand(0, -64).to(0).cross(1).to(-64).as_scaffold().with_sequence("AACAGATACC" * 12 + "TTGATTGA")
        self.assertEqual(["0<-8-0 1>-8-0", "1>-64--40 0<-64--40", "o 0<-40--8 1>-40--8"], self.staples(design))
        self.assert_complementary(design)

    def test_scaffold_without_dna(self) -> None:
        design = self.pair()
        design.draw_strand(0, 0).to(64).cross(1).to(0).as_scaffold()
        design.autostaple()
        self.assertTrue(all(strand.dna_sequence is None for strand in design.strands))

    def test_helices_without_scaffold_and_in_any_order(self) -> None:
        helices = {idx: sc.Helix(max_offset=64, grid_position=(h, 0)) for h, idx in enumerate([7, 2, 5, 4])}
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(7, 0).to(64).cross(2).to(0).as_scaffold()
        design.draw_strand(5, 0).to(64)
        self.assertEqual(["o 2>0-32 7<0-32", "o 2>32-64 7<32-64"], self.staples(design))

    def test_helix_groups(self) -> None:
        groups = {"a": sc.HelixGroup(grid=sc.square), "b": sc.HelixGroup(grid=sc.honeycomb)}
        helices = [sc.Helix(max_offset=64, grid_position=(i % 2, 0), group="ab"[i // 2]) for i in range(4)]
        design = sc.Design(helices=helices, groups=groups)
        for helix in (0, 2):
            design.draw_strand(helix, 0).to(64).cross(helix + 1).to(0).as_scaffold()
        self.assertEqual(
            [
                "2<49-64 3>49-64",
                "3>0-7 2<0-7",
                "o 0<0-32 1>0-32",
                "o 0<32-64 1>32-64",
                "o 2<28-49 3>28-49",
                "o 2<7-28 3>7-28",
            ],
            self.staples(design),
        )

    def test_loopouts_and_extensions(self) -> None:
        design = self.pair()
        design.draw_strand(0, 0).extension_5p(4).to(64).loopout(1, 5).to(0).as_scaffold().with_sequence(
            "ACCGATTGA" * 15 + "AC"
        )
        design.draw_strand(0, 120).to(100).loopout(1, 3).to(120).extension_3p(5)
        self.assertEqual(3, len(self.staples(design)))
        self.assert_complementary(design)

    def test_circular_scaffold_with_dna_after_nick(self) -> None:
        design = self.pair()
        design.draw_strand(0, 0).to(64).cross(1).to(0).as_circular().as_scaffold().with_sequence("ACGT" * 32)
        design.add_nick(0, 40, True)
        self.assertEqual(3, len(self.staples(design)))
        self.assert_complementary(design)

    def test_illegal_scaffolds(self) -> None:
        design_no_scaffold = self.pair()
        design_no_scaffold.draw_strand(0, 0).to(64)
        design_hex = self.pair(grid=sc.Grid.hex)
        design_hex.draw_strand(0, 0).to(64).as_scaffold()
        design_both = self.pair()
        design_both.draw_strand(0, 0).to(64).as_scaffold()
        design_both.draw_strand(0, 64).to(0).as_scaffold()
        design_honeycomb = self.pair((1, 0), (2, 0), sc.honeycomb)
        design_honeycomb.draw_strand(0, 0).to(64).as_scaffold()
        for design, message in [
            (design_no_scaffold, "no scaffold"),
            (design_hex, "only on a square or honeycomb grid"),
            (design_both, "both directions on helix 0"),
            (design_honeycomb, "helix 0, which is at"),
        ]:
            with self.subTest(message=message):
                before = design.to_json()
                with self.assertRaisesRegex(sc.IllegalDesignError, message):
                    design.autostaple()
                self.assertEqual(before, design.to_json())


class TestNickKeepsDomainFields(unittest.TestCase):
    # issue #417
    COLOR = sc.Color(255, 0, 0)

    def design(self, forward: bool) -> sc.Design:
        design = sc.Design(helices=[sc.Helix(max_offset=32)], grid=sc.square)
        start, end = (0, 32) if forward else (32, 0)
        builder = design.draw_strand(0, start).to(end)
        builder.with_domain_name("name").with_domain_label("label").with_domain_color(self.COLOR)
        return design

    def test_name_and_label_stay_at_5p_end_and_ligate_restores_them(self) -> None:
        for forward in (True, False):
            with self.subTest(forward=forward):
                design = self.design(forward)
                before = design.to_json()
                design.add_nick(0, 16, forward, new_color=False)
                domain_5p, domain_3p = (strand.domains[0] for strand in design.strands)
                self.assertEqual(0 if forward else 31, domain_5p.offset_5p())
                self.assertEqual(("name", "label", self.COLOR), (domain_5p.name, domain_5p.label, domain_5p.color))
                self.assertEqual((None, None, self.COLOR), (domain_3p.name, domain_3p.label, domain_3p.color))
                design.ligate(0, 16, forward)
                self.assertEqual(before, design.to_json())

    def test_ligate_prefers_domain_at_5p_end(self) -> None:
        for forward in (True, False):
            with self.subTest(forward=forward):
                design = sc.Design(helices=[sc.Helix(max_offset=32)], grid=sc.square)
                first, second = (0, 32) if forward else (32, 0)
                design.draw_strand(0, first).to(16).with_domain_name("5p").with_domain_label("label 5p")
                design.draw_strand(0, 16).to(second).with_domain_name("3p").with_domain_label("label 3p")
                design.ligate(0, 16, forward)
                domain = design.strands[0].domains[0]
                self.assertEqual(("5p", "label 5p"), (domain.name, domain.label))

    def test_assign_dna_to_nicked_circular_strand(self) -> None:
        # used to raise an exception because the strand still looked like it had the domain that was nicked
        design = sc.Design(helices=[sc.Helix(max_offset=64) for _ in range(2)], grid=sc.square)
        design.draw_strand(0, 0).to(64).cross(1).to(0).as_scaffold()
        staple = design.draw_strand(1, 24).to(56).cross(0).to(24).as_circular().strand
        design.add_nick(1, 40, True)
        design.assign_dna(staple, "ACGT" * 16)
        # the scaffold is bound to the staple at offsets 24 to 56 on both helices
        for domain in design.strands[0].bound_domains():
            self.assertEqual("?" * 24, domain.dna_sequence_in(0, 23))
            self.assertEqual("?" * 8, domain.dna_sequence_in(56, 63))
            self.assertEqual("ACGT" * 8, domain.dna_sequence_in(24, 55))


class TestOverlapAtNegativeOffsets(unittest.TestCase):
    # issue #418
    def test_assign_dna_complement(self) -> None:
        design = sc.Design(helices=[sc.Helix(min_offset=-32, max_offset=32)], grid=sc.square)
        design.draw_strand(0, -20).to(-10)
        design.draw_strand(0, -10).to(-20)
        design.assign_dna(design.strands[0], "ACGTACGTAA")
        self.assertEqual("TTACGTACGT", design.strands[1].dna_sequence)

    def test_overlaps(self) -> None:
        for start, expected in [(-15, True), (-10, False), (-25, True), (-30, False)]:
            with self.subTest(start=start):
                domain = sc.Domain(0, True, -20, -10)
                self.assertEqual(expected, domain.overlaps(sc.Domain(0, False, start, start + 10)))
                self.assertEqual(expected, domain.overlaps_illegally(sc.Domain(0, True, start, start + 10)))


class TestAutobreak(unittest.TestCase):
    # issues #414 and #303

    # 40 bases on each of helices 0, 1, 2
    SEQUENCE = (
        "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGT"
        "TGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAAC"
        "TGGCAGGGCTTTTAGTCGTGGGATGATCAGTGGGTAAAGG"
    )

    @staticmethod
    def design_without_strands() -> sc.Design:
        return sc.Design(helices=[sc.Helix(max_offset=2000) for _ in range(8)], grid=sc.square)

    def design_with_scaffold(self, sequence: str | None = SEQUENCE, circular: bool = True) -> sc.Design:
        design = self.design_without_strands()
        builder = design.draw_strand(0, 0).to(40).cross(1).to(0).cross(2).to(40).as_scaffold()
        if circular:
            builder.as_circular()
        if sequence is not None:
            builder.with_sequence(sequence, assign_complement=False)
        return design

    @staticmethod
    def staples(design: sc.Design) -> list[sc.Strand]:
        return [strand for strand in design.strands if not strand.is_scaffold]

    def assert_lengths(self, expected: list[int], design: sc.Design, **kwargs: Any) -> None:
        design.autobreak(method="length", **kwargs)
        self.assertCountEqual(expected, [strand.dna_length() for strand in design.strands])

    def test_length__close_to_target_and_even(self) -> None:
        for end, kwargs, expected in [
            (98, {}, [49, 49]),
            (100, {}, [50, 50]),  # 49 + 51 is as close, but less even
            (147, {}, [49, 49, 49]),
            (70, dict(target_length=40, min_length=30, max_length=40), [35, 35]),
            (70, dict(target_length=35, min_length=35, max_length=35), [35, 35]),
            (60, {}, [60]),
            (10, {}, [10]),
        ]:
            for start, stop in [(0, end), (end, 0)]:
                with self.subTest(start=start, stop=stop):
                    design = self.design_without_strands()
                    design.draw_strand(0, start).to(stop)
                    self.assert_lengths(expected, design, **kwargs)

    def test_length__min_distance_to_crossover(self) -> None:
        for kwargs, expected in [
            (dict(target_length=25, min_length=10, max_length=40), [25, 25]),
            (dict(target_length=17, min_length=16, max_length=17), [17, 16, 17]),
            (dict(target_length=29, min_length=21, max_length=29, min_distance_to_crossover=9), [50]),
            # the domain in the middle is too short for a nick
            (dict(target_length=25, min_length=10, max_length=40, min_distance_to_crossover=6), [14, 36]),
        ]:
            with self.subTest(kwargs=kwargs):
                design = self.design_without_strands()
                design.draw_strand(0, 0).to(20).cross(1).to(10).cross(2).to(30)
                self.assert_lengths(expected, design, **kwargs)

    def test_length__loopout_and_extension(self) -> None:
        design = self.design_without_strands()
        design.draw_strand(0, 0).to(20).loopout(1, 5).to(0).extension_3p(4)
        self.assert_lengths([28, 21], design, target_length=24, min_length=4, max_length=45)

    def test_length__insertions_and_deletions(self) -> None:
        for forward in [True, False]:
            with self.subTest(forward=forward):
                design = self.design_without_strands()
                design.draw_strand(0, 0 if forward else 40).to(40 if forward else 0)
                for offset in [3, 20]:
                    design.add_deletion(0, offset)
                design.add_insertion(0, 30, 4)
                design.autobreak(method="length", target_length=2, min_length=1, max_length=20)
                self.assertGreater(len(design.strands), 10)
                self.assertEqual(42, sum(strand.dna_length() for strand in design.strands))
                for domain in design.helices[0].domains:
                    for offset in domain.deletions + [offset for offset, _ in domain.insertions]:
                        self.assertTrue(domain.start < offset < domain.end - 1)

    def test_length__circular(self) -> None:
        for n, expected in [(25, [50]), (49, [49, 49]), (100, [50, 50, 50, 50])]:
            with self.subTest(n=n):
                design = self.design_without_strands()
                design.draw_strand(0, 0).to(n).cross(1).to(0).as_circular()
                self.assert_lengths(expected, design)
                self.assertFalse(any(strand.circular for strand in design.strands))

    def test_returns_strands_that_cannot_be_cut(self) -> None:
        design = self.design_without_strands()
        design.draw_strand(0, 0).to(5).cross(1).to(0).cross(2).to(5).cross(3).to(0)
        design.draw_strand(4, 0).to(5).cross(5).to(0).as_circular()
        design.draw_strand(6, 0).to(24)
        design.draw_strand(7, 0).to(3)
        short, circle, _, tiny = design.strands
        uncut = design.autobreak(method="length", target_length=10, min_length=4, max_length=12)
        self.assertEqual([id(short), id(circle)], [id(strand) for strand in uncut])
        self.assertTrue(any(strand is tiny for strand in design.strands))
        self.assertCountEqual([20, 10, 3, 12, 12], [strand.dna_length() for strand in design.strands])

    def test_dna_and_colors(self) -> None:
        design = self.design_without_strands()
        red = sc.Color(255, 0, 0)
        design.draw_strand(0, 0).to(100).with_sequence("ACGTACGTAC" * 10).with_color(red)
        design.autobreak()
        self.assertEqual(["ACGTACGTAC" * 5] * 2, [strand.dna_sequence for strand in design.strands])
        first, second = sorted(design.strands, key=lambda strand: strand.domains[0].start)
        self.assertEqual(red, first.color)
        self.assertNotEqual(red, second.color)

    def test_which_strands(self) -> None:
        def design_and_strands() -> tuple[sc.Design, list[sc.Strand]]:
            design = self.design_without_strands()
            design.draw_strand(0, 0).to(500).as_scaffold()
            design.draw_strand(1, 0).to(100)
            design.draw_strand(2, 0).to(100)
            return design, list(design.strands)

        for which, expected in [(None, [1, 2, 2]), ([], [1, 1, 1]), ([2], [1, 1, 2]), ([0], [10, 1, 1])]:
            with self.subTest(which=which):
                design, strands = design_and_strands()
                design.autobreak(strands=None if which is None else [strands[i] for i in which])
                self.assertEqual(expected, [len(design.helices[helix].domains) for helix in range(3)])
                for strand in design.strands:
                    self.assertEqual(strand.domains[0].helix == 0, strand.is_scaffold)
                    if strand.is_scaffold:
                        self.assertEqual(sc.default_scaffold_color, strand.color)
        design, _ = design_and_strands()
        with self.assertRaises(ValueError):
            design.autobreak(strands=[design_and_strands()[1][1]])

    def test_illegal_parameters(self) -> None:
        design = self.design_with_scaffold()
        for kwargs in [
            dict(method="best"),
            dict(min_length=0),
            dict(min_length=61),
            dict(target_length=0),
            dict(min_distance_to_crossover=0),
        ]:
            with self.subTest(kwargs=kwargs):
                with self.assertRaises(ValueError):
                    design.autobreak(**kwargs)

    def test_log_probability_bound__same_as_pyOrigamiBreak(self) -> None:
        # computed with utilities.py of pyOrigamiBreak: sequence_to_dG_dH_dS, position_to_loop_dG, and conc_to_dG at 50 C
        three = [(0, 21, 10), (1, 10, 25), (2, 25, 8)]
        around = [(2, 21, 10), (0, 17, 10)]
        for path, circular, expected in [
            (three, True, 7.973505889151238e-7),
            (three, False, 7.973505889151238e-7),
            (around, True, 4.4195285172305505),
            (around, False, 5.597546763013804),
            ([(0, 13, 10)], True, 17.37354268560521),
            ([(0, 11, 10)], True, 19.302879621584836),
        ]:
            with self.subTest(path=path, circular=circular):
                design = self.design_with_scaffold(circular=circular)
                helix, start, end = path[0]
                builder = design.draw_strand(helix, start).to(end)
                for helix, start, end in path[1:]:
                    builder.cross(helix, start).to(end)
                actual = design.log_probability_bound(design.strands[1])
                assert actual is not None
                self.assertAlmostEqual(1, -actual / expected, places=6)

    def log_odds(self, design: sc.Design, strand: sc.Strand) -> float:
        """-deltaG/RT"""
        log_probability = design.log_probability_bound(strand)
        assert log_probability is not None
        return -math.log(math.expm1(-log_probability))

    def test_log_probability_bound__unknown_bases_are_averaged(self) -> None:
        def log_odds(sequence: str | None) -> float:
            design = self.design_with_scaffold(sequence)
            design.draw_strand(0, 13).to(10)
            return self.log_odds(design, design.strands[1])

        all_log_odds = [
            log_odds("A" * 10 + "".join(bases) + "A" * 107) for bases in itertools.product("ACGT", repeat=3)
        ]
        self.assertAlmostEqual(sum(all_log_odds) / 64, log_odds(None), places=9)
        self.assertAlmostEqual(sum(all_log_odds) / 64, log_odds("?" * 120), places=9)

    def test_log_probability_bound__insertions_and_deletions(self) -> None:
        def log_odds(length: int, deletions: tuple[list[int], list[int]], insertions: list[tuple[int, int]]) -> float:
            design = self.design_without_strands()
            design.draw_strand(0, 0).to(length).as_scaffold()
            design.draw_strand(0, length).to(0)
            for strand, deletions_of_strand in zip(design.strands, deletions):
                strand.domains[0].deletions = deletions_of_strand
                strand.domains[0].insertions = list(insertions)
            scaffold = design.strands[0]
            scaffold.set_dna_sequence("G" * scaffold.dna_length())
            return self.log_odds(design, design.strands[1])

        plain = log_odds(12, ([], []), [])
        self.assertAlmostEqual(plain, log_odds(10, ([], []), [(5, 2)]), places=9)
        self.assertAlmostEqual(plain, log_odds(13, ([4], [4]), []), places=9)
        self.assertGreater(plain, log_odds(12, ([], [4]), []) + 1)

    def test_log_probability_bound__not_bound_to_scaffold(self) -> None:
        design = self.design_with_scaffold()
        design.draw_strand(5, 0).to(30)
        self.assertIsNone(design.log_probability_bound(design.strands[0]))
        self.assertIsNone(design.log_probability_bound(design.strands[1]))

    def test_log_probability_folded(self) -> None:
        design = self.design_with_scaffold()
        self.assertEqual(0, design.log_probability_folded())
        design.draw_strand(0, 21).to(10).cross(1).to(25).cross(2).to(8)
        design.draw_strand(0, 30).to(22)
        design.draw_strand(5, 0).to(30)  # not bound to the scaffold
        log_probabilities = [design.log_probability_bound(strand) for strand in design.strands[1:3]]
        self.assertAlmostEqual(
            math.prod(
                math.exp(log_probability) for log_probability in log_probabilities if log_probability is not None
            ),
            math.exp(design.log_probability_folded()),
        )
        self.assertLess(design.log_probability_folded(), 0)
        with self.assertRaises(ValueError):
            self.design_without_strands().log_probability_folded()

    def test_thermodynamic__no_better_way_on_random_strands(self) -> None:
        rng = random.Random(7)
        num_solved = 0
        for _ in range(80):
            circular, circular_scaffold = rng.random() < 0.5, rng.random() < 0.5
            left, length0, length1 = rng.randrange(15), rng.randint(2, 7), rng.randint(2, 7)
            min_distance, min_length = rng.randint(1, 2), rng.randint(1, 4)
            max_length = min_length + rng.randint(1, 8)
            sequence = "".join(rng.choices("ACGT?", k=120))

            def new_design(circular: bool) -> sc.Design:
                design = self.design_with_scaffold(sequence, circular_scaffold)
                builder = design.draw_strand(0, left + length0).to(left).cross(1).to(left + length1)
                if circular:
                    builder.as_circular()
                return design

            # all nicks, as arguments for add_nick
            possible = [
                (helix, left + k, helix == 1)
                for helix, length in [(0, length0), (1, length1)]
                for k in range(1, length)
                # k counts from the left, where the crossover from helix 0 to 1 is
                if k >= min_distance and (length - k >= min_distance or not circular)
            ]
            # try up to 3 nicks; if more are better, autobreak finds an even better solution
            best = None
            for n in range(1 if circular else 0, 4):
                for nicks in itertools.combinations(possible, n):
                    design = new_design(circular)
                    for nick in nicks:
                        design.add_nick(*nick)
                    if all(min_length <= staple.dna_length() <= max_length for staple in self.staples(design)):
                        log_probability = design.log_probability_folded()
                        best = log_probability if best is None else max(best, log_probability)

            design = new_design(circular)
            uncut = design.autobreak(
                min_length=min_length, max_length=max_length, min_distance_to_crossover=min_distance
            )
            if best is None:
                continue
            num_solved += 1
            self.assertEqual([], uncut)
            self.assertGreaterEqual(design.log_probability_folded(), best - 1e-6)
            for staple in self.staples(design):
                self.assertTrue(min_length <= staple.dna_length() <= max_length)
        self.assertGreater(num_solved, 40)

    def test_thermodynamic__strand_not_bound_to_scaffold_is_cut_by_length(self) -> None:
        design = self.design_with_scaffold()
        design.draw_strand(5, 0).to(98)
        design.autobreak()
        self.assertEqual([49, 49], [staple.dna_length() for staple in self.staples(design)])

    def test_thermodynamic__short_circular_strand_with_one_bound_part(self) -> None:
        # no piece may contain the bound part twice
        design = self.design_without_strands()
        design.draw_strand(0, 8).to(16).as_scaffold()
        design.draw_strand(0, 24).to(0).cross(1).to(24).as_circular()
        self.assertEqual([], design.autobreak())
        self.assertEqual([48], [staple.dna_length() for staple in self.staples(design)])
        self.assertFalse(self.staples(design)[0].circular)

    def test_negative_offsets_with_dna(self) -> None:
        for circular in [False, True]:
            with self.subTest(circular=circular):
                design = sc.Design(
                    helices=[sc.Helix(min_offset=-100, max_offset=100) for _ in range(2)], grid=sc.square
                )
                builder = design.draw_strand(0, -90).to(10).cross(1).to(-90)
                if circular:
                    builder.as_circular()
                builder.with_sequence("ACGTT" * 40)
                before = {
                    (domain.helix, offset): domain.dna_sequence_in(offset, offset)
                    for domain in design.strands[0].bound_domains()
                    for offset in range(domain.start, domain.end)
                }
                design.autobreak()
                self.assertGreater(len(design.strands), 3)
                after = {
                    (domain.helix, offset): domain.dna_sequence_in(offset, offset)
                    for strand in design.strands
                    for domain in strand.bound_domains()
                    for offset in range(domain.start, domain.end)
                }
                self.assertEqual(before, after)

    def test_nick_on_scaffold_keeps_scaffold(self) -> None:
        design = self.design_with_scaffold(circular=False)
        design.add_nick(0, 20, True)
        self.assertEqual(2, len(design.strands))
        for strand in design.strands:
            self.assertTrue(strand.is_scaffold)
            self.assertEqual(sc.default_scaffold_color, strand.color)


class TestExportCadnanoV2(unittest.TestCase):
    """
    Tests the export feature to cadnano v2 (see misc/cadnano-format-specs/v2.txt).
    """

    folder = "cadnano_v2_export"
    input_path = os.path.join("tests_inputs", folder)
    # This variable is used for writing out files, which can be useful for debugging
    output_path = os.path.join("tests_outputs", folder)
    ext = sc.default_scadnano_file_extension

    def test_export_design_with_helix_group(self):
        e = "east"
        s = "south"
        helices = [
            sc.Helix(max_offset=24, group=s),
            sc.Helix(max_offset=25, group=s),
        ]
        helices.extend(
            [
                sc.Helix(max_offset=22, group=e),
                sc.Helix(max_offset=23, group=e),
            ]
        )

        group_south = sc.HelixGroup(position=sc.Position3D(x=0, y=10, z=0), grid=sc.square)
        group_east = sc.HelixGroup(position=sc.Position3D(x=10, y=0, z=0), grid=sc.square)

        groups = {e: group_east, s: group_south}

        design = sc.Design(helices=helices, groups=groups, strands=[])
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(4, len(output_design.helices))

        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_export_design_with_helix_group.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_export_design_with_helix_group.json')

    def test_export_design_with_helix_group_not_same_grid(self):
        e = "east"
        s = "south"
        helices = [
            sc.Helix(max_offset=24, group=s),
            sc.Helix(max_offset=25, group=s),
        ]
        helices.extend(
            [
                sc.Helix(max_offset=22, group=e),
                sc.Helix(max_offset=23, group=e),
            ]
        )

        group_south = sc.HelixGroup(position=sc.Position3D(x=0, y=10, z=0), grid=sc.square)
        group_east = sc.HelixGroup(position=sc.Position3D(x=10, y=0, z=0), grid=sc.honeycomb)

        groups = {e: group_east, s: group_south}

        design = sc.Design(helices=helices, groups=groups, strands=[])

        # To help with debugging, uncomment these lines to write out the
        # scadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_export_design_with_helix_group_not_same_grid.{self.ext}')

        with self.assertRaises(ValueError) as context:
            design.to_cadnano_v2_json()
            # design.write_cadnano_v2_file(directory=self.output_path,
            #                          filename='test_export_design_with_helix_group_not_same_grid.json')
        self.assertTrue("helix groups" in context.exception.args[0])

    def test_2_staple_2_helix_origami_extremely_simple(self):
        helices = [sc.Helix(max_offset=32), sc.Helix(max_offset=32)]
        scaf_part = sc.Domain(helix=0, forward=True, start=0, end=32)
        scaf = sc.Strand(domains=[scaf_part], is_scaffold=True)
        design = sc.Design(helices=helices, strands=[scaf], grid=sc.square)
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(2, len(output_design.helices))
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_2_stape_2_helix_origami_extremely_simple.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_2_stape_2_helix_origami_extremely_simple.json')

    def test_2_staple_2_helix_origami_extremely_simple_2(self) -> None:
        helices = [sc.Helix(max_offset=32), sc.Helix(max_offset=32)]
        scaf_part1 = sc.Domain(helix=0, forward=True, start=0, end=32)
        scaf_part2 = sc.Domain(helix=1, forward=False, start=0, end=32)
        scaf = sc.Strand(domains=[scaf_part1, scaf_part2], is_scaffold=True)
        design = sc.Design(helices=helices, strands=[scaf], grid=sc.square)

        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_2_stape_2_helix_origami_extremely_simple_2.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_2_stape_2_helix_origami_extremely_simple_2.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(2, len(output_design.helices))

    def test_2_staple_2_helix_origami_deletions_insertions(self) -> None:
        # left staple
        stap_left_ss1 = sc.Domain(helix=1, forward=True, start=0, end=16)
        stap_left_ss0 = sc.Domain(helix=0, forward=False, start=0, end=16)
        stap_left = sc.Strand(domains=[stap_left_ss1, stap_left_ss0])

        # right staple
        stap_right_ss0 = sc.Domain(helix=0, forward=False, start=16, end=32)
        stap_right_ss1 = sc.Domain(helix=1, forward=True, start=16, end=32)
        stap_right = sc.Strand(domains=[stap_right_ss0, stap_right_ss1])

        # scaffold
        scaf_ss1_left = sc.Domain(helix=1, forward=False, start=0, end=16)
        scaf_ss0 = sc.Domain(helix=0, forward=True, start=0, end=32)
        # loopout = sc.Loopout(length=3) No loopout in cadnano
        scaf_ss1_right = sc.Domain(helix=1, forward=False, start=16, end=32)
        scaf = sc.Strand(domains=[scaf_ss1_left, scaf_ss0, scaf_ss1_right], is_scaffold=True)

        # whole design
        design = sc.Design(strands=[scaf, stap_left, stap_right], grid=sc.square)

        # deletions and insertions added to design so they can be added to both strands on a helix
        design.add_deletion(helix=0, offset=11)
        design.add_deletion(helix=0, offset=12)
        design.add_deletion(helix=0, offset=24)
        design.add_deletion(helix=1, offset=12)
        design.add_deletion(helix=1, offset=24)

        design.add_insertion(helix=0, offset=6, length=1)
        design.add_insertion(helix=0, offset=18, length=2)
        design.add_insertion(helix=1, offset=6, length=3)
        design.add_insertion(helix=1, offset=18, length=4)

        # also assigns complement to strands other than scaf bound to it
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        # To help with debugging, uncomment these lines to write out the
        self.assertEqual(output_design.grid, sc.Grid.square)
        self.assertEqual(2, len(output_design.helices))
        output_helix_0 = output_design.helices[0]
        output_helix_1 = output_design.helices[1]
        self.assertEqual(output_helix_0.grid_position, (0, 0))
        self.assertEqual(output_helix_1.grid_position, (0, 1))
        self.assertEqual(3, len(output_design.strands))
        self.assertIn(stap_left, output_design.strands)
        self.assertIn(stap_right, output_design.strands)
        self.assertIn(scaf, output_design.strands)
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_2_stape_2_helix_origami_deletions_insertions.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_2_stape_2_helix_origami_deletions_insertions.json')

    def test_6_helix_origami_rectangle(self) -> None:
        design = rect.create(
            num_helices=6, num_cols=10, nick_pattern=rect.staggered, twist_correction_deletion_spacing=3
        )
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        # To help with debugging, uncomment these lines to write out the
        self.assertEqual(6, len(output_design.helices))

        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_6_helix_origami_rectangle.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_6_helix_origami_rectangle.json')

    def test_export_no_whitespace(self) -> None:
        design = rect.create(
            num_helices=6, num_cols=10, nick_pattern=rect.staggered, twist_correction_deletion_spacing=3
        )
        output_json_with_space = design.to_cadnano_v2_json(whitespace=True)
        self.assertIn(" ", output_json_with_space)
        self.assertIn("\n", output_json_with_space)
        output_json_no_space = design.to_cadnano_v2_json(whitespace=False)
        self.assertNotIn(" ", output_json_no_space)
        self.assertNotIn("\n", output_json_no_space)

        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_6_helix_origami_rectangle.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_6_helix_origami_rectangle.json')

    def test_6_helix_bundle_honeycomb(self) -> None:
        design = sc.Design.from_scadnano_file(
            os.path.join(self.input_path, f"test_6_helix_bundle_honeycomb.{self.ext}")
        )
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        # To help with debugging, uncomment these lines to write out the
        self.assertEqual(6, len(output_design.helices))
        # cadnano file
        #
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_6_helix_bundle_honeycomb.json')

    def test_16_helix_origami_rectangle_no_twist(self) -> None:
        design = rect.create(num_helices=16, num_cols=26, assign_seq=True, twist_correction_deletion_spacing=3)
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_16_helix_origami_rectangle_no_twist.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_16_helix_origami_rectangle_no_twist.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(16, len(output_design.helices))

    def test_circular_strand(self) -> None:
        helices = [sc.Helix(max_offset=24) for _ in range(2)]
        design = sc.Design(helices=helices, grid=sc.square)

        design.draw_strand(1, 0).move(8).cross(0).move(-8).as_circular()
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_scadnano_file(directory=self.input_path,
        #                            filename=f'test_circular_strand.{self.ext}')
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_circular_strand.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(2, len(output_design.helices))

    def test_big_circular_staples_hex(self) -> None:
        design = sc.Design.from_scadnano_file(
            os.path.join(self.input_path, f"test_big_circular_staples_hex.{self.ext}")
        )
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_big_circular_staples_hex.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(6, len(output_design.helices))

    def test_big_circular_staples(self) -> None:
        design = sc.Design.from_scadnano_file(os.path.join(self.input_path, f"test_big_circular_staples.{self.ext}"))
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_big_circular_staples.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(8, len(output_design.helices))

    def test_paranemic_crossover(self) -> None:
        design = sc.Design.from_scadnano_file(os.path.join(self.input_path, f"test_paranemic_crossover.{self.ext}"))
        # To help with debugging, uncomment these lines to write out the
        # scadnano and/or cadnano file
        #
        # design.write_cadnano_v2_file(directory=self.output_path,
        #                          filename='test_paranemic_crossover.json')
        output_json = design.to_cadnano_v2_json()

        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(output_json))
        self.assertEqual(4, len(output_design.helices))

    def test_paranemic_crossover_both_directions(self) -> None:
        # issue #308
        for helix, start, move in [(1, 0, 8), (0, 8, -8)]:
            for other_helix in [helix, helix + 2]:
                with self.subTest(helix=helix, other_helix=other_helix):
                    helices = [sc.Helix(max_offset=64, grid_position=(0, row)) for row in range(4)]
                    design = sc.Design(helices=helices, grid=sc.square)
                    design.draw_strand(helix, start + 16).move(move).cross(other_helix, start + 32).move(move)
                    output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(design.to_cadnano_v2_json()))
                    self.assertEqual(1, len(output_design.strands))
                    self.assertListEqual(design.strands[0].domains, output_design.strands[0].domains)

    def test_one_base_domains(self) -> None:
        # issue #374
        # each path is the (helix, 5' offset, 3' offset) of each domain of a scaffold or staple
        paths = {
            "first": ("scaf", [(0, 10, 10), (1, 10, 5)]),
            "first reverse": ("scaf", [(1, 10, 10), (0, 10, 15)]),
            "middle": ("scaf", [(0, 5, 10), (1, 10, 10), (2, 10, 15)]),
            "middle reverse": ("stap", [(1, 5, 10), (2, 10, 10), (3, 10, 15)]),
            "last": ("scaf", [(1, 15, 10), (0, 10, 10)]),
            "last reverse": ("scaf", [(0, 5, 10), (1, 10, 10)]),
            "all": ("stap", [(0, 10, 10), (1, 10, 10), (2, 10, 10), (3, 10, 10)]),
        }
        for name, (strand_type, path) in paths.items():
            for circular in [False, True]:
                with self.subTest(name=name, circular=circular):
                    domains = [
                        sc.Domain(helix, (helix % 2 == 0) == (strand_type == "scaf"), min(p5, p3), max(p5, p3) + 1)
                        for helix, p5, p3 in path
                    ]
                    strand = sc.Strand(list(domains), is_scaffold=strand_type == "scaf", circular=circular)
                    # a strand next to it, whose links must not change
                    helix = path[0][0]
                    neighbor = sc.Strand(
                        [sc.Domain(helix, domains[0].forward, 20, 25)], is_scaffold=strand_type == "scaf"
                    )
                    helices = [sc.Helix(max_offset=32, grid_position=(0, row)) for row in range(4)]
                    design = sc.Design(helices=helices, strands=[strand, neighbor], grid=sc.square)

                    exported = design.to_cadnano_v2_serializable()

                    expected = {helix: [[-1, -1, -1, -1] for _ in range(32)] for helix in range(4)}
                    for domains_of_strand, closed in [(domains, circular), (neighbor.bound_domains(), False)]:
                        bases = [
                            (domain.helix, base)
                            for domain in domains_of_strand
                            for base in range(domain.start, domain.end)[:: 1 if domain.forward else -1]
                        ]
                        links = list(zip(bases, bases[1:])) + ([(bases[-1], bases[0])] if closed else [])
                        for (helix_from, base_from), (helix_to, base_to) in links:
                            expected[helix_from][base_from][2:] = [helix_to, base_to]
                            expected[helix_to][base_to][:2] = [helix_from, base_from]
                    for vstrand in exported["vstrands"]:
                        self.assertListEqual(expected[vstrand["num"]], vstrand[strand_type])

                    imported = sc.Design.from_cadnano_v2(json_dict=exported)
                    self.assertEqual(2, len(imported.strands))
                    imported_strand = next(s for s in imported.strands if len(s.domains) == len(domains))
                    self.assertEqual(circular, imported_strand.circular)
                    self.assertCountEqual(domains, imported_strand.domains)

    def test_one_base_domain_next_to_another_strand(self) -> None:
        # issue #374
        # The one-base domain at offset 10 was linked to the base at offset 11, in the other strand.
        helices = [sc.Helix(max_offset=32, grid_position=(0, row)) for row in range(2)]
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(1, 16).to(10).cross(0).to(11).as_scaffold()
        design.draw_strand(0, 11).to(16).as_scaffold()
        imported = sc.Design.from_cadnano_v2(json_dict=design.to_cadnano_v2_serializable())
        self.assertCountEqual([s.domains for s in design.strands], [s.domains for s in imported.strands])

    def test_strand_of_one_base_cannot_be_exported(self) -> None:
        # issue #374
        for helix in [0, 1]:
            with self.subTest(helix=helix):
                helices = [sc.Helix(max_offset=32, grid_position=(0, row)) for row in range(2)]
                design = sc.Design(helices=helices, grid=sc.square)
                design.draw_strand(helix, 10).move(1 if helix == 1 else -1)
                with self.assertRaisesRegex(ValueError, "only one offset"):
                    design.to_cadnano_v2_json()

    def test_crossover_to_same_helix_does_not_require_parity_of_grid_position(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=32, grid_position=(0, 1))], grid=sc.square)
        design.draw_strand(0, 0).move(8).cross(0, 12).move(8).as_scaffold()
        output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(design.to_cadnano_v2_json()))
        self.assertListEqual(design.strands[0].domains, output_design.strands[0].domains)

    def test_paranemic_crossover_requires_parity_of_grid_position(self) -> None:
        for grid_position_2, legal in [((0, 1), False), ((0, 2), True), ((1, 1), True), ((1, 2), False)]:
            for circular in [False, True]:
                with self.subTest(grid_position=grid_position_2, circular=circular):
                    helices = [
                        sc.Helix(idx=0, max_offset=32, grid_position=(0, 0)),
                        sc.Helix(idx=2, max_offset=32, grid_position=grid_position_2),
                    ]
                    design = sc.Design(helices=helices, grid=sc.square)
                    builder = design.draw_strand(2, 8).move(-8).cross(0, move=8).move(-8)
                    if circular:
                        builder.as_circular()
                    if not legal:
                        with self.assertRaisesRegex(ValueError, "paranemic"):
                            design.to_cadnano_v2_json()
                        continue
                    output_design = sc.Design.from_cadnano_v2(json_dict=json.loads(design.to_cadnano_v2_json()))
                    self.assertEqual(1, len(output_design.strands))
                    self.assertEqual(circular, output_design.strands[0].circular)
                    self.assertCountEqual(design.strands[0].domains, output_design.strands[0].domains)

    def test_parity_issue(self) -> None:
        """We do not design where the parity of the helix
        does not correspond to the direction.
        """
        # Bad case one: parity issue in design (see cadnano v2 format spec, v2.txt)
        helices = [sc.Helix(max_offset=32), sc.Helix(max_offset=32)]
        scaf_part = sc.Domain(helix=1, forward=True, start=0, end=32)
        scaf = sc.Strand(domains=[scaf_part], is_scaffold=True)
        design = sc.Design(helices=helices, strands=[scaf], grid=sc.square)

        with self.assertRaises(ValueError) as context:
            # To help with debugging, uncomment these lines to write out the
            # scadnano and/or cadnano file
            #
            # design.write_cadnano_v2_file(directory=self.output_path,
            #                          filename='test_parity_issue.json')
            design.to_cadnano_v2_json()
        self.assertTrue("forward" in context.exception.args[0])

    def test_loopout(self) -> None:
        """We do not handle Loopouts"""
        # Bad case two: Loopouts
        helices = [sc.Helix(max_offset=48), sc.Helix(max_offset=48)]

        # left staple
        stap_left_ss1 = sc.Domain(helix=1, forward=True, start=8, end=24)
        stap_left_ss0 = sc.Domain(helix=0, forward=False, start=8, end=24)
        stap_left = sc.Strand(domains=[stap_left_ss1, stap_left_ss0])

        # right staple
        stap_right_ss0 = sc.Domain(helix=0, forward=False, start=24, end=40)
        stap_right_ss1 = sc.Domain(helix=1, forward=True, start=24, end=40)
        stap_right = sc.Strand(domains=[stap_right_ss0, stap_right_ss1])

        # scaffold
        scaf_ss1_left = sc.Domain(helix=1, forward=False, start=8, end=24)
        scaf_ss0 = sc.Domain(helix=0, forward=True, start=8, end=40)
        loopout = sc.Loopout(length=3)
        scaf_ss1_right = sc.Domain(helix=1, forward=False, start=24, end=40)
        scaf = sc.Strand(domains=[scaf_ss1_left, scaf_ss0, loopout, scaf_ss1_right], is_scaffold=True)

        # whole design
        design = sc.Design(helices=helices, strands=[scaf, stap_left, stap_right], grid=sc.square)

        # deletions and insertions added to design are added to both strands on a helix
        design.add_deletion(helix=1, offset=20)
        design.add_insertion(helix=0, offset=14, length=1)
        design.add_insertion(helix=0, offset=26, length=2)

        with self.assertRaises(ValueError) as context:
            # To help with debugging, uncomment these lines to write out the
            # scadnano and/or cadnano file
            #
            # design.write_cadnano_v2_file(directory=self.output_path,
            #                          filename='test_loopout_issue.json')
            design.to_cadnano_v2_json()
        self.assertTrue("Loopouts" in context.exception.args[0])

    def test_extension(self) -> None:
        """We do not handle Extensions"""
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100)], grid=sc.Grid.square)
        sb = design.draw_strand(0, 0)
        sb.to(10)
        sb.as_scaffold()
        sb.extension_3p(5)

        with self.assertRaises(ValueError) as context:
            design.to_cadnano_v2_json()
        self.assertTrue("Extensions" in context.exception.args[0])


class TestDesignFromJson(unittest.TestCase):
    """
    Tests reading a design from a dict derived from JSON.
    """

    def setUp(self) -> None:
        r"""
                0       8       16
                |       |       |
            0   +--X-----------+
               /<--X---++------]\
               |       ||       loopout(3)
               \[---2--++------>/
            1   +---2--]<------+
                """
        st_l = sc.Strand(
            [
                sc.Domain(1, True, 0, 8, insertions=[(4, 2)]),
                sc.Domain(0, False, 0, 8, deletions=[3]),
            ],
            modification_5p=mod.biotin_5p,
        )
        st_r = sc.Strand(
            [
                sc.Domain(0, False, 8, 16),
                sc.Domain(1, True, 8, 16),
            ],
            modification_5p=mod.biotin_5p,
            modification_3p=mod.cy3_3p,
            modifications_int={1: mod.biotin_int, 2: mod.cy5_int},
        )
        scaf = sc.Strand(
            [
                sc.Domain(1, False, 0, 8, insertions=[(4, 2)]),
                sc.Domain(0, True, 0, 16, deletions=[3]),
                sc.Loopout(3),
                sc.Domain(1, False, 8, 16, deletions=[]),
            ],
            is_scaffold=True,
        )

        self.design_pre_json = sc.Design(strands=[st_l, st_r, scaf], grid=sc.square)
        self.design_pre_json.assign_dna(scaf, "A" * 36)

    def test_from_json__from_and_to_file_contents(self) -> None:
        json_str = self.design_pre_json.to_json()
        json_map = json.loads(json_str)
        design = sc.Design.from_scadnano_json_map(json_map)
        design.to_json_serializable()

    def test_from_json__three_strands(self) -> None:
        json_str = self.design_pre_json.to_json()
        json_map = json.loads(json_str)
        design = sc.Design.from_scadnano_json_map(json_map)

        self.assertTrue(isinstance(design, sc.Design))

        self.assertEqual(sc.Grid.square, design.grid)

        self.assertEqual(2, len(design.helices))
        helix0 = design.helices[0]
        helix1 = design.helices[1]
        self.assertEqual(0, helix0.idx)
        self.assertEqual(0, helix0.min_offset)
        self.assertEqual(16, helix0.max_offset)
        self.assertEqual((0, 0), helix0.grid_position)
        self.assertEqual(1, helix1.idx)
        self.assertEqual(0, helix1.min_offset)
        self.assertEqual(16, helix1.max_offset)
        self.assertEqual((0, 1), helix1.grid_position)

        self.assertEqual(3, len(design.strands))
        st_l = design.strands[0]
        st_r = design.strands[1]
        scaf = design.strands[2]

        self.assertEqual(scaf, design.scaffold)

        self.assertEqual(2, len(st_l.domains))
        self.assertEqual(2, len(st_r.domains))
        self.assertEqual(4, len(scaf.domains))

        self.assertEqual("A" * 36, scaf.dna_sequence)
        self.assertEqual("T" * 17, st_l.dna_sequence)
        self.assertEqual("T" * 16, st_r.dna_sequence)

        st_l_ss0 = st_l.domains[0]
        st_l_ss1 = st_l.domains[1]
        st_r_ss0 = st_r.domains[0]
        st_r_ss1 = st_r.domains[1]
        scaf_ss0 = scaf.domains[0]
        scaf_ss1 = scaf.domains[1]
        scaf_loop = scaf.domains[2]
        scaf_ss2 = scaf.domains[3]

        self.assertEqual(3, scaf_loop.dna_length())

        self.assertEqual(1, st_l_ss0.helix)
        self.assertEqual(0, st_l_ss1.helix)
        self.assertEqual(0, st_r_ss0.helix)
        self.assertEqual(1, st_r_ss1.helix)
        self.assertEqual(1, scaf_ss0.helix)
        self.assertEqual(0, scaf_ss1.helix)
        self.assertEqual(1, scaf_ss2.helix)

        self.assertEqual(True, st_l_ss0.forward)
        self.assertEqual(False, st_l_ss1.forward)
        self.assertEqual(False, st_r_ss0.forward)
        self.assertEqual(True, st_r_ss1.forward)
        self.assertEqual(False, scaf_ss0.forward)
        self.assertEqual(True, scaf_ss1.forward)
        self.assertEqual(False, scaf_ss2.forward)

        self.assertEqual(0, st_l_ss0.start)
        self.assertEqual(8, st_l_ss0.end)
        self.assertEqual(0, st_l_ss1.start)
        self.assertEqual(8, st_l_ss1.end)
        self.assertEqual(8, st_r_ss0.start)
        self.assertEqual(16, st_r_ss0.end)
        self.assertEqual(8, st_r_ss1.start)
        self.assertEqual(16, st_r_ss1.end)
        self.assertEqual(0, scaf_ss0.start)
        self.assertEqual(8, scaf_ss0.end)
        self.assertEqual(0, scaf_ss1.start)
        self.assertEqual(16, scaf_ss1.end)
        self.assertEqual(8, scaf_ss2.start)
        self.assertEqual(16, scaf_ss2.end)

        self.assertListEqual([(4, 2)], st_l_ss0.insertions)
        self.assertListEqual([], st_l_ss0.deletions)
        self.assertListEqual([], st_l_ss1.insertions)
        self.assertListEqual([3], st_l_ss1.deletions)
        self.assertListEqual([], st_r_ss0.insertions)
        self.assertListEqual([], st_r_ss0.deletions)
        self.assertListEqual([], st_r_ss1.insertions)
        self.assertListEqual([], st_r_ss1.deletions)
        self.assertListEqual([(4, 2)], scaf_ss0.insertions)
        self.assertListEqual([], scaf_ss0.deletions)
        self.assertListEqual([], scaf_ss1.insertions)
        self.assertListEqual([3], scaf_ss1.deletions)
        self.assertListEqual([], scaf_ss2.insertions)
        self.assertListEqual([], scaf_ss2.deletions)

        self.assertEqual(mod.biotin_5p, st_l.modification_5p)
        self.assertEqual(None, st_l.modification_3p)
        self.assertDictEqual({}, st_l.modifications_int)

        self.assertEqual(mod.biotin_5p, st_r.modification_5p)
        self.assertEqual(mod.cy3_3p, st_r.modification_3p)
        self.assertDictEqual({1: mod.biotin_int, 2: mod.cy5_int}, st_r.modifications_int)

        self.assertEqual(None, scaf.modification_5p)
        self.assertEqual(None, scaf.modification_3p)
        self.assertDictEqual({}, scaf.modifications_int)

    def test_from_json__helices_non_default_indices(self) -> None:
        h2 = sc.Helix(idx=2)
        h3 = sc.Helix(idx=3)
        h5 = sc.Helix(idx=5)
        helices = [h2, h3, h5]
        s1 = sc.Strand(
            [
                sc.Domain(2, True, 0, 4),
                sc.Domain(3, False, 0, 4),
            ]
        )
        s2 = sc.Strand(
            [
                sc.Domain(3, True, 4, 8),
                sc.Domain(5, False, 4, 8),
            ]
        )
        self.design_pre_json = sc.Design(helices=helices, strands=[s1, s2], grid=sc.square)

        json_str = self.design_pre_json.to_json()
        json_map = json.loads(json_str)
        design = sc.Design.from_scadnano_json_map(json_map)

        self.assertEqual(3, len(design.helices))

        self.assertEqual(2, design.helices[2].idx)
        self.assertEqual(3, design.helices[3].idx)
        self.assertEqual(5, design.helices[5].idx)

    def test_from_json__helices_non_default_indices_mixed_with_default(self) -> None:
        h2 = sc.Helix(idx=2)
        h3 = sc.Helix()
        h5 = sc.Helix(idx=5)
        helices = [h2, h3, h5]
        s1 = sc.Strand(
            [
                sc.Domain(2, True, 0, 4),
                sc.Domain(1, False, 0, 4),
            ]
        )
        s2 = sc.Strand(
            [
                sc.Domain(1, True, 4, 8),
                sc.Domain(5, False, 4, 8),
            ]
        )
        # expect error
        self.assertRaises(sc.IllegalDesignError, lambda: sc.Design(helices=helices, strands=[s1, s2], grid=sc.square))

    def test_from_json__helices_non_default_error_if_some_have_idx_not_others(self) -> None:
        h2 = sc.Helix(idx=2)
        h3 = sc.Helix(idx=3)
        h3_2 = sc.Helix(idx=3)
        helices = [h2, h3, h3_2]
        with self.assertRaises(sc.IllegalDesignError):
            self.design_pre_json = sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_from_json__helices_non_default_error_if_some_have_idx_not_others_mixed_default(self) -> None:
        h0 = sc.Helix()
        h0_2 = sc.Helix(idx=0)
        helices = [h0, h0_2]
        with self.assertRaises(sc.IllegalDesignError):
            self.design_pre_json = sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_helices_view_order_without_idx(self) -> None:
        design = sc.Design(
            helices=[sc.Helix(max_offset=8) for _ in range(3)], grid=sc.square, helices_view_order=[2, 0, 1]
        )
        json_str = design.to_json()
        self.assertNotIn('"idx"', json_str)
        read = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual([2, 0, 1], read.groups[sc.default_group_name].helices_view_order)

    def test_missing_min_offset(self) -> None:
        """If min_offset is missing, it is where the first domain starts if that is negative, and otherwise 0."""
        for start, major_tick_start, expected in [(-8, None, (-8, -8)), (-8, -3, (-8, -3)), (3, None, (0, 0))]:
            with self.subTest(start=start, major_tick_start=major_tick_start):
                helix: dict = {"max_offset": 8, "grid_position": [0, 0]}
                if major_tick_start is not None:
                    helix["major_tick_start"] = major_tick_start
                domain = {"helix": 0, "forward": True, "start": start, "end": 8}
                design = sc.Design.from_scadnano_json_map(
                    {"grid": "square", "helices": [helix], "strands": [{"color": "#f74308", "domains": [domain]}]}
                )
                self.assertEqual(expected, (design.helices[0].min_offset, design.helices[0].major_tick_start))

    def test_missing_min_offset_still_checks_major_ticks(self) -> None:
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design.from_scadnano_json_map(
                {
                    "grid": "square",
                    "helices": [{"max_offset": 8, "grid_position": [0, 0], "major_ticks": [0, 9]}],
                    "strands": [],
                }
            )

    def test_grid_missing_before_version_0_7(self) -> None:
        def read(version: str, **kwargs) -> sc.Design:
            return sc.Design.from_scadnano_json_map(
                {"version": version, "helices": [{"max_offset": 16, **kwargs}], "strands": []}
            )

        for version in ("0.6.7", "0.0.1"):
            design = read(version, grid_position=[2, 3])
            self.assertEqual(sc.square, design.grid)
            self.assertEqual((2, 3), design.helices[0].grid_position)
        self.assertEqual(sc.Grid.none, read("0.6.7", position={"x": 0, "y": 0, "z": 0}).grid)
        for version in ("0.7.0", "0.10.0", "1.0.1"):
            with self.assertRaises(sc.IllegalDesignError):
                read(version, grid_position=[2, 3])


class TestIllegalStrandsInJson(unittest.TestCase):
    """Strands that cannot be made with the API should not be read from a file either."""

    domain: dict = {"helix": 0, "forward": True, "start": 0, "end": 8}
    mods_5p: dict = {"/5Biosg/": {"display_text": "B", "vendor_code": "/5Biosg/", "location": "5'"}}
    mods_int: dict = {"/iBiodT/": {"display_text": "B", "vendor_code": "/iBiodT/", "location": "internal"}}

    def read(self, strand: dict, **design_fields: Any) -> sc.Design:
        json_map = {
            "version": "1.0.0",
            "grid": "square",
            "helices": [{"max_offset": 32, "grid_position": [0, 0]}],
            "strands": [{"color": "#f74308", "domains": [self.domain], **strand}],
            **design_fields,
        }
        return sc.Design.from_scadnano_json_str(json.dumps(json_map))

    def test_extension_on_circular_strand(self) -> None:
        extension = {"extension_num_bases": 4}
        for domains in ([extension, self.domain], [self.domain, extension]):
            with self.subTest(domains=domains):
                self.assertEqual(12, self.read({"domains": domains}).strands[0].dna_length())
                with self.assertRaises(sc.IllegalDesignError):
                    self.read({"circular": True, "domains": domains})

    def test_extension_of_negative_length(self) -> None:
        with self.assertRaises(sc.IllegalDesignError):
            self.read({"domains": [{"extension_num_bases": -3}, self.domain]})

    def test_internal_modification_offset(self) -> None:
        for sequence in ({}, {"sequence": "AAAACCCC"}):
            for offset, legal in [(-1, False), (0, True), (7, True), (8, False), (20, False)]:
                with self.subTest(sequence=sequence, offset=offset):
                    strand = {"internal_modifications": {str(offset): "/iBiodT/"}, **sequence}
                    if legal:
                        design = self.read(strand, modifications_int_in_design=self.mods_int)
                        self.assertEqual([offset], list(design.strands[0].modifications_int))
                    else:
                        with self.assertRaises(sc.IllegalDesignError):
                            self.read(strand, modifications_int_in_design=self.mods_int)

    def test_vendor_dna_sequence_internal_modification_after_last_base(self) -> None:
        strand = self.read({"sequence": "AAAACCCC"}).strands[0]
        strand.modifications_int[8] = sc.ModificationInternal(vendor_code="/iBiodT/", display_text="B")
        with self.assertRaises(sc.IllegalDesignError):
            strand.vendor_dna_sequence()

    def test_modification_missing_from_design(self) -> None:
        for strand in (
            {"5prime_modification": "/5Biosg/"},
            {"3prime_modification": "/3Bio/"},
            {"internal_modifications": {"3": "/iBiodT/"}},
        ):
            code = next(iter(strand.values()))
            code = code["3"] if isinstance(code, dict) else code
            other = {"/other/": {"display_text": "B", "vendor_code": "/other/", "location": "5'"}}
            for design_fields in ({}, {"modifications_5p_in_design": other}, {"modifications_in_design": other}):
                with self.subTest(strand=strand, design_fields=design_fields):
                    with self.assertRaisesRegex(sc.IllegalDesignError, code):
                        self.read(strand, **design_fields)

    def test_modifications_in_design_are_read(self) -> None:
        strand = {"5prime_modification": "/5Biosg/", "internal_modifications": {"3": "/iBiodT/"}}
        for design_fields in (
            {"modifications_5p_in_design": self.mods_5p, "modifications_int_in_design": self.mods_int},
            {"modifications_in_design": {**self.mods_5p, **self.mods_int}},
        ):
            with self.subTest(design_fields=design_fields):
                read_strand = self.read(strand, **design_fields).strands[0]
                self.assertEqual("/5Biosg/", read_strand.modification_5p.vendor_code)
                self.assertEqual("/iBiodT/", read_strand.modifications_int[3].vendor_code)


class TestStrandReversePolarity(unittest.TestCase):
    """
    Tests reversing polarity of all strands in the system.
    """

    def test_reverse_all__one_strand(self) -> None:
        """
            before
            0       8
            |       |
        0   [---X-->

            after
        0   <---X--]
        """
        design = sc.Design(strands=[sc.Strand([sc.Domain(0, True, 0, 8, deletions=[4])])], grid=sc.square)
        design.reverse_all()

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual(1, len(strand.domains))
        self.assertEqual(7, strand.offset_5p())
        self.assertEqual(0, strand.offset_3p())
        ss = strand.domains[0]
        self.assertEqual(0, ss.helix)
        self.assertEqual(False, ss.forward)
        self.assertEqual(0, ss.start)
        self.assertEqual(8, ss.end)

    def test_reverse_all__three_strands(self) -> None:
        r"""
        before
        0       8       16
        |       |       |

    0   +--X-----------+
       /<--X---++------]\
       |       ||       |
       \[---2--++------>/
    1   +---2--]<------+

        after
    0   +--X-----------+
       /[--X---++------>\
       |       ||       |
       \<---2--++------]/
    1   +---2-->[------+
        """
        design = sc.Design(
            strands=[
                sc.Strand(
                    [
                        sc.Domain(1, True, 0, 8, insertions=[(4, 2)]),
                        sc.Domain(0, False, 0, 8, deletions=[3]),
                    ]
                ),
                sc.Strand(
                    [
                        sc.Domain(0, False, 8, 16),
                        sc.Domain(1, True, 8, 16),
                    ]
                ),
                sc.Strand(
                    [
                        sc.Domain(1, False, 0, 8, insertions=[(4, 2)]),
                        sc.Domain(0, True, 0, 16, deletions=[3]),
                        sc.Domain(1, False, 8, 16, deletions=[]),
                    ]
                ),
            ],
            grid=sc.square,
        )
        design.reverse_all()

        self.assertEqual(3, len(design.strands))
        stap_l = design.strands[0]
        stap_r = design.strands[1]
        scaf = design.strands[2]

        self.assertEqual(0, stap_l.offset_5p())
        self.assertEqual(0, stap_l.offset_3p())
        self.assertEqual(15, stap_r.offset_5p())
        self.assertEqual(15, stap_r.offset_3p())
        self.assertEqual(8, scaf.offset_5p())
        self.assertEqual(7, scaf.offset_3p())

        self.assertEqual(2, len(stap_l.domains))
        stap_l_ss0 = stap_l.domains[0]
        stap_l_ss1 = stap_l.domains[1]

        self.assertEqual(0, stap_l_ss0.helix)
        self.assertEqual(True, stap_l_ss0.forward)
        self.assertEqual(0, stap_l_ss0.start)
        self.assertEqual(8, stap_l_ss0.end)
        self.assertEqual([3], stap_l_ss0.deletions)
        self.assertEqual([], stap_l_ss0.insertions)

        self.assertEqual(1, stap_l_ss1.helix)
        self.assertEqual(False, stap_l_ss1.forward)
        self.assertEqual(0, stap_l_ss1.start)
        self.assertEqual(8, stap_l_ss1.end)
        self.assertEqual([], stap_l_ss1.deletions)
        self.assertEqual([(4, 2)], stap_l_ss1.insertions)

        self.assertEqual(2, len(stap_r.domains))
        stap_r_ss0 = stap_r.domains[0]
        stap_r_ss1 = stap_r.domains[1]

        self.assertEqual(1, stap_r_ss0.helix)
        self.assertEqual(False, stap_r_ss0.forward)
        self.assertEqual(8, stap_r_ss0.start)
        self.assertEqual(16, stap_r_ss0.end)
        self.assertEqual([], stap_r_ss0.deletions)
        self.assertEqual([], stap_r_ss0.insertions)

        self.assertEqual(0, stap_r_ss1.helix)
        self.assertEqual(True, stap_r_ss1.forward)
        self.assertEqual(8, stap_r_ss1.start)
        self.assertEqual(16, stap_r_ss1.end)
        self.assertEqual([], stap_r_ss1.deletions)
        self.assertEqual([], stap_r_ss1.insertions)

        self.assertEqual(3, len(scaf.domains))
        scaf_ss0 = scaf.domains[0]
        scaf_ss1 = scaf.domains[1]
        scaf_ss2 = scaf.domains[2]

        self.assertEqual(1, scaf_ss0.helix)
        self.assertEqual(True, scaf_ss0.forward)
        self.assertEqual(8, scaf_ss0.start)
        self.assertEqual(16, scaf_ss0.end)
        self.assertEqual([], scaf_ss0.deletions)
        self.assertEqual([], scaf_ss0.insertions)

        self.assertEqual(0, scaf_ss1.helix)
        self.assertEqual(False, scaf_ss1.forward)
        self.assertEqual(0, scaf_ss1.start)
        self.assertEqual(16, scaf_ss1.end)
        self.assertEqual([3], scaf_ss1.deletions)
        self.assertEqual([], scaf_ss1.insertions)

        self.assertEqual(1, scaf_ss2.helix)
        self.assertEqual(True, scaf_ss2.forward)
        self.assertEqual(0, scaf_ss2.start)
        self.assertEqual(8, scaf_ss2.end)
        self.assertEqual([], scaf_ss2.deletions)
        self.assertEqual([(4, 2)], scaf_ss2.insertions)


class TestInlineInsDel(unittest.TestCase):
    """
    Tests inlining of insertions/deletions.
    """

    def setUp(self) -> None:
        self.design = sc.Design(helices=[sc.Helix(max_offset=24, major_tick_distance=8)], strands=[], grid=sc.square)

    def test_no_deletion_after_loopout(self) -> None:
        # not really a test of inlining, but I added the with_deletions and with_insertions to help these
        # tests, so easier just to test this behavior here
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 0).move(8).loopout(0, 5, 10).with_deletions(4)

    def test_no_insertion_after_loopout(self) -> None:
        # not really a test of inlining, but I added the with_deletions and with_insertions to help these
        # tests, so easier just to test this behavior here
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 0).move(8).loopout(0, 5, 10).with_insertions((4, 2))

    def test_deletion_below_range(self) -> None:
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 4).move(4).with_deletions(2)

    def test_deletion_above_range(self) -> None:
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 0).move(4).with_deletions(6)

    def test_insertion_below_range(self) -> None:
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 4).move(4).with_insertions((2, 1))

    def test_insertion_above_range(self) -> None:
        with self.assertRaises(ValueError):
            self.design.draw_strand(0, 0).move(4).with_insertions((6, 1))

    def test_inline_deletions_insertions__one_deletion(self) -> None:
        """
            before
            0   4   8       16      24
            |       |       |       |
        0   [---X-->

            after
            0   4  7       15      23
            |      |       |       |
        0   [----->
        """
        design = self.design
        design.draw_strand(0, 0).move(8).with_deletions(4)
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=23, major_ticks=[0, 7, 15, 23], start=0, end=7)

    def assert_helix0_strand0_inlined(self, design, max_offset, major_ticks, start, end):
        self.assertEqual(1, len(design.helices))
        self.assertEqual(1, len(design.strands))
        helix = design.helices[0]
        strand = design.strands[0]
        self.assertEqual(max_offset, helix.max_offset)
        self.assertEqual(major_ticks, helix.major_ticks)
        self.assertEqual(start, strand.domains[0].start)
        self.assertEqual(end, strand.domains[0].end)
        self.assertListEqual([], strand.domains[0].deletions)
        self.assertListEqual([], strand.domains[0].insertions)

    def test_inline_deletions_insertions__two_deletions(self) -> None:
        """
            before
            0 2 4   8       16      24
            |       |       |       |
        0   [-X-X-->

            after
            0     6       14      22
            |     |       |       |
        0   [---->
        """
        design = self.design
        design.draw_strand(0, 0).move(8).with_deletions([2, 4])
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=22, major_ticks=[0, 6, 14, 22], start=0, end=6)

    def test_inline_deletions_insertions__one_insertion(self) -> None:
        """
            before
            0   4   8       16      24
            |       |       |       |
        0   [---1-->

            after
            0        9       17      25
            |        |       |       |
        0   [------->
        """
        design = self.design
        design.draw_strand(0, 0).move(8).with_insertions((4, 1))
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=25, major_ticks=[0, 9, 17, 25], start=0, end=9)

    def test_inline_deletions_insertions__two_insertions(self) -> None:
        """
            before
            0 2 4   8       16      24
            |       |       |       |
        0   [-3-1-->

            after
            0           12      20      28
            |           |       |       |
        0   [---------->
        """
        design = self.design
        design.draw_strand(0, 0).move(8).with_insertions([(2, 3), (4, 1)])
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=28, major_ticks=[0, 12, 20, 28], start=0, end=12)

    def test_inline_deletions_insertions__one_deletion_one_insertion(self) -> None:
        """
            before
            0 2 4   8       16      24
            |       |       |       |
        0   [-3-X-->

            after
            0         10      18      26
            |         |       |       |
        0   [-------->
        """
        design = self.design
        design.draw_strand(0, 0).move(8).with_deletions(4).with_insertions((2, 3))
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=26, major_ticks=[0, 10, 18, 26], start=0, end=10)

    def test_inline_deletions_insertions__one_deletion_right_of_major_tick(self) -> None:
        """
            before
            0       89      16      24
            |       |       |       |
        0   [--------X->

            after
            0       8      15      23
            |       |      |       |
        0   [--------->
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_deletions(9)
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=23, major_ticks=[0, 8, 15, 23], start=0, end=11)

    def test_inline_deletions_insertions__one_deletion_on_major_tick(self) -> None:
        """
        | is major tick, and . is minor tick
        before
         0               8               16              24
        | . . . . . . . | . . . . . . . | . . . . . . . |
         [ - - - - - - - X - - >

        after
         0               8             15              23
        | . . . . . . . | . . . . . . | . . . . . . . |
         [ - - - - - - - - - >
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_deletions(8)
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=23, major_ticks=[0, 8, 15, 23], start=0, end=11)

    def test_inline_deletions_insertions__one_deletion_left_of_major_tick(self) -> None:
        """
            before
            0      78       16      24
            |       |       |       |
        0   [------X--->

            after
            0       8      15      23
            |       |      |       |
        0   [--------->
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_deletions(7)
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=23, major_ticks=[0, 7, 15, 23], start=0, end=11)

    def test_inline_deletions_insertions__one_insertion_right_of_major_tick(self) -> None:
        """
            before
            0       89      16      24
            |       |       |       |
        0   [--------1->

            after
            0       8        17      25
            |       |        |       |
        0   [----------->
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_insertions((9, 1))
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=25, major_ticks=[0, 8, 17, 25], start=0, end=13)

    def test_inline_deletions_insertions__one_insertion_on_major_tick(self) -> None:
        """
            before
            0       8       16      24
            |       |       |       |
        0   [-------1-->

            after
            0       8        17      25
            |       |        |       |
        0   [----------->
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_insertions((8, 1))
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=25, major_ticks=[0, 8, 17, 25], start=0, end=13)

    def test_inline_deletions_insertions__one_insertion_left_of_major_tick(self) -> None:
        """
            before
            0      78       16      24
            |       |       |       |
        0   [------1--->

            after
            0        9       17      25
            |        |       |       |
        0   [----------->
        """
        design = self.design
        design.draw_strand(0, 0).move(12).with_insertions((7, 1))
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=25, major_ticks=[0, 9, 17, 25], start=0, end=13)

    def test_inline_deletions_insertions__deletions_insertions_in_multiple_domains(self) -> None:
        """
            before
            0    5  8  11   16 19   24
            |       |       |       |
        0   [----2-----1-------X---->

            after
            0         10      19      26
            |         |       |       |
        0   [------------------------->
        """
        design = self.design
        design.draw_strand(0, 0).move(24).with_deletions(19).with_insertions([(5, 2), (11, 1)])
        design.inline_deletions_insertions()
        self.assert_helix0_strand0_inlined(design, max_offset=26, major_ticks=[0, 10, 19, 26], start=0, end=26)

    def test_inline_deletions_insertions__deletions_insertions_in_multiple_domains_two_strands(self) -> None:
        """
        | is major tick, . is minor tick
        before
         0   2     5     8   10          16    19        24
        | . . . . . . . | . . . . . . . | . . . . . . . |
         [ - X - - 2 - - - - 1 - - > [ - - - - X - - - >

        after
         0   2     5       9             16  18            25
        | . . . . . . . . | . . . . . . . . | . . . . . . |
         [ - - - - - - - - - - - - - - > [ - - - - - - - >
        """
        design = self.design
        design.draw_strand(0, 0).move(14).with_deletions(2).with_insertions([(5, 2), (10, 1)])
        design.draw_strand(0, 14).to(24).with_deletions(19)
        design.inline_deletions_insertions()
        self.assertEqual(1, len(design.helices))
        self.assertEqual(2, len(design.strands))
        helix = design.helices[0]
        strand0 = design.strands[0]
        strand1 = design.strands[1]
        self.assertEqual(25, helix.max_offset)
        self.assertEqual([0, 9, 18, 25], helix.major_ticks)
        self.assertEqual(0, strand0.domains[0].start)
        self.assertEqual(16, strand0.domains[0].end)
        self.assertEqual(16, strand1.domains[0].start)
        self.assertEqual(25, strand1.domains[0].end)
        self.assertListEqual([], strand0.domains[0].deletions)
        self.assertListEqual([], strand0.domains[0].insertions)
        self.assertListEqual([], strand1.domains[0].deletions)
        self.assertListEqual([], strand1.domains[0].insertions)


class TestNickLigateAndCrossover(unittest.TestCase):
    """
    Tests add_nick(), ligate(), add_*_crossover(), and remove_*_crossover() methods on Design
    """

    r"""
    small_design:
    0        8        16
    ACGTACGA AACCGGTA
0   [------- ------->
    <------- -------]
    TGCATGCT TTGGCCAT

    AAACCCGG TTTGGGCC
1   [------- ------->
    <------- -------]
    TTTGGGCC AAACCCGG
    
    
    small_nicked_design
    0        8        16
    ACGTACGA AACCGGTA
0   [------> [------>
    <------] <------]
    TGCATGCT TTGGCCAT

    AAACCCGG TTTGGGCC
1   [------> [------>
    <------] <------]
    TTTGGGCC AAACCCGG


    design:
    0        8        16       24       32       40       48       56       64       72       80       88       96
0   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

1   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

2   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

3   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

4   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

5   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]
    
    two_strand_design:    
    0        8        16
    
0   [------- ------->
    
   
1   <------- -------]        
    """

    def setUp(self) -> None:
        # small design
        strands_small_design = [
            sc.Strand([sc.Domain(0, True, 0, 16)]),
            sc.Strand([sc.Domain(0, False, 0, 16)]),
            sc.Strand([sc.Domain(1, True, 0, 16)]),
            sc.Strand([sc.Domain(1, False, 0, 16)]),
        ]
        self.small_design = sc.Design(strands=strands_small_design, grid=sc.square)
        self.small_design.assign_dna(strands_small_design[0], "ACGTACGA AACCGGTA")
        self.small_design.assign_dna(strands_small_design[2], "AAACCCGG TTTGGGCC")

        # small nicked design
        small_nicked_helices = [sc.Helix(max_offset=100) for _ in range(2)]
        self.small_nicked_design = sc.Design(helices=small_nicked_helices, grid=sc.square)
        # forward strands
        self.small_nicked_design.draw_strand(0, 0).move(8)
        self.small_nicked_design.draw_strand(0, 8).move(8)
        self.small_nicked_design.draw_strand(1, 0).move(8)
        self.small_nicked_design.draw_strand(1, 8).move(8)
        # reverse strands
        self.small_nicked_design.draw_strand(0, 8).move(-8)
        self.small_nicked_design.draw_strand(0, 16).move(-8)
        self.small_nicked_design.draw_strand(1, 8).move(-8)
        self.small_nicked_design.draw_strand(1, 16).move(-8)

        self.small_nicked_design.assign_dna(self.small_nicked_design.strands[0], "ACGTACGA")
        self.small_nicked_design.assign_dna(self.small_nicked_design.strands[1], "AACCGGTA")
        self.small_nicked_design.assign_dna(self.small_nicked_design.strands[2], "AAACCCGG")
        self.small_nicked_design.assign_dna(self.small_nicked_design.strands[3], "TTTGGGCC")

        # origami
        self.max_offset: int = 8 * 12
        scafs = []
        staps = []
        for helix in range(6):
            scaf_ss = sc.Domain(helix, helix % 2 == 0, 0, self.max_offset)
            stap_ss = sc.Domain(helix, helix % 2 == 1, 0, self.max_offset)
            scaf = sc.Strand([scaf_ss])
            stap = sc.Strand([stap_ss])
            scafs.append(scaf)
            staps.append(stap)
        self.origami: sc.Design = sc.Design(strands=scafs + staps, grid=sc.square)

        self.two_strand_design = sc.Design(helices=[sc.Helix(max_offset=100) for _ in range(2)])
        self.two_strand_design.draw_strand(0, 0).move(16)
        self.two_strand_design.draw_strand(1, 16).move(-16)

    def test_add_nick__twice_on_same_domain(self) -> None:
        """
            before
            0        8        16       24
        0   [------- -------- ------->

            after
            0        8        16       24
        0   [------> [------> [------>
        """
        design = sc.Design(
            strands=[
                sc.Strand([sc.Domain(0, True, 0, 24)]),
            ],
            grid=sc.square,
        )
        design.add_nick(helix=0, offset=8, forward=True)
        design.add_nick(helix=0, offset=16, forward=True)
        self.assertEqual(3, len(design.strands))
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 8)]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, True, 8, 16)]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, True, 16, 24)]), design.strands)

    def test_ligate__twice_on_same_domain(self) -> None:
        """
            before
            0        8        16       24
        0   [------> [------> [------>

            after
            0        8        16       24
        0   [------- -------- ------->
        """
        design = sc.Design(helices=[sc.Helix(max_offset=24)], grid=sc.square)
        design.draw_strand(0, 0).move(8)
        design.draw_strand(0, 8).move(8)
        design.draw_strand(0, 16).move(8)
        design.ligate(helix=0, offset=8, forward=True)
        design.ligate(helix=0, offset=16, forward=True)
        self.assertEqual(1, len(design.strands))
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 24)]), design.strands)

    def test_add_nick__small_design_no_nicks_added_yet(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------- -------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        self.assertEqual(4, len(self.small_design.strands))
        self.assertIn(
            sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA"))]),
            self.small_design.strands,
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TACCGGTT TCGTACGT"))]),
            self.small_design.strands,
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC"))]),
            self.small_design.strands,
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT"))]),
            self.small_design.strands,
        )
        # DNA
        strand = strand_matching(self.small_design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(self.small_design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(self.small_design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(self.small_design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_ligate__small_nicked_design_no_ligation_yet(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------> [------>
            <------] <------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------> [------>
            <------] <------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_nicked_design
        self.assertEqual(8, len(design.strands))
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 8, dna_sequence="ACGTACGA")]), design.strands)
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, False, 0, 8, dna_sequence="TGCATGCT"[::-1]),
                ]
            ),
            design.strands,
        )
        self.assertIn(sc.Strand([sc.Domain(1, True, 0, 8, dna_sequence="AAACCCGG")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, False, 0, 8, dna_sequence="TTTGGGCC"[::-1])]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, True, 8, 16, dna_sequence="AACCGGTA")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, False, 8, 16, dna_sequence="TTGGCCAT"[::-1])]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, True, 8, 16, dna_sequence="TTTGGGCC")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, False, 8, 16, dna_sequence="AAACCCGG"[::-1])]), design.strands)
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 8)
        self.assertEqual(remove_whitespace("ACGTACGA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, True, 8, 16)
        self.assertEqual(remove_whitespace("AACCGGTA"), strand.dna_sequence)

        strand = strand_matching(design.strands, 0, False, 0, 8)
        self.assertEqual(remove_whitespace("TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 8, 16)
        self.assertEqual(remove_whitespace("TACCGGTT"), strand.dna_sequence)

        strand = strand_matching(design.strands, 1, True, 0, 8)
        self.assertEqual(remove_whitespace("AAACCCGG"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 8, 16)
        self.assertEqual(remove_whitespace("TTTGGGCC"), strand.dna_sequence)

        strand = strand_matching(design.strands, 1, False, 0, 8)
        self.assertEqual(remove_whitespace("CCGGGTTT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 8, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA"), strand.dna_sequence)

    def test_add_nick__small_design_H0_forward(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------> [------>
            <------- -------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------- -------]
            TTTGGGCC AAACCCGG
        """

        design = self.small_design
        design.add_nick(helix=0, offset=8, forward=True)
        self.assertEqual(5, len(design.strands))
        # two new Strands
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 8, dna_sequence="ACGTACGA")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, True, 8, 16, dna_sequence="AACCGGTA")]), design.strands)
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TACCGGTT TCGTACGT"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 8)
        self.assertEqual(remove_whitespace("ACGTACGA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, True, 8, 16)
        self.assertEqual(remove_whitespace("AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_ligate__small_nicked_design_ligate_all(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------- -------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_nicked_design
        design.ligate(0, 8, True)
        design.ligate(0, 8, False)
        design.ligate(1, 8, True)
        design.ligate(1, 8, False)
        self.assertEqual(4, len(design.strands))
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence="ACGTACGAAACCGGTA")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence="TGCATGCTTTGGCCAT"[::-1])]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence="AAACCCGGTTTGGGCC")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence="TTTGGGCCAAACCCGG"[::-1])]), design.strands)
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_nick__small_design_H0_reverse(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------] <------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_nick(helix=0, offset=8, forward=False)
        self.assertEqual(5, len(design.strands))
        # two new Strands
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 8, dna_sequence=remove_whitespace("TCGTACGT"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 8, 16, dna_sequence=remove_whitespace("TACCGGTT"))]), design.strands
        )
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 8, 16)
        self.assertEqual(remove_whitespace("TACCGGTT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 8)
        self.assertEqual(remove_whitespace("TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_nick__small_design_H1_forward(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------- -------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------> [------>
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_nick(helix=1, offset=8, forward=True)
        self.assertEqual(5, len(design.strands))
        # two new Strands
        self.assertIn(sc.Strand([sc.Domain(1, True, 0, 8, dna_sequence=remove_whitespace("AAACCCGG"))]), design.strands)
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 8, 16, dna_sequence=remove_whitespace("TTTGGGCC"))]), design.strands
        )
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TACCGGTT TCGTACGT"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 8)
        self.assertEqual(remove_whitespace("AAACCCGG"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 8, 16)
        self.assertEqual(remove_whitespace("TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_nick__small_design_H1_reverse(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------- -------]
            TGCATGCT TTGGCCAT

            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------] <------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_nick(helix=1, offset=8, forward=False)
        self.assertEqual(5, len(design.strands))
        # two new Strands
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 8, dna_sequence=remove_whitespace("CCGGGTTT"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 8, 16, dna_sequence=remove_whitespace("GGCCCAAA"))]), design.strands
        )
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TACCGGTT TCGTACGT"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 8)
        self.assertEqual(remove_whitespace("CCGGGTTT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 8, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA"), strand.dna_sequence)

    def test_add_full_crossover__small_design_H0_forward(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------+ +------>
            <------- -------]
            TGCATGCT TTGGCCAT
                   | |
            AAACCCGG TTTGGGCC
        1   [------- ------->
            <------+ +------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)
        self.assertEqual(4, len(design.strands))
        # two new Strands
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, True, 0, 8, dna_sequence=remove_whitespace("ACGTACGA")),
                    sc.Domain(1, False, 0, 8, dna_sequence=remove_whitespace("TTTGGGCC"[::-1])),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, False, 8, 16, dna_sequence=remove_whitespace("AAACCCGG"[::-1])),
                    sc.Domain(0, True, 8, 16, dna_sequence=remove_whitespace("AACCGGTA")),
                ]
            ),
            design.strands,
        )
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TGCATGCT TTGGCCAT"[::-1]))]),
            design.strands,
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, True, 0, 8)
        self.assertEqual(remove_whitespace("ACGTACGA CCGGGTTT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 8, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA AACCGGTA"), strand.dna_sequence)

    def test_add_full_crossover__small_design_H0_reverse(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------+ +------]
            TGCATGCT TTGGCCAT
                   | |
            AAACCCGG TTTGGGCC
        1   [------+ +------>
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_full_crossover(helix=0, helix2=1, offset=8, forward=False)
        self.assertEqual(4, len(design.strands))
        # two new Strands
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, True, 0, 8, dna_sequence="AAACCCGG"),
                    sc.Domain(0, False, 0, 8, dna_sequence="TGCATGCT"[::-1]),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, False, 8, 16, dna_sequence="TTGGCCAT"[::-1]),
                    sc.Domain(1, True, 8, 16, dna_sequence="TTTGGGCC"),
                ]
            ),
            design.strands,
        )
        # existing Strands
        self.assertIn(sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence="ACGTACGAAACCGGTA")]), design.strands)
        self.assertIn(sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence="TTTGGGCCAAACCCGG"[::-1])]), design.strands)
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 8, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 8)
        self.assertEqual(remove_whitespace("AAACCCGG TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_full_crossover__horizontal_crossovers_already_there(self) -> None:
        """
            0       8        16
        0   [------+^+------>
        1   <------+^+------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8).move(8)
        design.draw_strand(1, 16).move(-8).move(-8)

        self.assertEqual(2, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("already a crossover", msg)

    def test_add_full_crossover__top_horizontal_crossover_already_there(self) -> None:
        """
            0       8        16
        0   [------+^+------>
        1   <------] <------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8).move(8)
        design.draw_strand(1, 16).move(-8)
        design.draw_strand(1, 8).move(-8)

        self.assertEqual(3, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("already a crossover", msg)

    def test_add_full_crossover__bottom_horizontal_crossover_already_there(self) -> None:
        """
            0       8        16
        0   [------> [------>
        1   <------+^+------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8)
        design.draw_strand(0, 8).move(8)
        design.draw_strand(1, 16).move(-8).move(-8)

        self.assertEqual(3, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("already a crossover", msg)

    def test_add_half_crossover__horizontal_crossovers_already_there(self) -> None:
        """
            0       8        16
        0   [------+^+------>
        1   <------+^+------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8).move(8)
        design.draw_strand(1, 16).move(-8).move(-8)

        self.assertEqual(2, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_half_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("is expected to be on the", msg)  # both 3' and 5' are problems, so just make sure
        self.assertIn("end of the strand", msg)  # one of them is mentioned here

    def test_add_half_crossover__top_horizontal_crossover_already_there(self) -> None:
        """
            0       8        16
        0   [------+^+------>
        1   <------] <------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8).move(8)
        design.draw_strand(1, 16).move(-8)
        design.draw_strand(1, 8).move(-8)

        self.assertEqual(3, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_half_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("is expected to be on the 5' end of the strand", msg)

    def test_add_half_crossover__bottom_horizontal_crossover_already_there(self) -> None:
        """
            0       8        16
        0   [------> [------>
        1   <------+^+------]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=16) for _ in range(2)])
        design.draw_strand(0, 0).move(8)
        design.draw_strand(0, 8).move(8)
        design.draw_strand(1, 16).move(-8).move(-8)

        self.assertEqual(3, len(design.strands))

        with self.assertRaises(sc.IllegalDesignError) as ctx:
            design.add_half_crossover(helix=0, helix2=1, offset=8, forward=True)
        msg = str(ctx.exception)
        self.assertIn("is expected to be on the 3' end of the strand", msg)

    def test_add_half_crossover__small_design_H0_reverse_8(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------] +------]
            TGCATGCT TTGGCCAT
                     |
            AAACCCGG TTTGGGCC
        1   [------> +------>
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_nick(helix=0, offset=8, forward=False)
        design.add_nick(helix=1, offset=8, forward=True)
        design.add_half_crossover(helix=0, helix2=1, offset=8, forward=False)
        self.assertEqual(5, len(design.strands))
        # three new Strands
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, True, 0, 8, dna_sequence=remove_whitespace("AAACCCGG")),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, False, 0, 8, dna_sequence=remove_whitespace("TCGTACGT")),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, False, 8, 16, dna_sequence=remove_whitespace("TACCGGTT")),
                    sc.Domain(1, True, 8, 16, dna_sequence=remove_whitespace("TTTGGGCC")),
                ]
            ),
            design.strands,
        )
        # existing Strands
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA")),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT")),
                ]
            ),
            design.strands,
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 8, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 8)
        self.assertEqual(remove_whitespace("TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 8)
        self.assertEqual(remove_whitespace("AAACCCGG"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_half_crossover__both_scaffolds_preserved(self) -> None:
        """
            0       8        16

        0   [------- -------> scaffold


        1   <------- -------] scaffold

        """
        design: sc.Design = self.two_strand_design
        design.strands[0].set_scaffold(True)
        design.strands[1].set_scaffold(True)
        design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)
        self.assertEqual(1, len(design.strands))
        self.assertTrue(design.strands[0].is_scaffold)
        self.assertIsNotNone(design.scaffold)

    def test_add_half_crossover__first_scaffold_preserved(self) -> None:
        """
            0       8        16

        0   [------- -------> scaffold


        1   <------- -------]

        """
        design: sc.Design = self.two_strand_design
        design.strands[0].set_scaffold(True)
        design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)
        self.assertEqual(1, len(design.strands))
        self.assertTrue(design.strands[0].is_scaffold)
        self.assertIsNotNone(design.scaffold)

    def test_add_half_crossover__second_scaffold_preserved(self) -> None:
        """
            0       8        16

        0   [------- ------->


        1   <------- -------] scaffold

        """
        design: sc.Design = self.two_strand_design
        design.strands[1].set_scaffold(True)
        design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)
        self.assertEqual(1, len(design.strands))
        self.assertTrue(design.strands[0].is_scaffold)
        self.assertIsNotNone(design.scaffold)

    def test_add_half_crossover__neither_scaffold_preserved(self) -> None:
        """
            0       8        16

        0   [------- ------->


        1   <------- -------]

        """
        design: sc.Design = self.two_strand_design
        design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)
        self.assertEqual(1, len(design.strands))
        self.assertFalse(design.strands[0].is_scaffold)
        self.assertIsNone(design.scaffold)

    def test_add_half_crossover__small_design_H0_reverse_0(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            +------- -------]
            TGCATGCT TTGGCCAT
            |
            AAACCCGG TTTGGGCC
        1   -------- ------->
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_half_crossover(helix=0, helix2=1, offset=0, forward=False)
        self.assertEqual(3, len(design.strands))
        # one new Strand
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TGCATGCT TTGGCCAT"[::-1])),
                    sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC")),
                ]
            ),
            design.strands,
        )
        # existing Strands
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA")),
                ]
            ),
            design.strands,
        )
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("TTTGGGCC AAACCCGG"[::-1])),
                ]
            ),
            design.strands,
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 0, False, 0, 16)
        self.assertEqual(remove_whitespace("TACCGGTT TCGTACGT AAACCCGG TTTGGGCC"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_half_crossover__small_design_H0_reverse_15(self) -> None:
        """
            0        8        16
            ACGTACGA AACCGGTA
        0   [------- ------->
            <------- -------+
            TGCATGCT TTGGCCAT
                            |
            AAACCCGG TTTGGGCC
        1   [------- -------+
            <------- -------]
            TTTGGGCC AAACCCGG
        """
        design = self.small_design
        design.add_half_crossover(helix=0, helix2=1, offset=15, forward=False)
        self.assertEqual(3, len(design.strands))
        # one new Strand
        self.assertIn(
            sc.Strand(
                [
                    sc.Domain(1, True, 0, 16, dna_sequence=remove_whitespace("AAACCCGG TTTGGGCC")),
                    sc.Domain(0, False, 0, 16, dna_sequence=remove_whitespace("TGCATGCT TTGGCCAT"[::-1])),
                ]
            ),
            design.strands,
        )
        # existing Strands
        self.assertIn(
            sc.Strand([sc.Domain(0, True, 0, 16, dna_sequence=remove_whitespace("ACGTACGA AACCGGTA"))]), design.strands
        )
        self.assertIn(
            sc.Strand([sc.Domain(1, False, 0, 16, dna_sequence=remove_whitespace("GGCCCAAA CCGGGTTT"))]), design.strands
        )
        # DNA
        strand = strand_matching(design.strands, 0, True, 0, 16)
        self.assertEqual(remove_whitespace("ACGTACGA AACCGGTA"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, True, 0, 16)
        self.assertEqual(remove_whitespace("AAACCCGG TTTGGGCC TACCGGTT TCGTACGT"), strand.dna_sequence)
        strand = strand_matching(design.strands, 1, False, 0, 16)
        self.assertEqual(remove_whitespace("GGCCCAAA CCGGGTTT"), strand.dna_sequence)

    def test_add_half_crossover__small_design_illegal(self) -> None:
        """
            0        8        16
        0   [------- ------->
            <------- -------- ?
                              |
        1   [------- -------- ?
            <------- -------]
        """
        with self.assertRaises(sc.IllegalDesignError):
            self.small_design.add_half_crossover(helix=0, helix2=1, offset=16, forward=False)

    def test_add_full_crossover__small_design_illegal(self) -> None:
        """
            0        8        16
        0   [------- ------->
            <------- -------+ ?
                            | |
        1   [------- -------+ ?
            <------- -------]
        """
        with self.assertRaises(sc.IllegalDesignError):
            self.small_design.add_full_crossover(helix=0, helix2=1, offset=16, forward=False)

    def test_add_full_crossover__small_design_illegal_only_one_helix_has_domain(self) -> None:
        """
            0        8        16
        0   [------- ------->
            <------+ +------]
                   | |
        1   [--->  ? ?
            <---]
        """
        design = sc.Design(
            strands=[
                sc.Strand([sc.Domain(0, True, 0, 16)]),
                sc.Strand([sc.Domain(0, False, 0, 16)]),
                sc.Strand([sc.Domain(1, True, 0, 5)]),
                sc.Strand([sc.Domain(1, False, 0, 5)]),
            ],
            grid=sc.square,
        )
        with self.assertRaises(sc.IllegalDesignError):
            design.add_full_crossover(helix=0, helix2=1, offset=10, forward=False)

    r"""
    0        8        16       24       32       40       48       56       64       72       80       88       96
0   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------] <------- -------- -------- -------] <------- -------- -------]

1   [------- -------- -------> [------- -------- -------- -------> [------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------]

2   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------] <------- -------- -------- -------] <------- -------- -------]

3   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------> [------- -------- -------- -------> [------- -------- -------- -------- -------]

4   [------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------] <------- -------- -------- -------] <------- -------- -------]

5   [------- -------- -------> [------- -------- -------- -------> [------- -------- -------- -------- ------->
    <------- -------- -------- -------- -------- -------] <------- -------- -------- -------- -------- -------]
    """

    @staticmethod
    def add_nicks(design: sc.Design):
        design.add_nick(helix=5, offset=48, forward=False)
        design.add_nick(helix=0, offset=40, forward=False)
        design.add_nick(helix=0, offset=72, forward=False)
        design.add_nick(helix=2, offset=40, forward=False)
        design.add_nick(helix=2, offset=72, forward=False)
        design.add_nick(helix=4, offset=40, forward=False)
        design.add_nick(helix=4, offset=72, forward=False)
        design.add_nick(helix=1, offset=24, forward=True)
        design.add_nick(helix=1, offset=56, forward=True)
        design.add_nick(helix=3, offset=24, forward=True)
        design.add_nick(helix=3, offset=56, forward=True)
        design.add_nick(helix=5, offset=24, forward=True)
        design.add_nick(helix=5, offset=56, forward=True)

    def test_add_nick__6_helix_rectangle(self) -> None:
        self.add_nicks(self.origami)
        self.assertEqual(25, len(self.origami.strands))
        for helix in range(0, len(self.origami.helices), 2):
            # even helix
            self.assertIn(sc.Strand([sc.Domain(helix, True, 0, 96)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix, False, 0, 40)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix, False, 40, 72)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix, False, 72, 96)]), self.origami.strands)
            # odd helix
            if helix + 1 < len(self.origami.helices) - 1:
                self.assertIn(sc.Strand([sc.Domain(helix + 1, False, 0, 96)]), self.origami.strands)
            else:
                # nick in scaffold on bottom helix
                self.assertIn(sc.Strand([sc.Domain(helix + 1, False, 0, 48)]), self.origami.strands)
                self.assertIn(sc.Strand([sc.Domain(helix + 1, False, 48, 96)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix + 1, True, 0, 24)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix + 1, True, 24, 56)]), self.origami.strands)
            self.assertIn(sc.Strand([sc.Domain(helix + 1, True, 56, 96)]), self.origami.strands)

    # TODO: re-write this test after support for circular Strands is added and test making crossovers first
    r"""
    Crossovers needed to be added after nicks so that there will be no circular strands 
    0        8        16       24       32       40       48       56       64       72       80       88       96
0   +------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------- -------] <------- -------- -------- -------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
1  \[------- -------+ +------> [------+ +------- -------- -------> [------+ +------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
                                      | |               | |               | |
2   +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------+ +------] <------- -------- -------+ +------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
3  \[------- -------+ +------> [------+ +------- -------- -------> [------+ +------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
                                      | |               | |               | |
4   +------- -------- -------- -------- -------- -------+ +------- -------- -------- -------- -------- -------+
   /<------- -------+ +------- -------+ +------] <------- -------- -------+ +------] <------+ +------- -------]\
  (                 | |                                                                     | |                 )
5  \[------- -------+ +------> [------- -------- -------- -------> [------- -------- -------+ +------- ------->/
    +------- -------- -------- -------- -------- -------] <------- -------- -------- -------- -------- -------+

    """

    @staticmethod
    def add_crossovers_after_nicks(design: sc.Design):
        # scaffold seam crossovers
        design.add_full_crossover(helix=1, helix2=2, offset=48, forward=False)
        design.add_full_crossover(helix=3, helix2=4, offset=48, forward=False)

        # staple crossovers
        design.add_full_crossover(helix=0, helix2=1, offset=16, forward=False)
        design.add_full_crossover(helix=0, helix2=1, offset=80, forward=False)
        design.add_full_crossover(helix=1, helix2=2, offset=32, forward=True)
        design.add_full_crossover(helix=1, helix2=2, offset=64, forward=True)
        design.add_full_crossover(helix=2, helix2=3, offset=16, forward=False)
        design.add_full_crossover(helix=2, helix2=3, offset=80, forward=False)
        design.add_full_crossover(helix=3, helix2=4, offset=32, forward=True)
        design.add_full_crossover(helix=3, helix2=4, offset=64, forward=True)
        design.add_full_crossover(helix=4, helix2=5, offset=16, forward=False)
        design.add_full_crossover(helix=4, helix2=5, offset=80, forward=False)

        # The left and right edge crossovers need to be added last to ensure the Strands remain
        # non-circular during all intermediate stages.

        # scaffold left crossovers
        design.add_half_crossover(helix=0, helix2=1, offset=0, forward=True)
        design.add_half_crossover(helix=2, helix2=3, offset=0, forward=True)
        design.add_half_crossover(helix=4, helix2=5, offset=0, forward=True)

        # scaffold right crossovers
        design.add_half_crossover(helix=0, helix2=1, offset=95, forward=True)
        design.add_half_crossover(helix=2, helix2=3, offset=95, forward=True)
        design.add_half_crossover(helix=4, helix2=5, offset=95, forward=True)

    def test_add_nick_then_add_crossovers__6_helix_rectangle(self) -> None:
        self.add_nicks(self.origami)
        self.add_crossovers_after_nicks(self.origami)

        self.assertEqual(19, len(self.origami.strands))

        # staples left edge
        # {"helix": 1, "forward": true, "start": 0, "end": 16},
        # {"helix": 0, "forward": false, "start": 0, "end": 16}
        stap = sc.Strand(
            [
                sc.Domain(1, True, 0, 16),
                sc.Domain(0, False, 0, 16),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 3, "forward": true, "start": 0, "end": 16},
        # {"helix": 2, "forward": false, "start": 0, "end": 16}
        stap = sc.Strand(
            [
                sc.Domain(3, True, 0, 16),
                sc.Domain(2, False, 0, 16),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 5, "forward": true, "start": 0, "end": 16},
        # {"helix": 4, "forward": false, "start": 0, "end": 16}
        stap = sc.Strand(
            [
                sc.Domain(5, True, 0, 16),
                sc.Domain(4, False, 0, 16),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # staples right edge
        # {"helix": 0, "forward": false, "start": 80, "end": 96},
        # {"helix": 1, "forward": true, "start": 80, "end": 96}
        stap = sc.Strand(
            [
                sc.Domain(0, False, 80, 96),
                sc.Domain(1, True, 80, 96),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 2, "forward": false, "start": 80, "end": 96},
        # {"helix": 3, "forward": true, "start": 80, "end": 96}
        stap = sc.Strand(
            [
                sc.Domain(2, False, 80, 96),
                sc.Domain(3, True, 80, 96),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 4, "forward": false, "start": 80, "end": 96},
        # {"helix": 5, "forward": true, "start": 80, "end": 96}
        stap = sc.Strand(
            [
                sc.Domain(4, False, 80, 96),
                sc.Domain(5, True, 80, 96),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # staples remainder
        # {"helix": 0, "forward": false, "start": 40, "end": 72}
        stap = sc.Strand([sc.Domain(0, False, 40, 72)])
        self.assertIn(stap, self.origami.strands)

        # {"helix": 2, "forward": false, "start": 32, "end": 40},
        # {"helix": 1, "forward": true, "start": 32, "end": 56}
        stap = sc.Strand(
            [
                sc.Domain(2, False, 32, 40),
                sc.Domain(1, True, 32, 56),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 1, "forward": true, "start": 56, "end": 64},
        # {"helix": 2, "forward": false, "start": 40, "end": 64}
        stap = sc.Strand(
            [
                sc.Domain(1, True, 56, 64),
                sc.Domain(2, False, 40, 64),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 4, "forward": false, "start": 32, "end": 40},
        # {"helix": 3, "forward": true, "start": 32, "end": 56}
        stap = sc.Strand(
            [
                sc.Domain(4, False, 32, 40),
                sc.Domain(3, True, 32, 56),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 3, "forward": true, "start": 56, "end": 64},
        # {"helix": 4, "forward": false, "start": 40, "end": 64}
        stap = sc.Strand(
            [
                sc.Domain(3, True, 56, 64),
                sc.Domain(4, False, 40, 64),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 5, "forward": true, "start": 24, "end": 56}
        stap = sc.Strand([sc.Domain(5, True, 24, 56)])
        self.assertIn(stap, self.origami.strands)

        # {"helix": 0, "forward": false, "start": 16, "end": 40},
        # {"helix": 1, "forward": true, "start": 16, "end": 24}
        stap = sc.Strand(
            [
                sc.Domain(0, False, 16, 40),
                sc.Domain(1, True, 16, 24),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 1, "forward": true, "start": 24, "end": 32},
        # {"helix": 2, "forward": false, "start": 16, "end": 32},
        # {"helix": 3, "forward": true, "start": 16, "end": 24}
        stap = sc.Strand(
            [
                sc.Domain(1, True, 24, 32),
                sc.Domain(2, False, 16, 32),
                sc.Domain(3, True, 16, 24),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 3, "forward": true, "start": 24, "end": 32},
        # {"helix": 4, "forward": false, "start": 16, "end": 32},
        # {"helix": 5, "forward": true, "start": 16, "end": 24}
        stap = sc.Strand(
            [
                sc.Domain(3, True, 24, 32),
                sc.Domain(4, False, 16, 32),
                sc.Domain(5, True, 16, 24),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 5, "forward": true, "start": 56, "end": 80},
        # {"helix": 4, "forward": false, "start": 72, "end": 80}
        stap = sc.Strand(
            [
                sc.Domain(5, True, 56, 80),
                sc.Domain(4, False, 72, 80),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 2, "forward": false, "start": 64, "end": 72},
        # {"helix": 1, "forward": true, "start": 64, "end": 80},
        # {"helix": 0, "forward": false, "start": 72, "end": 80}
        stap = sc.Strand(
            [
                sc.Domain(2, False, 64, 72),
                sc.Domain(1, True, 64, 80),
                sc.Domain(0, False, 72, 80),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # {"helix": 4, "forward": false, "start": 64, "end": 72},
        # {"helix": 3, "forward": true, "start": 64, "end": 80},
        # {"helix": 2, "forward": false, "start": 72, "end": 80}
        stap = sc.Strand(
            [
                sc.Domain(4, False, 64, 72),
                sc.Domain(3, True, 64, 80),
                sc.Domain(2, False, 72, 80),
            ]
        )
        self.assertIn(stap, self.origami.strands)

        # scaffold
        #     {"helix": 5, "forward": false, "start": 0, "end": 48},
        #     {"helix": 4, "forward": true, "start": 0, "end": 48},
        #     {"helix": 3, "forward": false, "start": 0, "end": 48},
        #     {"helix": 2, "forward": true, "start": 0, "end": 48},
        #     {"helix": 1, "forward": false, "start": 0, "end": 48},
        #     {"helix": 0, "forward": true, "start": 0, "end": 96},
        #     {"helix": 1, "forward": false, "start": 48, "end": 96},
        #     {"helix": 2, "forward": true, "start": 48, "end": 96},
        #     {"helix": 3, "forward": false, "start": 48, "end": 96},
        #     {"helix": 4, "forward": true, "start": 48, "end": 96},
        #     {"helix": 5, "forward": false, "start": 48, "end": 96}
        scaf = sc.Strand(
            [
                sc.Domain(5, False, 0, 48),
                sc.Domain(4, True, 0, 48),
                sc.Domain(3, False, 0, 48),
                sc.Domain(2, True, 0, 48),
                sc.Domain(1, False, 0, 48),
                sc.Domain(0, True, 0, 96),
                sc.Domain(1, False, 48, 96),
                sc.Domain(2, True, 48, 96),
                sc.Domain(3, False, 48, 96),
                sc.Domain(4, True, 48, 96),
                sc.Domain(5, False, 48, 96),
            ]
        )
        self.assertIn(scaf, self.origami.strands)

    def test_ligate_on_middle_domain_should_error_3p_case(self) -> None:
        """
        Error to ligate here
               |
               v
        [-----+[----->
              |
        <-----+
        """
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(10).cross(1).to(0)
        design.draw_strand(0, 10).to(20)

        with self.assertRaises(sc.IllegalDesignError):
            design.ligate(0, 10, True)

    def test_ligate_on_middle_domain_should_error_5p_case(self) -> None:
        """
        Error to ligate here
               |
               v
        [----->+----->
               |
               +-----]
        """
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(10)
        design.draw_strand(1, 20).to(10).cross(0).to(20)

        with self.assertRaises(sc.IllegalDesignError):
            design.ligate(0, 10, True)

    def test_ligate_on_extension_side_should_error(self) -> None:
        """
                    ↗
                   /
                  /
          [-------[----->
                  ^
                  |
        error to ligate here
        """
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(10).extension_3p(5)
        design.draw_strand(0, 10).to(20)
        with self.assertRaises(sc.IllegalDesignError):
            design.ligate(0, 10, True)

    def test_ligate_on_non_extension_side_ok(self) -> None:
        """
        Before:
                □
                 \
                  \
                   --------->[-------->

        After:
                □
                 \
                  \
                   ------------------->
        """
        # Setup
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).extension_5p(5).to(10)
        design.draw_strand(0, 10).to(20)

        # Action
        design.ligate(0, 10, True)

        # Verify
        self.assertEqual(1, len(design.strands))
        actual_substrands = design.strands[0].domains
        self.assertEqual(2, len(actual_substrands))
        self.assertEqual(sc.Extension(5), actual_substrands[0])
        self.assertEqual(sc.Domain(0, True, 0, 20), actual_substrands[1])

    def test_add_full_crossover_extension_ok(self) -> None:
        """
        Before:
                              ↗
                             /
                            /
                           /
        0 [------- --------

        1 <------- -------]

        After:

                              ↗
                             /
                            /
                           /
        0 [------+ +-------
                 | |
        1 <------+ +------]
        """
        # Setup
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(16).extension_3p(5)
        design.draw_strand(1, 16).to(0)

        # Action
        design.add_full_crossover(0, 1, 8, True)

        # Validation
        expected_strand_0: sc.Strand = sc.Strand([sc.Domain(0, True, 0, 8), sc.Domain(1, False, 0, 8)])
        expected_strand_1: sc.Strand = sc.Strand(
            [sc.Domain(1, False, 8, 16), sc.Domain(0, True, 8, 16), sc.Extension(5)]
        )
        self.assertEqual(2, len(design.strands))
        self.assertIn(expected_strand_0, design.strands)
        self.assertIn(expected_strand_1, design.strands)

    def test_add_full_crossover_on_extension_error(self) -> None:
        """
        Before:
                     ↗
                    /
                   /
                  /
        0 [------- [------>

        1 <------] <------]

        Error:
                     ↗
                    /
                   /
                  /
        0 [------+ +------>
                 | |
        1 <------+ +------]
        """
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(8).extension_3p(5)
        design.draw_strand(0, 8).to(16)
        design.draw_strand(1, 8).to(0)
        design.draw_strand(1, 16).to(8)

        with self.assertRaises(sc.IllegalDesignError):
            design.add_full_crossover(0, 1, 8, True)

    def test_add_half_crossover_on_extension_ok(self) -> None:
        """
        Before:
                □
                 \
                  \
        0          ------->

        1          <------]

        After:
                □
                 \
                  \
        0          -------+
                          |
        1          <------+
        """
        # Setup
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).extension_5p(5).to(8)
        design.draw_strand(1, 8).to(0)

        # Action
        design.add_half_crossover(0, 1, 7, True)

        # Validation
        expected_strand: sc.Strand = sc.Strand([sc.Extension(5), sc.Domain(0, True, 0, 8), sc.Domain(1, False, 0, 8)])
        self.assertEqual(1, len(design.strands))
        self.assertEqual(expected_strand, design.strands[0])

    def test_add_half_crossover_on_extension_error(self) -> None:
        """
        Before:
                □
                 \
                  \
        0          ------->

        1          <------]

        Error:
                □
                 \
                  \
        0          +------>
                   |
        1          +------]
        """
        # Setup
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).extension_5p(5).to(8)
        design.draw_strand(1, 8).to(0)

        with self.assertRaises(sc.IllegalDesignError):
            design.add_half_crossover(0, 1, 0, True)

    def test_add_half_crossover_on_existing_crossover_should_error_5p_case(self) -> None:
        """
        0  +------]
           |
        1  +------>
           ^
            error to cross here
           v
        2  <------]
        """
        # Setup
        design: sc.Design = sc.Design(
            helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        )
        design.draw_strand(0, 10).to(0).cross(1).to(10)
        design.draw_strand(2, 10).to(0)

        with self.assertRaises(sc.IllegalDesignError):
            design.add_half_crossover(1, 2, 0, True)

    def test_add_half_crossover_on_existing_crossover_should_error_3p_case(self) -> None:
        """
        0  <------+
                  |
        1  [------+
                  ^
            error to cross here
                  v
        2  <------]
        """
        # Setup
        design: sc.Design = sc.Design(
            helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        )
        design.draw_strand(1, 0).to(10).cross(0).to(0)
        design.draw_strand(2, 10).to(0)

        with self.assertRaises(sc.IllegalDesignError):
            design.add_half_crossover(1, 2, 9, True)

    def test_nick_on_extension(self) -> None:
        """
        Before:
                     ↗
                    /
                   /
                  /
        0 [-------

        After:
                     ↗
                    /
                   /
                  /
        0 [-->[---
        """
        # Setup
        design: sc.Design = sc.Design(helices=[sc.Helix(max_offset=100), sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).to(8).extension_3p(5)

        # Nick
        design.add_nick(0, 4, True)

        # Verification
        expected_strand1: sc.Strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 4),
            ]
        )
        expected_strand2: sc.Strand = sc.Strand([sc.Domain(0, True, 4, 8), sc.Extension(5)])
        self.assertEqual(2, len(design.strands))
        self.assertIn(expected_strand1, design.strands)
        self.assertIn(expected_strand2, design.strands)


def base_addresses(strand: sc.Strand) -> list[tuple[int, bool, int]]:
    """
    Physical address (helix, forward, offset) of each base of `strand`, indexed by the base's position
    in :data:`Strand.dna_sequence`, i.e., ``base_addresses(strand)[i]`` is the address of the base at
    index `i` of the strand's DNA sequence. Accounts for deletions (the offset has no base) and
    insertions (the offset has more than one base). Assumes `strand` has no loopouts/extensions.

    This is an independent way of working out where each base physically sits, so a test can assert that
    a strand edit left an internal modification on the same base it started on.
    """
    addresses = []
    for domain in strand.domains:
        offsets = range(domain.start, domain.end) if domain.forward else range(domain.end - 1, domain.start - 1, -1)
        insertion_lengths = dict(domain.insertions)
        for offset in offsets:
            if offset in domain.deletions:
                continue
            num_bases = 1 + insertion_lengths.get(offset, 0)
            addresses.extend([(domain.helix, domain.forward, offset)] * num_bases)
    return addresses


class TestModificationsOnStrandEdits(unittest.TestCase):
    """
    Tests that add_nick(), ligate(), add_half_crossover(), and add_full_crossover() preserve
    :any:`Modification`'s on the :any:`Strand`'s they edit.

    https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/321

    When two strands are joined, with strand A supplying the 5' part of the joined strand and strand B
    the 3' part, the joined strand's 5' modification is A's, its 3' modification is B's, and its internal
    modifications are A's at unchanged indices together with B's shifted up by A's DNA length.
    Splitting a strand is the reverse. In all cases an internal modification must stay attached to the
    same physical base.
    """

    def assert_mods_on_same_bases(
        self, strand: sc.Strand, expected: dict[tuple[int, bool, int], sc.ModificationInternal]
    ) -> None:
        """Assert that the internal mods of `strand` sit on the bases at the given physical addresses."""
        addresses = base_addresses(strand)
        actual = {addresses[idx]: mod_int for idx, mod_int in strand.modifications_int.items()}
        self.assertDictEqual(expected, actual)

    def setUp(self) -> None:
        r"""
        two_strand_design:
            0        8        16
            AACCGGTT AACCGGTT
        0   [------- ------->
        1   <------- -------]
            TTGGCCAA TTGGCCAA
        """
        self.design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        self.design.draw_strand(0, 0).move(16)
        self.design.draw_strand(1, 16).move(-16)
        self.forward_strand = self.design.strands[0]
        self.reverse_strand = self.design.strands[1]
        self.forward_strand.set_dna_sequence("AACCGGTT" * 2)
        self.reverse_strand.set_dna_sequence("TTGGCCAA" * 2)

    ##############################################################################
    # add_half_crossover

    def test_add_half_crossover__preserves_modifications(self) -> None:
        r"""
        Joins the two strands at offset 15, so the forward strand supplies the 5' half of the joined
        strand and the reverse strand the 3' half:

            0        8        16
        0   [------- --------\
        1   <------- --------/
        """
        self.forward_strand.set_modification_5p(mod.biotin_5p)
        self.forward_strand.set_modification_3p(mod.cy5_3p)  # at the junction; cannot survive
        self.forward_strand.set_modification_internal(4, mod.cy3_int)
        self.reverse_strand.set_modification_5p(mod.cy3_5p)  # at the junction; cannot survive
        self.reverse_strand.set_modification_3p(mod.biotin_3p)
        self.reverse_strand.set_modification_internal(2, mod.cy5_int)

        self.design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)

        self.assertEqual(1, len(self.design.strands))
        strand = self.design.strands[0]
        self.assertEqual(mod.biotin_5p, strand.modification_5p)
        self.assertEqual(mod.biotin_3p, strand.modification_3p)
        # reverse strand's internal mod at index 2 shifts up by the forward strand's length (16)
        self.assertDictEqual({4: mod.cy3_int, 18: mod.cy5_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(0, True, 4): mod.cy3_int, (1, False, 13): mod.cy5_int})

    def test_add_half_crossover__preserves_modifications_other_strand_first(self) -> None:
        r"""
        Joins at offset 0, so now the *reverse* strand supplies the 5' half of the joined strand.
        This exercises the other branch of add_half_crossover, where strand_first is strand2.

            0        8        16
        0   \------- ------->
        1   /------- -------]
        """
        self.reverse_strand.set_modification_5p(mod.biotin_5p)
        self.reverse_strand.set_modification_internal(2, mod.cy5_int)
        self.forward_strand.set_modification_3p(mod.biotin_3p)
        self.forward_strand.set_modification_internal(4, mod.cy3_int)

        self.design.add_half_crossover(helix=0, helix2=1, offset=0, forward=True)

        self.assertEqual(1, len(self.design.strands))
        strand = self.design.strands[0]
        self.assertEqual(mod.biotin_5p, strand.modification_5p)
        self.assertEqual(mod.biotin_3p, strand.modification_3p)
        self.assertDictEqual({2: mod.cy5_int, 20: mod.cy3_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(1, False, 13): mod.cy5_int, (0, True, 4): mod.cy3_int})

    def test_add_half_crossover__to_itself_with_terminal_modification_raises(self) -> None:
        """A circular strand cannot carry a 5'/3' modification, so this must raise rather than
        silently drop it."""
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        design.draw_strand(0, 0).move(8).cross(1).move(-8)
        design.strands[0].set_modification_5p(mod.biotin_5p)
        with self.assertRaises(sc.StrandError):
            design.add_half_crossover(helix=0, helix2=1, offset=0, forward=True)

    ##############################################################################
    # add_full_crossover

    def test_add_full_crossover__preserves_modifications(self) -> None:
        r"""
        add_full_crossover nicks both strands at offset 8 and then adds two half crossovers, turning the
        two 16-base strands into two different 16-base strands, each half on helix 0 and half on helix 1:

            0        8        16
        0   [-------\ /------>
        1   <-------/ \------]

        Every internal modification must end up on the same physical base it started on, even though the
        strand it belongs to, and its index within that strand, both change.
        """
        self.forward_strand.set_modification_5p(mod.biotin_5p)
        self.forward_strand.set_modification_internal(4, mod.cy3_int)  # helix 0 offset 4
        self.forward_strand.set_modification_internal(12, mod.fluorescein_int)  # helix 0 offset 12
        self.reverse_strand.set_modification_3p(mod.biotin_3p)
        self.reverse_strand.set_modification_internal(2, mod.cy5_int)  # helix 1 offset 13

        self.design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)

        self.assertEqual(2, len(self.design.strands))

        # this strand runs from helix 0 offset 0 across to helix 1 and ends at helix 1 offset 0,
        # so it keeps the forward strand's 5' mod and the reverse strand's 3' mod
        strand_left = strand_matching(self.design.strands, 0, True, 0, 8)
        self.assertEqual(mod.biotin_5p, strand_left.modification_5p)
        self.assertEqual(mod.biotin_3p, strand_left.modification_3p)
        self.assertDictEqual({4: mod.cy3_int}, strand_left.modifications_int)
        self.assert_mods_on_same_bases(strand_left, {(0, True, 4): mod.cy3_int})

        # this strand runs from helix 1 offset 15 across to helix 0 and ends at helix 0 offset 15;
        # it has no terminal mods, and picks up an internal mod from each of the original strands
        strand_right = strand_matching(self.design.strands, 1, False, 8, 16)
        self.assertIsNone(strand_right.modification_5p)
        self.assertIsNone(strand_right.modification_3p)
        self.assertDictEqual({2: mod.cy5_int, 12: mod.fluorescein_int}, strand_right.modifications_int)
        self.assert_mods_on_same_bases(strand_right, {(1, False, 13): mod.cy5_int, (0, True, 12): mod.fluorescein_int})

    ##############################################################################
    # ligate

    def test_ligate__preserves_modifications(self) -> None:
        r"""
            0        8        16
        0   [------> [------>
        becomes
        0   [------- ------->
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(8)
        design.draw_strand(0, 8).move(8)
        strand_left, strand_right = design.strands
        strand_left.set_dna_sequence("AACCGGTT")
        strand_right.set_dna_sequence("TTGGCCAA")
        strand_left.set_modification_5p(mod.biotin_5p)
        strand_left.set_modification_3p(mod.cy5_3p)  # at the nick; cannot survive
        strand_left.set_modification_internal(2, mod.cy3_int)
        strand_right.set_modification_5p(mod.cy3_5p)  # at the nick; cannot survive
        strand_right.set_modification_3p(mod.biotin_3p)
        strand_right.set_modification_internal(3, mod.cy5_int)

        design.ligate(helix=0, offset=8, forward=True)

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual(mod.biotin_5p, strand.modification_5p)
        self.assertEqual(mod.biotin_3p, strand.modification_3p)
        self.assertDictEqual({2: mod.cy3_int, 11: mod.cy5_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(0, True, 2): mod.cy3_int, (0, True, 11): mod.cy5_int})

    def test_ligate__preserves_modifications_reverse(self) -> None:
        r"""
            0        8        16
        0   <------] <------]
        becomes
        0   <------- -------]
        The 5' end of the joined strand is on the *right*, so the right-hand strand supplies the 5' part.
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 16).move(-8)
        design.draw_strand(0, 8).move(-8)
        strand_right, strand_left = design.strands
        strand_right.set_dna_sequence("AACCGGTT")
        strand_left.set_dna_sequence("TTGGCCAA")
        strand_right.set_modification_5p(mod.biotin_5p)
        strand_right.set_modification_internal(2, mod.cy3_int)
        strand_left.set_modification_3p(mod.biotin_3p)
        strand_left.set_modification_internal(3, mod.cy5_int)

        design.ligate(helix=0, offset=8, forward=False)

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual(mod.biotin_5p, strand.modification_5p)
        self.assertEqual(mod.biotin_3p, strand.modification_3p)
        self.assertDictEqual({2: mod.cy3_int, 11: mod.cy5_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(0, False, 13): mod.cy3_int, (0, False, 4): mod.cy5_int})

    def test_ligate__stale_3p_modification_at_nick_is_removed(self) -> None:
        """
        The 3' modification of the strand on the 5' side of the nick ends up in the middle of the
        joined strand, so it must not be left behind as the joined strand's 3' modification.
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(8)
        design.draw_strand(0, 8).move(8)
        strand_left, strand_right = design.strands
        strand_left.set_modification_3p(mod.cy5_3p)  # at the nick; must not survive

        design.ligate(helix=0, offset=8, forward=True)

        self.assertEqual(1, len(design.strands))
        self.assertIsNone(design.strands[0].modification_3p)

    def test_ligate__circular_rotates_dna_and_internal_modifications(self) -> None:
        r"""
        Ligating a strand to itself makes it circular, which rotates the strand's 5' end from the 5' end
        of its first domain to the 5' end of its last domain. The DNA sequence and the internal
        modification indices must follow.

            0    4    8
        0   /---][---\
        1   \--------/
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        design.draw_strand(0, 4).move(4).cross(1).move(-8).cross(0).move(4)
        strand = design.strands[0]
        strand.set_dna_sequence("AAAA" + "CCCCGGGG" + "TTTT")
        strand.set_modification_internal(0, mod.cy3_int)  # first 'A', at helix 0 offset 4
        strand.set_modification_internal(12, mod.cy5_int)  # first 'T', at helix 0 offset 0

        design.ligate(helix=0, offset=4, forward=True)

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertTrue(strand.circular)
        # the joined domain (0, True, 0, 8) is now the strand's first domain, so the sequence starts
        # with the 'TTTT' that used to be at the 3' end
        self.assertEqual("TTTT" + "AAAA" + "CCCCGGGG", strand.dna_sequence)
        self.assertDictEqual({4: mod.cy3_int, 0: mod.cy5_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(0, True, 4): mod.cy3_int, (0, True, 0): mod.cy5_int})

    def test_ligate__to_itself_with_terminal_modification_raises_and_design_unchanged(self) -> None:
        """A circular strand cannot carry a 5'/3' modification, so this must raise; and because the
        check fails, the design must be left exactly as it was."""
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        design.draw_strand(0, 4).move(4).cross(1).move(-8).cross(0).move(4)
        strand = design.strands[0]
        strand.set_dna_sequence("AAAA" + "CCCCGGGG" + "TTTT")
        strand.set_modification_5p(mod.biotin_5p)

        with self.assertRaises(sc.StrandError):
            design.ligate(helix=0, offset=4, forward=True)

        self.assertFalse(strand.circular)
        self.assertEqual(3, len(strand.domains))
        self.assertEqual("AAAA" + "CCCCGGGG" + "TTTT", strand.dna_sequence)

    ##############################################################################
    # add_nick

    def test_add_nick__preserves_modifications(self) -> None:
        r"""
            0        8        16
        0   [------- ------->
        becomes
        0   [------> [------>
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(16)
        strand = design.strands[0]
        strand.set_dna_sequence("AACCGGTT" * 2)
        strand.set_modification_5p(mod.biotin_5p)
        strand.set_modification_3p(mod.biotin_3p)
        strand.set_modification_internal(2, mod.cy3_int)
        strand.set_modification_internal(11, mod.cy5_int)

        design.add_nick(helix=0, offset=8, forward=True)

        self.assertEqual(2, len(design.strands))
        strand_before = strand_matching(design.strands, 0, True, 0, 8)
        strand_after = strand_matching(design.strands, 0, True, 8, 16)

        self.assertEqual(mod.biotin_5p, strand_before.modification_5p)
        self.assertIsNone(strand_before.modification_3p)
        self.assertDictEqual({2: mod.cy3_int}, strand_before.modifications_int)
        self.assert_mods_on_same_bases(strand_before, {(0, True, 2): mod.cy3_int})

        self.assertIsNone(strand_after.modification_5p)
        self.assertEqual(mod.biotin_3p, strand_after.modification_3p)
        # index 11 on the original strand is index 11 - 8 = 3 on the 3' strand
        self.assertDictEqual({3: mod.cy5_int}, strand_after.modifications_int)
        self.assert_mods_on_same_bases(strand_after, {(0, True, 11): mod.cy5_int})

    def test_add_nick__preserves_modifications_reverse(self) -> None:
        r"""
            0        8        16
        0   <------- -------]
        becomes
        0   <------] <------]
        The 5' end is on the right, so the nick's "before" strand is the right-hand one.
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 16).move(-16)
        strand = design.strands[0]
        strand.set_dna_sequence("AACCGGTT" * 2)
        strand.set_modification_5p(mod.biotin_5p)
        strand.set_modification_3p(mod.biotin_3p)
        strand.set_modification_internal(2, mod.cy3_int)
        strand.set_modification_internal(11, mod.cy5_int)

        design.add_nick(helix=0, offset=8, forward=False)

        self.assertEqual(2, len(design.strands))
        strand_before = strand_matching(design.strands, 0, False, 8, 16)
        strand_after = strand_matching(design.strands, 0, False, 0, 8)

        self.assertEqual(mod.biotin_5p, strand_before.modification_5p)
        self.assertDictEqual({2: mod.cy3_int}, strand_before.modifications_int)
        self.assert_mods_on_same_bases(strand_before, {(0, False, 13): mod.cy3_int})

        self.assertEqual(mod.biotin_3p, strand_after.modification_3p)
        self.assertDictEqual({3: mod.cy5_int}, strand_after.modifications_int)
        self.assert_mods_on_same_bases(strand_after, {(0, False, 4): mod.cy5_int})

    def test_add_nick__circular_rotates_dna_and_internal_modifications(self) -> None:
        r"""
        Nicking a circular strand makes it linear, rotating its domains so that the strand now starts
        just 3' of the nick. The DNA sequence and internal modification indices must follow.

            0        8
        0   /-------\
        1   \---]<--/
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        design.draw_strand(0, 0).move(8).cross(1).move(-8).as_circular()
        strand = design.strands[0]
        strand.set_dna_sequence("AAAACCCC" + "GGGGTTTT")
        strand.set_modification_internal(0, mod.cy3_int)  # first 'A', at helix 0 offset 0
        strand.set_modification_internal(8, mod.cy5_int)  # first 'G', at helix 1 offset 7

        design.add_nick(helix=1, offset=4, forward=False)

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertFalse(strand.circular)
        # new domain order is (1,False,0,4), (0,True,0,8), (1,False,4,8), so the sequence now starts
        # with the 'TTTT' that the reverse domain reads out over offsets 3..0
        self.assertEqual("TTTT" + "AAAACCCC" + "GGGG", strand.dna_sequence)
        self.assertDictEqual({4: mod.cy3_int, 12: mod.cy5_int}, strand.modifications_int)
        self.assert_mods_on_same_bases(strand, {(0, True, 0): mod.cy3_int, (1, False, 7): mod.cy5_int})

    ##############################################################################
    # deletions/insertions, which change Domain.dna_length() and so shift internal mod indices

    def test_add_nick__carries_deletions_and_insertions_to_the_correct_side(self) -> None:
        r"""
        A deletion or insertion changes how many bases a domain has, so it changes the DNA index of every
        base 3' of it. add_nick must give each deletion/insertion to the piece whose offsets contain it,
        or the internal modifications (and the DNA sequence) end up on the wrong bases.

            0    X   8       I  16          X = deletion at offset 4
        0   [----------------------->       I = insertion of 2 at offset 12
        """
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(16).with_deletions(4).with_insertions((12, 2))
        strand = design.strands[0]
        # 16 offsets - 1 deletion + 2 inserted bases = 17 bases
        self.assertEqual(17, strand.dna_length())
        strand.set_dna_sequence("AACCGGTTAACCGGTTA")
        strand.set_modification_internal(2, mod.cy3_int)  # 5' of the nick, at helix 0 offset 2
        strand.set_modification_internal(10, mod.cy5_int)  # 3' of the nick, at helix 0 offset 11

        design.add_nick(helix=0, offset=8, forward=True)

        strand_before = strand_matching(design.strands, 0, True, 0, 8)
        strand_after = strand_matching(design.strands, 0, True, 8, 16)
        # the deletion at offset 4 belongs to the 5' piece, the insertion at offset 12 to the 3' piece
        self.assertEqual([4], strand_before.domains[0].deletions)
        self.assertEqual([], strand_before.domains[0].insertions)
        self.assertEqual([], strand_after.domains[0].deletions)
        self.assertEqual([(12, 2)], strand_after.domains[0].insertions)
        self.assertEqual(7, strand_before.dna_length())  # 8 offsets - 1 deletion
        self.assertEqual(10, strand_after.dna_length())  # 8 offsets + 2 inserted bases
        # and the DNA is intact: the two pieces still spell the original sequence
        self.assertEqual("AACCGGT", strand_before.dna_sequence)
        self.assertEqual("TAACCGGTTA", strand_after.dna_sequence)

        self.assertDictEqual({2: mod.cy3_int}, strand_before.modifications_int)
        self.assert_mods_on_same_bases(strand_before, {(0, True, 2): mod.cy3_int})
        # DNA index 10 of the original strand is index 10 - 7 = 3 on the 3' piece
        self.assertDictEqual({3: mod.cy5_int}, strand_after.modifications_int)
        self.assert_mods_on_same_bases(strand_after, {(0, True, 11): mod.cy5_int})

    def test_add_nick_then_ligate__round_trips_with_deletions_and_insertions(self) -> None:
        """Nicking and then ligating at the same place must restore the original strand exactly."""
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(16).with_deletions(4).with_insertions((12, 2))
        strand = design.strands[0]
        strand.set_dna_sequence("AACCGGTTAACCGGTTA")
        strand.set_modification_5p(mod.biotin_5p)
        strand.set_modification_3p(mod.biotin_3p)
        strand.set_modification_internal(2, mod.cy3_int)
        strand.set_modification_internal(10, mod.cy5_int)

        design.add_nick(helix=0, offset=8, forward=True)
        design.ligate(helix=0, offset=8, forward=True)

        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual([4], strand.domains[0].deletions)
        self.assertEqual([(12, 2)], strand.domains[0].insertions)
        self.assertEqual("AACCGGTTAACCGGTTA", strand.dna_sequence)
        self.assertEqual(mod.biotin_5p, strand.modification_5p)
        self.assertEqual(mod.biotin_3p, strand.modification_3p)
        self.assertDictEqual({2: mod.cy3_int, 10: mod.cy5_int}, strand.modifications_int)


class TestNamesOnStrandEdits(unittest.TestCase):
    """
    Tests that add_nick(), ligate(), add_half_crossover(), and add_full_crossover() preserve
    :data:`Strand.name` and :data:`Strand.label`.

    https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/320

    The rule is that the name/label of the 5' :any:`Strand` wins: when two strands are joined, the joined
    strand takes the name of the one supplying its 5' end, and when a strand is split, the piece keeping
    the 5' end keeps the name. (:py:meth:`Design.ligate` already worked this way, since it joins by
    mutating the 5' strand in place.)
    """

    def setUp(self) -> None:
        r"""
            0        8        16
        0   [------- ------->    "forward"
        1   <------- -------]    "reverse"
        """
        self.design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)])
        self.design.draw_strand(0, 0).move(16).with_name("forward").with_label("forward_label")
        self.design.draw_strand(1, 16).move(-16).with_name("reverse").with_label("reverse_label")

    def test_add_half_crossover__preserves_name_and_label_of_5p_strand(self) -> None:
        """Joining at offset 15 makes the forward strand the 5' half, so its name/label win."""
        self.design.add_half_crossover(helix=0, helix2=1, offset=15, forward=True)
        self.assertEqual(1, len(self.design.strands))
        self.assertEqual("forward", self.design.strands[0].name)
        self.assertEqual("forward_label", self.design.strands[0].label)

    def test_add_half_crossover__preserves_name_and_label_of_5p_strand_other_strand_first(self) -> None:
        """Joining at offset 0 makes the reverse strand the 5' half, so now *its* name/label win.
        This exercises the other branch of add_half_crossover, where strand_first is strand2."""
        self.design.add_half_crossover(helix=0, helix2=1, offset=0, forward=True)
        self.assertEqual(1, len(self.design.strands))
        self.assertEqual("reverse", self.design.strands[0].name)
        self.assertEqual("reverse_label", self.design.strands[0].label)

    def test_add_nick__keeps_name_and_label_on_5p_strand(self) -> None:
        """The piece keeping the 5' end keeps the name; the other piece gets no name (a name identifies
        one strand, so it cannot be given to both pieces)."""
        self.design.add_nick(helix=0, offset=8, forward=True)

        strand_before = strand_matching(self.design.strands, 0, True, 0, 8)
        strand_after = strand_matching(self.design.strands, 0, True, 8, 16)
        self.assertEqual("forward", strand_before.name)
        self.assertEqual("forward_label", strand_before.label)
        self.assertIsNone(strand_after.name)
        self.assertIsNone(strand_after.label)

    def test_add_nick__keeps_name_on_5p_strand_reverse(self) -> None:
        """For a reverse domain the 5' end is on the right, so the right-hand piece keeps the name."""
        self.design.add_nick(helix=1, offset=8, forward=False)

        strand_before = strand_matching(self.design.strands, 1, False, 8, 16)
        strand_after = strand_matching(self.design.strands, 1, False, 0, 8)
        self.assertEqual("reverse", strand_before.name)
        self.assertIsNone(strand_after.name)

    def test_add_full_crossover__preserves_names(self) -> None:
        """add_full_crossover nicks and then joins, so both original names must survive, each on the
        strand that inherits the corresponding 5' end."""
        self.design.add_full_crossover(helix=0, helix2=1, offset=8, forward=True)

        self.assertEqual(2, len(self.design.strands))
        # starts at helix 0 offset 0, which was the forward strand's 5' end
        self.assertEqual("forward", strand_matching(self.design.strands, 0, True, 0, 8).name)
        # starts at helix 1 offset 15, which was the reverse strand's 5' end
        self.assertEqual("reverse", strand_matching(self.design.strands, 1, False, 8, 16).name)

    def test_ligate__preserves_name_and_label_of_5p_strand(self) -> None:
        """Regression guard: ligate already keeps the 5' strand's name, since it joins by mutating that
        strand in place."""
        design = sc.Design(helices=[sc.Helix(max_offset=32)])
        design.draw_strand(0, 0).move(8).with_name("five_prime").with_label("five_prime_label")
        design.draw_strand(0, 8).move(8).with_name("three_prime")

        design.ligate(helix=0, offset=8, forward=True)

        self.assertEqual(1, len(design.strands))
        self.assertEqual("five_prime", design.strands[0].name)
        self.assertEqual("five_prime_label", design.strands[0].label)


class TestAutocalculatedData(unittest.TestCase):
    def test_helix_min_max_offsets_illegal_explicitly_specified(self) -> None:
        helices = [sc.Helix(min_offset=5, max_offset=5)]
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_helix_min_max_offsets_illegal_autocalculated(self) -> None:
        helices = [sc.Helix(min_offset=5)]
        ss = sc.Domain(0, True, 0, 4)
        strand = sc.Strand([ss])
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(helices=helices, strands=[strand], grid=sc.square)

    def test_helix_min_max_offsets(self) -> None:
        helices = [sc.Helix(), sc.Helix(min_offset=-5), sc.Helix(max_offset=5), sc.Helix(min_offset=5, max_offset=10)]
        ss_0 = sc.Domain(helix=0, forward=True, start=20, end=25)
        ss_1 = sc.Domain(helix=1, forward=False, start=-5, end=30)
        ss_2 = sc.Domain(helix=2, forward=True, start=0, end=5)
        ss_3 = sc.Domain(helix=3, forward=False, start=5, end=10)
        strand = sc.Strand([ss_0, ss_1, ss_2, ss_3])
        design = sc.Design(helices=helices, strands=[strand], grid=sc.square)
        self.assertEqual(0, design.helices[0].min_offset)
        self.assertEqual(25, design.helices[0].max_offset)
        self.assertEqual(-5, design.helices[1].min_offset)
        self.assertEqual(30, design.helices[1].max_offset)
        self.assertEqual(0, design.helices[2].min_offset)
        self.assertEqual(5, design.helices[2].max_offset)
        self.assertEqual(5, design.helices[3].min_offset)
        self.assertEqual(10, design.helices[3].max_offset)

    def test_helix_max_offset(self) -> None:
        helices = [sc.Helix(), sc.Helix(max_offset=8), sc.Helix()]
        ss_0 = sc.Domain(helix=0, forward=True, start=5, end=10)
        ss_1 = sc.Domain(helix=1, forward=False, start=2, end=6)
        ss_2 = sc.Domain(helix=2, forward=True, start=0, end=5)
        strand = sc.Strand([ss_0, ss_1, ss_2])
        design = sc.Design(helices=helices, strands=[strand], grid=sc.square)
        self.assertEqual(10, design.helices[0].max_offset)
        self.assertEqual(8, design.helices[1].max_offset)
        self.assertEqual(5, design.helices[2].max_offset)


class TestSetHelixIdx(unittest.TestCase):
    def test_set_helix_idx(self) -> None:
        helices = [sc.Helix(max_offset=20), sc.Helix(max_offset=20), sc.Helix(max_offset=20)]
        ss_0 = sc.Domain(helix=0, forward=True, start=0, end=6)
        ss_1 = sc.Domain(helix=1, forward=True, start=0, end=7)
        ss_2 = sc.Domain(helix=2, forward=True, start=0, end=8)
        strand = sc.Strand([ss_0, ss_1, ss_2])
        design = sc.Design(helices=helices, strands=[strand], grid=sc.square)
        design.set_helix_idx(2, 5)
        design.set_helix_idx(1, 3)
        design.set_helix_idx(0, 2)
        self.assertEqual(3, len(design.helices))
        self.assertTrue(2 in design.helices)
        self.assertTrue(3 in design.helices)
        self.assertTrue(5 in design.helices)
        h2 = design.helices[2]
        h3 = design.helices[3]
        h5 = design.helices[5]
        self.assertEqual(2, h2.idx)
        self.assertEqual(3, h3.idx)
        self.assertEqual(5, h5.idx)

        ss2 = design.domain_at(2, 0, True)
        ss3 = design.domain_at(3, 0, True)
        ss5 = design.domain_at(5, 0, True)
        self.assertEqual(2, ss2.helix)
        self.assertEqual(3, ss3.helix)
        self.assertEqual(5, ss5.helix)
        self.assertEqual(6, ss2.end)
        self.assertEqual(7, ss3.end)
        self.assertEqual(8, ss5.end)


class TestDesignPitchYawRollOfHelix(unittest.TestCase):
    def setUp(self) -> None:
        n = "north"
        helix = sc.Helix(max_offset=12, group=n, grid_position=(1, 2), roll=4)

        group_north = sc.HelixGroup(position=sc.Position3D(x=0, y=-200, z=0), grid=sc.square, pitch=12, yaw=40, roll=32)
        self.design = sc.Design(helices=[helix], groups={n: group_north}, strands=[])
        self.helix = helix

    def test_design_pitch_of_helix(self) -> None:
        self.assertEqual(12, self.design.pitch_of_helix(self.helix))

    def test_design_yaw_of_helix(self) -> None:
        self.assertEqual(40, self.design.yaw_of_helix(self.helix))

    def test_design_roll_of_helix(self) -> None:
        self.assertEqual(36, self.design.roll_of_helix(self.helix))


class TestHelixGroups(unittest.TestCase):
    def setUp(self) -> None:
        n = "north"
        e = "east"
        s = "south"
        w = "west"
        # when helices are given as a list, either all of them specify idx or none of them do, so since
        # the last two need an explicit idx, all of them state theirs explicitly
        helices = [
            sc.Helix(idx=0, max_offset=20, group=n, grid_position=(1, 1)),
            sc.Helix(idx=1, max_offset=21, group=n, grid_position=(0, 1)),
            sc.Helix(idx=2, max_offset=19, group=n, grid_position=(0, 2)),
            sc.Helix(idx=3, max_offset=18, group=n, grid_position=(1, 2)),
            sc.Helix(idx=4, max_offset=17, group=n, grid_position=(2, 2)),
            sc.Helix(idx=5, max_offset=16, group=n, grid_position=(2, 1)),
            sc.Helix(idx=6, max_offset=24, group=s),
            sc.Helix(idx=7, max_offset=25, group=s),
            sc.Helix(idx=8, max_offset=26, group=w, position=sc.Position3D(x=0, y=0, z=0)),
            sc.Helix(idx=9, max_offset=27, group=w, position=sc.Position3D(x=0, y=2.5, z=0)),
            sc.Helix(idx=13, max_offset=22, group=e),
            sc.Helix(idx=15, max_offset=23, group=e),
        ]
        group_north = sc.HelixGroup(position=sc.Position3D(x=0, y=-200, z=0), grid=sc.honeycomb)
        group_south = sc.HelixGroup(position=sc.Position3D(x=0, y=70, z=0), helices_view_order=[7, 6], grid=sc.square)
        group_east = sc.HelixGroup(position=sc.Position3D(x=0, y=0, z=100), pitch=45, grid=sc.square)
        group_west = sc.HelixGroup()
        groups = {
            n: group_north,
            e: group_east,
            s: group_south,
            w: group_west,
        }
        self.design = sc.Design(helices=helices, groups=groups, strands=[])
        self.n = n
        self.e = e
        self.s = s
        self.w = w

    def test_helices_mixing_specified_and_unspecified_idx_raises_error(self) -> None:
        """
        When helices are given as a list, either all specify idx or none do. This is the mix that setUp
        used to have (some helices with no idx, followed by helices with an explicit idx), which went
        undetected: the check recorded only the *first* un-indexed helix, and once it had, the branch
        that records an explicitly-indexed helix could no longer run, so the two were never seen
        together and no error was raised.

        The explicit indices here (13 and 15) are chosen so they cannot collide with the indices 0 and 1
        that the first two helices would be auto-assigned. Otherwise the duplicate-index check would
        raise instead, and this test would pass without ever exercising the mixing check.
        """
        helices = [
            sc.Helix(max_offset=20),
            sc.Helix(max_offset=21),
            sc.Helix(idx=13, max_offset=22),
            sc.Helix(idx=15, max_offset=23),
        ]
        with self.assertRaisesRegex(sc.IllegalDesignError, "either all helices must have idx"):
            sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_helices_mixing_unspecified_and_specified_idx_raises_error(self) -> None:
        """Same, but with the explicitly-indexed helices first, so that neither ordering can regress."""
        helices = [
            sc.Helix(idx=13, max_offset=22),
            sc.Helix(idx=15, max_offset=23),
            sc.Helix(max_offset=20),
            sc.Helix(max_offset=21),
        ]
        with self.assertRaisesRegex(sc.IllegalDesignError, "either all helices must have idx"):
            sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_helix_groups(self) -> None:
        self._asserts_for_fixture(self.design)

    def test_helix_groups_to_from_JSON(self) -> None:
        n = self.n
        e = self.e
        s = self.s
        w = self.w
        design_json_str = self.design.to_json()

        design_json_map = json.loads(design_json_str)
        groups_map = design_json_map[sc.groups_key]
        group_n = groups_map[n]
        group_e = groups_map[e]
        group_s = groups_map[s]
        group_w = groups_map[w]

        pos_n = group_n[sc.position_key]
        self.assertAlmostEqual(0, pos_n["x"])
        self.assertAlmostEqual(-200, pos_n["y"])
        self.assertAlmostEqual(0, pos_n["z"])

        pos_s = group_e[sc.position_key]
        self.assertAlmostEqual(0, pos_s["x"])
        self.assertAlmostEqual(0, pos_s["y"])
        self.assertAlmostEqual(100, pos_s["z"])

        pos_w = group_s[sc.position_key]
        self.assertAlmostEqual(0, pos_w["x"])
        self.assertAlmostEqual(70, pos_w["y"])
        self.assertAlmostEqual(0, pos_w["z"])

        pos_e = group_w[sc.position_key]
        self.assertAlmostEqual(0, pos_e["x"])
        self.assertAlmostEqual(0, pos_e["y"])
        self.assertAlmostEqual(0, pos_e["z"])

        helices_map = design_json_map[sc.helices_key]
        self.assertEqual(12, len(helices_map))
        helix0_map = helices_map[0]
        helix1_map = helices_map[1]
        helix2_map = helices_map[2]
        helix3_map = helices_map[3]
        helix4_map = helices_map[4]
        helix5_map = helices_map[5]
        helix6_map = helices_map[6]
        helix7_map = helices_map[7]
        helix8_map = helices_map[8]
        helix9_map = helices_map[9]
        helix13_map = helices_map[10]
        helix15_map = helices_map[11]

        self.assertEqual(n, helix0_map[sc.group_key])
        self.assertEqual(n, helix1_map[sc.group_key])
        self.assertEqual(n, helix2_map[sc.group_key])
        self.assertEqual(n, helix3_map[sc.group_key])
        self.assertEqual(n, helix4_map[sc.group_key])
        self.assertEqual(n, helix5_map[sc.group_key])
        self.assertEqual(s, helix6_map[sc.group_key])
        self.assertEqual(s, helix7_map[sc.group_key])
        self.assertEqual(w, helix8_map[sc.group_key])
        self.assertEqual(w, helix9_map[sc.group_key])
        self.assertEqual(e, helix13_map[sc.group_key])
        self.assertEqual(e, helix15_map[sc.group_key])

        self.assertEqual(0, helix0_map[sc.idx_on_helix_key])
        self.assertEqual(1, helix1_map[sc.idx_on_helix_key])
        self.assertEqual(2, helix2_map[sc.idx_on_helix_key])
        self.assertEqual(3, helix3_map[sc.idx_on_helix_key])
        self.assertEqual(4, helix4_map[sc.idx_on_helix_key])
        self.assertEqual(5, helix5_map[sc.idx_on_helix_key])
        self.assertEqual(6, helix6_map[sc.idx_on_helix_key])
        self.assertEqual(7, helix7_map[sc.idx_on_helix_key])
        self.assertEqual(8, helix8_map[sc.idx_on_helix_key])
        self.assertEqual(9, helix9_map[sc.idx_on_helix_key])
        self.assertEqual(13, helix13_map[sc.idx_on_helix_key])
        self.assertEqual(15, helix15_map[sc.idx_on_helix_key])

        design_from_json = sc.Design.from_scadnano_json_str(design_json_str)
        self._asserts_for_fixture(design_from_json)

    def test_helix_groups_fail_nonexistent(self) -> None:
        helices = [
            sc.Helix(max_offset=20, group="north"),
            sc.Helix(max_offset=21, group="east"),
        ]
        group_north = sc.HelixGroup(position=sc.Position3D(x=0, y=-200, z=0), grid=sc.honeycomb)
        groups = {self.n: group_north}
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(helices=helices, groups=groups, strands=[])

    def _asserts_for_fixture(self, design: sc.Design):
        n = self.n
        e = self.e
        s = self.s
        w = self.w
        groups = design.groups
        if groups is None:
            return  # this makes MyPy shut up about how groups might be None

        self.assertEqual(4, len(groups))

        self.assertSequenceEqual([0, 1, 2, 3, 4, 5], groups[n].helices_view_order)
        self.assertSequenceEqual([7, 6], groups[s].helices_view_order)
        self.assertSequenceEqual([8, 9], groups[w].helices_view_order)
        self.assertSequenceEqual([13, 15], groups[e].helices_view_order)

        self.assertEqual(sc.Grid.honeycomb, groups[n].grid)
        self.assertEqual(sc.Grid.square, groups[e].grid)
        self.assertEqual(sc.Grid.square, groups[s].grid)
        self.assertEqual(sc.Grid.none, groups[w].grid)

        self.assertAlmostEqual(0, groups[n].pitch)
        self.assertAlmostEqual(45, groups[e].pitch)
        self.assertAlmostEqual(0, groups[s].pitch)
        self.assertAlmostEqual(0, groups[w].pitch)

        # test auto-assignment of grid_positions based on helices view order
        self.assertSequenceEqual([0, 1], design.helices[6].grid_position)
        self.assertSequenceEqual([0, 0], design.helices[7].grid_position)
        self.assertSequenceEqual([0, 0], design.helices[13].grid_position)
        self.assertSequenceEqual([0, 1], design.helices[15].grid_position)

    def test_JSON_bad_uses_groups_and_top_level_grid(self) -> None:
        json_str = """
{
  "grid": "none",
  "groups": {
    "north": {
      "position": {"x": 0, "y": -200, "z": 0},
      "grid": "honeycomb"
    },
    "east": {
      "position": {"x": 0, "y": 0, "z": 100},
      "pitch": 45,
      "grid": "square"
    }
  },
  "helices": [
    {"group": "north", "max_offset": 20, "grid_position": [1, 1]},
    {"group": "north", "max_offset": 21, "grid_position": [0, 1]},
    {"group": "east", "max_offset": 22, "grid_position": [0, 13]},
    {"group": "east", "max_offset": 23, "grid_position": [0, 15]}
  ],
  "strands": [
    {
      "color": "#f74308",
      "domains": [
        {"helix": 0, "forward": true, "start": 0, "end": 8},
        {"helix": 1, "forward": false, "start": 0, "end": 8}
      ]
    },
    {
      "color": "#57bb00",
      "domains": [
        {"helix": 2, "forward": true, "start": 0, "end": 8},
        {"helix": 3, "forward": false, "start": 0, "end": 8}
      ]
    }
  ]
}
        """
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design.from_scadnano_json_str(json_str)

    def test_JSON_bad_uses_groups_and_top_level_helices_view_order(self) -> None:
        json_str = """
{
  "helices_view_order": [3, 2, 1, 0],
  "groups": {
    "north": {
      "position": {"x": 0, "y": -200, "z": 0},
      "grid": "honeycomb"
    },
    "east": {
      "position": {"x": 0, "y": 0, "z": 100},
      "pitch": 45,
      "grid": "square"
    }
  },
  "helices": [
    {"group": "north", "max_offset": 20, "grid_position": [1, 1]},
    {"group": "north", "max_offset": 21, "grid_position": [0, 1]},
    {"group": "east", "max_offset": 22, "grid_position": [0, 13]},
    {"group": "east", "max_offset": 23, "grid_position": [0, 15]}
  ],
  "strands": [
    {
      "color": "#f74308",
      "domains": [
        {"helix": 0, "forward": true, "start": 0, "end": 8},
        {"helix": 1, "forward": false, "start": 0, "end": 8}
      ]
    },
    {
      "color": "#57bb00",
      "domains": [
        {"helix": 2, "forward": true, "start": 0, "end": 8},
        {"helix": 3, "forward": false, "start": 0, "end": 8}
      ]
    }
  ]
}
        """
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design.from_scadnano_json_str(json_str)

    def test_JSON_bad_no_groups_but_helices_reference_groups(self) -> None:
        json_str = """
{
  "grid": "square",
  "helices": [
    {"group": "north", "max_offset": 20, "grid_position": [0, 0]},
    {"group": "north", "max_offset": 21, "grid_position": [0, 1]},
    {"group": "east", "max_offset": 22, "grid_position": [0, 2]},
    {"group": "east", "max_offset": 23, "grid_position": [0, 3]}
  ],
  "strands": [
    {
      "color": "#f74308",
      "domains": [
        {"helix": 0, "forward": true, "start": 0, "end": 8},
        {"helix": 1, "forward": false, "start": 0, "end": 8}
      ]
    },
    {
      "color": "#57bb00",
      "domains": [
        {"helix": 2, "forward": true, "start": 0, "end": 8},
        {"helix": 3, "forward": false, "start": 0, "end": 8}
      ]
    }
  ]
}

"""
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design.from_scadnano_json_str(json_str)


class TestNames(unittest.TestCase):
    def test_strand_domain_names_json(self) -> None:
        helices = [sc.Helix(max_offset=100), sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        strand0 = sc.Strand(
            name="strand0",
            domains=[
                sc.Domain(0, True, 0, 8, name="domain_forward0"),
                sc.Domain(0, True, 8, 16, name="domain_forward1"),
            ],
        )
        strand1 = sc.Strand(
            name="strand1",
            domains=[
                sc.Domain(0, False, 0, 8, name="domain_reverse0"),
                sc.Loopout(3, name="loopout"),
                sc.Domain(2, True, 0, 8, name="domain_forward2"),
            ],
        )
        strand2 = sc.Strand(
            domains=[
                sc.Domain(1, True, 0, 8),
                sc.Domain(1, True, 8, 16, name="domain_forward0"),
            ]
        )
        strands = [strand0, strand1, strand2]
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)

        json_map = design.to_json_serializable(suppress_indent=False)

        self.assertIn(sc.strand_name_key, json_map[sc.strands_key][0].keys())
        self.assertIn(sc.strand_name_key, json_map[sc.strands_key][1].keys())
        self.assertNotIn(sc.strand_name_key, json_map[sc.strands_key][2].keys())
        self.assertEqual("strand0", json_map[sc.strands_key][0][sc.strand_name_key])
        self.assertEqual("strand1", json_map[sc.strands_key][1][sc.strand_name_key])

        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][0]["domains"][0])
        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][0]["domains"][1])
        self.assertEqual("domain_forward0", json_map[sc.strands_key][0]["domains"][0][sc.domain_name_key])
        self.assertEqual("domain_forward1", json_map[sc.strands_key][0]["domains"][1][sc.domain_name_key])

        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][1]["domains"][0])
        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][1]["domains"][1])
        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][1]["domains"][2])
        self.assertEqual("domain_reverse0", json_map[sc.strands_key][1]["domains"][0][sc.domain_name_key])
        self.assertEqual("loopout", json_map[sc.strands_key][1]["domains"][1][sc.domain_name_key])
        self.assertEqual("domain_forward2", json_map[sc.strands_key][1]["domains"][2][sc.domain_name_key])

        self.assertIn(sc.domain_name_key, json_map[sc.strands_key][2]["domains"][1])
        self.assertEqual("domain_forward0", json_map[sc.strands_key][2]["domains"][1][sc.domain_name_key])

        design_from_json = sc.Design.from_scadnano_json_map(json_map)

        self.assertEqual(3, len(design_from_json.strands))
        self.assertEqual("strand0", design_from_json.strands[0].name)
        self.assertEqual("strand1", design_from_json.strands[1].name)
        self.assertEqual(None, design_from_json.strands[2].name)

        self.assertEqual("domain_forward0", design_from_json.strands[0].domains[0].name)
        self.assertEqual("domain_forward1", design_from_json.strands[0].domains[1].name)

        self.assertEqual("domain_reverse0", design_from_json.strands[1].domains[0].name)
        self.assertEqual("loopout", design_from_json.strands[1].domains[1].name)
        self.assertEqual("domain_forward2", design_from_json.strands[1].domains[2].name)

        self.assertEqual(None, design_from_json.strands[2].domains[0].name)
        self.assertEqual("domain_forward0", design_from_json.strands[2].domains[1].name)

    def test_strand_names_can_be_nonunique(self) -> None:
        helices = [sc.Helix(max_offset=100)]
        strand0 = sc.Strand(
            name="strand0",
            domains=[
                sc.Domain(0, True, 0, 8, name="domain_forward0"),
                sc.Domain(0, True, 8, 16, name="domain_forward1"),
            ],
        )
        strand1 = sc.Strand(
            name="strand0",
            domains=[
                sc.Domain(0, False, 0, 8, name="domain_reverse0"),
                sc.Domain(0, False, 8, 16, name="domain_reverse1"),
            ],
        )
        strands = [strand0, strand1]
        sc.Design(helices=helices, strands=strands, grid=sc.square)


class TestJSON(unittest.TestCase):
    def test_grid_design_level_converted_to_enum_from_string(self) -> None:
        # reproduces an error where the grid was stored as a string instead of the Grid enum type
        json_str = """
{
  "version": "0.14.0",
  "grid": "square",
  "helices": [
    {"grid_position": [0, 0]},
    {"grid_position": [0, 1]}
  ],
  "strands": []
}
    """
        design = sc.Design.from_scadnano_json_str(json_str)
        grid = design.grid
        self.assertTrue(type(grid) is sc.Grid)
        self.assertEqual(sc.Grid.square, grid)

    def test_grid_helix_group_level_converted_to_enum_from_string(self) -> None:
        # reproduces an error where the grid was stored as a string instead of the Grid enum type
        json_str = """
{
  "version": "0.15.0",
  "groups": {
    "north": {
      "position": {"x": 0, "y": -10, "z": 0},
      "grid": "honeycomb"
    },
    "east": {
      "position": {"x": 0, "y": 0, "z": 10},
      "grid": "square"
    },
    "south": {
      "position": {"x": 0, "y": 10, "z": 0},
      "grid": "hex"
    },
    "west": {
      "position": {"x": 0, "y": 0, "z": -10},
      "grid": "none"
    }
  },
  "helices": [
    {"group": "north", "max_offset": 20, "grid_position": [0, 0], "idx": 0},
    {"group": "north", "max_offset": 21, "grid_position": [1, 0], "idx": 1},
    {"group": "north", "max_offset": 19, "grid_position": [1, 1], "idx": 2},
    {"group": "north", "max_offset": 18, "grid_position": [0, 1], "idx": 3},
    {"group": "north", "max_offset": 17, "grid_position": [-1, 1], "idx": 4},
    {"group": "north", "max_offset": 16, "grid_position": [-1, 0], "idx": 5},
    {"group": "south", "max_offset": 24, "grid_position": [0, 1], "idx": 6},
    {"group": "south", "max_offset": 25, "grid_position": [0, 0], "idx": 7},
    {"group": "west", "max_offset": 26, "position": {"x": 0, "y": 0, "z": 0}, "idx": 8},
    {"group": "west", "max_offset": 27, "position": {"x": 0, "y": 3, "z": 0}, "idx": 9},
    {"group": "east", "max_offset": 22, "grid_position": [0, 0], "idx": 13},
    {"group": "east", "max_offset": 23, "grid_position": [0, 1], "idx": 15}
  ],
  "strands": []
}
    """
        design = sc.Design.from_scadnano_json_str(json_str)

        grid_n = design.groups["north"].grid
        grid_e = design.groups["east"].grid
        grid_s = design.groups["south"].grid
        grid_w = design.groups["west"].grid
        for grid in [grid_n, grid_e, grid_s, grid_w]:
            self.assertTrue(type(grid) is sc.Grid)

        self.assertEqual(sc.Grid.honeycomb, grid_n)
        self.assertEqual(sc.Grid.square, grid_e)
        self.assertEqual(sc.Grid.hex, grid_s)
        self.assertEqual(sc.Grid.none, grid_w)

    def test_legacy_idt_name_import__no_strand_name(self) -> None:
        # tests proper importing of old format when name was a subfield of idt;
        # ensures if that exists and no Strand.name field exists, the idt.name is used as Strand.name
        json_str = """
    {
      "version": "0.14.0",
      "grid": "square",
      "helices": [
        {"grid_position": [0, 0]},
        {"grid_position": [0, 1]}
      ],
      "strands": [
        {
          "color": "#f74308",
          "sequence": "TATTATAGTCTTACCCTGAC",
          "idt": {"name": "staple1", "scale": "100nm", "purification": "HPLC", "plate": "plate1", "well": "A1"},
          "domains": [
            {"helix": 0, "forward": true, "start": 0, "end": 10},
            {"helix": 1, "forward": false, "start": 0, "end": 10}
          ]
        }
      ]
    }
    """
        design = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual("staple1", strand.name)
        self.assertEqual("100nm", strand.vendor_fields.scale)
        self.assertEqual("HPLC", strand.vendor_fields.purification)
        self.assertEqual("plate1", strand.vendor_fields.plate)
        self.assertEqual("A1", strand.vendor_fields.well)

    def test_legacy_idt_name_import__strand_name_exists(self) -> None:
        # tests proper importing of old format when name was a subfield of idt;
        # ensures if both exist, we use Strand.name
        json_str = """
    {
      "version": "0.14.0",
      "grid": "square",
      "helices": [
        {"grid_position": [0, 0]},
        {"grid_position": [0, 1]}
      ],
      "strands": [
        {
          "name": "staple1 strand level",
          "color": "#f74308",
          "sequence": "TATTATAGTCTTACCCTGAC",
          "idt": {"name": "staple1", "scale": "100nm", "purification": "HPLC", "plate": "plate1", "well": "A1"},
          "domains": [
            {"helix": 0, "forward": true, "start": 0, "end": 10},
            {"helix": 1, "forward": false, "start": 0, "end": 10}
          ]
        }
      ]
    }
    """
        design = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(1, len(design.strands))
        strand = design.strands[0]
        self.assertEqual("staple1 strand level", strand.name)

    @staticmethod
    def _design_json_str_with_strand_fields(**strand_fields: Any) -> str:
        return json.dumps(
            {
                "version": "0.22.0",
                "grid": "square",
                "helices": [{"grid_position": [0, 0], "max_offset": 16}],
                "strands": [
                    {
                        "color": "#f74308",
                        **strand_fields,
                        "domains": [{"helix": 0, "forward": True, "start": 0, "end": 8}],
                    }
                ],
            }
        )

    def test_vendor_fields_import__current_and_legacy_keys(self) -> None:
        # https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/354
        # "vendor_fields" is written by the web interface (and now by this package),
        # "vendor" was written by this package from v0.19.0 to v0.22.0, and "idt" was written by both before that
        fields = {"scale": "100nm", "purification": "HPLC", "plate": "plate1", "well": "A1"}
        for key in ["vendor_fields", "vendor", "idt"]:
            with self.subTest(key=key):
                json_str = self._design_json_str_with_strand_fields(**{key: fields})
                design = sc.Design.from_scadnano_json_str(json_str)
                self.assertEqual(sc.VendorFields(**fields), design.strands[0].vendor_fields)

    def test_vendor_fields_import__current_key_takes_precedence_over_legacy(self) -> None:
        # The web interface preserves "vendor" as an unrecognized field, so a file can have both keys.
        json_str = self._design_json_str_with_strand_fields(
            vendor={"scale": "25nm", "purification": "STD"},
            vendor_fields={"scale": "100nm", "purification": "HPLC"},
        )
        design = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(sc.VendorFields(scale="100nm", purification="HPLC"), design.strands[0].vendor_fields)

    def test_vendor_fields_export__uses_same_key_as_web_interface(self) -> None:
        fields = {"scale": "100nm", "purification": "HPLC", "plate": "plate1", "well": "A1"}
        design = sc.Design(helices=[sc.Helix(max_offset=16)], grid=sc.square)
        design.draw_strand(0, 0).move(8).with_vendor_fields(**fields)

        strand_json = json.loads(design.to_json())["strands"][0]

        # literal keys, not the constants in scadnano.py, since these must match the web interface
        self.assertEqual(fields, strand_json["vendor_fields"])
        self.assertNotIn("vendor", strand_json)
        self.assertNotIn("idt", strand_json)

    def test_Helix_major_tick_start_default_min_offset(self) -> None:
        helices = [
            sc.Helix(min_offset=10, max_offset=100),
            sc.Helix(max_offset=100),
            sc.Helix(major_tick_start=15),
        ]
        design = sc.Design(helices=helices, strands=[], grid=sc.square)
        self.assertEqual(10, design.helices[0].major_tick_start)
        self.assertEqual(0, design.helices[1].major_tick_start)
        self.assertEqual(15, design.helices[2].major_tick_start)

        design_json_map = design.to_json_serializable(suppress_indent=False)
        self.assertNotIn(sc.major_tick_start_key, design_json_map["helices"][0])
        self.assertNotIn(sc.major_tick_start_key, design_json_map["helices"][1])
        self.assertIn(sc.major_tick_start_key, design_json_map["helices"][2])
        self.assertEqual(15, design_json_map["helices"][2][sc.major_tick_start_key])

        # this isn't related to major_tick_start, but it failed for some reason so let's check it
        self.assertIn(sc.grid_position_key, design_json_map["helices"][0])
        self.assertIn(sc.grid_position_key, design_json_map["helices"][1])
        self.assertIn(sc.grid_position_key, design_json_map["helices"][2])
        self.assertSequenceEqual([0, 0], design_json_map["helices"][0][sc.grid_position_key])
        self.assertSequenceEqual([0, 1], design_json_map["helices"][1][sc.grid_position_key])
        self.assertSequenceEqual([0, 2], design_json_map["helices"][2][sc.grid_position_key])

        design_json_str = json.dumps(design_json_map)
        design = sc.Design.from_scadnano_json_str(design_json_str)
        self.assertEqual(10, design.helices[0].major_tick_start)
        self.assertEqual(0, design.helices[1].major_tick_start)
        self.assertEqual(15, design.helices[2].major_tick_start)

    def test_Helix_major_tick_periodic_distances(self) -> None:
        grid = sc.square
        helices = [
            sc.Helix(major_tick_start=10, max_offset=30, major_tick_distance=5),
            sc.Helix(major_tick_start=10, max_offset=30, major_tick_periodic_distances=[2, 3]),
            sc.Helix(major_tick_start=10, max_offset=30, major_ticks=[10, 20, 30]),
            sc.Helix(major_tick_start=10, max_offset=30),
            sc.Helix(max_offset=30),
        ]
        design = sc.Design(helices=helices, strands=[], grid=grid)
        self.assertEqual(10, design.helices[0].major_tick_start)

        self.assertSequenceEqual([10, 15, 20, 25, 30], design.helices[0].calculate_major_ticks(grid))
        self.assertSequenceEqual([10, 12, 15, 17, 20, 22, 25, 27, 30], design.helices[1].calculate_major_ticks(grid))
        self.assertSequenceEqual([10, 20, 30], design.helices[2].calculate_major_ticks(grid))
        self.assertSequenceEqual([10, 18, 26], design.helices[3].calculate_major_ticks(grid))
        self.assertSequenceEqual([0, 8, 16, 24], design.helices[4].calculate_major_ticks(grid))

        design_json_map = design.to_json_serializable(suppress_indent=False)

        h0 = design_json_map["helices"][0]
        self.assertNotIn(sc.major_ticks_key, h0)
        self.assertNotIn(sc.major_tick_periodic_distances_key, h0)
        self.assertIn(sc.major_tick_distance_key, h0)
        self.assertEqual(5, h0[sc.major_tick_distance_key])

        h1 = design_json_map["helices"][1]
        self.assertNotIn(sc.major_ticks_key, h1)
        self.assertIn(sc.major_tick_periodic_distances_key, h1)
        self.assertNotIn(sc.major_tick_distance_key, h1)
        self.assertSequenceEqual([2, 3], h1[sc.major_tick_periodic_distances_key])

        h2 = design_json_map["helices"][2]
        self.assertIn(sc.major_ticks_key, h2)
        self.assertNotIn(sc.major_tick_distance_key, h2)
        self.assertNotIn(sc.major_tick_periodic_distances_key, h2)
        self.assertSequenceEqual([10, 20, 30], h2[sc.major_ticks_key])

        h3 = design_json_map["helices"][3]
        self.assertNotIn(sc.major_ticks_key, h3)
        self.assertNotIn(sc.major_tick_distance_key, h3)
        self.assertNotIn(sc.major_tick_periodic_distances_key, h3)
        self.assertIn(sc.major_tick_start_key, h3)

        h4 = design_json_map["helices"][4]
        self.assertNotIn(sc.major_ticks_key, h4)
        self.assertNotIn(sc.major_tick_distance_key, h4)
        self.assertNotIn(sc.major_tick_periodic_distances_key, h4)
        self.assertNotIn(sc.major_tick_start_key, h4)

    def test_default_helices_view_order_with_nondefault_helix_idxs_in_default_order(self) -> None:
        helices = [sc.Helix(idx=1, max_offset=100), sc.Helix(idx=3, max_offset=100)]
        design = sc.Design(helices=helices, strands=[])
        self.assertListEqual([1, 3], design.helices_view_order)

        # [1, 3] is default so json should not contain key
        design_json_ser = design.to_json_serializable(suppress_indent=False)
        self.assertFalse(sc.helices_view_order_key in design_json_ser)

    def test_default_helices_view_order_with_nondefault_helix_idxs_in_nondefault_order(self) -> None:
        helices = [sc.Helix(idx=1, max_offset=100), sc.Helix(idx=3, max_offset=100)]
        design = sc.Design(helices=helices, strands=[], helices_view_order=[3, 1])
        self.assertListEqual([3, 1], design.helices_view_order)

        # [1, 3] is default so json should not contain key
        design_json_ser = design.to_json_serializable(suppress_indent=False)
        actual_view_order = design_json_ser[sc.helices_view_order_key]
        self.assertListEqual([3, 1], actual_view_order)

    def test_strand_labels(self) -> None:
        helices = [sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        strand0_expected = sc.Strand(
            [sc.Domain(0, True, 0, 10)],
            label={
                "name": "strand 0",
                "num_domains": 1,
            },
        )
        strand1_expected = sc.Strand(
            [sc.Domain(0, False, 0, 10), sc.Domain(1, True, 0, 10)],
            label={
                "name": "strand 1",
                "num_domains": 2,
            },
        )
        strands = [strand0_expected, strand1_expected]
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)
        json_str = design.to_json()
        design_from_json = sc.Design.from_scadnano_json_str(json_str)
        strand0 = design_from_json.strands[0]
        strand1 = design_from_json.strands[1]
        self.assertDictEqual(strand0_expected.label, strand0.label)
        self.assertDictEqual(strand1_expected.label, strand1.label)

    def test_strand_idt(self) -> None:
        helices = [sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        idt = sc.VendorFields(scale="25nm", purification="HPLC", plate="plate1", well="A2")
        strand0_expected = sc.Strand([sc.Domain(0, True, 0, 10)], name="strand1", vendor_fields=idt)
        strands = [strand0_expected]
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)
        json_str = design.to_json()
        design_from_json = sc.Design.from_scadnano_json_str(json_str)
        strand0 = design_from_json.strands[0]
        self.assertEqual(strand0_expected.vendor_fields, strand0.vendor_fields)
        self.assertEqual("strand1", strand0.vendor_export_name())
        self.assertEqual("25nm", strand0.vendor_fields.scale)
        self.assertEqual("HPLC", strand0.vendor_fields.purification)
        self.assertEqual("plate1", strand0.vendor_fields.plate)
        self.assertEqual("A2", strand0.vendor_fields.well)

    def test_domain_labels(self) -> None:
        helices = [sc.Helix(max_offset=100), sc.Helix(max_offset=100)]
        dom00_expected = sc.Domain(0, True, 0, 10, label="domain 00")
        dom10_expected = sc.Domain(0, False, 0, 10)
        dom11_expected = sc.Domain(1, True, 0, 10, label="domain 11")
        strand0 = sc.Strand([dom00_expected])
        strand1 = sc.Strand([dom10_expected, dom11_expected])
        strands = [strand0, strand1]
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)
        json_str = design.to_json()
        design_from_json = sc.Design.from_scadnano_json_str(json_str)
        dom00 = design_from_json.strands[0].domains[0]
        dom10 = design_from_json.strands[1].domains[0]
        dom11 = design_from_json.strands[1].domains[1]
        self.assertEqual(dom00_expected.label, dom00.label)
        self.assertIsNone(dom10.label)
        self.assertEqual(dom11_expected.label, dom11.label)

    def test_nondefault_geometry(self) -> None:
        geometry_expected = sc.Geometry(
            rise_per_base_pair=10.0, helix_radius=4.0, bases_per_turn=11.0, minor_groove_angle=10.0, inter_helix_gap=5.0
        )
        design = sc.Design(helices=[], strands=[], geometry=geometry_expected)
        json_str = design.to_json()
        design_from_json = sc.Design.from_scadnano_json_str(json_str)
        geometry_actual = design_from_json.geometry
        self.assertAlmostEqual(geometry_expected.rise_per_base_pair, geometry_actual.rise_per_base_pair)
        self.assertAlmostEqual(geometry_expected.helix_radius, geometry_actual.helix_radius)
        self.assertAlmostEqual(geometry_expected.bases_per_turn, geometry_actual.bases_per_turn)
        self.assertAlmostEqual(geometry_expected.minor_groove_angle, geometry_actual.minor_groove_angle)
        self.assertAlmostEqual(geometry_expected.inter_helix_gap, geometry_actual.inter_helix_gap)

    def test_nondefault_geometry_some_default(self) -> None:
        geometry_expected = sc.Geometry(rise_per_base_pair=10.0, minor_groove_angle=10.0, inter_helix_gap=5.0)
        design = sc.Design(helices=[], strands=[], geometry=geometry_expected)
        json_str = design.to_json()
        design_from_json = sc.Design.from_scadnano_json_str(json_str)
        geometry_actual = design_from_json.geometry
        self.assertAlmostEqual(geometry_expected.rise_per_base_pair, geometry_actual.rise_per_base_pair)
        self.assertAlmostEqual(geometry_expected.helix_radius, geometry_actual.helix_radius)
        self.assertAlmostEqual(geometry_expected.bases_per_turn, geometry_actual.bases_per_turn)
        self.assertAlmostEqual(geometry_expected.minor_groove_angle, geometry_actual.minor_groove_angle)
        self.assertAlmostEqual(geometry_expected.inter_helix_gap, geometry_actual.inter_helix_gap)

    def test_lack_of_NoIndent_on_helix_if_position_or_major_ticks_present(self) -> None:
        helices = [sc.Helix(position=sc.Position3D(0, 0, 0))]
        strands = []
        design = sc.Design(helices=helices, strands=strands)
        json_map = design.to_json_serializable(suppress_indent=True)
        helix_json = json_map[sc.helices_key][0]
        self.assertTrue(isinstance(helix_json, sc.NoIndent))
        # self.assertTrue(isinstance(helix_json[sc.position_key], sc.NoIndent))

    def test_NoIndent_on_helix_without_position_or_major_ticks_present(self) -> None:
        helices = [sc.Helix()]
        strands = []
        # will only be NoIndent if we don't have a Helix.position field, so make sure one isn't created
        # by choosing a grid
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)
        json_map = design.to_json_serializable(suppress_indent=True)
        helix_json = json_map[sc.helices_key][0]
        self.assertTrue(isinstance(helix_json, sc.NoIndent))

    def test_error_when_grid_missing(self) -> None:
        json_str = """
        { 
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("grid" in msg)

    def test_error_when_domain_helix_missing(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("helix" in msg)

    def test_error_when_domain_forward_and_right_missing(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("forward" in msg)
        self.assertTrue("right" in msg)

    def test_error_when_domain_start_missing(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "forward": true, "end": 32} ]
            } 
          ] 
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("start" in msg)

    def test_error_when_domain_end_missing(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "forward": true, "start": 0 } ]
            } 
          ] 
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("end" in msg)

    def test_error_when_strands_missing(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}]
        }
        """
        with self.assertRaises(sc.IllegalDesignError) as ex:
            sc.Design.from_scadnano_json_str(json_str)
        msg = ex.exception.args[0]
        self.assertTrue("strands" in msg)

    def test_legacy_right_key(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "right": true, "start": 0, "end": 5 } ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(True, d.strands[0].domains[0].forward)

    def test_legacy_dna_sequence_key(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "dna_sequence": "ACGTA",
              "domains": [ {"helix": 0, "right": true, "start": 0, "end": 5 } ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual("ACGTA", d.strands[0].dna_sequence)

    def test_legacy_substrands_key(self) -> None:
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "substrands": [ {"helix": 0, "forward": true, "start": 0, "end": 5 } ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(0, d.strands[0].domains[0].helix)
        self.assertEqual(True, d.strands[0].domains[0].forward)
        self.assertEqual(0, d.strands[0].domains[0].start)
        self.assertEqual(5, d.strands[0].domains[0].end)

    def test_color_specified_with_integer(self) -> None:
        # addresses https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/58
        # 0066cc hex is 26316 decimal
        json_str = """
        { 
          "grid": "square",
          "helices": [{"grid_position": [0,0]}],
          "strands": [ 
            { 
              "color": 26316, 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        expected_color_hex = "#0066cc"
        actual_color_hex = d.strands[0].color.to_json_serializable(False)
        self.assertEqual(expected_color_hex, actual_color_hex)

    def test_single_helix_group_and_helices_specify_pitch_and_yaw(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "pitch": 4,
              "roll": 5,
              "yaw": 6
            },
            {
              "group": "north",
              "position": {"x": 3, "y": 2, "z": 3},
              "roll": 15
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "pitch": 21,
              "yaw": 13,
              "grid": "none"
            }
          },
          "strands": [ 
            { 
              "color": "#0066cc", 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        helix0 = d.helices[0]
        helix1 = d.helices[1]
        self.assertEqual(sc.Position3D(1, 2, 3), helix0.position)
        self.assertEqual(5, helix0.roll)
        # Helix 0 should have been moved to a new helix group
        pitch_25_yaw_19_group_name = "pitch_25_yaw_19"
        pitch_25_yaw_19_group = d.groups[pitch_25_yaw_19_group_name]
        self.assertEqual(25, pitch_25_yaw_19_group.pitch)
        self.assertEqual(19, pitch_25_yaw_19_group.yaw)
        self.assertEqual(pitch_25_yaw_19_group_name, helix0.group)
        self.assertEqual(sc.Position3D(3, 2, 3), helix1.position)
        self.assertEqual(15, helix1.roll)
        self.assertEqual("north", helix1.group)
        self.assertEqual(2, len(d.groups))

    def test_only_individual_helices_specify_pitch_and_yaw(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "pitch": 25,
              "yaw": 19,
              "roll": 5
            },
            {
              "group": "north",
              "position": {"x": 3, "y": 2, "z": 3},
              "pitch": 21,
              "yaw": 13,
              "roll": 15
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "grid": "none"
            }
          },
          "strands": [ 
            { 
              "color": "#0066cc", 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        helix0 = d.helices[0]
        helix1 = d.helices[1]

        # Helix 0 should have been moved to a new helix group
        pitch_25_yaw_19_group_name = "pitch_25.0_yaw_19.0"
        pitch_25_yaw_19_group = d.groups[pitch_25_yaw_19_group_name]
        self.assertEqual(sc.Position3D(1, 2, 3), helix0.position)
        self.assertEqual(25, pitch_25_yaw_19_group.pitch)
        self.assertEqual(19, pitch_25_yaw_19_group.yaw)
        self.assertEqual(5, helix0.roll)
        self.assertEqual(pitch_25_yaw_19_group_name, helix0.group)

        # Helix 1 should have been moved to a new helix group
        pitch_21_yaw_13_group_name = "pitch_21.0_yaw_13.0"
        pitch_21_yaw_13_group = d.groups[pitch_21_yaw_13_group_name]
        self.assertEqual(sc.Position3D(3, 2, 3), helix1.position)
        self.assertEqual(21, pitch_21_yaw_13_group.pitch)
        self.assertEqual(13, pitch_21_yaw_13_group.yaw)
        self.assertEqual(15, helix1.roll)
        self.assertEqual(pitch_21_yaw_13_group_name, helix1.group)

        self.assertEqual(3, len(d.groups))

    def test_only_helix_groups_specify_pitch_and_yaw(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "roll": 5
            },
            {
              "group": "south",
              "position": {"x": 3, "y": 2, "z": 3},
              "roll": 15
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "pitch": 21,
              "yaw": 13,
              "grid": "none"
            },
            "south": {
              "position": {"x": 0, "y": -400, "z": 0},
              "pitch": 23,
              "yaw": 98,
              "grid": "none"
            }
          },
          "strands": [
            {
              "color": "#0066cc",
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            }
          ]
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        helix0 = d.helices[0]
        helix1 = d.helices[1]

        north_str = "north"
        south_str = "south"
        north_group = d.groups[north_str]
        south_group = d.groups[south_str]
        self.assertEqual(2, len(d.groups))

        self.assertEqual(sc.Position3D(1, 2, 3), helix0.position)
        self.assertEqual(5, helix0.roll)
        self.assertEqual(21, north_group.pitch)
        self.assertEqual(13, north_group.yaw)
        self.assertEqual(north_str, helix0.group)

        self.assertEqual(sc.Position3D(3, 2, 3), helix1.position)
        self.assertEqual(15, helix1.roll)
        self.assertEqual(23, south_group.pitch)
        self.assertEqual(98, south_group.yaw)
        self.assertEqual(south_str, helix1.group)

    def test_both_helix_groups_and_helices_do_not_specify_pitch_nor_yaw(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "roll": 5
            },
            {
              "group": "south",
              "position": {"x": 3, "y": 2, "z": 3},
              "roll": 15
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "grid": "none"
            },
            "south": {
              "position": {"x": 0, "y": -400, "z": 0},
              "grid": "none"
            }
          },
          "strands": [
            {
              "color": "#0066cc",
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            }
          ]
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        helix0 = d.helices[0]
        helix1 = d.helices[1]

        north_str = "north"
        south_str = "south"
        north_group = d.groups[north_str]
        south_group = d.groups[south_str]
        self.assertEqual(2, len(d.groups))

        self.assertEqual(sc.Position3D(1, 2, 3), helix0.position)
        self.assertEqual(5, helix0.roll)
        self.assertEqual(0, north_group.pitch)
        self.assertEqual(0, north_group.yaw)
        self.assertEqual(north_str, helix0.group)

        self.assertEqual(sc.Position3D(3, 2, 3), helix1.position)
        self.assertEqual(15, helix1.roll)
        self.assertEqual(0, south_group.pitch)
        self.assertEqual(0, south_group.yaw)
        self.assertEqual(south_str, helix1.group)

    def test_multiple_helix_groups_helices_specify_pitch_and_yaw(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "pitch": 4,
              "roll": 5,
              "yaw": 6            },
            {
              "group": "south",
              "position": {"x": 3, "y": 2, "z": 3},
              "roll": 15
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "pitch": 21,
              "yaw": 13,
              "grid": "none"
            },
            "south": {
              "position": {"x": 0, "y": -400, "z": 0},
              "pitch": 23,
              "yaw": 98,
              "grid": "none"
            }
          },
          "strands": [
            {
              "color": "#0066cc",
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            }
          ]
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        helix0 = d.helices[0]
        helix1 = d.helices[1]

        north_str = "north"
        south_str = "south"
        north_group = d.groups[north_str]
        south_group = d.groups[south_str]
        self.assertEqual(2, len(d.groups))

        self.assertEqual(sc.Position3D(1, 2, 3), helix0.position)
        self.assertEqual(5, helix0.roll)
        self.assertEqual(25, north_group.pitch)
        self.assertEqual(19, north_group.yaw)
        self.assertEqual(north_str, helix0.group)

        self.assertEqual(sc.Position3D(3, 2, 3), helix1.position)
        self.assertEqual(15, helix1.roll)
        self.assertEqual(23, south_group.pitch)
        self.assertEqual(98, south_group.yaw)
        self.assertEqual(south_str, helix1.group)

    def test_multiple_helix_groups_helices_specify_pitch_and_yaw_invalid(self) -> None:
        json_str = """
        {
          "helices": [
            {
              "group": "north",
              "position": {"x": 1, "y": 2, "z": 3},
              "pitch": 4,
              "roll": 5,
              "yaw": 6
            },
            {
              "group": "north",
              "position": {"x": 3, "y": 2, "z": 3},
              "pitch": 10,
              "roll": 5,
              "yaw": 84
            }
          ],
          "groups": {
            "north": {
              "position": {"x": 0, "y": -200, "z": 0},
              "grid": "none"
            },
            "east": {
              "position": {"x": 0, "y": 0, "z": 100},
              "pitch": 45,
              "grid": "square"
            }
          },
          "strands": [ 
            { 
              "color": "#0066cc", 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        # Should fail because multiple helices in same helix group are non-parallel
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design.from_scadnano_json_str(json_str)

    def test_position_specified_with_origin_keyword(self) -> None:
        # addresses https://github.com/UC-Davis-molecular-computing/scadnano-python-package/issues/59
        json_str = """
        { 
          "grid": "none",
          "helices": [{
            "origin": {"x": 1, "y": 2, "z": 3}, 
            "pitch": 4, 
            "roll": 5, 
            "yaw": 6 
          }],
          "strands": [ 
            { 
              "color": "#0066cc", 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ]
            } 
          ] 
        }
        """
        d = sc.Design.from_scadnano_json_str(json_str)
        expected_position = sc.Position3D(1, 2, 3)
        expected_pitch = 4
        expected_roll = 5
        expected_yaw = 6
        actual_position = d.helices[0].position
        expected_group_name = f"pitch_{expected_pitch}_yaw_{expected_yaw}"
        expected_group = d.groups[expected_group_name]
        actual_pitch = expected_group.pitch
        actual_roll = d.helices[0].roll
        actual_yaw = expected_group.yaw
        self.assertEqual(expected_position, actual_position)
        self.assertEqual(expected_pitch, actual_pitch)
        self.assertEqual(expected_roll, actual_roll)
        self.assertEqual(expected_yaw, actual_yaw)
        self.assertEqual(expected_group_name, d.helices[0].group)

    def test_json_tristan_example_issue_32(self) -> None:
        json_str = """
        { 
          "version": "0.3.0", 
          "grid": "square",
          "helices": [ 
            {"grid_position": [0, 0]}, 
            {"max_offset": 32, "grid_position": [0, 1]} 
          ], 
          "strands": [ 
            { 
              "color": "#0066cc", 
              "domains": [ {"helix": 0, "forward": true, "start": 0, "end": 32} ], 
              "is_scaffold": true 
            } 
          ] 
        }
        """
        sc.Design.from_scadnano_json_str(json_str)

    def test_to_json__hairpin(self) -> None:
        """
        01234
        AAACC    # helix 0 going forward
             \
              T  # loopout
              G  # loopout
              C  # loopout
              A  # loopout
              C  # loopout
             /
        TTTGG    # helix 0 going reverse
        """
        ss_f = sc.Domain(helix=0, forward=True, start=0, end=5)
        loop = sc.Loopout(length=5)
        ss_r = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_forward = sc.Strand([ss_f, loop, ss_r])
        design = sc.Design(strands=[strand_forward], grid=sc.square)
        design.assign_dna(strand_forward, "AAACC TGCAC")
        design.to_json()
        # should be no error getting here

    def test_to_json__roll(self) -> None:
        helix = sc.Helix(roll=90)
        ss_f = sc.Domain(helix=0, forward=True, start=0, end=5)
        ss_r = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_f = sc.Strand([ss_f])
        strand_r = sc.Strand([ss_r])
        design = sc.Design(helices=[helix], strands=[strand_f, strand_r], grid=sc.square)
        design.to_json()
        # should be no error getting here

    def test_from_json_extension_design(self) -> None:
        json_str = """
        {
          "version": "0.17.3",
          "grid": "square",
          "helices": [
            {"grid_position": [0, 0], "max_offset": 100}
          ],
          "strands": [
            {
              "domains": [
                  {"helix": 0, "forward": true, "start": 0, "end": 10},
                  {"extension_num_bases": 5, "display_length": 1.4, "display_angle": 50.0}
                ],
              "is_scaffold": true
            }
          ]
        }
        """
        design = sc.Design.from_scadnano_json_str(json_str)
        self.assertEqual(sc.Extension(5, display_length=1.4, display_angle=50.0), design.strands[0].domains[1])

    def test_to_json_extension_design__extension(self) -> None:
        # Setup
        design = sc.Design(helices=[sc.Helix(max_offset=100)], strands=[], grid=sc.square)
        design.draw_strand(0, 0).to(10).extension_3p(5)

        # Action
        result = design.to_json()

        # Verify
        document = json.loads(result)
        self.assertEqual(2, len(document["strands"][0]["domains"]))
        self.assertIn(sc.extension_key, document["strands"][0]["domains"][1])
        self.assertEqual(5, document["strands"][0]["domains"][1][sc.extension_key])


class TestIllegalStructuresPrevented(unittest.TestCase):
    # def test_to_json__error_if_DNAOrigamiDesign_no_scaffold(self) -> None:
    #     # we are allowed to delay assigning a scaffold to a DNAOrigamiDesign,
    #     # but to_json should fail
    #     st_l = sc.Strand([
    #         sc.Substrand(1, True, 0, 8, insertions=[(4, 2)]),
    #         sc.Substrand(0, False, 0, 8, deletions=[3]),
    #     ])
    #     st_r = sc.Strand([
    #         sc.Substrand(0, False, 8, 16),
    #         sc.Substrand(1, True, 8, 16),
    #     ])
    #     scaf = sc.Strand([
    #         sc.Substrand(1, False, 0, 8, insertions=[(4, 2)]),
    #         sc.Substrand(0, True, 0, 16, deletions=[3]),
    #         sc.Loopout(3),
    #         sc.Substrand(1, False, 8, 16, deletions=[]),
    #     ])
    #     design_pre_json = sc.DNAOrigamiDesign(strands=[st_l, st_r, scaf], grid=sc.square)
    #
    #     with self.assertRaises(sc.IllegalDesignError):
    #         design_pre_json.to_json()

    def test_domains_not_none_in_Strand_constructor(self) -> None:
        with self.assertRaises(sc.IllegalDesignError):
            sc.Strand(domains=None)  # type: ignore
        with self.assertRaises(sc.IllegalDesignError):
            sc.Strand(domains=[None])  # type: ignore

    def test_strands_not_specified_in_Design_constructor(self) -> None:
        design = sc.Design(helices=[])
        self.assertEqual(0, len(design.helices))
        self.assertEqual(0, len(design.strands))

    def test_helices_not_specified_in_Design_constructor(self) -> None:
        design = sc.Design(strands=[])
        self.assertEqual(0, len(design.helices))
        self.assertEqual(0, len(design.strands))

    def test_strands_and_helices_not_specified_in_Design_constructor(self) -> None:
        design = sc.Design()
        self.assertEqual(0, len(design.helices))
        self.assertEqual(0, len(design.strands))

    def test_consecutive_domains_loopout(self) -> None:
        ss1 = sc.Domain(0, True, 0, 3)
        ss2 = sc.Loopout(4)
        ss3 = sc.Loopout(4)
        with self.assertRaises(sc.IllegalDesignError):
            sc.Strand([ss1, ss2, ss3])

        # XXX: we used to allow Strands to violate the loopout rules and caught it only at the design level
        # now the Strand constructor checks, so that means we can't set up a bad Strand for the Design check
        # strand = sc.Strand([ss1, ss2])
        # strand.domains.append(ss3)
        # helices = [sc.Helix(max_offset=10)]
        # with self.assertRaises(sc.IllegalDesignError):
        #     sc.Design(helices=helices, strands=[strand], grid=sc.square)

    def test_singleton_loopout(self) -> None:
        loopout = sc.Loopout(4)
        with self.assertRaises(sc.StrandError):
            sc.Strand([loopout])

        # XXX: we used to allow Strands to violate the loopout rules and caught it only at the design level
        # now the Strand constructor checks, so that means we can't set up a bad Strand for the Design check
        # strand = sc.Strand([])
        # strand.domains.append(loopout)
        # helices = [sc.Helix(max_offset=10)]
        # with self.assertRaises(sc.StrandError):
        #     sc.Design(helices=helices, strands=[strand], grid=sc.square)

    def test_strand_offset_beyond_maxbases(self) -> None:
        helices = [sc.Helix(max_offset=10)]
        ss1 = sc.Domain(0, True, 0, 20)
        strands = [sc.Strand([ss1])]
        with self.assertRaises(sc.StrandError):
            sc.Design(helices=helices, strands=strands)

    def test_assign_dna__conflicting_sequences_directly_assigned(self) -> None:
        ss_right = sc.Domain(0, True, 0, 5)
        ss_left = sc.Domain(0, False, 0, 5)
        strand_right = sc.Strand([ss_right])
        strand_left = sc.Strand([ss_left])
        design = sc.Design(strands=[strand_left, strand_right])
        design.assign_dna(strand_right, "ACGTT")
        with self.assertRaises(sc.IllegalDesignError):
            design.assign_dna(strand_right, "TTTTT")

    def test_assign_dna__conflicting_sequences_indirectly_assigned(self) -> None:
        ss_right = sc.Domain(0, True, 0, 5)
        ss_left = sc.Domain(0, False, 0, 5)
        strand_right = sc.Strand([ss_right])
        strand_left = sc.Strand([ss_left])
        design = sc.Design(strands=[strand_left, strand_right])
        design.assign_dna(strand_right, "ACGTT")
        with self.assertRaises(sc.IllegalDesignError):
            design.assign_dna(strand_left, "GGGGG")

    def test_overlapping_caught_in_strange_counterexample(self) -> None:
        # found this counterexample as a simplified version of something caught in practice
        s1_left_ss0 = sc.Domain(0, False, 0, 5)
        s1_ss1 = sc.Domain(0, True, 0, 15)
        s1_right_ss0 = sc.Domain(0, False, 5, 15)
        s1 = sc.Strand([s1_left_ss0, s1_ss1, s1_right_ss0])

        s2_ss1 = sc.Domain(0, True, 10, 20)
        s2_ss0 = sc.Domain(0, False, 10, 20)
        s2 = sc.Strand([s2_ss1, s2_ss0])

        strands = [s1, s2]

        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(strands=strands, grid=sc.square)

    def test_major_tick_outside_range(self) -> None:
        with self.assertRaises(sc.IllegalDesignError):
            sc.Helix(max_offset=9, major_ticks=[2, 5, 10])

    def test_major_tick_just_inside_range(self) -> None:
        sc.Helix(max_offset=9, major_ticks=[0, 5, 9])

    def test_two_illegally_overlapping_strands(self) -> None:
        ss_bot = sc.Domain(helix=0, forward=False, start=0, end=9)
        ss_top = sc.Domain(helix=0, forward=False, start=0, end=9)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top = sc.Strand(domains=[ss_top])
        strands = [strand_bot, strand_top]
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(grid=sc.square, strands=strands)

    def test_two_nonconsecutive_illegally_overlapping_strands(self) -> None:
        ss_top1 = sc.Domain(helix=0, forward=False, start=0, end=5)
        ss_bot = sc.Domain(helix=0, forward=True, start=2, end=9)
        ss_top2 = sc.Domain(helix=0, forward=False, start=4, end=8)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top1 = sc.Strand(domains=[ss_top1])
        strand_top2 = sc.Strand(domains=[ss_top2])
        strands = [strand_bot, strand_top1, strand_top2]
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(grid=sc.square, strands=strands)

    def test_four_legally_leapfrogging_strands(self) -> None:
        ss_top1 = sc.Domain(helix=0, forward=False, start=0, end=20)
        ss_bot1 = sc.Domain(helix=0, forward=True, start=10, end=30)
        ss_top2 = sc.Domain(helix=0, forward=False, start=20, end=40)
        ss_bot2 = sc.Domain(helix=0, forward=True, start=30, end=50)
        strand_bot1 = sc.Strand(domains=[ss_bot1])
        strand_bot2 = sc.Strand(domains=[ss_bot2])
        strand_top1 = sc.Strand(domains=[ss_top1])
        strand_top2 = sc.Strand(domains=[ss_top2])
        strands = [strand_bot1, strand_bot2, strand_top1, strand_top2]
        sc.Design(grid=sc.square, strands=strands)

    def test_strand_references_nonexistent_helix(self) -> None:
        h1 = sc.Helix(max_offset=9)
        h2 = sc.Helix(max_offset=9)
        ss_bot = sc.Domain(helix=2, forward=False, start=0, end=9)
        ss_top = sc.Domain(helix=3, forward=False, start=0, end=9)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top = sc.Strand(domains=[ss_top])
        strands = [strand_bot, strand_top]
        with self.assertRaises(sc.IllegalDesignError):
            sc.Design(grid=sc.square, helices=[h1, h2], strands=strands)


class TestInsertRemoveDomains(unittest.TestCase):
    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=100) for _ in range(4)]
        self.design = sc.Design(helices=helices, strands=[])
        self.design.draw_strand(0, 0).to(3).cross(1).to(0).cross(2).to(3).with_sequence("ACA TCT GTG")
        self.strand = self.design.strands[0]

    def test_3_helix_before_design(self) -> None:
        expected_strand_before = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(1, False, 0, 3),
                sc.Domain(2, True, 0, 3),
            ],
            dna_sequence="ACA TCT GTG".replace(" ", ""),
        )
        self.assertEqual(expected_strand_before, self.strand)

    def test_insert_domain_with_sequence(self) -> None:
        helices = [sc.Helix(max_offset=100) for _ in range(4)]
        design = sc.Design(helices=helices, strands=[])
        design.draw_strand(0, 0).to(3).cross(1).to(0).cross(3).to(3).with_sequence("ACA TCT GTG")
        strand = design.strands[0]

        expected_strand_before = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(1, False, 0, 3),
                sc.Domain(3, True, 0, 3),
            ],
            dna_sequence="ACA TCT GTG".replace(" ", ""),
        )
        self.assertEqual(expected_strand_before, design.strands[0])

        domain = sc.Domain(2, True, 0, 3)
        design.insert_domain(strand, 2, domain)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(1, False, 0, 3),
                sc.Domain(2, True, 0, 3),
                sc.Domain(3, True, 0, 3),
            ],
            dna_sequence="ACA TCT ??? GTG".replace(" ", ""),
        )
        self.assertEqual(expected_strand, design.strands[0])

    def test_append_domain_with_sequence(self) -> None:
        domain = sc.Domain(3, False, 0, 3)
        self.design.append_domain(self.strand, domain)
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(1, False, 0, 3),
                sc.Domain(2, True, 0, 3),
                sc.Domain(3, False, 0, 3),
            ],
            dna_sequence="ACA TCT GTG ???".replace(" ", ""),
        )
        self.assertEqual(expected_strand, self.strand)

    def test_remove_first_domain_with_sequence(self) -> None:
        self.design.remove_domain(self.strand, self.strand.domains[0])
        expected_strand = sc.Strand(
            [
                sc.Domain(1, False, 0, 3),
                sc.Domain(2, True, 0, 3),
            ],
            dna_sequence="    TCT GTG".replace(" ", ""),
        )
        self.assertEqual(expected_strand, self.strand)

    def test_remove_middle_domain_with_sequence(self) -> None:
        self.design.remove_domain(self.strand, self.strand.domains[1])
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(2, True, 0, 3),
            ],
            dna_sequence="ACA     GTG".replace(" ", ""),
        )
        self.assertEqual(expected_strand, self.strand)

    def test_remove_last_domain_with_sequence(self) -> None:
        self.design.remove_domain(self.strand, self.strand.domains[2])
        expected_strand = sc.Strand(
            [
                sc.Domain(0, True, 0, 3),
                sc.Domain(1, False, 0, 3),
            ],
            dna_sequence="ACA TCT".replace(" ", ""),
        )
        self.assertEqual(expected_strand, self.strand)


class TestLabels(unittest.TestCase):
    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=100) for _ in range(10)]
        self.design = sc.Design(helices=helices, strands=[], grid=sc.square)

    def test_with_label__str(self) -> None:
        label = "abc"
        self.design.draw_strand(0, 0).to(5).cross(1).to(0).with_label(label)
        actual_strand = self.design.strands[0]
        expected_strand = sc.Strand(
            domains=[
                sc.Domain(0, True, 0, 5),
                sc.Domain(0, False, 0, 5),
            ],
            label=label,
        )

        self.assertEqual(expected_strand.label, actual_strand.label)

    def test_with_label__dict(self) -> None:
        label = {"name": "abc", "type": 3}
        self.design.draw_strand(0, 0).to(5).cross(1).to(0).with_label(label)
        actual_strand = self.design.strands[0]
        expected_strand = sc.Strand(
            domains=[
                sc.Domain(0, True, 0, 5),
                sc.Domain(0, False, 0, 5),
            ],
            label=label,
        )

        self.assertDictEqual(expected_strand.label, actual_strand.label)

    def test_with_domain_label(self) -> None:
        label0: Union[str, Dict[str, Any]] = "abc"
        label1: Union[str, Dict[str, Any]] = {"name": "abc", "type": 3}
        self.design.draw_strand(0, 0).to(5).with_domain_label(label0).cross(1).to(0).with_domain_label(label1)
        actual_strand = self.design.strands[0]
        expected_strand = sc.Strand(
            domains=[
                sc.Domain(0, True, 0, 5, label=label0),
                sc.Domain(0, False, 0, 5, label=label1),
            ]
        )

        self.assertEqual(expected_strand.domains[0].label, actual_strand.domains[0].label)
        self.assertDictEqual(expected_strand.domains[1].label, actual_strand.domains[1].label)

    def test_with_domain_label__and__with_label(self) -> None:
        strand_label = "xyz"
        label0: Union[str, Dict[str, Any]] = "abc"
        label1: Union[str, Dict[str, Any]] = {"name": "abc", "type": 3}
        self.design.draw_strand(0, 0).to(5).with_domain_label(label0).cross(1).to(0).with_domain_label(
            label1
        ).with_label(strand_label)
        actual_strand = self.design.strands[0]
        expected_strand = sc.Strand(
            domains=[
                sc.Domain(0, True, 0, 5, label=label0),
                sc.Domain(0, False, 0, 5, label=label1),
            ],
            label=strand_label,
        )

        self.assertEqual(expected_strand.label, actual_strand.label)
        self.assertEqual(expected_strand.domains[0].label, actual_strand.domains[0].label)
        self.assertDictEqual(expected_strand.domains[1].label, actual_strand.domains[1].label)


def set_colors_black(*strands) -> None:
    for strand in strands:
        strand.set_color(sc.Color(r=0, g=0, b=0))


class TestCircularStrandsLegalMods(unittest.TestCase):
    """
    Tests that circular strands cannot have 5' or 3' mods.
    """

    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=10) for _ in range(2)]
        self.design = sc.Design(helices=helices, strands=[])
        self.design.draw_strand(0, 0).move(10).cross(1).move(-10)
        self.strand = self.design.strands[0]
        r"""
        0  [--------\
                    |
        1  <--------/
        """

    def test_can_add_internal_mod_to_circular_strand(self) -> None:
        self.strand.set_circular()
        self.assertTrue(self.strand.circular)
        self.strand.set_modification_internal(2, mod.biotin_int)
        self.assertEqual(1, len(self.strand.modifications_int))

    def test_cannot_make_strand_circular_if_5p_mod(self) -> None:
        self.strand.set_modification_5p(mod.biotin_5p)
        with self.assertRaises(sc.StrandError):
            self.strand.set_circular(True)

    def test_cannot_make_strand_circular_if_3p_mod(self) -> None:
        self.strand.set_modification_3p(mod.biotin_3p)
        with self.assertRaises(sc.StrandError):
            self.strand.set_circular(True)

    def test_add_5p_mod_to_circular_strand(self) -> None:
        self.strand.set_circular(True)
        with self.assertRaises(sc.StrandError):
            self.strand.set_modification_5p(mod.biotin_5p)

    def test_add_3p_mod_to_circular_strand(self) -> None:
        self.strand.set_circular(True)
        with self.assertRaises(sc.StrandError):
            self.strand.set_modification_3p(mod.biotin_3p)


class TestCircularStrandEdits(unittest.TestCase):
    """
    Tests that circular strand edits (nicking, ligating, adding crossovers/loopouts)
    works properly with circular strands.
    """

    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=50) for _ in range(3)]
        self.design = sc.Design(helices=helices, strands=[])
        self.design.draw_strand(0, 0).move(10).cross(1).move(-10)
        self.design.draw_strand(0, 15).move(5).cross(1).move(-10).cross(0).move(5)
        self.design.draw_strand(0, 20).move(10)
        self.design.draw_strand(1, 30).move(-10)
        self.design.draw_strand(0, 30).move(10).loopout(1, 5).move(-10).cross(2).move(10).as_circular()
        self.design.draw_strand(0, 40).move(10).cross(1).move(-10).as_circular()
        self.num_strands = len(self.design.strands)
        r"""
           0          10         20         30         40
            strand 0   strand 1   strand 2   strand 4   strand 5
        0  [--------\ /--->[---\ [--------> [--------\ /--------\
                    | |        |                     ) |        |
        1  <--------/ \--------/ <--------] /--------/ \--------/
                                  strand 3  |
        2                                   \-------->cross to 5' end here
        """

    def test_add_crossover_from_linear_strand_to_itself_makes_it_circular(self) -> None:
        # add crossover to strand 0
        r"""
           0
            strand 0
        0  /--------\
           |        |
        1  \--------/
        """
        self.assertEqual(2, len(self.design.strands[0].domains))
        self.assertFalse(self.design.strands[0].circular)
        self.design.add_half_crossover(0, 1, 0, True)
        self.assertTrue(self.design.strands[0].circular)
        self.assertEqual(self.num_strands, len(self.design.strands))
        self.assertEqual(2, len(self.design.strands[0].domains))

    def test_add_nick_to_2_domain_circular_strand_makes_it_linear_nick_first_domain(self) -> None:
        r"""
           40
            strand 5
        0  /--->[---\
           |        |
        1  \--------/
        """
        self.assertTrue(self.design.strands[5].circular)

        # nick strand 5
        self.design.add_nick(0, 45, True)
        self.assertFalse(self.design.strands[5].circular)
        self.assertEqual(self.num_strands, len(self.design.strands))

        strand = self.design.strands[5]
        self.assertEqual(3, len(strand.domains))
        self.assertEqual(3, len(strand.bound_domains()))

        d0, d1, d2 = strand.bound_domains()
        self.assertEqual(0, d0.helix)
        self.assertEqual(True, d0.forward)
        self.assertEqual(45, d0.start)
        self.assertEqual(50, d0.end)

        self.assertEqual(1, d1.helix)
        self.assertEqual(False, d1.forward)
        self.assertEqual(40, d1.start)
        self.assertEqual(50, d1.end)

        self.assertEqual(0, d2.helix)
        self.assertEqual(True, d2.forward)
        self.assertEqual(40, d2.start)
        self.assertEqual(45, d2.end)

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    def test_add_nick_to_2_domain_circular_strand_makes_it_linear_nick_second_domain(self) -> None:
        # nick strand 5
        r"""
           40
            strand 5
        0  /--------\
           |        |
        1  \---]<---/
        """
        self.design.add_nick(1, 45, False)
        strand = self.design.strands[5]
        self.assertFalse(strand.circular)
        self.assertEqual(self.num_strands, len(self.design.strands))

        self.assertEqual(3, len(strand.domains))
        self.assertEqual(3, len(strand.bound_domains()))

        d0, d1, d2 = strand.bound_domains()
        self.assertEqual(1, d0.helix)
        self.assertEqual(False, d0.forward)
        self.assertEqual(40, d0.start)
        self.assertEqual(45, d0.end)

        self.assertEqual(0, d1.helix)
        self.assertEqual(True, d1.forward)
        self.assertEqual(40, d1.start)
        self.assertEqual(50, d1.end)

        self.assertEqual(1, d2.helix)
        self.assertEqual(False, d2.forward)
        self.assertEqual(45, d2.start)
        self.assertEqual(50, d2.end)

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    def test_add_nick_to_3_domain_circular_strand_makes_it_linear_nick_first_domain(self) -> None:
        # nick strand 4
        r"""
           30         40
            strand 4
        0  [--->[---\
                     ) loopout length 5
        1  /--------/
           |
        2  \-------->cross to 5' end here
        """
        self.design.add_nick(0, 35, True)
        strand = self.design.strands[4]
        self.assertFalse(strand.circular)
        self.assertEqual(self.num_strands, len(self.design.strands))

        self.assertEqual(5, len(strand.domains))
        self.assertEqual(4, len(strand.bound_domains()))

        d0, loopout, d1, d2, d3 = strand.domains
        self.assertIsInstance(loopout, sc.Loopout)

        self.assertEqual(0, d0.helix)
        self.assertEqual(True, d0.forward)
        self.assertEqual(35, d0.start)
        self.assertEqual(40, d0.end)

        self.assertEqual(1, d1.helix)
        self.assertEqual(False, d1.forward)
        self.assertEqual(30, d1.start)
        self.assertEqual(40, d1.end)

        self.assertEqual(2, d2.helix)
        self.assertEqual(True, d2.forward)
        self.assertEqual(30, d2.start)
        self.assertEqual(40, d2.end)

        self.assertEqual(0, d3.helix)
        self.assertEqual(True, d3.forward)
        self.assertEqual(30, d3.start)
        self.assertEqual(35, d3.end)

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    def test_add_nick_to_3_domain_circular_strand_makes_it_linear_nick_middle_domain(self) -> None:
        # nick strand 4
        r"""
           30         40
            strand 4
        0  [--------\
                     ) loopout length 5
        1  /---]<---/
           |
        2  \-------->cross to 5' end here
        """
        self.design.add_nick(1, 35, False)
        strand = self.design.strands[4]
        self.assertFalse(strand.circular)
        self.assertEqual(self.num_strands, len(self.design.strands))

        self.assertEqual(5, len(strand.domains))
        self.assertEqual(4, len(strand.bound_domains()))

        d0, d1, d2, loopout, d3 = strand.domains
        self.assertIsInstance(loopout, sc.Loopout)

        self.assertEqual(1, d0.helix)
        self.assertEqual(False, d0.forward)
        self.assertEqual(30, d0.start)
        self.assertEqual(35, d0.end)

        self.assertEqual(2, d1.helix)
        self.assertEqual(True, d1.forward)
        self.assertEqual(30, d1.start)
        self.assertEqual(40, d1.end)

        self.assertEqual(0, d2.helix)
        self.assertEqual(True, d2.forward)
        self.assertEqual(30, d2.start)
        self.assertEqual(40, d2.end)

        self.assertEqual(1, d3.helix)
        self.assertEqual(False, d3.forward)
        self.assertEqual(35, d3.start)
        self.assertEqual(40, d3.end)

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    def test_add_nick_to_3_domain_circular_strand_makes_it_linear_nick_last_domain(self) -> None:
        # nick strand 4
        r"""
           30         40
            strand 4
        0  [--------\
                     ) loopout length 5
        1  /--------/
           |
        2  \--->[--->cross to 5' end here
        """
        self.design.add_nick(2, 35, True)
        strand = self.design.strands[4]
        self.assertFalse(strand.circular)
        self.assertEqual(self.num_strands, len(self.design.strands))

        self.assertEqual(5, len(strand.domains))
        self.assertEqual(4, len(strand.bound_domains()))

        d0, d1, loopout, d2, d3 = strand.domains
        self.assertIsInstance(loopout, sc.Loopout)

        self.assertEqual(2, d0.helix)
        self.assertEqual(True, d0.forward)
        self.assertEqual(35, d0.start)
        self.assertEqual(40, d0.end)

        self.assertEqual(0, d1.helix)
        self.assertEqual(True, d1.forward)
        self.assertEqual(30, d1.start)
        self.assertEqual(40, d1.end)

        self.assertEqual(1, d2.helix)
        self.assertEqual(False, d2.forward)
        self.assertEqual(30, d2.start)
        self.assertEqual(40, d2.end)

        self.assertEqual(2, d3.helix)
        self.assertEqual(True, d3.forward)
        self.assertEqual(30, d3.start)
        self.assertEqual(35, d3.end)

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    def test_ligate_linear_strand_to_itself_makes_it_circular(self) -> None:
        self.assertFalse(self.design.strands[1].circular)
        self.assertEqual(3, len(self.design.strands[1].domains))

        self.design.ligate(0, 15, True)

        strand = self.design.strands[1]
        self.assertEqual(self.num_strands, len(self.design.strands))
        self.assertTrue(strand.circular)
        self.assertEqual(2, len(strand.domains))

        for domain in strand.domains:
            self.assertIs(strand, domain.strand())

    # TODO: add functionality for removing crossovers and loopouts, and test that here


class TestAddStrand(unittest.TestCase):
    def test_add_strand__with_loopout(self) -> None:
        helices = [sc.Helix(max_offset=10), sc.Helix(max_offset=10)]
        design = sc.Design(helices=helices, strands=[])

        ss1 = sc.Domain(0, True, 0, 10)
        loop = sc.Loopout(4)
        ss2 = sc.Domain(1, False, 0, 10)
        strand = sc.Strand([ss1, loop, ss2])

        design.add_strand(strand)

        self.assertEqual(1, len(design.strands))
        self.assertEqual(strand, design.strands[0])
        self.assertEqual(ss1, design.domain_at(0, 0, True))
        self.assertEqual(ss2, design.domain_at(1, 0, False))

    def test_add_strand__illegal_overlapping_domains(self) -> None:
        helices = [sc.Helix(max_offset=50), sc.Helix(max_offset=50)]
        design = sc.Design(helices=helices, strands=[], grid=sc.square)
        with self.assertRaises(sc.StrandError):
            strand = sc.Strand(
                [
                    sc.Domain(0, False, 40, 48),
                    sc.Domain(0, False, 32, 48, deletions=[44]),
                    sc.Domain(1, True, 32, 40),
                ]
            )
            design.add_strand(strand)


class TestAssignDNA(unittest.TestCase):
    def test_assign_dna__hairpin(self) -> None:
        """
        01234
        AAACC    # helix 0 going forward
             \
              T  # loopout
              G  # loopout
              C  # loopout
              A  # loopout
              C  # loopout
             /
        TTTGG    # helix 0 going reverse
        """
        ss_f = sc.Domain(helix=0, forward=True, start=0, end=5)
        loop = sc.Loopout(length=5)
        ss_r = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_forward = sc.Strand([ss_f, loop, ss_r])
        design = sc.Design(strands=[strand_forward], grid=sc.square)
        design.assign_dna(strand_forward, "AAACC TGCAC")
        self.assertEqual("AAACC TGCAC GGTTT".replace(" ", ""), strand_forward.dna_sequence)

    def test_assign_dna__from_strand_with_loopout(self) -> None:
        """
          01234
        <-TTTGG-]
        [-AAACC-    # helix 0
                \
                 T  # loopout
                 G  # loopout
                 C  # loopout
                 A  # loopout
                 C  # loopout
                /
        <-GCTTA-    # helix 1
        [-CGAAT->
        """
        ss_f = sc.Domain(helix=0, forward=True, start=0, end=5)
        loop = sc.Loopout(length=5)
        ss_r = sc.Domain(helix=1, forward=False, start=0, end=5)
        strand_multi = sc.Strand([ss_f, loop, ss_r])

        ss_single0 = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_single0 = sc.Strand([ss_single0])

        ss_single1 = sc.Domain(helix=1, forward=True, start=0, end=5)
        strand_single1 = sc.Strand([ss_single1])

        design = sc.Design(strands=[strand_multi, strand_single0, strand_single1], grid=sc.square)

        design.assign_dna(strand_multi, "AAACC TGCAC ATTCG")

        self.assertEqual("AAACC TGCAC ATTCG".replace(" ", ""), strand_multi.dna_sequence)
        self.assertEqual("GGTTT".replace(" ", ""), strand_single0.dna_sequence)
        self.assertEqual("CGAAT".replace(" ", ""), strand_single1.dna_sequence)

    def test_assign_dna__to_strand_with_loopout(self) -> None:
        """
          01234
        <-TTTGG-]
        [-AAACC-    # helix 0
                \
                 ?  # loopout
                 ?  # loopout
                 ?  # loopout
                 ?  # loopout
                 ?  # loopout
                /
        <-GCTTA-    # helix 1
        [-CGAAT->
        """
        ss_f = sc.Domain(helix=0, forward=True, start=0, end=5)
        loop = sc.Loopout(length=5)
        ss_r = sc.Domain(helix=1, forward=False, start=0, end=5)
        strand_multi = sc.Strand([ss_f, loop, ss_r])

        ss_single0 = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_single0 = sc.Strand([ss_single0])

        ss_single1 = sc.Domain(helix=1, forward=True, start=0, end=5)
        strand_single1 = sc.Strand([ss_single1])

        design = sc.Design(strands=[strand_multi, strand_single0, strand_single1], grid=sc.square)

        design.assign_dna(strand_single0, "GGTTT")

        self.assertEqual("AAACC ????? ?????".replace(" ", ""), strand_multi.dna_sequence)
        self.assertEqual("GGTTT".replace(" ", ""), strand_single0.dna_sequence)

        design.assign_dna(strand_single1, "CGAAT")

        self.assertEqual("AAACC ????? ATTCG".replace(" ", ""), strand_multi.dna_sequence)
        self.assertEqual("GGTTT".replace(" ", ""), strand_single0.dna_sequence)
        self.assertEqual("CGAAT".replace(" ", ""), strand_single1.dna_sequence)

    def test_assign_dna__assign_from_strand_multi_other_single(self) -> None:
        """
          01234567
        <-TTTG----GACA-]
        +-AAAC->[-CTGT-+   # helix 0
        |              |
        +-GCTT----AGTA-+   # helix 1
        """
        ss_f_left = sc.Domain(helix=0, forward=True, start=0, end=4)
        ss_f_right = sc.Domain(helix=0, forward=True, start=4, end=8)
        ss_h1 = sc.Domain(helix=1, forward=False, start=0, end=8)
        strand_multi = sc.Strand([ss_f_right, ss_h1, ss_f_left])

        ss_single = sc.Domain(helix=0, forward=False, start=0, end=8)
        strand_single = sc.Strand([ss_single])

        design = sc.Design(strands=[strand_multi, strand_single], grid=sc.square)

        design.assign_dna(strand_multi, "CTGT ATGA TTCG AAAC")

        self.assertEqual("CTGT ATGA TTCG AAAC".replace(" ", ""), strand_multi.dna_sequence)
        self.assertEqual("ACAG GTTT".replace(" ", ""), strand_single.dna_sequence)

    def test_assign_dna__assign_to_strand_multi_other_single(self) -> None:
        """
          01234567
        <-TTTG----GACA-]
        +-AAAC->[-CTGT-+   # helix 0
        |              |
        +-????----????-+   # helix 1
        """
        ss_f_left = sc.Domain(helix=0, forward=True, start=0, end=4)
        ss_f_right = sc.Domain(helix=0, forward=True, start=4, end=8)
        ss_h1 = sc.Domain(helix=1, forward=False, start=0, end=8)
        strand_multi = sc.Strand([ss_f_right, ss_h1, ss_f_left])

        ss_single = sc.Domain(helix=0, forward=False, start=0, end=8)
        strand_single = sc.Strand([ss_single])

        design = sc.Design(strands=[strand_multi, strand_single], grid=sc.square)

        design.assign_dna(strand_single, "ACAG GTTT")

        self.assertEqual("CTGT ???? ???? AAAC".replace(" ", ""), strand_multi.dna_sequence)
        self.assertEqual("ACAG GTTT".replace(" ", ""), strand_single.dna_sequence)

    def test_assign_dna__other_strand_fully_defined_already(self) -> None:
        """
        01234567
        [------>
        CAAAGTCG
        GTTT
        <--]
        """
        ss_r = sc.Domain(helix=0, forward=True, start=0, end=8)
        ss_l = sc.Domain(helix=0, forward=False, start=0, end=4)
        strand_r = sc.Strand(domains=[ss_r])
        strand_l = sc.Strand(domains=[ss_l])
        design = sc.Design(grid=sc.square, strands=[strand_r, strand_l])
        design.assign_dna(strand_r, "CAAAGTCG")
        design.assign_dna(strand_l, "TTTG")
        # should not have an error by this point

    def test_assign_dna__other_strand_fully_defined_already_and_other_extends_beyond(self) -> None:
        """
        01234567
        [------>
        CAAAGTCG
          TTCA
          <--]
        """
        ss_r = sc.Domain(helix=0, forward=True, start=0, end=8)
        ss_l = sc.Domain(helix=0, forward=False, start=2, end=6)
        strand_r = sc.Strand(domains=[ss_r])
        strand_l = sc.Strand(domains=[ss_l])
        design = sc.Design(grid=sc.square, strands=[strand_r, strand_l])
        design.assign_dna(strand_r, "CAAAGTCG")
        design.assign_dna(strand_l, "ACTT")
        # should not have an error by this point

    def test_assign_dna__other_strand_fully_defined_already_and_self_extends_beyond(self) -> None:
        """
        01234567
        [------>
        CAAAGTCG
          TTCA
          <--]
        """
        ss_r = sc.Domain(helix=0, forward=True, start=0, end=8)
        ss_l = sc.Domain(helix=0, forward=False, start=2, end=6)
        strand_r = sc.Strand(domains=[ss_r])
        strand_l = sc.Strand(domains=[ss_l])
        design = sc.Design(grid=sc.square, strands=[strand_r, strand_l])
        design.assign_dna(strand_l, "ACTT")
        design.assign_dna(strand_r, "CAAAGTCG")
        # should not have an error by this point

    def test_assign_dna__two_equal_length_strands_on_one_helix(self) -> None:
        """
        01234
        <---]
        CAAAA
        GTTTT
        [--->
        """
        ss_r = sc.Domain(helix=0, forward=True, start=0, end=5)
        ss_l = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_r = sc.Strand(domains=[ss_r])
        strand_l = sc.Strand(domains=[ss_l])
        design = sc.Design(grid=sc.square, strands=[strand_r, strand_l])
        design.assign_dna(strand_l, "AAAAC")
        self.assertEqual("GTTTT", strand_r.dna_sequence)

    def test_assign_dna__assign_seq_with_wildcards(self) -> None:
        """
        01234
        <---]
        C??AA
        G??TT
        [--->
        """
        ss_bot = sc.Domain(helix=0, forward=True, start=0, end=5)
        ss_top = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top = sc.Strand(domains=[ss_top])
        strands = [strand_bot, strand_top]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_top, "AA??C")
        self.assertEqual("G??TT", strand_bot.dna_sequence)

    def test_assign_dna__one_strand_assigned_by_complement_from_two_other_strands(self) -> None:
        """
          0123     4567
        <-AAAC-] <-GGGA-]
        [-TTTG-----CCCT->
        """
        ss_top_left = sc.Domain(0, False, 0, 4)
        ss_top_right = sc.Domain(0, False, 4, 8)
        ss_bot = sc.Domain(0, True, 0, 8)
        st_top_left = sc.Strand([ss_top_left])
        st_top_right = sc.Strand([ss_top_right])
        st_bot = sc.Strand([ss_bot])
        design = sc.Design(strands=[st_bot, st_top_left, st_top_right], grid=sc.square)
        design.assign_dna(st_top_left, "CAAA")
        self.assertEqual("TTTG????", st_bot.dna_sequence)
        design.assign_dna(st_top_right, "AGGG")
        self.assertEqual("TTTGCCCT", st_bot.dna_sequence)

    def test_assign_dna__adapter_assigned_from_scaffold_and_tiles(self) -> None:
        """
        XXX: it appears the behavior this tests (which the other tests miss) is assigning DNA to
        tile0 first, then to tile1, and adap is connected to each of them on different helices.
        This means that when tile1 is assigned, we need to ensure when assigning to adap that we
        keep the old information and don't discard it by simply padding the shorter portion of it on
        helix 1 with ?'s, but remember the old DNA sequence.

               01 2345     6789  01
        adap    [-TTTC-----CATT-------+
        scaf <-GT-AAAG-+ <-GTAA--AA-] |
                       |              |
             [-AA-TTTG-+ [-TGCC--GG-> |
                <-AAAC-----ACGG-------+
        """
        scaf0_ss = sc.Domain(0, False, 0, 6)
        scaf1_ss = sc.Domain(1, True, 0, 6)
        tile1_ss = sc.Domain(1, True, 6, 12)
        tile0_ss = sc.Domain(0, False, 6, 12)
        adap0_ss = sc.Domain(0, True, 2, 10)
        adap1_ss = sc.Domain(1, False, 2, 10)
        scaf = sc.Strand([scaf1_ss, scaf0_ss])
        adap = sc.Strand([adap0_ss, adap1_ss])
        tile0 = sc.Strand([tile0_ss])
        tile1 = sc.Strand([tile1_ss])

        design = sc.Design(strands=[scaf, adap, tile0, tile1])

        design.assign_dna(tile0, "AA AATG")
        self.assertEqual("???? CATT ???? ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(tile1, "TGCC GG")
        self.assertEqual("???? CATT GGCA ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(scaf, "AA TTTG GAAA TG")
        self.assertEqual("TTTC CATT GGCA CAAA".replace(" ", ""), adap.dna_sequence)

    def test_assign_dna__adapter_assigned_from_scaffold_and_tiles_with_deletions(self) -> None:
        """
        XXX: it appears the behavior this tests (which the other tests miss) is assigning DNA to
        tile0 first, then to tile1, and adap is connected to each of them on different helices.
        This means that when tile1 is assigned, we need to ensure when assigning to adap that we
        keep the old information and don't discard it by simply padding the shorter portion of it on
        helix 1 with ?'s, but remember the old DNA sequence.

               01 2345     6789  01
                   X         X           deletions
        adap    [-T TC-----CA T-------+
        scaf <-GT-A AG-+ <-GT A--AA-] |
                       |              |
             [-AA-TTTG-+ [-TG C--GG-> |
                <-AAAC-----AC G-------+
                             X           deletions
        """
        scaf0_ss = sc.Domain(0, False, 0, 6)
        scaf1_ss = sc.Domain(1, True, 0, 6)
        tile1_ss = sc.Domain(1, True, 6, 12)
        tile0_ss = sc.Domain(0, False, 6, 12)
        adap0_ss = sc.Domain(0, True, 2, 10)
        adap1_ss = sc.Domain(1, False, 2, 10)
        scaf = sc.Strand([scaf1_ss, scaf0_ss])
        adap = sc.Strand([adap0_ss, adap1_ss])
        tile0 = sc.Strand([tile0_ss])
        tile1 = sc.Strand([tile1_ss])

        design = sc.Design(strands=[scaf, adap, tile0, tile1])
        design.add_deletion(0, 3)
        design.add_deletion(0, 8)
        design.add_deletion(1, 8)

        design.assign_dna(tile0, "AA ATG")
        self.assertEqual("??? CAT ??? ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(tile1, "TGC GG")
        self.assertEqual("??? CAT GCA ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(scaf, "AA TTTG GAA TG")
        self.assertEqual("TTC CAT GCA CAAA".replace(" ", ""), adap.dna_sequence)

    def test_assign_dna__adapter_assigned_from_scaffold_and_tiles_with_insertions(self) -> None:
        """
        XXX: it appears the behavior this tests (which the other tests miss) is assigning DNA to
        tile0 first, then to tile1, and adap is connected to each of them on different helices.
        This means that when tile1 is assigned, we need to ensure when assigning to adap that we
        keep the old information and don't discard it by simply padding the shorter portion of it on
        helix 1 with ?'s, but remember the old DNA sequence.

               01 2345     678I9  01
                              I          insertions
        adap    [-TTTC-----CATTT-------+
        scaf <-GT-AAAG-+ <-GTAAA--AA-] |
                       |              |
             [-AA-TTTG-+ [-TGCCC--GG-> |
                <-AAAC-----ACGGG-------+
                              I          insertions
        """
        scaf0_ss = sc.Domain(0, False, 0, 6)
        scaf1_ss = sc.Domain(1, True, 0, 6)
        tile1_ss = sc.Domain(1, True, 6, 12)
        tile0_ss = sc.Domain(0, False, 6, 12)
        adap0_ss = sc.Domain(0, True, 2, 10)
        adap1_ss = sc.Domain(1, False, 2, 10)
        scaf = sc.Strand([scaf1_ss, scaf0_ss])
        adap = sc.Strand([adap0_ss, adap1_ss])
        tile0 = sc.Strand([tile0_ss])
        tile1 = sc.Strand([tile1_ss])

        design = sc.Design(strands=[scaf, adap, tile0, tile1])
        design.add_insertion(0, 8, 1)
        design.add_insertion(1, 8, 1)

        design.assign_dna(tile0, "AA AAATG")
        self.assertEqual("???? CATTT ????? ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(tile1, "TGCCC GG")
        self.assertEqual("???? CATTT GGGCA ????".replace(" ", ""), adap.dna_sequence)

        design.assign_dna(scaf, "AA TTTG GAAA TG")
        self.assertEqual("TTTC CATTT GGGCA CAAA".replace(" ", ""), adap.dna_sequence)

    def test_assign_dna__dna_sequence_shorter_than_complementary_strand_right_strand_longer(self) -> None:
        """
        <---]
        CAAAA
        GTTTT?????
        [-------->
        """
        ss_long = sc.Domain(helix=0, forward=True, start=0, end=10)
        ss_short = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_long = sc.Strand(domains=[ss_long])
        strand_short = sc.Strand(domains=[ss_short])
        strands = [strand_long, strand_short]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_short, "AAAAC")
        self.assertEqual("GTTTT?????", strand_long.dna_sequence)

    def test_assign_dna__dna_sequence_shorter_than_complementary_strand_left_strand_longer(self) -> None:
        """
        [--->
        AAAAC
        TTTTG?????
        <--------]
        """
        ss_long = sc.Domain(helix=0, forward=False, start=0, end=10)
        ss_short = sc.Domain(helix=0, forward=True, start=0, end=5)
        strand_long = sc.Strand(domains=[ss_long])
        strand_short = sc.Strand(domains=[ss_short])
        strands = [strand_long, strand_short]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_short, "AAAAC")
        self.assertEqual("?????GTTTT", strand_long.dna_sequence)

    def test_assign_dna__dna_sequence_with_uncomplemented_domain_on_different_helix(self) -> None:
        """
        <---]
        CAAAA
        GTTTT?????
        [--------+
                 |
               <-+
               ???
        """
        ss_long = sc.Domain(helix=0, forward=True, start=0, end=10)
        ss_long_h1 = sc.Domain(helix=0, forward=False, start=7, end=10)
        ss_short = sc.Domain(helix=0, forward=False, start=0, end=5)
        strand_long = sc.Strand(domains=[ss_long, ss_long_h1])
        strand_short = sc.Strand(domains=[ss_short])
        strands = [strand_long, strand_short]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_short, "AAAAC")
        self.assertEqual("GTTTT????????", strand_long.dna_sequence)

    def test_assign_dna__dna_sequence_with_uncomplemented_domain_on_different_helix_wildcards_both_ends(self) -> None:
        """
             <---]
             CAAAA
        ?????GTTTT
        [--------+
                 |
               <-+
               ???
        """
        ss_long_h0 = sc.Domain(helix=0, forward=True, start=0, end=10)
        ss_long_h1 = sc.Domain(helix=1, forward=False, start=7, end=10)
        ss_short_h0 = sc.Domain(helix=0, forward=False, start=5, end=10)
        strand_long = sc.Strand(domains=[ss_long_h0, ss_long_h1])
        strand_short = sc.Strand(domains=[ss_short_h0])
        strands = [strand_long, strand_short]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_short, "AAAAC")
        self.assertEqual("?????GTTTT???", strand_long.dna_sequence)

    def test_assign_dna__one_helix_with_one_bottom_strand_and_three_top_strands(self) -> None:
        """
         012   345   678
        -TTT> -GGG> -CCC>
        <AAA---CCC---GGG-
         876   543   210
        """
        ss_bot = sc.Domain(helix=0, forward=False, start=0, end=9)
        ss_top1 = sc.Domain(helix=0, forward=True, start=0, end=3)
        ss_top2 = sc.Domain(helix=0, forward=True, start=3, end=6)
        ss_top3 = sc.Domain(helix=0, forward=True, start=6, end=9)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top1 = sc.Strand(domains=[ss_top1])
        strand_top2 = sc.Strand(domains=[ss_top2])
        strand_top3 = sc.Strand(domains=[ss_top3])
        strands = [strand_bot, strand_top1, strand_top2, strand_top3]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(strand_bot, "AAACCCGGG")
        self.assertEqual("CCC", strand_top1.dna_sequence)
        self.assertEqual("GGG", strand_top2.dna_sequence)
        self.assertEqual("TTT", strand_top3.dna_sequence)

    def test_assign_dna__two_helices_with_multiple_domain_intersections(self) -> None:
        """
                012    345   678    901
        M13   [-ACC----TAA---GAA----AAC---+
              +-TGG-]<-ATT-+ CTT----TTG-+ |
              |            | |          | |
              +-GAT----TTC-+ ATG->[-AGT-+ |
              <-CTA----AAG---TAC----TCA---+
        """
        scaf0_ss = sc.Domain(helix=0, forward=True, start=0, end=12)
        scaf1_ss = sc.Domain(helix=1, forward=False, start=0, end=12)
        scaf = sc.Strand(domains=[scaf0_ss, scaf1_ss])

        first_stap0_left_ss = sc.Domain(helix=0, forward=False, start=0, end=3)
        first_stap1_ss = sc.Domain(helix=1, forward=True, start=0, end=6)
        first_stap0_right_ss = sc.Domain(helix=0, forward=False, start=3, end=6)
        first_stap = sc.Strand(domains=[first_stap0_left_ss, first_stap1_ss, first_stap0_right_ss])

        second_stap1_right_ss = sc.Domain(helix=1, forward=True, start=9, end=12)
        second_stap0_ss = sc.Domain(helix=0, forward=False, start=6, end=12)
        second_stap1_left_ss = sc.Domain(helix=1, forward=True, start=6, end=9)
        second_stap = sc.Strand(domains=[second_stap1_right_ss, second_stap0_ss, second_stap1_left_ss])

        strands = [scaf, first_stap, second_stap]
        design = sc.Design(grid=sc.square, strands=strands)
        design.assign_dna(scaf, "ACC TAA GAA AAC ACT CAT GAA ATC".replace(" ", ""))
        self.assertEqual("GGT GAT TTC TTA".replace(" ", ""), first_stap.dna_sequence)
        self.assertEqual("AGT GTT TTC ATG".replace(" ", ""), second_stap.dna_sequence)

    def test_assign_dna__upper_left_edge_staple_of_16H_origami_rectangle(self) -> None:
        """
        staple <ACATAAGAAAACGGAG--+
        M13   +-TGTATTCTTTTGCCTC> |
              |                   |
              +-GATTTTGTGAGTAGAA- |
               -CTAAAACACTCATCTT--+
        """
        scaf0_ss = sc.Domain(helix=0, forward=True, start=0, end=16)
        scaf1_ss = sc.Domain(helix=1, forward=False, start=0, end=16)
        stap0_ss = sc.Domain(helix=0, forward=False, start=0, end=16)
        stap1_ss = sc.Domain(helix=1, forward=True, start=0, end=16)
        scaf = sc.Strand(domains=[scaf1_ss, scaf0_ss])
        stap = sc.Strand(domains=[stap1_ss, stap0_ss])
        strands = [scaf, stap]
        design = sc.Design(grid=sc.square, strands=strands)

        seq_m13_upper_left = "AAGATGAGTGTTTTAGTGTATTCTTTTGCCTC"
        design.assign_dna(scaf, seq_m13_upper_left)
        expected_seq_stap_upperleft = "CTAAAACACTCATCTTGAGGCAAAAGAATACA"
        self.assertEqual(expected_seq_stap_upperleft, stap.dna_sequence)

    def test_assign_dna__2helix_with_deletions(self) -> None:
        r"""
        scaf index: 2     3  4     5
        offset:     0 D1  2  3 D4  5
                    +     -  -     +
                   /C     A  T     C\
                  | G     T  A     G |
        helix 0   | <     +  +     ] |
                  |       |  |       |
        helix 1   | [     +  +     > |
                  | T     T  A     C |
                   \A     A  T     G/
                    +     ]  <     +
        offset:     0 D1  2  3 D4  5
        scaf index: 1     0  7     6
        """
        width = 6
        width_h = width // 2
        helices = [sc.Helix(max_offset=width), sc.Helix(max_offset=width)]
        stap_left_ss1 = sc.Domain(1, True, 0, width_h)
        stap_left_ss0 = sc.Domain(0, False, 0, width_h)
        stap_right_ss0 = sc.Domain(0, False, width_h, width)
        stap_right_ss1 = sc.Domain(1, True, width_h, width)
        scaf_ss1_left = sc.Domain(1, False, 0, width_h)
        scaf_ss0 = sc.Domain(0, True, 0, width)
        scaf_ss1_right = sc.Domain(1, False, width_h, width)
        stap_left = sc.Strand([stap_left_ss1, stap_left_ss0])
        stap_right = sc.Strand([stap_right_ss0, stap_right_ss1])
        scaf = sc.Strand([scaf_ss1_left, scaf_ss0, scaf_ss1_right], color=sc.default_scaffold_color)
        strands = [stap_left, stap_right, scaf]
        design = sc.Design(helices=helices, strands=strands, grid=sc.square)
        design.add_deletion(helix=0, offset=1)
        design.add_deletion(helix=0, offset=4)
        design.add_deletion(helix=1, offset=1)
        design.add_deletion(helix=1, offset=4)
        design.assign_dna(scaf, "AACATCGT")
        self.assertEqual("AACATCGT", scaf.dna_sequence)
        self.assertEqual("TTTG", stap_left.dna_sequence)
        self.assertEqual("GAAC", stap_right.dna_sequence)

    def test_assign_dna__wildcards_simple(self) -> None:
        """
         012   345   678
        -TTC> -GGA> -CCT>
        <AAG---CCT---GGA-
         876   543   210
        """
        ss_bot = sc.Domain(helix=0, forward=False, start=0, end=9)
        ss_top1 = sc.Domain(helix=0, forward=True, start=0, end=3)
        ss_top2 = sc.Domain(helix=0, forward=True, start=3, end=6)
        ss_top3 = sc.Domain(helix=0, forward=True, start=6, end=9)
        strand_bot = sc.Strand(domains=[ss_bot])
        strand_top1 = sc.Strand(domains=[ss_top1])
        strand_top2 = sc.Strand(domains=[ss_top2])
        strand_top3 = sc.Strand(domains=[ss_top3])
        strands = [strand_bot, strand_top1, strand_top2, strand_top3]
        design = sc.Design(grid=sc.square, strands=strands)

        design.assign_dna(strand_top1, "TTC")
        self.assertEqual("??????GAA", strand_bot.dna_sequence)

        design.assign_dna(strand_top3, "CCT")
        self.assertEqual("AGG???GAA", strand_bot.dna_sequence)

        design.assign_dna(strand_top2, "GGA")
        self.assertEqual("AGGTCCGAA", strand_bot.dna_sequence)

    def test_assign_dna__one_bound_strand__with_insertions__complement_true(self) -> None:
        """
            0                  16
            AACGTATCGCGATGCATCC
        0   [-------I: 3------->
            <-------I: 3-------]
        """
        design = sc.Design(grid=sc.square, helices=[sc.Helix(max_offset=100)], strands=[])
        design.draw_strand(0, 0).move(16)
        design.draw_strand(0, 16).move(-16)
        design.add_insertion(0, 8, 3)
        design.assign_dna(strand=design.strands[0], sequence="AACGTATCGCGATGCATCC", assign_complement=True)

        """
            0                  16
            AACGTATCGCGATGCATCC
        0   [-------I: 3------->
            <-------I: 3-------]
            TTGCATAGCGCTACGTAGG  
        """
        self.assertEqual(design.strands[0].dna_sequence, "AACGTATCGCGATGCATCC")
        self.assertEqual(design.strands[1].dna_sequence, "GGATGCATCGCGATACGTT")

    def test_assign_dna__two_bound_strands__with_insertions__complement_true(self) -> None:
        """
            0                  16

        0   [-------I: 3------>
            <---]<--I: 3------]
            TTGCATAGCGCTACGTAGG
        """
        design = sc.Design(grid=sc.square, helices=[sc.Helix(max_offset=100)], strands=[])
        design.draw_strand(0, 0).move(16)
        design.draw_strand(0, 5).move(-5)
        design.draw_strand(0, 16).move(-11)
        design.add_insertion(0, 8, 3)
        design.assign_dna(strand=design.strands[1], sequence="ACGTT", assign_complement=True)
        design.assign_dna(strand=design.strands[2], sequence="GGATGCATCGCGAT", assign_complement=True)

        """
            0                  16
            AACGTATCGCGATGCATCC
        0   [-------I: 3------>
            <---]<--I: 3------]
            TTGCATAGCGCTACGTAGG
        """
        self.assertEqual(design.strands[0].dna_sequence, "AACGTATCGCGATGCATCC")
        self.assertEqual(design.strands[1].dna_sequence, "ACGTT")
        self.assertEqual(design.strands[2].dna_sequence, "GGATGCATCGCGAT")

    def test_assign_dna__one_bound_strand__with_deletions__complement_true(self) -> None:
        """
            0               16
            AACGTACG TGCATCC
        0   [-------X------>
            <-------X------]
        """
        design = sc.Design(grid=sc.square, helices=[sc.Helix(max_offset=100)], strands=[])
        design.draw_strand(0, 0).move(16)
        design.draw_strand(0, 16).move(-16)
        design.add_deletion(0, 8)
        design.assign_dna(strand=design.strands[0], sequence="AACGTACGTGCATCC", assign_complement=True)

        """
            0               16
            AACGTACG TGCATCC
        0   [-------X------>
            <-------X------]
            TTGCATGC ACGTAGG
        """
        self.assertEqual(design.strands[0].dna_sequence, "AACGTACGTGCATCC")
        self.assertEqual(design.strands[1].dna_sequence, "GGATGCACGTACGTT")

    def test_assign_dna__two_bound_strands__with_deletions__complement_true(self) -> None:
        """
            0               16
        0   [-------X------>
            <---]<--X------]
            TTGCATAG GCTACGT
        """
        design = sc.Design(grid=sc.square, helices=[sc.Helix(max_offset=100)], strands=[])
        design.draw_strand(0, 0).move(16)
        design.draw_strand(0, 5).move(-5)
        design.draw_strand(0, 16).move(-11)
        design.add_deletion(0, 8)
        design.assign_dna(strand=design.strands[1], sequence="ACGTT", assign_complement=True)
        design.assign_dna(strand=design.strands[2], sequence="TGCATCGGAT", assign_complement=True)

        """
            0               16
            AACGTATC CGATGCA
        0   [-------X------>
            <---]<--X------]
            TTGCATAG GCTACGT
        """
        self.assertEqual(design.strands[0].dna_sequence, "AACGTATCCGATGCA")
        self.assertEqual(design.strands[1].dna_sequence, "ACGTT")
        self.assertEqual(design.strands[2].dna_sequence, "TGCATCGGAT")


class TestAssignDNAToDomains(unittest.TestCase):
    def setUp(self) -> None:
        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        self.dom_bot = sc.Domain(helix=0, forward=False, start=0, end=21)
        self.dom_top0 = sc.Domain(helix=0, forward=True, start=0, end=3)
        self.dom_top3 = sc.Domain(helix=0, forward=True, start=3, end=6)
        self.dom_top6 = sc.Domain(helix=0, forward=True, start=6, end=9)
        self.dom_top9 = sc.Domain(helix=0, forward=True, start=9, end=12)
        self.dom_top12 = sc.Domain(helix=0, forward=True, start=12, end=15)
        self.dom_top15 = sc.Domain(helix=0, forward=True, start=15, end=18)
        self.dom_top18 = sc.Domain(helix=0, forward=True, start=18, end=21)
        self.strand_bot = sc.Strand(domains=[self.dom_bot])
        self.strand_top_small0 = sc.Strand(domains=[self.dom_top0])
        self.strand_top_small12 = sc.Strand(domains=[self.dom_top12])
        self.strand_top_big9 = sc.Strand(domains=[self.dom_top9, self.dom_top3])
        self.strand_top_big6 = sc.Strand(domains=[self.dom_top6, self.dom_top15, self.dom_top18])
        strands = [
            self.strand_bot,
            self.strand_top_small0,
            self.strand_top_small12,
            self.strand_top_big9,
            self.strand_top_big6,
        ]
        self.design = sc.Design(grid=sc.square, strands=strands)

    def test_assign_dna__wildcards_multiple_overlaps(self) -> None:
        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big9, "AACTTC")
        self.assertEqual("??? ??? ??? GTT ??? GAA ???".replace(" ", ""), self.strand_bot.dna_sequence)

        self.design.assign_dna(self.strand_top_small12, "TGC")
        self.assertEqual("??? ??? GCA GTT ??? GAA ???".replace(" ", ""), self.strand_bot.dna_sequence)

        self.design.assign_dna(self.strand_top_small0, "ACG")
        self.assertEqual("??? ??? GCA GTT ??? GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

        self.design.assign_dna(self.strand_top_big6, "GGATTGGCA")
        self.assertEqual("TGC CAA GCA GTT TCC GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

    def test_assign_dna__domain_sequence_too_long_error(self) -> None:
        with self.assertRaises(sc.IllegalDesignError):
            self.design.assign_dna(self.strand_top_big9, "AACTTC", domain=self.dom_top9)

    def test_assign_dna__to_individual_domains__wildcards_multiple_overlaps(self) -> None:
        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -???> +???> -???+ -AAC+ -???> +???+ +???>
        <???---???---???---TTG---???---???---???-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big9, "AAC", domain=self.dom_top9)
        self.assertEqual("AAC ???".replace(" ", ""), self.strand_top_big9.dna_sequence)
        self.assertEqual("??? ??? ??? GTT ??? ??? ???".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -???> +TTC> -???+ -AAC+ -???> +???+ +???>
        <???---AAG---???---TTG---???---???---???-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big9, "TTC", domain=self.dom_top3)
        self.assertEqual("AAC TTC".replace(" ", ""), self.strand_top_big9.dna_sequence)
        self.assertEqual("??? ??? ??? GTT ??? GAA ???".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -???> +TTC> -???+ -AAC+ -TGC> +???+ +???>
        <???---AAG---???---TTG---ACG---???---???-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_small12, "TGC")
        self.assertEqual("TGC", self.strand_top_small12.dna_sequence)
        self.assertEqual("??? ??? GCA GTT ??? GAA ???".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -???+ -AAC+ -TGC> +???+ +???>
        <TGC---AAG---???---TTG---ACG---???---???-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_small0, "ACG")
        self.assertEqual("ACG", self.strand_top_small0.dna_sequence)
        self.assertEqual("??? ??? GCA GTT ??? GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -???+ -AAC+ -TGC> +TTG+ +???>
        <TGC---AAG---???---TTG---ACG---AAC---???-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big6, "TTG", domain=self.dom_top15)
        self.assertEqual("??? TTG ???".replace(" ", ""), self.strand_top_big6.dna_sequence)
        self.assertEqual("??? CAA GCA GTT ??? GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -???+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---???---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big6, "GCA", domain=self.dom_top18)
        self.assertEqual("??? TTG GCA".replace(" ", ""), self.strand_top_big6.dna_sequence)
        self.assertEqual("TGC CAA GCA GTT ??? GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        self.design.assign_dna(self.strand_top_big6, "GGA", domain=self.dom_top6)
        self.assertEqual("GGA TTG GCA".replace(" ", ""), self.strand_top_big6.dna_sequence)
        self.assertEqual("TGC CAA GCA GTT TCC GAA CGT".replace(" ", ""), self.strand_bot.dna_sequence)

    def test_method_chaining_with_domain_sequence(self) -> None:
        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <TGC---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        design = sc.Design(grid=sc.square, helices=[sc.Helix(max_offset=100)], strands=[])

        """
         012   345   678   901   234   567   890
        
        <???---???---???---???---???---???---???-
         098   765   432   109   876   543   210
        """
        design.draw_strand(0, 21).to(0)
        self.assertEqual(1, len(design.strands))
        self.assertEqual(21, design.strands[0].domains[0].dna_length())

        """
         012   345   678   901   234   567   890
        
                                -TGC>
        <???---???---???---???---ACG---???---???-
         098   765   432   109   876   543   210
        """
        design.draw_strand(0, 12).to(15).with_sequence("TGC", assign_complement=True)
        self.assertEqual("TGC".replace(" ", ""), design.strands[-1].dna_sequence)
        self.assertEqual("??? ??? GCA ??? ??? ??? ???".replace(" ", ""), design.strands[0].dna_sequence)

        """
         012   345   678   901   234   567   890
        
        -ACG>                   -TGC>
        <???---???---???---???---ACG---???---???-
         098   765   432   109   876   543   210
        """
        design.draw_strand(0, 0).to(3).with_sequence("ACG", assign_complement=False)
        self.assertEqual("ACG".replace(" ", ""), design.strands[-1].dna_sequence)
        self.assertEqual("??? ??? GCA ??? ??? ??? ???".replace(" ", ""), design.strands[0].dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |               |
              |               |
        -ACG> +TTC>       -AAC+ -TGC>
        <???---AAG---???---TTG---ACG---???---???-
         098   765   432   109   876   543   210
        """
        sb = design.draw_strand(0, 9).to(12)
        sb.with_domain_sequence("AAC", assign_complement=True)
        sb.cross(0, offset=3)
        sb.to(6)
        sb.with_domain_sequence("TTC", assign_complement=True)
        self.assertEqual("AAC TTC".replace(" ", ""), design.strands[-1].dna_sequence)
        self.assertEqual("??? ??? GCA GTT ??? GAA ???".replace(" ", ""), design.strands[0].dna_sequence)

        """
         012   345   678   901   234   567   890
              +---------------+
              |               |
              |         +-----|-------+   +-+
              |         |     |       |   | |
        -ACG> +TTC> -GGA+ -AAC+ -TGC> +TTG+ +GCA>
        <???---AAG---CCT---TTG---ACG---AAC---CGT-
         098   765   432   109   876   543   210
        """
        design.draw_strand(0, 6).to(9).with_domain_sequence("GGA", assign_complement=True).cross(0, offset=15).to(
            18
        ).with_domain_sequence("TTG", assign_complement=True).to(21).with_domain_sequence("GCA", assign_complement=True)
        self.assertEqual("GGA TTG GCA".replace(" ", ""), design.strands[-1].dna_sequence)
        self.assertEqual("TGC CAA GCA GTT TCC GAA ???".replace(" ", ""), design.strands[0].dna_sequence)


TEST_OFFSETS_AT_DELETION_INSERTIONS = False


class TestSubstrandDNASequenceIn(unittest.TestCase):
    def test_dna_sequence_in__right_then_left(self) -> None:
        ss0 = sc.Domain(0, True, 0, 10)
        ss1 = sc.Domain(1, False, 0, 10)
        strand = sc.Strand([ss0, ss1])
        strand.set_dna_sequence("AAAACCCCGGGGTTTTACGT")
        # offset: 0  1  2  3  4  5  6  7  8  9
        # index:  0  1  2  3  4  5  6  7  8  9
        #         A  A  A  A  C  C  C  C  G  G
        # helix 0 [  -  -  -  -  -  -  -  -  +
        #                                    |
        # helix 1 <  -  -  -  -  -  -  -  -  +
        #         T  G  C  A  T  T  T  T  G  G
        # offset: 0  1  2  3  4  5  6  7  8  9
        # index: 19 18 17 16 15 14 13 12 11 10
        self.assertEqual("A", ss0.dna_sequence_in(0, 0))
        self.assertEqual("AA", ss0.dna_sequence_in(0, 1))
        self.assertEqual("AAA", ss0.dna_sequence_in(0, 2))
        self.assertEqual("AAAA", ss0.dna_sequence_in(0, 3))
        self.assertEqual("AAAAC", ss0.dna_sequence_in(0, 4))
        self.assertEqual("AAAACC", ss0.dna_sequence_in(0, 5))
        self.assertEqual("AAAACCC", ss0.dna_sequence_in(0, 6))
        self.assertEqual("AAAACCCC", ss0.dna_sequence_in(0, 7))
        self.assertEqual("AAAACCCCG", ss0.dna_sequence_in(0, 8))
        self.assertEqual("AAAACCCCGG", ss0.dna_sequence_in(0, 9))
        #
        self.assertEqual("G", ss1.dna_sequence_in(9, 9))
        self.assertEqual("GG", ss1.dna_sequence_in(8, 9))
        self.assertEqual("GGT", ss1.dna_sequence_in(7, 9))
        self.assertEqual("GGTT", ss1.dna_sequence_in(6, 9))
        self.assertEqual("GGTTT", ss1.dna_sequence_in(5, 9))
        self.assertEqual("GGTTTT", ss1.dna_sequence_in(4, 9))
        self.assertEqual("GGTTTTA", ss1.dna_sequence_in(3, 9))
        self.assertEqual("GGTTTTAC", ss1.dna_sequence_in(2, 9))
        self.assertEqual("GGTTTTACG", ss1.dna_sequence_in(1, 9))
        self.assertEqual("GGTTTTACGT", ss1.dna_sequence_in(0, 9))

    def test_dna_sequence_in__right_then_left_deletions(self) -> None:
        ss0 = sc.Domain(0, True, 0, 10, deletions=[2, 5, 6])
        ss1 = sc.Domain(1, False, 0, 10, deletions=[2, 6, 7])
        strand = sc.Strand([ss0, ss1])
        strand.set_dna_sequence("AAACCGGGGTTAGT")
        # offset: 0  1 D2  3  4 D5 D6  7  8  9
        # index:  0  1     2  3        4  5  6
        #         A  A     A  C        C  G  G
        # helix 0 [  -  -  -  -  -  -  -  -  +
        #                                    |
        # helix 1 <  -  -  -  -  -  -  -  -  +
        #         T  G     A  T  T        G  G
        # offset: 0  1 D2  3  4  5 D6 D7  8  9
        # index: 13 12    11 10  9        9  7
        self.assertEqual("A", ss0.dna_sequence_in(0, 0))
        self.assertEqual("AA", ss0.dna_sequence_in(0, 1))
        self.assertEqual("AA", ss0.dna_sequence_in(0, 2))
        self.assertEqual("AAA", ss0.dna_sequence_in(0, 3))
        self.assertEqual("AAAC", ss0.dna_sequence_in(0, 4))
        self.assertEqual("AAAC", ss0.dna_sequence_in(0, 5))
        self.assertEqual("AAAC", ss0.dna_sequence_in(0, 6))
        self.assertEqual("AAACC", ss0.dna_sequence_in(0, 7))
        self.assertEqual("AAACCG", ss0.dna_sequence_in(0, 8))
        self.assertEqual("AAACCGG", ss0.dna_sequence_in(0, 9))
        #
        self.assertEqual("G", ss1.dna_sequence_in(9, 9))
        self.assertEqual("GG", ss1.dna_sequence_in(8, 9))
        self.assertEqual("GG", ss1.dna_sequence_in(7, 9))
        self.assertEqual("GG", ss1.dna_sequence_in(6, 9))
        self.assertEqual("GGT", ss1.dna_sequence_in(5, 9))
        self.assertEqual("GGTT", ss1.dna_sequence_in(4, 9))
        self.assertEqual("GGTTA", ss1.dna_sequence_in(3, 9))
        self.assertEqual("GGTTA", ss1.dna_sequence_in(2, 9))
        self.assertEqual("GGTTAG", ss1.dna_sequence_in(1, 9))
        self.assertEqual("GGTTAGT", ss1.dna_sequence_in(0, 9))

        # if TEST_OFFSETS_AT_DELETION_INSERTIONS:
        #     self.assertEqual("AA", ss0.dna_sequence_in(0, 3))
        #     self.assertEqual("AAACC", ss0.dna_sequence_in(0, 7))
        #     self.assertEqual("GGT", ss1.dna_sequence_in(6, 10))
        #     self.assertEqual("GGTTTA", ss1.dna_sequence_in(2, 10))

    def test_dna_sequence_in__right_then_left_insertions(self) -> None:
        ss0 = sc.Domain(0, True, 0, 10, insertions=[(2, 1), (6, 2)])
        ss1 = sc.Domain(1, False, 0, 10, insertions=[(2, 1), (6, 2)])
        strand = sc.Strand([ss0, ss1])
        strand.set_dna_sequence("AAAACCCCGGGGTTTTACGTACGTAC")
        # offset: 0  1  2  I  3  4  5  6  I  I  7  8  9
        # index:  0  1  2  3  4  5  6  7  8  9 10 11 12
        #         A  A  A  A  C  C  C  C  G  G  G  G  T
        # helix 0 [  -  -  -  -  -  -  -  -  -  -  -  +
        #                                             |
        # helix 1 <  -  -  -  -  -  -  -  -  -  -  -  +
        #         C  A  T  G  C  A  T  G  C  A  T  T  T
        # offset: 0  1  2  I  3  4  5  6  I  I  7  8  9
        # index: 25 24 23 22 21 20 19 18 17 16 15 14 13
        self.assertEqual("A", ss0.dna_sequence_in(0, 0))
        self.assertEqual("AA", ss0.dna_sequence_in(0, 1))
        self.assertEqual("AAAA", ss0.dna_sequence_in(0, 2))
        self.assertEqual("AAAAC", ss0.dna_sequence_in(0, 3))
        self.assertEqual("AAAACC", ss0.dna_sequence_in(0, 4))
        self.assertEqual("AAAACCC", ss0.dna_sequence_in(0, 5))
        self.assertEqual("AAAACCCCGG", ss0.dna_sequence_in(0, 6))
        self.assertEqual("AAAACCCCGGG", ss0.dna_sequence_in(0, 7))
        self.assertEqual("AAAACCCCGGGG", ss0.dna_sequence_in(0, 8))
        self.assertEqual("AAAACCCCGGGGT", ss0.dna_sequence_in(0, 9))
        #
        self.assertEqual("T", ss1.dna_sequence_in(9, 9))
        self.assertEqual("TT", ss1.dna_sequence_in(8, 9))
        self.assertEqual("TTT", ss1.dna_sequence_in(7, 9))
        self.assertEqual("TTTACG", ss1.dna_sequence_in(6, 9))
        self.assertEqual("TTTACGT", ss1.dna_sequence_in(5, 9))
        self.assertEqual("TTTACGTA", ss1.dna_sequence_in(4, 9))
        self.assertEqual("TTTACGTAC", ss1.dna_sequence_in(3, 9))
        self.assertEqual("TTTACGTACGT", ss1.dna_sequence_in(2, 9))
        self.assertEqual("TTTACGTACGTA", ss1.dna_sequence_in(1, 9))
        self.assertEqual("TTTACGTACGTAC", ss1.dna_sequence_in(0, 9))

        # if TEST_OFFSETS_AT_DELETION_INSERTIONS:
        #     self.assertEqual("AAAA", ss0.dna_sequence_in(0, 3))
        #     self.assertEqual("AAAACCCCGG", ss0.dna_sequence_in(0, 7))
        #     self.assertEqual("TTTACG", ss1.dna_sequence_in(6, 10))
        #     self.assertEqual("TTTACGTACGT", ss1.dna_sequence_in(2, 10))

    def test_dna_sequence_in__right_then_left_deletions_and_insertions(self) -> None:
        ss0 = sc.Domain(0, True, 0, 10, deletions=[4], insertions=[(2, 1), (6, 2)])
        ss1 = sc.Domain(1, False, 0, 10, deletions=[4], insertions=[(2, 1), (6, 2)])
        strand = sc.Strand([ss0, ss1])
        strand.set_dna_sequence("AAAACCCCGGGGTTTTACGTACGT")
        # offset: 0  1  2  I  3 D4  5  6  I  I  7  8  9
        # index:  0  1  2  3  4     5  6  7  8  9 10 11
        #         A  A  A  A  C     C  C  C  G  G  G  G
        # helix 0 [  -  -  -  -  -  -  -  -  -  -  -  +
        #                                             |
        # helix 1 <  -  -  -  -  -  -  -  -  -  -  -  +
        #         T  G  C  A  T     G  C  A  T  T  T  T
        # offset: 0  1  2  I  3 D4  5  6  I  I  7  8  9
        # index: 23 22 21 20 19    18 17 16 15 14 13 12
        self.assertEqual("AA", ss0.dna_sequence_in(2, 2))
        self.assertEqual("CCG", ss0.dna_sequence_in(6, 6))
        self.assertEqual("TAC", ss1.dna_sequence_in(6, 6))
        self.assertEqual("AC", ss1.dna_sequence_in(2, 2))
        #
        self.assertEqual("A           ".strip(), ss0.dna_sequence_in(0, 0))
        self.assertEqual("AA          ".strip(), ss0.dna_sequence_in(0, 1))
        self.assertEqual("AAAA        ".strip(), ss0.dna_sequence_in(0, 2))
        self.assertEqual("AAAAC       ".strip(), ss0.dna_sequence_in(0, 3))
        self.assertEqual("AAAAC       ".strip(), ss0.dna_sequence_in(0, 4))
        self.assertEqual("AAAACC      ".strip(), ss0.dna_sequence_in(0, 5))
        self.assertEqual("AAAACCCCG   ".strip(), ss0.dna_sequence_in(0, 6))
        self.assertEqual("AAAACCCCGG  ".strip(), ss0.dna_sequence_in(0, 7))
        self.assertEqual("AAAACCCCGGG ".strip(), ss0.dna_sequence_in(0, 8))
        self.assertEqual("AAAACCCCGGGG".strip(), ss0.dna_sequence_in(0, 9))
        self.assertEqual(" AAACCCCGGGG".strip(), ss0.dna_sequence_in(1, 9))
        self.assertEqual("  AACCCCGGGG".strip(), ss0.dna_sequence_in(2, 9))
        self.assertEqual("    CCCCGGGG".strip(), ss0.dna_sequence_in(3, 9))
        self.assertEqual("     CCCGGGG".strip(), ss0.dna_sequence_in(4, 9))
        self.assertEqual("     CCCGGGG".strip(), ss0.dna_sequence_in(5, 9))
        self.assertEqual("      CCGGGG".strip(), ss0.dna_sequence_in(6, 9))
        self.assertEqual("         GGG".strip(), ss0.dna_sequence_in(7, 9))
        self.assertEqual("          GG".strip(), ss0.dna_sequence_in(8, 9))
        self.assertEqual("           G".strip(), ss0.dna_sequence_in(9, 9))
        # strip() below is so auto-formatting preserves nice lineup of characters
        self.assertEqual("T           ".strip(), ss1.dna_sequence_in(9, 9))
        self.assertEqual("TT          ".strip(), ss1.dna_sequence_in(8, 9))
        self.assertEqual("TTT         ".strip(), ss1.dna_sequence_in(7, 9))
        self.assertEqual("TTTTAC      ".strip(), ss1.dna_sequence_in(6, 9))
        self.assertEqual("TTTTACG     ".strip(), ss1.dna_sequence_in(5, 9))
        self.assertEqual("TTTTACG     ".strip(), ss1.dna_sequence_in(4, 9))
        self.assertEqual("TTTTACGT    ".strip(), ss1.dna_sequence_in(3, 9))
        self.assertEqual("TTTTACGTAC  ".strip(), ss1.dna_sequence_in(2, 9))
        self.assertEqual("TTTTACGTACG ".strip(), ss1.dna_sequence_in(1, 9))
        self.assertEqual("TTTTACGTACGT".strip(), ss1.dna_sequence_in(0, 9))
        self.assertEqual(" TTTACGTACGT".strip(), ss1.dna_sequence_in(0, 8))
        self.assertEqual("  TTACGTACGT".strip(), ss1.dna_sequence_in(0, 7))
        self.assertEqual("   TACGTACGT".strip(), ss1.dna_sequence_in(0, 6))
        self.assertEqual("      GTACGT".strip(), ss1.dna_sequence_in(0, 5))
        self.assertEqual("       TACGT".strip(), ss1.dna_sequence_in(0, 4))
        self.assertEqual("       TACGT".strip(), ss1.dna_sequence_in(0, 3))
        self.assertEqual("        ACGT".strip(), ss1.dna_sequence_in(0, 2))
        self.assertEqual("          GT".strip(), ss1.dna_sequence_in(0, 1))
        self.assertEqual("           T".strip(), ss1.dna_sequence_in(0, 0))

        # if TEST_OFFSETS_AT_DELETION_INSERTIONS:
        #     self.assertEqual("AAAA", ss0.dna_sequence_in(0, 3))
        #     self.assertEqual("AAAAC", ss0.dna_sequence_in(0, 5))
        #     self.assertEqual("AAAACCCCGG", ss0.dna_sequence_in(0, 7))
        #     self.assertEqual("TTTACG", ss1.dna_sequence_in(6, 10))
        #     self.assertEqual("TTTTACG", ss1.dna_sequence_in(4, 10))
        #     self.assertEqual("TTTACGTACGT", ss1.dna_sequence_in(2, 10))


class TestOxviewExport(unittest.TestCase):
    def test_export(self):
        "Ensures that OxView export matches OxDNA export."
        # Uses the basic design from OxdnaExport
        helices = [sc.Helix(max_offset=7), sc.Helix(max_offset=7)]
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(0, 0).move(7).cross(1).move(-7).with_color(sc.Color(254, 123, 222))
        design.draw_strand(0, 7).move(-7).cross(1).move(7)

        oxdna_system = _convert_design_to_oxdna_system(design)

        oxv = design.to_oxview_json(use_strand_colors=True)
        oxv_no_color = design.to_oxview_json(use_strand_colors=False)

        # Is the box correct?
        self.assertEqual(list(oxdna_system.compute_bounding_box()), oxv["box"])

        # Do we have the same number of strands?
        self.assertEqual(len(oxdna_system.strands), len(oxv["systems"][0]["strands"]))

        for i, (oxdna_strand, oxview_strand, oxview_nocolor_strand, des_strand) in enumerate(
            zip(
                oxdna_system.strands,
                oxv["systems"][0]["strands"],
                oxv_no_color["systems"][0]["strands"],
                design.strands,
            )
        ):
            self.assertEqual(i + 1, oxview_strand["id"])

            if des_strand.color:
                scolor = des_strand.color.to_cadnano_v2_int_hex()
            else:
                scolor = None

            self.assertEqual(len(oxdna_strand.nucleotides), len(oxview_strand["monomers"]))
            for j, (oxdna_nt, oxview_nt, oxview_nocolor_nt) in enumerate(
                zip(oxdna_strand.nucleotides, oxview_strand["monomers"], oxview_nocolor_strand["monomers"])
            ):
                self.assertListEqual(list(oxdna_nt.r), oxview_nt["p"])
                self.assertListEqual(list(oxdna_nt.b), oxview_nt["a1"])
                self.assertListEqual(list(oxdna_nt.n), oxview_nt["a3"])
                if scolor is not None:
                    self.assertEqual(scolor, oxview_nt["color"])
                    self.assertNotIn("color", oxview_nocolor_nt)
                else:
                    self.assertNotIn("color", oxview_nt)
                    self.assertNotIn("color", oxview_nocolor_nt)
                self.assertEqual(oxdna_nt.base, oxview_nt["type"])

    def test_bp(self):
        des = sc.Design()
        des.set_grid(sc.Grid.square)
        des.helices = {i: sc.Helix(max_offset=20, idx=i, grid_position=(0, i)) for i in range(3)}
        des.draw_strand(0, 0).to(6).with_deletions(4).to(15).cross(1, 9).to(20).with_insertions((15, 2)).cross(0).to(9)
        des.draw_strand(1, 0).to(9).cross(0).to(0).with_deletions(4)
        des.draw_strand(1, 20).to(2).with_insertions((15, 2)).cross(2, 0).to(20).with_sequence(
            "TTTCTCATGGGAAGCAAACTCGGTTTCCGCGTCGGATAGT"
        )
        des.draw_strand(2, 8).to(5).loopout(2, 5, 4).to(0)
        des.draw_strand(2, 20).extension_5p(8).to(12).extension_3p(8).with_sequence(
            "ATACTGGAACTACGCGCGTGAATT", assign_complement=False
        )

        oxv = des.to_oxview_json()

        strands = oxv["systems"][0]["strands"]

        # Basic complements with a deletion (wildcard sequences)
        for i in range(0, 8):
            self.assertEqual(strands[0]["monomers"][i]["bp"], strands[1]["monomers"][-i - 1]["id"])
            self.assertEqual(strands[1]["monomers"][-i - 1]["bp"], strands[0]["monomers"][i]["id"])

        # Self-complementary strand (wildcard sequences)
        for i in range(8, 14):
            self.assertEqual(strands[0]["monomers"][i]["bp"], strands[0]["monomers"][7 - i]["id"])

        # Insertion (defined sequences)
        for i in range(14, 27):
            self.assertEqual(strands[0]["monomers"][i]["bp"], strands[2]["monomers"][26 - i]["id"])

        # Before, in, and after a loopout (one strand with no sequence, one with defined sequence)
        for i in range(0, 3):
            self.assertEqual(strands[3]["monomers"][i]["bp"], strands[2]["monomers"][27 - i]["id"])

        for i in range(3, 8):
            self.assertNotIn("bp", strands[3]["monomers"][i])

        for i in range(8, 12):
            self.assertEqual(strands[3]["monomers"][i]["bp"], strands[2]["monomers"][23 + 8 - i]["id"])

        # Mismatches should not be paired; also, extensions:
        for i in range(0, 8):  # 5p extension
            self.assertNotIn("bp", strands[4]["monomers"][i])
        for i in range(8, 12):  # complementary
            print(i)
            self.assertEqual(strands[4]["monomers"][i]["bp"], strands[2]["monomers"][40 + 7 - i]["id"])
        for i in range(12, 14):  # two mismatches
            self.assertNotIn("bp", strands[4]["monomers"][i])
            self.assertNotIn("bp", strands[2]["monomers"][32 + 15 - i])
        for i in range(14, 16):  # complementary again
            self.assertEqual(strands[4]["monomers"][i]["bp"], strands[2]["monomers"][32 + 15 - i]["id"])
        for i in range(16, len(strands[4]["monomers"])):  # 3p extension
            self.assertNotIn("bp", strands[4]["monomers"][i])

        # Unbound region
        for i in range(28, 32):
            self.assertNotIn("bp", strands[2]["monomers"][i])

    def test_circular_strand(self) -> None:
        """Linear strands before and after the circular one check that IDs are offset correctly."""
        design = sc.Design(helices=[sc.Helix(max_offset=40) for _ in range(2)], grid=sc.square)
        design.draw_strand(0, 20).move(5)
        design.draw_strand(0, 0).move(8).cross(1).move(-8).as_circular()
        design.draw_strand(0, 30).move(5)

        strands = design.to_oxview_json()["systems"][0]["strands"]

        self.assertEqual([(0, 4), (5, 20), (21, 25)], [(s["end5"], s["end3"]) for s in strands])
        for strand in strands:
            ids = [nuc["id"] for nuc in strand["monomers"]]
            self.assertEqual(list(range(strand["end5"], strand["end3"] + 1)), ids)
            # interior neighbors
            self.assertEqual(ids[:-1], [nuc["n5"] for nuc in strand["monomers"][1:]])
            self.assertEqual(ids[1:], [nuc["n3"] for nuc in strand["monomers"][:-1]])

        for linear in (strands[0], strands[2]):
            self.assertNotIn("n5", linear["monomers"][0])
            self.assertNotIn("n3", linear["monomers"][-1])
        self.assertEqual(20, strands[1]["monomers"][0]["n5"])
        self.assertEqual(5, strands[1]["monomers"][-1]["n3"])

    def test_export_file(self):
        "Ensures that file export works, and writes a suitable JSON file that matches the output."
        self.maxDiff = None
        helices = [sc.Helix(max_offset=7), sc.Helix(max_offset=7)]
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(0, 0).move(7).cross(1).move(-7).with_color(sc.Color(254, 123, 222))
        design.draw_strand(0, 7).move(-7).cross(1).move(7)

        oxv = design.to_oxview_json(use_strand_colors=True)

        with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as f:
            design.write_oxview_file(filename=f.name)
            filename = f.name
        with open(filename, "r") as f2:
            oxv2 = json.load(f2)
        os.unlink(filename)

        # The dates won't be equal, so delete them
        del oxv["date"]
        del oxv2["date"]

        self.assertEqual(oxv, oxv2)

    def test_black_strand(self) -> None:
        """oxView takes color 0 to mean that there is no color."""
        design = sc.Design(helices=[sc.Helix(max_offset=16)], grid=sc.square)
        design.draw_strand(0, 0).to(8).with_color(sc.Color(0, 0, 0))
        design.draw_strand(0, 8).to(16).with_color(sc.Color(255, 0, 0))
        strands = design.to_oxview_json()["systems"][0]["strands"]
        self.assertEqual([1, 0xFF0000], [strand["monomers"][0]["color"] for strand in strands])

    def _check_pairs(self, forward: list, reverse: list, expected: list) -> None:
        """`forward` and `reverse` are the deletions and insertions of the two strands."""
        design = sc.Design(helices=[sc.Helix(max_offset=20)], grid=sc.square)
        design.draw_strand(0, 0).move(10).with_deletions(forward[0]).with_insertions(forward[1])
        design.draw_strand(0, 10).move(-10).with_deletions(reverse[0]).with_insertions(reverse[1])
        strand1, strand2 = design.to_oxview_json()["systems"][0]["strands"]
        start2 = strand2["end5"]
        pairs = [(i, nuc["bp"] - start2) for i, nuc in enumerate(strand1["monomers"]) if "bp" in nuc]
        self.assertEqual(expected, pairs)
        pairs2 = [(nuc["bp"], i) for i, nuc in enumerate(strand2["monomers"]) if "bp" in nuc]
        self.assertEqual(expected, sorted(pairs2))

    def test_bp_deletion_or_insertion_on_both_strands(self) -> None:
        for offset in range(10):
            with self.subTest(offset=offset):
                self._check_pairs([[offset], []], [[offset], []], [(i, 8 - i) for i in range(9)])
                insertions = [(offset, 2)]
                self._check_pairs([[], insertions], [[], insertions], [(i, 11 - i) for i in range(12)])

    def test_bp_deletion_or_insertion_on_one_strand(self) -> None:
        for offset in range(10):
            with self.subTest(offset=offset):
                left = [(i, 9 - i) for i in range(offset)]
                # the base across from a deletion has no pair
                self._check_pairs([[offset], []], [[], []], left + [(i - 1, 9 - i) for i in range(offset + 1, 10)])
                # the bases of the insertion, which are left of the base at the offset, have no pairs
                self._check_pairs([[], [(offset, 2)]], [[], []], left + [(i + 2, 9 - i) for i in range(offset, 10)])
                left = [(i, 11 - i) for i in range(offset)]
                self._check_pairs([[], []], [[], [(offset, 2)]], left + [(i, 9 - i) for i in range(offset, 10)])

    def test_bp_everything_deleted(self) -> None:
        self._check_pairs([list(range(5)), []], [list(range(5, 10)), []], [])


class TestOxdnaExport(unittest.TestCase):
    def setUp(self) -> None:
        self.OX_UNITS_TO_NM = 0.8518
        self.NM_TO_OX_UNITS = 1.0 / self.OX_UNITS_TO_NM
        self.OX_BASE_DIST = 0.6
        self.BASES_PER_TURN = 10.5
        self.HELIX_ANGLE = math.pi * 2 / self.BASES_PER_TURN
        self.RISE_PER_BASE_PAIR = 0.332
        # square of expected distance between adjacent nucleotide centers of mass
        self.EXPECTED_ADJ_NUC_CM_DIST2 = (2 * self.OX_BASE_DIST * math.sin(self.HELIX_ANGLE / 2)) ** 2 + (
            self.RISE_PER_BASE_PAIR * self.NM_TO_OX_UNITS
        ) ** 2

    def test_extension_next_to_insertion_or_deletion(self) -> None:
        """The extension should point away from the helix at the base next to it."""
        for forward, is_5p in itertools.product([True, False], repeat=2):
            for insertion_length, deletion in [(0, False), (2, False), (0, True)]:
                with self.subTest(forward=forward, is_5p=is_5p, insertion_length=insertion_length, deletion=deletion):
                    design = sc.Design(helices=[sc.Helix(min_offset=2, max_offset=20)], grid=sc.square)
                    # domain has offsets 4 to 11; extension is attached at offset 4 or 11
                    offset = 4 if forward == is_5p else 11
                    builder = design.draw_strand(0, 4 if forward else 12)
                    if is_5p:
                        builder.extension_5p(1)
                    builder.move(8 if forward else -8)
                    if insertion_length > 0:
                        builder.with_insertions((offset, insertion_length))
                    if deletion:
                        builder.with_deletions(offset)
                    if not is_5p:
                        builder.extension_3p(1)

                    nucleotides = sc_internal._convert_design_to_oxdna_system(design).strands[0].nucleotides
                    self.assertEqual(9 + insertion_length - (1 if deletion else 0), len(nucleotides))
                    if is_5p:
                        extension, attached = nucleotides[0], nucleotides[1]
                    else:
                        extension, attached = nucleotides[-1], nucleotides[-2]
                    expected_center = attached.center + attached.normal
                    self.assertAlmostEqual(expected_center.x, extension.center.x)
                    self.assertAlmostEqual(expected_center.y, extension.center.y)
                    self.assertAlmostEqual(expected_center.z, extension.center.z)

    def test_circular_strand(self) -> None:
        """Linear strands before and after the circular one check that IDs are offset correctly."""
        design = sc.Design(helices=[sc.Helix(max_offset=40) for _ in range(2)], grid=sc.square)
        design.draw_strand(0, 20).move(5)
        design.draw_strand(0, 0).move(8).cross(1).move(-8).as_circular()
        design.draw_strand(0, 30).move(5)

        _, top = design.to_oxdna_format()
        lines = top.strip().split("\n")

        self.assertEqual("26 3", lines[0])
        # each line is: strand, base, 3' neighbor, 5' neighbor
        expected = (
            [f"1 T {i + 1 if i < 4 else -1} {i - 1 if i > 0 else -1}" for i in range(5)]
            + [f"2 T {i + 1 if i < 20 else 5} {i - 1 if i > 5 else 20}" for i in range(5, 21)]
            + [f"3 T {i + 1 if i < 25 else -1} {i - 1 if i > 21 else -1}" for i in range(21, 26)]
        )
        self.assertEqual(expected, lines[1:])

    def test_nonzero_min_offset(self) -> None:
        """Shifting a design along its helices, including min_offset, should only translate the nucleotides."""

        def shifted_system(shift: int):
            helices = [sc.Helix(min_offset=shift, max_offset=shift + 20, roll=30) for _ in range(2)]
            design = sc.Design(helices=helices, grid=sc.square)
            design.draw_strand(0, shift).extension_5p(3).move(16).cross(1).move(-16).extension_3p(3)
            design.draw_strand(0, shift + 16).move(-16)
            design.add_deletion(0, shift + 4)
            design.add_insertion(0, shift + 6, 3)
            design.add_insertion(1, shift + 15, 2)
            return _convert_design_to_oxdna_system(design)

        expected_system = shifted_system(0)
        for shift in (2, -3, 25):
            with self.subTest(shift=shift):
                actual_system = shifted_system(shift)
                translation = sc.scadnano._OxdnaVector(0, 0, shift * self.RISE_PER_BASE_PAIR * self.NM_TO_OX_UNITS)
                self.assertEqual(len(expected_system.strands), len(actual_system.strands))
                for expected_strand, actual_strand in zip(expected_system.strands, actual_system.strands):
                    self.assertEqual(len(expected_strand.nucleotides), len(actual_strand.nucleotides))
                    for expected, actual in zip(expected_strand.nucleotides, actual_strand.nucleotides):
                        for expected_vec, actual_vec in [
                            (expected.center + translation, actual.center),
                            (expected.normal, actual.normal),
                            (expected.forward, actual.forward),
                        ]:
                            self.assertAlmostEqual(expected_vec.x, actual_vec.x)
                            self.assertAlmostEqual(expected_vec.y, actual_vec.y)
                            self.assertAlmostEqual(expected_vec.z, actual_vec.z)

    def test_basic_design(self) -> None:
        """ 2 double strands of length 7 connected across helices.
                  0      7
        helix 0   [------+
                  +------]\
                  |       |
        helix 1   +------>/
                  <------+
        """
        helices = [sc.Helix(max_offset=7), sc.Helix(max_offset=7)]
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(0, 0).move(7).cross(1).move(-7)
        design.draw_strand(0, 7).move(-7).cross(1).move(7)

        # expected values for verification
        expected_num_nucleotides = 7 * 4
        expected_strand_length = 7 * 2

        dat, top = design.to_oxdna_format()
        dat_lines = dat.strip().split("\n")
        top_lines = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat_lines))
        self.assertEqual(expected_num_nucleotides + 1, len(top_lines))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat_lines[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base versor, normal versor, velocity, angular velocity (more info on versors: https://eater.net/quaternions)
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        strand2_idxs = []
        for nuc_idx, line in enumerate(top_lines[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there are only 2 strands
            strand_num = int(data[0])
            self.assertIn(strand_num, [1, 2])
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                if strand_num == 1:
                    strand1_start = nuc_idx
                    strand1_idxs.append(strand1_start)
                else:
                    strand2_start = nuc_idx
                    strand2_idxs.append(strand2_start)

        # reconstruct strands using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        next_idx = nbrs_3p[strand2_start]
        while next_idx >= 0:
            strand2_idxs.append(next_idx)
            next_idx = nbrs_3p[strand2_idxs[-1]]

        # assert that strands are the correct length
        self.assertEqual(expected_strand_length, len(strand1_idxs))
        self.assertEqual(expected_strand_length, len(strand2_idxs))

        for i in range(expected_strand_length - 1):
            # ignore nucleotide distance between domains (on crossover)
            if i == 6:
                continue

            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]
            strand2_nuc_idx1 = strand2_idxs[i]
            strand2_nuc_idx2 = strand2_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]
            s2_cmp1 = cm_poss[strand2_nuc_idx1]
            s2_cmp2 = cm_poss[strand2_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            diff2 = tuple([s2_cmp1[j] - s2_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])
            sqr_dist2 = sum([x**2 for x in diff2])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)
            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist2)

    def test_helix_groups(self) -> None:
        """
        2 double strands of length 7 connected across helices.

        honeycomb                       square
        group a                         group b

                  01234567             01234567
        helix 0   [------+    helix 2
                         |             +------]
                         |             |
        helix 1          |    helix 3  +------>
                  <------+


        Other than placing second strand on new helices in new helix group, same design as basic design,
        so testing the same things essentially.
        """
        helices = [
            sc.Helix(max_offset=7, group="a"),
            sc.Helix(max_offset=7, group="a"),
            sc.Helix(max_offset=7, group="b"),
            sc.Helix(max_offset=7, group="b"),
        ]
        groups = {
            "a": sc.HelixGroup(position=sc.Position3D(0, 0, 0), grid=sc.honeycomb),
            "b": sc.HelixGroup(position=sc.Position3D(100, 0, 0), grid=sc.square),
        }
        design = sc.Design(helices=helices, groups=groups)
        design.draw_strand(0, 0).move(7).cross(1).move(-7)
        design.draw_strand(2, 7).move(-7).cross(3).move(7)  # unlike basic design, put strand on helices 2,3

        # expected values for verification
        expected_num_nucleotides = 7 * 4
        expected_strand_length = 7 * 2

        dat, top = design.to_oxdna_format()
        dat_lines = dat.strip().split("\n")
        top_lines = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat_lines))
        self.assertEqual(expected_num_nucleotides + 1, len(top_lines))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat_lines[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base versor, normal versor, velocity, angular velocity (more info on versors: https://eater.net/quaternions)
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        strand2_idxs = []
        for nuc_idx, line in enumerate(top_lines[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there are only 2 strands
            strand_num = int(data[0])
            self.assertIn(strand_num, [1, 2])
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                if strand_num == 1:
                    strand1_start = nuc_idx
                    strand1_idxs.append(strand1_start)
                else:
                    strand2_start = nuc_idx
                    strand2_idxs.append(strand2_start)

        # reconstruct strands using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        next_idx = nbrs_3p[strand2_start]
        while next_idx >= 0:
            strand2_idxs.append(next_idx)
            next_idx = nbrs_3p[strand2_idxs[-1]]

        # assert that strands are the correct length
        self.assertEqual(expected_strand_length, len(strand1_idxs))
        self.assertEqual(expected_strand_length, len(strand2_idxs))

        for i in range(expected_strand_length - 1):
            # ignore nucleotide distance between domains (on crossover)
            if i == 6:
                continue

            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]
            strand2_nuc_idx1 = strand2_idxs[i]
            strand2_nuc_idx2 = strand2_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]
            s2_cmp1 = cm_poss[strand2_nuc_idx1]
            s2_cmp2 = cm_poss[strand2_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            diff2 = tuple([s2_cmp1[j] - s2_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])
            sqr_dist2 = sum([x**2 for x in diff2])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)
            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist2)

    def test_honeycomb_design(self) -> None:
        """A single strand on a honeycomb grid.
                  0       8
        helix 0   [-------+
                          |
        helix 1   +--------
                  |
        helix 2   +------->
        """
        helices = [
            sc.Helix(grid_position=(1, 1), max_offset=8),
            sc.Helix(grid_position=(0, 1), max_offset=8),
            sc.Helix(grid_position=(0, 2), max_offset=8),
        ]
        design = sc.Design(helices=helices, grid=sc.honeycomb)
        design.draw_strand(0, 0).to(8).cross(1).move(-8).cross(2).to(8)

        # expected values for verification
        expected_num_nucleotides = 8 * 3
        expected_strand_length = 8 * 3

        dat, top = design.to_oxdna_format()
        dat = dat.strip().split("\n")
        top = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat))
        self.assertEqual(expected_num_nucleotides + 1, len(top))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base, normal, velocity, angular velocity
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        for nuc_idx, line in enumerate(top[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there's only 1 strand
            strand_num = int(data[0])
            self.assertEqual(1, strand_num)
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                strand1_start = nuc_idx
                strand1_idxs.append(strand1_start)

        # reconstruct strand using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        # assert that strand is correct length
        self.assertEqual(expected_strand_length, len(strand1_idxs))

        for i in range(expected_strand_length - 1):
            # ignore nucleotide distances between domains (on crossovers)
            if i == 7:
                continue

            if i == 15:
                continue

            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)

    def test_deletion_design(self) -> None:
        """
        0      7
        [---X-->
        """
        helix = [sc.Helix(max_offset=7)]
        design = sc.Design(helices=helix, grid=sc.square)
        design.draw_strand(0, 0).to(7)
        design.add_deletion(helix=0, offset=4)

        # expected values for verification
        expected_num_nucleotides = 6
        expected_strand_length = 6

        dat, top = design.to_oxdna_format()
        dat = dat.strip().split("\n")
        top = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat))
        self.assertEqual(expected_num_nucleotides + 1, len(top))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base, normal, velocity, angular velocity
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        for nuc_idx, line in enumerate(top[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there's only 1 strand
            strand_num = int(data[0])
            self.assertEqual(1, strand_num)
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                strand1_start = nuc_idx
                strand1_idxs.append(strand1_start)

        # reconstruct strand using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        # assert that strand is correct length
        self.assertEqual(expected_strand_length, len(strand1_idxs))

        for i in range(expected_strand_length - 1):
            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)

    def test_insertion_design(self) -> None:
        """
        0      7
            ^ insertion of length 1
        [------>
        """
        helix = [sc.Helix(max_offset=10)]
        design = sc.Design(helices=helix, grid=sc.square)
        design.draw_strand(0, 0).to(7)
        design.add_insertion(helix=0, offset=4, length=1)

        # expected values for verification
        expected_num_nucleotides = 8
        expected_strand_length = 8

        dat, top = design.to_oxdna_format()
        dat = dat.strip().split("\n")
        top = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat))
        self.assertEqual(expected_num_nucleotides + 1, len(top))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base, normal, velocity, angular velocity
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        for nuc_idx, line in enumerate(top[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there's only 1 strand
            strand_num = int(data[0])
            self.assertEqual(1, strand_num)
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                strand1_start = nuc_idx
                strand1_idxs.append(strand1_start)

        # reconstruct strand using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        # assert that strand is correct length
        self.assertEqual(expected_strand_length, len(strand1_idxs))

        for i in range(expected_strand_length - 1):
            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)

    def test_loopout_design(self) -> None:
        """2 strands, one with a loopout
        0      7
            ^ loopout at 4 of length = 4 bases
        [------>
        <------]
        """
        helix = [sc.Helix(max_offset=14)]
        design = sc.Design(helices=helix, grid=sc.square)
        design.draw_strand(0, 0).to(4).loopout(0, 4).to(7)
        design.draw_strand(0, 7).to(0)

        # expected values for verification
        expected_num_nucleotides = 7 * 2 + 4
        expected_strand_1_length = 7 + 4  # strand 1 has loopout of 4
        expected_strand_2_length = 7

        dat, top = design.to_oxdna_format()
        dat = dat.strip().split("\n")
        top = top.strip().split("\n")

        # check length of output files are as expected (matches # of nucleotides plus header size)
        self.assertEqual(expected_num_nucleotides + 3, len(dat))
        self.assertEqual(expected_num_nucleotides + 1, len(top))

        # find relevant values for nucleotides
        cm_poss = []  # center of mass position
        nbrs_3p = []
        nbrs_5p = []

        for line in dat[3:]:
            data = line.strip().split()
            # make sure there are 15 values per line (3 values per vector * 5 vectors per line)
            # order of vectors: center of mass position, backbone base, normal, velocity, angular velocity
            self.assertEqual(15, len(data))

            cm_poss.append(tuple([float(x) for x in data[0:3]]))
            bb_vec = tuple([float(x) for x in data[3:6]])  # backbone base vector
            nm_vec = tuple([float(x) for x in data[6:9]])  # normal vector

            # make sure normal vectors and backbone vectors are unit length
            sqr_bb_vec = sum([x**2 for x in bb_vec])
            sqr_nm_vec = sum([x**2 for x in nm_vec])
            self.assertAlmostEqual(1.0, sqr_bb_vec)
            self.assertAlmostEqual(1.0, sqr_nm_vec)

            for value in data[9:]:  # values for velocity and angular velocity vectors are 0
                self.assertAlmostEqual(0, float(value))

        strand1_idxs = []
        strand2_idxs = []
        for nuc_idx, line in enumerate(top[1:]):
            data = line.strip().split()
            # make sure there are 4 values per line: strand, base, 3' neighbor, 5' neighbor
            self.assertEqual(4, len(data))

            # make sure there are only 2 strands
            strand_num = int(data[0])
            self.assertIn(strand_num, [1, 2])
            # make sure base is valid
            base = data[1]
            self.assertIn(base, ["A", "C", "G", "T"])

            nbrs_3p.append(int(data[2]))
            nbrs_5p.append(int(data[3]))

            # append start of strand (no 5' neighbor) to list of indexes for strand
            neighbor_5 = int(data[3])
            if neighbor_5 == -1:
                if strand_num == 1:
                    strand1_start = nuc_idx
                    strand1_idxs.append(strand1_start)
                else:
                    strand2_start = nuc_idx
                    strand2_idxs.append(strand2_start)

        # reconstruct strands using indices from oxDNA files
        next_idx = nbrs_3p[strand1_start]
        while next_idx >= 0:
            strand1_idxs.append(next_idx)
            next_idx = nbrs_3p[strand1_idxs[-1]]

        next_idx = nbrs_3p[strand2_start]
        while next_idx >= 0:
            strand2_idxs.append(next_idx)
            next_idx = nbrs_3p[strand2_idxs[-1]]

        # assert that strands are the correct length
        self.assertEqual(expected_strand_1_length, len(strand1_idxs))
        self.assertEqual(expected_strand_2_length, len(strand2_idxs))

        # calculate distance between nucleotides preceding and following loopout and confirm that it matches expected distance between nucleotides.
        # loopout here is nucleotides 4 to 7, so check distance between nucleotides 3 to 8
        cm_poss_pre_loopout = cm_poss[strand1_idxs[3]]
        cm_poss_post_loopout = cm_poss[strand1_idxs[8]]
        diff = tuple([cm_poss_pre_loopout[j] - cm_poss_post_loopout[j] for j in range(3)])
        sqr_dist = sum([x**2 for x in diff])
        self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist)

        for i in range(expected_strand_1_length - 1):
            if (
                i in [3, 4, 5, 6, 7]
            ):  # skip nucleotide distances having to do with loopout, as these won't have regular distance between nucleotides (i = 3 denotes distance from 3 to 4, which includes loopout)
                continue

            strand1_nuc_idx1 = strand1_idxs[i]
            strand1_nuc_idx2 = strand1_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s1_cmp1 = cm_poss[strand1_nuc_idx1]
            s1_cmp2 = cm_poss[strand1_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff1 = tuple([s1_cmp1[j] - s1_cmp2[j] for j in range(3)])
            sqr_dist1 = sum([x**2 for x in diff1])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist1)

        for i in range(expected_strand_2_length - 1):  # check adjacent nucleotide distances for second strand
            strand2_nuc_idx1 = strand2_idxs[i]
            strand2_nuc_idx2 = strand2_idxs[i + 1]

            # find the center of mass for adjacent nucleotides
            s2_cmp1 = cm_poss[strand2_nuc_idx1]
            s2_cmp2 = cm_poss[strand2_nuc_idx2]

            # calculate and verify squared distance between adjacent nucleotides in a domain
            diff2 = tuple([s2_cmp1[j] - s2_cmp2[j] for j in range(3)])
            sqr_dist2 = sum([x**2 for x in diff2])

            self.assertAlmostEqual(self.EXPECTED_ADJ_NUC_CM_DIST2, sqr_dist2)

    def test_file_output(self) -> None:
        # Arbitrary design
        helix = [sc.Helix(max_offset=14)]
        design = sc.Design(helices=helix, grid=sc.square)
        design.draw_strand(0, 0).to(4).loopout(0, 4).to(7)
        design.draw_strand(0, 7).to(0)

        scriptname = os.path.basename(sys.argv[0])[:-3]

        dat, top = design.to_oxdna_format()

        with tempfile.TemporaryDirectory() as tmpdir:
            # First, write to the directory, in which case the names should be the script name
            design.write_oxdna_files(directory=tmpdir)
            with open(tmpdir + "/" + scriptname + ".top") as f:
                self.assertEqual(top, f.read())
            with open(tmpdir + "/" + scriptname + ".dat") as f:
                self.assertEqual(dat, f.read())

            # Now, write, to a specific filename without extensions
            design.write_oxdna_files(directory=tmpdir, filename_no_extension="oxdna-Export with spaces in name")
            with open(tmpdir + "/oxdna-Export with spaces in name.top") as f:
                self.assertEqual(top, f.read())

            with open(tmpdir + "/oxdna-Export with spaces in name.dat") as f:
                self.assertEqual(dat, f.read())

    def test_unknown_bases(self) -> None:
        """Unknown bases of partly assigned sequences are written as T, as for strands without a sequence."""
        design = sc.Design(helices=[sc.Helix(max_offset=20) for _ in range(2)], grid=sc.square)
        design.draw_strand(0, 0).extension_5p(2).move(4).loopout(1, 2).move(-4).extension_3p(2).with_sequence(
            "?AA?GT?CGG?AC?", assign_complement=False
        )
        _, top = design.to_oxdna_format()
        self.assertEqual("TAATGTTCGGTACT", "".join(line.split()[1] for line in top.strip().split("\n")[1:]))
        self.assertEqual("?AA?GT?CGG?AC?", design.strands[0].dna_sequence)

    def test_helix_without_max_offset(self) -> None:
        """One helix has no domains, and the others get theirs after the design is created."""
        design = sc.Design(helices=[sc.Helix() for _ in range(3)], grid=sc.square)
        design.draw_strand(0, 0).move(8).cross(1).move(-8)
        self.assertIsNone(design.helices[0].max_offset)
        self.assertIsNone(design.helices[2].max_offset)
        _, top = design.to_oxdna_format()
        self.assertEqual("16 1", top.split("\n")[0])
        self.assertEqual(16, len(design.to_oxview_json()["systems"][0]["strands"][0]["monomers"]))

    def test_a3_points_from_3p_to_5p(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=32) for _ in range(2)], grid=sc.square)
        design.draw_strand(0, 0).extension_5p(3).move(8).loopout(1, 4).move(-8).extension_3p(3)
        nucleotides = _convert_design_to_oxdna_system(design).strands[0].nucleotides
        # leave out the bases next to a turn of the strand
        for i in [0, 1, *range(3, 10), 11, 12, 13, *range(15, 22), 23, 24]:
            with self.subTest(i=i):
                step = (nucleotides[i + 1].center - nucleotides[i].center).normalize()
                self.assertAlmostEqual(-1, step.dot(nucleotides[i].n), places=5)


class TestPlateMaps(unittest.TestCase):
    def setUp(self) -> None:
        helices = [sc.Helix(max_offset=100)]
        self.design = sc.Design(helices=helices, strands=[], grid=sc.square)
        self.design.draw_strand(0, 0).move(10).with_name("strand 0").with_vendor_fields(plate="plate 1", well="A1")
        self.design.draw_strand(0, 10).move(10).with_name("strand 1").with_vendor_fields(plate="plate 1", well="A2")
        self.design.draw_strand(0, 20).move(10).with_name("strand 2").with_vendor_fields(plate="plate 1", well="B2")
        self.design.draw_strand(0, 30).move(10).with_name("strand 3").with_vendor_fields(plate="plate 1", well="B3")
        self.design.draw_strand(0, 40).move(10).with_name("strand 4").with_vendor_fields(plate="plate 1", well="D7")

    def test_plate_map_markdown(self) -> None:
        plate_maps = self.design.plate_maps()
        self.assertEqual(1, len(plate_maps))
        plate_map = plate_maps[0]
        actual_md = plate_map.to_table().strip()
        expected_md = """
### plate "plate 1"
|     | 1        | 2        | 3        | 4   | 5   | 6   | 7        | 8   | 9   | 10   | 11   | 12   |
|:----|:---------|:---------|:---------|:----|:----|:----|:---------|:----|:----|:-----|:-----|:-----|
| A   | strand 0 | strand 1 |          |     |     |     |          |     |     |      |      |      |
| B   |          | strand 2 | strand 3 |     |     |     |          |     |     |      |      |      |
| C   |          |          |          |     |     |     |          |     |     |      |      |      |
| D   |          |          |          |     |     |     | strand 4 |     |     |      |      |      |
| E   |          |          |          |     |     |     |          |     |     |      |      |      |
| F   |          |          |          |     |     |     |          |     |     |      |      |      |
| G   |          |          |          |     |     |     |          |     |     |      |      |      |
| H   |          |          |          |     |     |     |          |     |     |      |      |      |
""".strip()
        self.assertEqual(expected_md, actual_md)


class TestExtension(unittest.TestCase):
    def test_to_json_serializable__extension_key_contains_num_bases(self) -> None:
        ext = sc.Extension(5)
        result = ext.to_json_serializable(False)
        self.assertEqual(result[sc.extension_key], 5)

    def test_to_json_serializable__no_display_length_key_when_default_display_length(self) -> None:
        ext = sc.Extension(5)
        result = ext.to_json_serializable(False)
        self.assertNotIn(sc.display_length_key, result)

    def test_to_json_serializable__no_display_angle_key_when_default_display_angle(self) -> None:
        ext = sc.Extension(5)
        result = ext.to_json_serializable(False)
        self.assertNotIn(sc.display_angle_key, result)

    def test_to_json_serializable__no_name_key_when_default_name(self) -> None:
        ext = sc.Extension(5)
        result = ext.to_json_serializable(False)
        self.assertNotIn(sc.domain_name_key, result)

    def test_to_json_serializable__no_label_key_when_default_label(self) -> None:
        ext = sc.Extension(5)
        result = ext.to_json_serializable(False)
        self.assertNotIn(sc.domain_label_key, result)

    def test_to_json_serializable__display_length_key_contains_non_default_display_length(self) -> None:
        ext = sc.Extension(5, display_length=1.9)
        result = ext.to_json_serializable(False)
        self.assertEqual(result[sc.display_length_key], 1.9)

    def test_to_json_serializable__display_angle_key_contains_non_default_display_angle(self) -> None:
        ext = sc.Extension(5, display_angle=39.9)
        result = ext.to_json_serializable(False)
        self.assertEqual(result[sc.display_angle_key], 39.9)

    def test_to_json_serializable__name_key_contains_non_default_name(self) -> None:
        ext = sc.Extension(5, name="A")
        result = ext.to_json_serializable(False)
        self.assertEqual(result[sc.domain_name_key], "A")

    def test_to_json_serializable__label_key_contains_non_default_name(self) -> None:
        ext = sc.Extension(5, label="ext1")
        result = ext.to_json_serializable(False)
        self.assertEqual(result[sc.domain_label_key], "ext1")


class TestBasePairs(unittest.TestCase):
    def setUp(self) -> None:
        """
        X shows position of mismatches
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        0 [-->[-->    [-->    [-->    [-->
           <] <--------]   <-]      <-]     <] <]
               X
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        1     [----------->   [-->
                  <--] <-----------]
                    X
        """
        helices = [sc.Helix(max_offset=40) for _ in range(2)]
        self.design = sc.Design(helices=helices)
        # helix 0 forward
        self.design.draw_strand(0, 0).move(4).with_sequence("AAAA")
        self.design.draw_strand(0, 4).move(4).with_sequence("AAAA")
        self.design.draw_strand(0, 12).move(4).with_sequence("AAAA")
        self.design.draw_strand(0, 20).move(4).with_sequence("AAAA")
        self.design.draw_strand(0, 28).move(4).with_sequence("AAAA")
        # helix 0 reverse
        self.design.draw_strand(0, 3).move(-2).with_sequence("TT")
        self.design.draw_strand(0, 14).to(4).with_sequence("TTTTTTTTCT")
        self.design.draw_strand(0, 20).to(17).with_sequence("TTT")
        self.design.draw_strand(0, 29).to(26).with_sequence("TTT")
        self.design.draw_strand(0, 36).to(34).with_sequence("TT")
        self.design.draw_strand(0, 39).to(37).with_sequence("TT")
        # helix 1 forward
        self.design.draw_strand(1, 4).to(17).with_sequence("A" * 13)
        self.design.draw_strand(1, 20).to(24).with_sequence("A" * 4)
        # helix 1 reverse
        self.design.draw_strand(1, 12).to(8).with_sequence("TGTT")
        self.design.draw_strand(1, 26).to(13).with_sequence("T" * 13)

    def test_find_overlapping_domains(self) -> None:
        d01f = self.design.strands[0].domains[0]
        d02f = self.design.strands[1].domains[0]
        d03f = self.design.strands[2].domains[0]
        d04f = self.design.strands[3].domains[0]
        d05f = self.design.strands[4].domains[0]

        d01r = self.design.strands[5].domains[0]
        d02r = self.design.strands[6].domains[0]
        d03r = self.design.strands[7].domains[0]
        d04r = self.design.strands[8].domains[0]
        d05r = self.design.strands[9].domains[0]
        d06r = self.design.strands[10].domains[0]

        d11f = self.design.strands[11].domains[0]
        d12f = self.design.strands[12].domains[0]

        d11r = self.design.strands[13].domains[0]
        d12r = self.design.strands[14].domains[0]

        overlapping_domains_h0 = sc.find_overlapping_domains_on_helix(self.design.helices[0])
        overlapping_domains_h1 = sc.find_overlapping_domains_on_helix(self.design.helices[1])

        self.assertEqual(len(overlapping_domains_h0), 4)
        self.assertEqual(len(overlapping_domains_h1), 3)

        self.assertIn((d01f, d01r), overlapping_domains_h0)
        self.assertIn((d02f, d02r), overlapping_domains_h0)
        self.assertIn((d03f, d02r), overlapping_domains_h0)
        self.assertIn((d05f, d04r), overlapping_domains_h0)

        self.assertIn((d11f, d11r), overlapping_domains_h1)
        self.assertIn((d11f, d12r), overlapping_domains_h1)
        self.assertIn((d12f, d12r), overlapping_domains_h1)
        """
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        0 [-->[-->    [-->    [-->    [-->
           <] <--------]   <-]      <-]     <] <]

                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        1     [----------->   [-->
                  <--] <-----------]
        """

    def test_design_base_pairs_mismatches(self) -> None:
        base_pairs = self.design.base_pairs(allow_mismatches=True)
        self.assertEqual(len(base_pairs), 2)
        self.assertEqual(len(base_pairs[0]), 9)
        self.assertEqual(len(base_pairs[1]), 12)

        # d01f, d01r
        self.assertIn(1, base_pairs[0])
        self.assertIn(2, base_pairs[0])

        # d02f, d02r
        self.assertIn(4, base_pairs[0])
        self.assertIn(5, base_pairs[0])
        self.assertIn(6, base_pairs[0])
        self.assertIn(7, base_pairs[0])

        # d03f, d02r
        self.assertIn(12, base_pairs[0])
        self.assertIn(13, base_pairs[0])

        # d05f, d04r
        self.assertIn(28, base_pairs[0])

        # d11f, d11r
        self.assertIn(8, base_pairs[1])
        self.assertIn(9, base_pairs[1])
        self.assertIn(10, base_pairs[1])
        self.assertIn(11, base_pairs[1])

        # d11f, d12r
        self.assertIn(13, base_pairs[1])
        self.assertIn(14, base_pairs[1])
        self.assertIn(15, base_pairs[1])
        self.assertIn(16, base_pairs[1])

        # d12f, d12r
        self.assertIn(20, base_pairs[1])
        self.assertIn(21, base_pairs[1])
        self.assertIn(22, base_pairs[1])
        self.assertIn(23, base_pairs[1])
        """
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        0 [-->[-->    [-->    [-->    [-->
           <] <--------]   <-]      <-]     <] <]

                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        1     [----------->   [-->
                  <--] <-----------]
        """

    def test_design_base_pairs_no_mismatches(self) -> None:
        base_pairs = self.design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 2)
        self.assertEqual(len(base_pairs[0]), 8)
        self.assertEqual(len(base_pairs[1]), 11)

        # d01f, d01r
        self.assertIn(1, base_pairs[0])
        self.assertIn(2, base_pairs[0])

        # d02f, d02r
        self.assertIn(4, base_pairs[0])
        # self.assertIn(5, base_pairs[0]) # mismatch
        self.assertIn(6, base_pairs[0])
        self.assertIn(7, base_pairs[0])

        # d03f, d02r
        self.assertIn(12, base_pairs[0])
        self.assertIn(13, base_pairs[0])

        # d05f, d04r
        self.assertIn(28, base_pairs[0])

        # d11f, d11r
        self.assertIn(8, base_pairs[1])
        self.assertIn(9, base_pairs[1])
        # self.assertIn(10, base_pairs[1]) # mismatch
        self.assertIn(11, base_pairs[1])

        # d11f, d12r
        self.assertIn(13, base_pairs[1])
        self.assertIn(14, base_pairs[1])
        self.assertIn(15, base_pairs[1])
        self.assertIn(16, base_pairs[1])

        # d12f, d12r
        self.assertIn(20, base_pairs[1])
        self.assertIn(21, base_pairs[1])
        self.assertIn(22, base_pairs[1])
        self.assertIn(23, base_pairs[1])
        """
        X shows position of mismatches
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        0 [-->[-->    [-->    [-->    [-->
           <] <--------]   <-]      <-]     <] <]
               X
                    111111111122222222223333333333
          0123456789012345678901234567890123456789
        1     [----------->   [-->
                  <--] <-----------]
                    X
        """

    def test_design_base_pairs_no_dna(self) -> None:
        """
          0123456789
        0 [-------->
          <---]<---]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(10)
        design.draw_strand(0, 5).move(-5)
        design.draw_strand(0, 10).move(-5)

        base_pairs = design.base_pairs()
        self.assertEqual(len(base_pairs), 1)
        self.assertEqual(len(base_pairs[0]), 10)

        for offset in range(10):
            self.assertIn(offset, base_pairs[0])

    def test_design_base_pairs_dna_on_some_strands_and_mismatches(self) -> None:
        """
          0123456789
          AAAAAAAAAA
        0 [-------->
          <---]<---]
          TTCTT
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(10).with_sequence("A" * 10)
        design.draw_strand(0, 5).move(-5).with_sequence("TTCTT")
        design.draw_strand(0, 10).move(-5)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 1)
        self.assertEqual(len(base_pairs[0]), 9)

        for offset in range(10):
            if offset != 2:
                self.assertIn(offset, base_pairs[0])

    def test_design_base_pairs_deletions_insertions(self) -> None:
        """
          0123456789
                AA
          A  AAAAAAA
        0 [XX---II->
          <-XX]<-II]
          TT  TTTTTT
                 TT
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(10).with_deletions([1, 2]).with_insertions([(6, 1), (7, 1)]).with_sequence(
            "A" * 10
        )
        design.draw_strand(0, 5).move(-5).with_deletions([2, 3]).with_sequence("TTT")
        design.draw_strand(0, 10).move(-5).with_insertions([(7, 1), (8, 1)]).with_sequence("T" * 7)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 1)
        self.assertEqual(len(base_pairs[0]), 5)

        self.assertIn(0, base_pairs[0])
        self.assertIn(4, base_pairs[0])
        self.assertIn(5, base_pairs[0])
        self.assertIn(7, base_pairs[0])
        self.assertIn(9, base_pairs[0])

    def test_design_base_pairs_deletions_insertions_mismatch_in_insertion(self) -> None:
        """
          0123456789
                AA
          A  AAAAAAA
        0 [XX---II->
          <-XX]<-II]
          TT  TTTTTT
                 CT
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(10).with_deletions([1, 2]).with_insertions([(6, 1), (7, 1)]).with_sequence(
            "A" * 10
        )
        design.draw_strand(0, 5).move(-5).with_deletions([2, 3]).with_sequence("TTT")
        design.draw_strand(0, 10).move(-5).with_insertions([(7, 1), (8, 1)]).with_sequence("TTTCTTT")

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 1)
        self.assertEqual(len(base_pairs[0]), 4)

        self.assertIn(0, base_pairs[0])
        self.assertIn(4, base_pairs[0])
        self.assertIn(5, base_pairs[0])
        self.assertIn(9, base_pairs[0])

    def test_no_base_pairs(self) -> None:
        """
        0123456789
        [-->
             <--]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(4)
        design.draw_strand(0, 9).move(-4)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 0)

    def test_no_base_pairs_only_forward_strand(self) -> None:
        """
        0123456789
        [-->
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 0).move(4)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 0)

    def test_no_base_pairs_only_reverse_strand(self) -> None:
        """
        0123456789
            <--]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 8).move(-4)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 0)

    def test_base_pairs_on_forward_strand_ahead_of_reverse_strand(self) -> None:
        """
        0123456789
          [---->
        <----]
        """
        design = sc.Design(helices=[sc.Helix(max_offset=100)])
        design.draw_strand(0, 2).move(6)
        design.draw_strand(0, 6).move(-6)

        base_pairs = design.base_pairs(allow_mismatches=False)
        self.assertEqual(len(base_pairs), 1)
        self.assertEqual(len(base_pairs[0]), 4)

        self.assertIn(2, base_pairs[0])
        self.assertIn(3, base_pairs[0])
        self.assertIn(4, base_pairs[0])
        self.assertIn(5, base_pairs[0])


class TestInsertionDeletionPreservesDNA(unittest.TestCase):
    """Adding or removing an insertion or deletion should only change bases at its offset."""

    @staticmethod
    def design_with(seq: str, seq_reverse: str | None = None, **kwargs: Any) -> sc.Design:
        # one or two strands from 0 to 8 on helix 0
        design = sc.Design(helices=[sc.Helix(max_offset=20) for _ in range(2)], grid=sc.square)
        deletions = kwargs.get("deletions", [])
        insertions = kwargs.get("insertions", [])
        for sequence, start, delta in [(seq, 0, 8), (seq_reverse, 8, -8)]:
            if sequence is not None:
                (
                    design.draw_strand(0, start)
                    .move(delta)
                    .with_deletions(deletions)
                    .with_insertions(insertions)
                    .with_sequence(sequence)
                )
        return design

    def check(self, design: sc.Design, *seqs: str) -> None:
        self.assertEqual(list(seqs), [strand.dna_sequence for strand in design.strands])
        # design can be written and read back
        design2 = sc.Design.from_scadnano_json_str(design.to_json())
        self.assertEqual(list(seqs), [strand.dna_sequence for strand in design2.strands])

    def test_add_deletion(self) -> None:
        design = self.design_with("ACGTTGCA", "TGCAACGT")
        design.add_deletion(helix=0, offset=3)
        self.check(design, "ACGTGCA", "TGCACGT")
        design.add_deletion(helix=0, offset=3)  # already there, so no change
        self.assertEqual([3], design.strands[0].bound_domains()[0].deletions)
        self.check(design, "ACGTGCA", "TGCACGT")

    def test_remove_deletion(self) -> None:
        design = self.design_with("ACGTGCA", "TGCACGT", deletions=[3])
        design.remove_deletion(helix=0, offset=3)
        self.assertEqual([], design.strands[0].bound_domains()[0].deletions)
        self.check(design, "ACG?TGCA", "TGCA?CGT")

    def test_add_insertion(self) -> None:
        design = self.design_with("ACGTTGCA", "TGCAACGT")
        design.add_insertion(helix=0, offset=3, length=2)
        self.check(design, "ACGT??TGCA", "TGCA??ACGT")

    def test_remove_insertion(self) -> None:
        design = self.design_with("ACGTCCTGCA", "TGCAGGACGT", insertions=[(3, 2)])
        design.remove_insertion(helix=0, offset=3)
        self.assertEqual([], design.strands[0].bound_domains()[0].insertions)
        self.check(design, "ACGTTGCA", "TGCAACGT")

    def test_remove_nonexistent_raises(self) -> None:
        design = self.design_with("ACGTTGCA")
        with self.assertRaises(sc.IllegalDesignError):
            design.remove_deletion(helix=0, offset=3)
        with self.assertRaises(sc.IllegalDesignError):
            design.remove_insertion(helix=0, offset=3)
        with self.assertRaises(sc.IllegalDesignError):
            design.remove_deletion(helix=0, offset=12)

    def test_no_dna(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=20)], grid=sc.square)
        design.draw_strand(0, 0).move(8)
        design.add_deletion(helix=0, offset=3)
        self.assertIsNone(design.strands[0].dna_sequence)

    def test_deletion_and_insertion_at_same_offset(self) -> None:
        design = self.design_with("ACGTTGCA", "TGCAACGT")
        design.add_insertion(helix=0, offset=3, length=2)
        design.add_deletion(helix=0, offset=3)
        self.check(design, "ACGT?TGCA", "TGCA?ACGT")
        design.remove_insertion(helix=0, offset=3)
        self.check(design, "ACGTGCA", "TGCACGT")

    def test_deletion_or_insertion_already_outside_of_domain(self) -> None:
        # setting start or end directly does not remove deletions and insertions
        for set_new_end in [lambda _, dom: setattr(dom, "end", 6), lambda _, dom: setattr(dom, "start", 4)]:
            for outside in [{"deletions": [3, 6]}, {"insertions": [(3, 1), (6, 1)]}]:
                design = sc.Design(helices=[sc.Helix(max_offset=20)], grid=sc.square)
                builder = design.draw_strand(0, 0).move(10)
                builder.with_deletions(outside.get("deletions", []))
                builder.with_insertions(outside.get("insertions", []))
                domain = design.strands[0].bound_domains()[0]
                set_new_end(design, domain)
                design.add_deletion(helix=0, offset=5)
                design.add_insertion(helix=0, offset=4, length=2)
                self.assertIn(5, domain.deletions)
                self.assertIn((4, 2), domain.insertions)

    def test_dna_already_has_wrong_length(self) -> None:
        # setting insertions directly does not change the DNA sequence
        design = self.design_with("ACGTTGCA")
        design.strands[0].bound_domains()[0].insertions = [(3, 2)]
        design.add_deletion(helix=0, offset=5)
        self.assertEqual("ACGTTGCA", design.strands[0].dna_sequence)
        design.strands[0].set_dna_sequence("ACGTACGTA")
        self.check(design, "ACGTACGTA")

    def test_internal_modifications_stay_on_their_bases(self) -> None:
        mods = [sc.ModificationInternal(display_text=text, vendor_code=f"/i{text}/") for text in "ABCD"]

        def new_design() -> sc.Design:
            design = sc.Design(helices=[sc.Helix(max_offset=20) for _ in range(2)], grid=sc.square)
            design.draw_strand(0, 0).move(8).cross(1).move(-8).with_sequence("ACGTTGCAACGTTGCA")
            for idx, mod in zip([1, 3, 5, 10], mods):
                design.strands[0].set_modification_internal(idx, mod)
            return design

        design = new_design()
        design.add_deletion(helix=0, offset=3)
        self.assertEqual({1: mods[0], 4: mods[2], 9: mods[3]}, design.strands[0].modifications_int)
        self.check(design, "ACGTGCAACGTTGCA")

        design = new_design()
        design.add_insertion(helix=0, offset=3, length=2)
        self.assertEqual({1: mods[0], 3: mods[1], 7: mods[2], 12: mods[3]}, design.strands[0].modifications_int)


class TestHelixRollRelax(unittest.TestCase):
    def setUp(self) -> None:
        """
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+
              |         |           |
        1 <---+<--------+<----------+
        """
        self.design2h = sc.Design(helices=[sc.Helix(max_offset=50) for _ in range(2)])
        # helix 0 forward
        self.design2h.draw_strand(0, 0).move(5).cross(1).move(-5)
        self.design2h.draw_strand(0, 5).move(10).cross(1).move(-10)
        self.design2h.draw_strand(0, 15).move(12).cross(1).move(-12)

        """
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+
              |         |           |
        1 <---+         |<----------+
                        |
        2      <--------+
        """
        self.design3helix3strand = sc.Design(helices=[sc.Helix(max_offset=50) for _ in range(3)])
        # helix 0 forward
        self.design3helix3strand.draw_strand(0, 0).move(5).cross(1).move(-5)
        self.design3helix3strand.draw_strand(0, 5).move(10).cross(2).move(-10)
        self.design3helix3strand.draw_strand(0, 15).move(12).cross(1).move(-12)

    def test_3_helix_2_crossovers(self) -> None:
        """
          0         1
          012345678901234
        0 [---+[------+
              |       |
        1 <---+       |
                      |
        2      <------+
        """
        helices = [sc.Helix(max_offset=60) for _ in range(3)]
        helices[2].grid_position = (1, 0)
        design3h = sc.Design(helices=helices, grid=sc.square)
        design3h.draw_strand(0, 0).move(5).cross(1).move(-5)
        design3h.draw_strand(0, 5).move(8).cross(2).move(-8)
        f1 = 4 / 10.5
        f2 = 12 / 10.5
        a1 = f1 * 360 % 360
        a2 = f2 * 360 % 360

        # rules for angles:
        # - add 150 if on reverse strand to account for minor groove
        # - subtract angle of helix crossover is connecting to

        ave_h0 = (a1 - 180 + a2 - 90) / 2  # helix 1 at 180 degrees, helix 2 at 90 degrees
        exp_h0_roll = (-ave_h0) % 360

        ave_h1 = a1 + 150  # helix 0 at 0 degrees relative to helix 1
        exp_h1_roll = (-ave_h1) % 360

        ave_h2 = a2 + 150 - (-90)  # helix 0 at -90 degrees relative to helix 2
        exp_h2_roll = (-ave_h2) % 360

        design3h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, design3h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, design3h.helices[1].roll)
        self.assertAlmostEqual(exp_h2_roll, design3h.helices[2].roll)

    def test_3_helix_2_crossovers_1_loopout_crossovers_method(self) -> None:
        """
          0         1          2
          012345678901234567890
        0 [---+[------+[------+
              |       |        \
        1 <---+       |        |
                      |        /
        2      <------+<------+
        """
        helices = [sc.Helix(max_offset=60) for _ in range(3)]
        helices[2].grid_position = (1, 0)
        design3h = sc.Design(helices=helices, grid=sc.square)
        design3h.draw_strand(0, 0).move(5).cross(1).move(-5)
        design3h.draw_strand(0, 5).move(8).cross(2).move(-8)
        design3h.draw_strand(0, 13).move(8).loopout(2, 3).move(-8)

        crossover_addresses_h0 = helices[0].crossover_addresses(design3h.helices)
        crossover_addresses_h1 = helices[1].crossover_addresses(design3h.helices)
        crossover_addresses_h2 = helices[2].crossover_addresses(design3h.helices)

        self.assertEqual(2, len(crossover_addresses_h0))
        self.assertEqual(1, len(crossover_addresses_h1))
        self.assertEqual(1, len(crossover_addresses_h2))

        self.assertEqual((1, 4, True), crossover_addresses_h0[0])
        self.assertEqual((2, 12, True), crossover_addresses_h0[1])

        self.assertEqual((0, 4, False), crossover_addresses_h1[0])

        self.assertEqual((0, 12, False), crossover_addresses_h2[0])

    def test_3_helix_2_crossovers_1_loopout(self) -> None:
        """
          0         1          2
          012345678901234567890
        0 [---+[------+[------+
              |       |        \
        1 <---+       |        |
                      |        /
        2      <------+<------+
        """
        helices = [sc.Helix(max_offset=60) for _ in range(3)]
        helices[2].grid_position = (1, 0)
        design3h = sc.Design(helices=helices, grid=sc.square)
        design3h.draw_strand(0, 0).move(5).cross(1).move(-5)
        design3h.draw_strand(0, 5).move(8).cross(2).move(-8)
        design3h.draw_strand(0, 13).move(8).loopout(2, 3).move(-8)
        f1 = 4 / 10.5
        f2 = 12 / 10.5
        a1 = f1 * 360 % 360
        a2 = f2 * 360 % 360

        # rules for angles:
        # - add 150 if on reverse strand to account for minor groove
        # - subtract angle of helix crossover is connecting to

        ave_h0 = (a1 - 180 + a2 - 90) / 2  # helix 1 at 180 degrees, helix 2 at 90 degrees
        exp_h0_roll = (-ave_h0) % 360

        ave_h1 = a1 + 150  # helix 0 at 0 degrees relative to helix 1
        exp_h1_roll = (-ave_h1) % 360

        ave_h2 = a2 + 150 - (-90)  # helix 0 at -90 degrees relative to helix 2
        exp_h2_roll = (-ave_h2) % 360

        design3h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, design3h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, design3h.helices[1].roll)
        self.assertAlmostEqual(exp_h2_roll, design3h.helices[2].roll)

    def test_3_helix_6_crossover(self) -> None:
        """
          0         1         2         3         4         5         6
          012345678901234567890123456789012345678901234567890123456789
        0 [---+[--------+[----------+[------+[--------+[--------+
              |         |           |       |         |         |
        1 <---+<--------+<----------+       |         |         |
                                            |         |         |
        2                            <------+<--------+<--------+
        """
        helices = [sc.Helix(max_offset=60) for _ in range(3)]
        helices[2].grid_position = (1, 0)
        design3h = sc.Design(helices=helices, grid=sc.square)
        design3h.draw_strand(0, 0).move(5).cross(1).move(-5)
        design3h.draw_strand(0, 5).move(10).cross(1).move(-10)
        design3h.draw_strand(0, 15).move(12).cross(1).move(-12)
        design3h.draw_strand(0, 27).move(7).cross(2).move(-7)
        design3h.draw_strand(0, 34).move(10).cross(2).move(-10)
        design3h.draw_strand(0, 44).move(10).cross(2).move(-10)

        f1 = 4 / 10.5
        f2 = 14 / 10.5
        f3 = 26 / 10.5
        f4 = 33 / 10.5
        f5 = 43 / 10.5
        f6 = 53 / 10.5
        a1 = f1 * 360 % 360
        a2 = f2 * 360 % 360
        a3 = f3 * 360 % 360
        a4 = f4 * 360 % 360
        a5 = f5 * 360 % 360
        a6 = f6 * 360 % 360

        # rules for angles:
        # - add 150 if on reverse strand to account for minor groove
        # - subtract angle of helix crossover is connecting to

        ave_h0 = (a1 - 180 + a2 - 180 + a3 - 180 + a4 - 90 + a5 - 90 + a6 - 90) / 6
        exp_h0_roll = (-ave_h0) % 360

        ave_h1 = (a1 + 150 + a2 + 150 + a3 + 150) / 3
        exp_h1_roll = (-ave_h1) % 360

        ave_h2 = (a4 + 150 - (-90) + a5 + 150 - (-90) + a6 + 150 - (-90)) / 3
        exp_h2_roll = (-ave_h2) % 360

        design3h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, design3h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, design3h.helices[1].roll)
        self.assertAlmostEqual(exp_h2_roll, design3h.helices[2].roll)

    def test_2_helix_no_crossover(self) -> None:
        """
          0         1         2
          012345678901234567890
        0 [--->[-------->

        1 <---]<--------]
        """
        initial_roll = 30.0
        helices = [sc.Helix(max_offset=60, roll=initial_roll) for _ in range(2)]
        design2h = sc.Design(helices=helices, grid=sc.square)
        design2h.draw_strand(0, 0).move(5)
        design2h.draw_strand(0, 5).move(10)
        design2h.draw_strand(1, 5).move(-5)
        design2h.draw_strand(1, 15).move(-10)

        design2h.relax_helix_rolls()

        self.assertAlmostEqual(initial_roll, design2h.helices[0].roll)
        self.assertAlmostEqual(initial_roll, design2h.helices[1].roll)

    def test_2_helix_3_crossover(self) -> None:
        f1 = 4 / 10.5
        f2 = 14 / 10.5
        f3 = 26 / 10.5
        a1 = f1 * 360 % 360
        a2 = f2 * 360 % 360
        a3 = f3 * 360 % 360

        # rules for angles:
        # - add 150 if on reverse strand to account for minor groove
        # - subtract angle of helix crossover is connecting to

        ave_h0 = (a1 - 180 + a2 - 180 + a3 - 180) / 3
        ave_h1 = (a1 + 150 + a2 + 150 + a3 + 150) / 3
        exp_h0_roll = (-ave_h0) % 360
        exp_h1_roll = (-ave_h1) % 360

        self.design2h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, self.design2h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, self.design2h.helices[1].roll)

    def test_2_helix_3_crossover_and_intrahelix_crossovers(self) -> None:
        """1         2         3
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+[--+c+-->
              |         |           |
        1 [---+<--------+<----------+<--+c+--]
        """
        self.design2h.draw_strand(0, 27).move(4).cross(0, 32).move(4)
        self.design2h.draw_strand(1, 36).move(-4).cross(1, 31).move(-4)

        f1 = 4 / 10.5
        f2 = 14 / 10.5
        f3 = 26 / 10.5
        a1 = f1 * 360 % 360
        a2 = f2 * 360 % 360
        a3 = f3 * 360 % 360

        # rules for angles:
        # - add 150 if on reverse strand to account for minor groove
        # - subtract angle of helix crossover is connecting to

        ave_h0 = (a1 - 180 + a2 - 180 + a3 - 180) / 3
        ave_h1 = (a1 + 150 + a2 + 150 + a3 + 150) / 3
        exp_h0_roll = (-ave_h0) % 360
        exp_h1_roll = (-ave_h1) % 360

        self.design2h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, self.design2h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, self.design2h.helices[1].roll)

    def test_2_helix_2_crossovers_call_relax_twice(self) -> None:
        """
          0         1
          012345678901234
        0 [---+[-----+
              |      |
        1 [---+<-----+
        """
        helices = [sc.Helix(max_offset=11) for _ in range(2)]
        design2h = sc.Design(helices=helices, grid=sc.square)
        design2h.draw_strand(0, 0).move(5).cross(1).move(-5)
        design2h.draw_strand(0, 5).move(6).cross(1).move(-6)

        exp_h0_roll = 120.0
        exp_h1_roll = 150.0

        design2h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, design2h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, design2h.helices[1].roll)

        # test for bug that reset roll; if called twice in a row it should have no effect the second time
        design2h.relax_helix_rolls()

        self.assertAlmostEqual(exp_h0_roll, design2h.helices[0].roll)
        self.assertAlmostEqual(exp_h1_roll, design2h.helices[1].roll)

    def test_backbone_angle_at_offset_starts_at_min_offset(self) -> None:
        helix = sc.Helix(min_offset=2, max_offset=20, roll=30)
        geometry = sc.Geometry()
        self.assertAlmostEqual(30, helix.backbone_angle_at_offset(2, True, geometry))
        self.assertAlmostEqual(180, helix.backbone_angle_at_offset(2, False, geometry))
        self.assertAlmostEqual(30 + 7 * 360 / 10.5, helix.backbone_angle_at_offset(9, True, geometry))

    def test_backbone_angle_at_offset_insertions_deletions(self) -> None:
        """
        Insertions and deletions count only at offsets strictly before the given offset, and those
        shared by the forward and reverse domains count only once.
        """
        design = sc.Design(helices=[sc.Helix(max_offset=20)], grid=sc.square)
        design.draw_strand(0, 0).move(20)
        design.draw_strand(0, 20).move(-20)
        design.add_deletion(0, 4)
        design.add_insertion(0, 6, 3)
        helix = design.helices[0]
        for domain in helix.domains:
            self.assertEqual([4], domain.deletions)
            self.assertEqual([(6, 3)], domain.insertions)

        for offset, num_bases in [(4, 4), (5, 4), (6, 5), (7, 9), (9, 11)]:
            with self.subTest(offset=offset):
                expected = num_bases * 360 / 10.5 % 360
                actual = helix.backbone_angle_at_offset(offset, True, design.geometry)
                self.assertAlmostEqual(expected, actual)

    def test_relax_insertions_deletions_min_offset(self) -> None:
        """
        min_offset is 2 on both helices; helix 0 has a deletion (X) at 4 and 3 insertions (I) at 6
          0123456789
        0   [-X-I--+
                   |
        1   <------+
        """
        helices = [sc.Helix(min_offset=2, max_offset=20) for _ in range(2)]
        design = sc.Design(helices=helices, grid=sc.square)
        design.draw_strand(0, 2).move(8).cross(1).move(-8)
        design.add_deletion(0, 4)
        design.add_insertion(0, 6, 3)

        design.relax_helix_rolls()

        # from offset 2 up to offset 9 there are 7 - 1 + 3 = 9 bases on helix 0, and 7 on helix 1
        self.assertAlmostEqual((180 - 9 * 360 / 10.5) % 360, design.helices[0].roll)
        self.assertAlmostEqual((0 - 150 - 7 * 360 / 10.5) % 360, design.helices[1].roll)

        # backbones point at each other: helix 1 is below helix 0
        angle0 = design.helices[0].backbone_angle_at_offset(9, True, design.geometry)
        angle1 = design.helices[1].backbone_angle_at_offset(9, False, design.geometry)
        self.assertAlmostEqual(0, sc.angle_distance(angle0, 180))
        self.assertAlmostEqual(0, sc.angle_distance(angle1, 0))

    def test_relax_uses_helix_group_geometry(self) -> None:
        """Each group should use its own geometry if it has one, and the design's geometry otherwise."""
        helices = [sc.Helix(max_offset=20, grid_position=(0, i % 2), group=f"g{i // 2}") for i in range(4)]
        group_geometry = sc.Geometry(bases_per_turn=12, minor_groove_angle=120)
        groups = {
            "g0": sc.HelixGroup(grid=sc.square, geometry=group_geometry),
            "g1": sc.HelixGroup(grid=sc.square),
        }
        design = sc.Design(helices=helices, groups=groups, geometry=sc.Geometry(bases_per_turn=10))
        design.draw_strand(0, 0).move(8).cross(1).move(-8)
        design.draw_strand(2, 0).move(8).cross(3).move(-8)

        design.relax_helix_rolls()

        # crossovers are at offset 7
        self.assertAlmostEqual((180 - 7 * 360 / 12) % 360, design.helices[0].roll)
        self.assertAlmostEqual((0 - 120 - 7 * 360 / 12) % 360, design.helices[1].roll)
        self.assertAlmostEqual((180 - 7 * 360 / 10) % 360, design.helices[2].roll)
        self.assertAlmostEqual((0 - 150 - 7 * 360 / 10) % 360, design.helices[3].roll)

    def test_circular_strand_crossover_from_last_to_first_domain(self) -> None:
        """See https://github.com/UC-Davis-molecular-computing/scadnano/issues/1200"""

        def new_design() -> sc.Design:
            return sc.Design(helices=[sc.Helix(max_offset=20) for _ in range(2)], grid=sc.square)

        circular = new_design()
        circular.draw_strand(0, 0).move(16).cross(1).move(-16).as_circular()
        helices = circular.helices
        self.assertCountEqual([(1, 0, True), (1, 15, True)], helices[0].crossover_addresses(helices))
        self.assertCountEqual([(0, 0, False), (0, 15, False)], helices[1].crossover_addresses(helices))

        # relaxed rolls should be the same as if the same two crossovers were on two linear strands
        linear = new_design()
        linear.draw_strand(0, 8).move(8).cross(1).move(-8)
        linear.draw_strand(1, 8).move(-8).cross(0).move(8)
        circular.relax_helix_rolls()
        linear.relax_helix_rolls()
        for idx in range(2):
            self.assertAlmostEqual(linear.helices[idx].roll, circular.helices[idx].roll)

    def test_circular_strand_with_loopout_and_with_one_domain(self) -> None:
        design = sc.Design(helices=[sc.Helix(max_offset=20) for _ in range(3)], grid=sc.square)
        design.draw_strand(0, 0).move(16).loopout(1, 3).move(-16).as_circular()
        design.draw_strand(2, 0).move(16).as_circular()
        self.assertEqual([(1, 0, True)], design.helices[0].crossover_addresses(design.helices))
        # crossover from helix to itself
        self.assertEqual(2, len(design.helices[2].crossover_addresses(design.helices)))
        self.assertEqual([], design.helices[2].crossover_addresses(design.helices, allow_intrahelix=False))

    def test_helix_crossover_addresses_3_helix_3_strand(self) -> None:
        xs0 = self.design3helix3strand.helices[0].crossover_addresses(self.design3helix3strand.helices)
        self.assertEqual(len(xs0), 3)
        h0, o0, f0 = xs0[0]
        h1, o1, f1 = xs0[1]
        h2, o2, f2 = xs0[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 1)
        self.assertEqual(h1, 2)
        self.assertEqual(h2, 1)
        self.assertEqual(f0, True)
        self.assertEqual(f1, True)
        self.assertEqual(f2, True)

        xs1 = self.design3helix3strand.helices[1].crossover_addresses(self.design3helix3strand.helices)
        self.assertEqual(len(xs1), 2)
        h0, o0, f0 = xs1[0]
        h1, o1, f1 = xs1[1]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 26)
        self.assertEqual(h0, 0)
        self.assertEqual(h1, 0)
        self.assertEqual(f0, False)
        self.assertEqual(f1, False)

        xs2 = self.design3helix3strand.helices[2].crossover_addresses(self.design3helix3strand.helices)
        self.assertEqual(len(xs2), 1)
        h0, o0, f0 = xs2[0]
        self.assertEqual(o0, 14)
        self.assertEqual(h0, 0)
        self.assertEqual(h0, False)

    def test_helix_crossover_addresses_2_helix_3_strand(self) -> None:
        xs0 = self.design2h.helices[0].crossover_addresses(self.design2h.helices)
        self.assertEqual(len(xs0), 3)
        h0, o0, f0 = xs0[0]
        h1, o1, f1 = xs0[1]
        h2, o2, f2 = xs0[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 1)
        self.assertEqual(h1, 1)
        self.assertEqual(h2, 1)
        self.assertEqual(h0, True)
        self.assertEqual(h1, True)
        self.assertEqual(h2, True)

        xs1 = self.design2h.helices[1].crossover_addresses(self.design2h.helices)
        self.assertEqual(len(xs1), 3)
        h0, o0, f0 = xs1[0]
        h1, o1, f1 = xs1[1]
        h2, o2, f2 = xs1[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 0)
        self.assertEqual(h1, 0)
        self.assertEqual(h2, 0)
        self.assertEqual(f0, False)
        self.assertEqual(f1, False)
        self.assertEqual(f2, False)

    def test_helix_crossover_addresses_2_helix_disallow_intrahelix_crossovers(self) -> None:
        """1         2         3
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+[--+c+-->
              |         |           |
        1 <---+<--------+<----------+<--+c+--]
        """
        self.design2h.draw_strand(0, 27).move(4).cross(0, 32).move(4)
        self.design2h.draw_strand(1, 36).move(-4).cross(1, 31).move(-4)

        xs0 = self.design2h.helices[0].crossover_addresses(self.design2h.helices, allow_intrahelix=False)
        self.assertEqual(len(xs0), 3)
        h0, o0, f0 = xs0[0]
        h1, o1, f1 = xs0[1]
        h2, o2, f2 = xs0[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 1)
        self.assertEqual(h1, 1)
        self.assertEqual(h2, 1)
        self.assertEqual(f0, True)
        self.assertEqual(f1, True)
        self.assertEqual(f2, True)

        xs1 = self.design2h.helices[1].crossover_addresses(self.design2h.helices, allow_intrahelix=False)
        self.assertEqual(len(xs1), 3)
        h0, o0, f0 = xs1[0]
        h1, o1, f1 = xs1[1]
        h2, o2, f2 = xs1[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 0)
        self.assertEqual(h1, 0)
        self.assertEqual(h2, 0)
        self.assertEqual(f0, False)
        self.assertEqual(f1, False)
        self.assertEqual(f2, False)

    def test_helix_crossover_addresses_2_helix_allow_intrahelix_crossovers(self) -> None:
        """1         2         3
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+[--+c+-->
              |         |           |
        1 [---+<--------+<----------+<--+c+--]
        """
        self.design2h.draw_strand(0, 27).move(4).cross(0, 32).move(4)
        self.design2h.draw_strand(1, 36).move(-4).cross(1, 31).move(-4)

        xs0 = self.design2h.helices[0].crossover_addresses(self.design2h.helices, allow_intrahelix=True)
        self.assertEqual(len(xs0), 5)
        h0, o0, f0 = xs0[0]
        h1, o1, f1 = xs0[1]
        h2, o2, f2 = xs0[2]
        h3, o3, f3 = xs0[3]
        h4, o4, f4 = xs0[4]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(o3, 30)
        self.assertEqual(o4, 32)
        self.assertEqual(h0, 1)
        self.assertEqual(h1, 1)
        self.assertEqual(h2, 1)
        self.assertEqual(h3, 0)
        self.assertEqual(h4, 0)
        self.assertEqual(f0, True)
        self.assertEqual(f1, True)
        self.assertEqual(f2, True)
        self.assertEqual(f3, True)
        self.assertEqual(f4, True)

        xs1 = self.design2h.helices[1].crossover_addresses(self.design2h.helices, allow_intrahelix=True)
        self.assertEqual(len(xs1), 5)
        h0, o0, f0 = xs1[0]
        h1, o1, f1 = xs1[1]
        h2, o2, f2 = xs1[2]
        h3, o3, f3 = xs1[3]
        h4, o4, f4 = xs1[4]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(o3, 30)
        self.assertEqual(o4, 32)
        self.assertEqual(h0, 0)
        self.assertEqual(h1, 0)
        self.assertEqual(h2, 0)
        self.assertEqual(h3, 1)
        self.assertEqual(h4, 1)
        self.assertEqual(f0, False)
        self.assertEqual(f1, False)
        self.assertEqual(f2, False)
        self.assertEqual(f3, False)
        self.assertEqual(f3, False)

    def test_helix_crossover_addresses_2_helix_disallow_intergroup_crossovers(self) -> None:
        """1         2         3
          0123456789012345678901234567890123456789
        0 [---+[--------+[----------+[--+
              |         |           |   |
        1 <---+<--------+<----------+   |
                                        |
        group 2                         |
        2                            <--+
        """
        group2name = "group 2"
        group2 = sc.HelixGroup(position=sc.Position3D(x=0, y=-10, z=0), grid=sc.square, helices_view_order=[2])
        self.design2h.groups[group2name] = group2
        self.design2h.add_helix(2, sc.Helix(max_offset=50, group=group2name))
        self.design2h.draw_strand(0, 27).move(4).cross(2).move(-4)

        self.assertEqual(2, len(self.design2h.groups))

        exp_group_names = list(self.design2h.groups.keys())
        self.assertListEqual([sc.default_group_name, group2name], exp_group_names)

        xs0 = self.design2h.helices[0].crossover_addresses(self.design2h.helices, allow_intergroup=False)
        self.assertEqual(len(xs0), 3)
        h0, o0, f0 = xs0[0]
        h1, o1, f1 = xs0[1]
        h2, o2, f2 = xs0[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 1)
        self.assertEqual(h1, 1)
        self.assertEqual(h2, 1)
        self.assertEqual(f0, True)
        self.assertEqual(f1, True)
        self.assertEqual(f2, True)

        xs1 = self.design2h.helices[1].crossover_addresses(self.design2h.helices, allow_intergroup=False)
        self.assertEqual(len(xs1), 3)
        h0, o0, f0 = xs1[0]
        h1, o1, f1 = xs1[1]
        h2, o2, f2 = xs1[2]
        self.assertEqual(o0, 4)
        self.assertEqual(o1, 14)
        self.assertEqual(o2, 26)
        self.assertEqual(h0, 0)
        self.assertEqual(h1, 0)
        self.assertEqual(h2, 0)
        self.assertEqual(f0, False)
        self.assertEqual(f1, False)
        self.assertEqual(f2, False)

        xs2 = self.design2h.helices[2].crossover_addresses(self.design2h.helices, allow_intergroup=False)
        self.assertEqual(len(xs2), 0)

    def test_minimum_strain_angle_0_10_20_relative_to_0(self) -> None:
        relative_angles = [
            (0, 0),
            (10, 0),
            (20, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 350.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_0_10_50_relative_to_0(self) -> None:
        relative_angles = [
            (0, 0),
            (10, 0),
            (50, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 340.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_0_10_80_relative_to_0(self) -> None:
        relative_angles = [
            (0, 0),
            (10, 0),
            (80, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 330.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_350_0_10_relative_to_0(self) -> None:
        relative_angles = [
            (350, 0),
            (0, 0),
            (10, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 0.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_350_0_40_relative_to_0(self) -> None:
        relative_angles = [
            (350, 0),
            (0, 0),
            (40, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 350.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_350_10_60_relative_to_0(self) -> None:
        relative_angles = [
            (350, 0),
            (10, 0),
            (60, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 340.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_350_10_60_relative_to_0_and_20_0_310_relative_to_10(self) -> None:
        relative_angles = [
            (350, 0),  # -10
            (10, 0),  # 10
            (60, 0),  # 60
            ############ ave to 20
            (20, 10),  # 10
            (0, 10),  # -10
            (340, 10),  # -30
            ############ ave to -10
            ############ total average is (20-10)/2 = 5, so 355 (-5) to correct it
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 355.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_179_181_relative_to_0(self) -> None:
        relative_angles = [
            (179, 0),
            (181, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 180.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_181_183_relative_to_0(self) -> None:
        relative_angles = [
            (181, 0),
            (183, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 178.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_minimum_strain_angle_174_179_184_relative_to_0(self) -> None:
        relative_angles = [
            (174, 0),
            (179, 0),
            (184, 0),
        ]
        act_min_strain_angle = sc.minimum_strain_angle(relative_angles)
        exp_min_strain_angle = 181.0
        self.assertAlmostEqual(exp_min_strain_angle, act_min_strain_angle)

    def test_average_angle_1_359(self) -> None:
        angles = [1, 359]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 0.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_10_350(self) -> None:
        angles = [10, 350]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 0.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_30_350(self) -> None:
        angles = [30, 350]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 10.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_0_10_20(self) -> None:
        angles = [0, 10, 20]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 10.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_0_0_90(self) -> None:
        angles = [0, 0, 90]
        act_ave_angle = sc.average_angle(angles)
        # exp_ave_angle_radians = math.atan2(1, 2)
        # exp_ave_angle = math.degrees(exp_ave_angle_radians)
        exp_ave_angle = 30.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_0_45_90(self) -> None:
        angles = [0, 45, 90]
        act_ave_angle = sc.average_angle(angles)
        # exp_ave_angle_radians = math.atan2(1, 2)
        # exp_ave_angle = math.degrees(exp_ave_angle_radians)
        exp_ave_angle = 45.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_0_10_50(self) -> None:
        angles = [0, 10, 50]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 20.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_0_10_80(self) -> None:
        angles = [0, 10, 80]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 30.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_350_0_40(self) -> None:
        angles = [350, 0, 40]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 10.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_330_40_50(self) -> None:
        angles = [330, 40, 50]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 20.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)

    def test_average_angle_330_40_80(self) -> None:
        angles = [330, 40, 80]
        act_ave_angle = sc.average_angle(angles)
        exp_ave_angle = 30.0
        self.assertAlmostEqual(exp_ave_angle, act_ave_angle)


if __name__ == "__main__":
    unittest.main()
