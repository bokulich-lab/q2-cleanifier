# ----------------------------------------------------------------------------
# Copyright (c) 2026, Bokulich Lab.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from qiime2.plugin import ValidationError
from qiime2.plugin.testing import TestPluginBase

from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._types import CleanifierIndex


class CleanifierIndexFormatTests(TestPluginBase):
    package = "q2_cleanifier.tests"

    def test_probabilistic_index_is_valid(self):
        index = CleanifierIndexDirFmt(self.get_data_path("index-filter"), mode="r")
        index.validate()

    def test_exact_index_is_valid(self):
        index = CleanifierIndexDirFmt(self.get_data_path("index-hash"), mode="r")
        index.validate()

    def test_index_requires_one_payload(self):
        index = CleanifierIndexDirFmt()
        (index.path / "index.info").write_bytes(b"metadata")
        (index.path / "index.filter").write_bytes(b"filter")
        (index.path / "index.hash").write_bytes(b"hash")

        with self.assertRaisesRegex(ValidationError, "exactly one"):
            index.validate()

    def test_index_components_cannot_be_empty(self):
        index = CleanifierIndexDirFmt()
        (index.path / "index.info").write_bytes(b"metadata")
        (index.path / "index.filter").touch()

        with self.assertRaisesRegex(ValidationError, "is empty"):
            index.validate()

    def test_type_and_format_are_registered(self):
        self.assertRegisteredSemanticType(CleanifierIndex)
        self.assertSemanticTypeRegisteredToFormat(
            CleanifierIndex, CleanifierIndexDirFmt
        )
