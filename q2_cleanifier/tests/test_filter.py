# ----------------------------------------------------------------------------
# Copyright (c) 2026, Bokulich Lab.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import gzip
from pathlib import Path
import shutil
import subprocess
from unittest.mock import patch

from qiime2 import Artifact
from qiime2.plugin.testing import TestPluginBase
from q2_types.per_sample_sequences import (
    CasavaOneEightSingleLanePerSampleDirFmt,
    PairedEndSequencesWithQuality,
    SequencesWithQuality,
)
from q2_types.sample_data import SampleData

from q2_cleanifier._filtering import _collate_reads, _filter_reads
from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._types import CleanifierIndex


class FilterMethodTests(TestPluginBase):
    package = "q2_cleanifier.tests"

    def setUp(self):
        super().setUp()
        self.single = CasavaOneEightSingleLanePerSampleDirFmt(
            self.get_data_path("casava-single"), mode="r"
        )
        self.paired = CasavaOneEightSingleLanePerSampleDirFmt(
            self.get_data_path("casava-paired"), mode="r"
        )
        self.single_b = CasavaOneEightSingleLanePerSampleDirFmt(
            self.get_data_path("casava-single-b"), mode="r"
        )
        self.index = CleanifierIndexDirFmt(self.get_data_path("index-filter"), mode="r")

    def _mock_cleanifier_output(self, cmd, **kwargs):
        prefix = cmd[cmd.index("--prefix") + 1]
        if "--pairs" in cmd:
            shutil.copyfile(
                self.get_data_path("expected/paired-forward.fastq.gz"),
                f"{prefix}_1_keep.fastq.gz",
            )
            shutil.copyfile(
                self.get_data_path("expected/paired-reverse.fastq.gz"),
                f"{prefix}_2_keep.fastq.gz",
            )
            shutil.copyfile(
                self.get_data_path("expected/excluded-paired-forward.fastq.gz"),
                f"{prefix}_1_filter.fastq.gz",
            )
            shutil.copyfile(
                self.get_data_path("expected/excluded-paired-reverse.fastq.gz"),
                f"{prefix}_2_filter.fastq.gz",
            )
        else:
            shutil.copyfile(
                self.get_data_path("expected/single.fastq.gz"),
                f"{prefix}_keep.fastq.gz",
            )
            shutil.copyfile(
                self.get_data_path("expected/excluded-single.fastq.gz"),
                f"{prefix}_filter.fastq.gz",
            )

    def _mock_filtered_output_only(self, cmd, **kwargs):
        prefix = cmd[cmd.index("--prefix") + 1]
        shutil.copyfile(
            self.get_data_path("expected/single.fastq.gz"),
            f"{prefix}_keep.fastq.gz",
        )

    def _assert_fastq_matches(self, observed_path, expected_name):
        with gzip.open(observed_path, "rt") as observed:
            observed_text = observed.read()
        expected = Path(
            self.get_data_path(f"human-readable/{expected_name}")
        ).read_text()
        self.assertEqual(observed_text, expected)

    @patch("q2_cleanifier._utils.run_command")
    def test_filter_single(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        filtered, excluded = _filter_reads(
            self.single,
            self.index,
            threshold=0.75,
            threads=3,
            sensitive=True,
        )

        self.assertIsInstance(filtered, CasavaOneEightSingleLanePerSampleDirFmt)
        self.assertIsInstance(excluded, CasavaOneEightSingleLanePerSampleDirFmt)
        filtered.validate()
        excluded.validate()
        filtered_manifest = filtered.manifest
        excluded_manifest = excluded.manifest
        self.assertEqual(list(filtered_manifest.index), ["sample-a"])
        self._assert_fastq_matches(
            filtered_manifest.loc["sample-a", "forward"],
            "expected-single.fastq",
        )
        self._assert_fastq_matches(
            excluded_manifest.loc["sample-a", "forward"],
            "expected-excluded-single.fastq",
        )
        cmd = mock_run.call_args.args[0]
        self.assertEqual(cmd[:2], ["cleanifier", "filter"])
        self.assertEqual(cmd[cmd.index("--threshold") + 1], "0.75")
        self.assertEqual(cmd[cmd.index("--threads") + 1], "3")
        self.assertIn("--sensitive", cmd)
        self.assertIn("--keep-host", cmd)
        self.assertNotIn("--pairs", cmd)

    @patch("q2_cleanifier._utils.run_command")
    def test_filter_paired(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        filtered, excluded = _filter_reads(self.paired, self.index)

        self.assertIsInstance(filtered, CasavaOneEightSingleLanePerSampleDirFmt)
        self.assertIsInstance(excluded, CasavaOneEightSingleLanePerSampleDirFmt)
        filtered.validate()
        excluded.validate()
        filtered_manifest = filtered.manifest
        excluded_manifest = excluded.manifest
        self._assert_fastq_matches(
            filtered_manifest.loc["sample-a", "forward"],
            "expected-paired-forward.fastq",
        )
        self._assert_fastq_matches(
            filtered_manifest.loc["sample-a", "reverse"],
            "expected-paired-reverse.fastq",
        )
        self._assert_fastq_matches(
            excluded_manifest.loc["sample-a", "forward"],
            "expected-excluded-paired-forward.fastq",
        )
        self._assert_fastq_matches(
            excluded_manifest.loc["sample-a", "reverse"],
            "expected-excluded-paired-reverse.fastq",
        )
        cmd = mock_run.call_args.args[0]
        self.assertIn("--pairs", cmd)
        self.assertIn("--keep-host", cmd)
        self.assertNotIn("--sensitive", cmd)

    @patch("q2_cleanifier._utils.run_command")
    def test_filter_failure_is_actionable(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(
            returncode=9,
            cmd=["cleanifier", "filter"],
            stderr="index is corrupt",
        )

        with self.assertRaisesRegex(RuntimeError, "index is corrupt"):
            _filter_reads(self.single, self.index)

    @patch("q2_cleanifier._utils.run_command")
    def test_missing_filtered_output_is_reported(self, mock_run):
        with self.assertRaisesRegex(RuntimeError, "did not produce"):
            _filter_reads(self.single, self.index)

    @patch("q2_cleanifier._utils.run_command")
    def test_missing_excluded_output_is_reported(self, mock_run):
        mock_run.side_effect = self._mock_filtered_output_only

        with self.assertRaisesRegex(RuntimeError, "_filter.fastq.gz"):
            _filter_reads(self.single, self.index)

    def test_collate_reads(self):
        observed = _collate_reads([self.single, self.single_b])

        observed.validate()
        self.assertEqual(list(observed.manifest.index), ["sample-a", "sample-b"])

    def test_collate_reads_rejects_duplicate_files(self):
        with self.assertRaisesRegex(ValueError, "duplicate file name"):
            _collate_reads([self.single, self.single])

    def test_collate_reads_requires_a_partition(self):
        with self.assertRaisesRegex(ValueError, "At least one"):
            _collate_reads([])

    def test_filter_action_is_registered(self):
        self.assertIn("filter_reads", self.plugin.pipelines)
        self.assertNotIn("filter_reads", self.plugin.methods)
        self.assertIn("_filter_reads", self.plugin.methods)
        self.assertIn("_collate_reads", self.plugin.methods)
        self.assertNotIn("filter_single", self.plugin.methods)
        self.assertNotIn("filter_paired", self.plugin.methods)

    @patch("q2_cleanifier._utils.run_command")
    def test_registered_action_preserves_single_end_type(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output
        sequences = Artifact.import_data(
            SampleData[SequencesWithQuality],
            self.get_data_path("single-end"),
        )
        index = Artifact.import_data(
            CleanifierIndex, self.get_data_path("index-filter")
        )

        observed = self.plugin.pipelines["filter_reads"](
            sequences=sequences, index=index
        )

        self.assertEqual(
            observed.filtered_sequences.type,
            SampleData[SequencesWithQuality],
        )
        self.assertEqual(
            observed.excluded_sequences.type,
            SampleData[SequencesWithQuality],
        )

    @patch("q2_cleanifier._utils.run_command")
    def test_registered_action_preserves_paired_end_type(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output
        sequences = Artifact.import_data(
            SampleData[PairedEndSequencesWithQuality],
            self.get_data_path("paired-end"),
        )
        index = Artifact.import_data(
            CleanifierIndex, self.get_data_path("index-filter")
        )

        observed = self.plugin.pipelines["filter_reads"](
            sequences=sequences, index=index
        )

        self.assertEqual(
            observed.filtered_sequences.type,
            SampleData[PairedEndSequencesWithQuality],
        )
        self.assertEqual(
            observed.excluded_sequences.type,
            SampleData[PairedEndSequencesWithQuality],
        )

    @patch("q2_cleanifier._utils.run_command")
    def test_registered_action_returns_both_outputs(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output
        sequences = Artifact.import_data(
            SampleData[SequencesWithQuality],
            self.get_data_path("single-end"),
        )
        index = Artifact.import_data(
            CleanifierIndex, self.get_data_path("index-filter")
        )

        observed = self.plugin.pipelines["filter_reads"](
            sequences=sequences, index=index
        )

        filtered_format = observed.filtered_sequences.view(
            CasavaOneEightSingleLanePerSampleDirFmt
        )
        excluded_format = observed.excluded_sequences.view(
            CasavaOneEightSingleLanePerSampleDirFmt
        )
        self._assert_fastq_matches(
            filtered_format.manifest.loc["sample-a", "forward"],
            "expected-single.fastq",
        )
        self._assert_fastq_matches(
            excluded_format.manifest.loc["sample-a", "forward"],
            "expected-excluded-single.fastq",
        )

    @patch("q2_cleanifier._utils.run_command")
    def test_registered_action_runs_with_parsl(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output
        sequences = Artifact.import_data(
            SampleData[SequencesWithQuality],
            self.get_data_path("single-end-multiple"),
        )
        index = Artifact.import_data(
            CleanifierIndex, self.get_data_path("index-filter")
        )

        with self.test_config:
            observed = (
                self.plugin.pipelines["filter_reads"]
                .parallel(
                    sequences=sequences,
                    index=index,
                    num_partitions=2,
                )
                ._result()
            )

        self.assertEqual(mock_run.call_count, 2)
        for output in observed:
            self.assertEqual(output.type, SampleData[SequencesWithQuality])
            output_format = output.view(CasavaOneEightSingleLanePerSampleDirFmt)
            self.assertEqual(
                list(output_format.manifest.index),
                ["sample-a", "sample-b"],
            )
