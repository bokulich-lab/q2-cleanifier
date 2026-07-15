import gzip
from pathlib import Path
import shutil
import subprocess
from unittest.mock import patch

import pandas as pd

from qiime2.plugin.testing import TestPluginBase
from q2_types.per_sample_sequences import (
    SingleLanePerSamplePairedEndFastqDirFmt,
    SingleLanePerSampleSingleEndFastqDirFmt,
)

from q2_cleanifier._filter import filter_paired, filter_single
from q2_cleanifier._formats import CleanifierIndexDirFmt


class FilterMethodTests(TestPluginBase):
    package = "q2_cleanifier.tests"

    def setUp(self):
        super().setUp()
        self.single = SingleLanePerSampleSingleEndFastqDirFmt(
            self.get_data_path("single-end"), mode="r"
        )
        self.paired = SingleLanePerSamplePairedEndFastqDirFmt(
            self.get_data_path("paired-end"), mode="r"
        )
        self.index = CleanifierIndexDirFmt(
            self.get_data_path("index-filter"), mode="r"
        )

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
        else:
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

    @patch("q2_cleanifier._methods.run_command")
    def test_filter_single(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        observed = filter_single(
            self.single,
            self.index,
            threshold=0.75,
            threads=3,
            sensitive=True,
        )

        self.assertIsInstance(
            observed, SingleLanePerSampleSingleEndFastqDirFmt
        )
        observed.validate()
        manifest = observed.manifest.view(pd.DataFrame)
        self.assertEqual(list(manifest.index), ["sample-a"])
        output_path = manifest.loc["sample-a", "forward"]
        self._assert_fastq_matches(output_path, "expected-single.fastq")
        cmd = mock_run.call_args.args[0]
        self.assertEqual(cmd[:2], ["cleanifier", "filter"])
        self.assertEqual(cmd[cmd.index("--threshold") + 1], "0.75")
        self.assertEqual(cmd[cmd.index("--threads") + 1], "3")
        self.assertIn("--sensitive", cmd)
        self.assertNotIn("--pairs", cmd)

    @patch("q2_cleanifier._methods.run_command")
    def test_filter_paired(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        observed = filter_paired(self.paired, self.index)

        self.assertIsInstance(
            observed, SingleLanePerSamplePairedEndFastqDirFmt
        )
        observed.validate()
        manifest = observed.manifest.view(pd.DataFrame)
        self._assert_fastq_matches(
            manifest.loc["sample-a", "forward"],
            "expected-paired-forward.fastq",
        )
        self._assert_fastq_matches(
            manifest.loc["sample-a", "reverse"],
            "expected-paired-reverse.fastq",
        )
        cmd = mock_run.call_args.args[0]
        self.assertIn("--pairs", cmd)
        self.assertNotIn("--sensitive", cmd)

    @patch("q2_cleanifier._methods.run_command")
    def test_filter_failure_is_actionable(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(
            returncode=9,
            cmd=["cleanifier", "filter"],
            stderr="index is corrupt",
        )

        with self.assertRaisesRegex(RuntimeError, "index is corrupt"):
            filter_single(self.single, self.index)

    @patch("q2_cleanifier._methods.run_command")
    def test_missing_filtered_output_is_reported(self, mock_run):
        with self.assertRaisesRegex(RuntimeError, "did not produce"):
            filter_single(self.single, self.index)

    def test_filter_actions_are_registered(self):
        self.assertIn("filter_single", self.plugin.methods)
        self.assertIn("filter_paired", self.plugin.methods)
