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

from q2_cleanifier._filtering import filter_reads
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

        observed = filter_reads(
            self.single,
            self.index,
            threshold=0.75,
            threads=3,
            sensitive=True,
        )

        self.assertIsInstance(observed, CasavaOneEightSingleLanePerSampleDirFmt)
        observed.validate()
        manifest = observed.manifest
        self.assertEqual(list(manifest.index), ["sample-a"])
        self._assert_fastq_matches(
            manifest.loc["sample-a", "forward"], "expected-single.fastq"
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

        observed = filter_reads(self.paired, self.index)

        self.assertIsInstance(observed, CasavaOneEightSingleLanePerSampleDirFmt)
        observed.validate()
        manifest = observed.manifest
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
        self.assertIn("--keep-host", cmd)
        self.assertNotIn("--sensitive", cmd)

    @patch("q2_cleanifier._utils.run_command")
    def test_return_excluded_single_reads(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        observed = filter_reads(self.single, self.index, exclude=False)

        observed.validate()
        self._assert_fastq_matches(
            observed.manifest.loc["sample-a", "forward"],
            "expected-excluded-single.fastq",
        )

    @patch("q2_cleanifier._utils.run_command")
    def test_return_excluded_paired_reads(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output

        observed = filter_reads(self.paired, self.index, exclude=False)

        observed.validate()
        manifest = observed.manifest
        self._assert_fastq_matches(
            manifest.loc["sample-a", "forward"],
            "expected-excluded-paired-forward.fastq",
        )
        self._assert_fastq_matches(
            manifest.loc["sample-a", "reverse"],
            "expected-excluded-paired-reverse.fastq",
        )

    @patch("q2_cleanifier._utils.run_command")
    def test_filter_failure_is_actionable(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(
            returncode=9,
            cmd=["cleanifier", "filter"],
            stderr="index is corrupt",
        )

        with self.assertRaisesRegex(RuntimeError, "index is corrupt"):
            filter_reads(self.single, self.index)

    @patch("q2_cleanifier._utils.run_command")
    def test_missing_filtered_output_is_reported(self, mock_run):
        with self.assertRaisesRegex(RuntimeError, "did not produce"):
            filter_reads(self.single, self.index)

    def test_filter_action_is_registered(self):
        self.assertIn("filter_reads", self.plugin.methods)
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

        observed = self.plugin.methods["filter_reads"](
            sequences=sequences, index=index
        ).filtered_sequences

        self.assertEqual(observed.type, SampleData[SequencesWithQuality])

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

        observed = self.plugin.methods["filter_reads"](
            sequences=sequences, index=index
        ).filtered_sequences

        self.assertEqual(observed.type, SampleData[PairedEndSequencesWithQuality])

    @patch("q2_cleanifier._utils.run_command")
    def test_registered_action_returns_excluded_reads(self, mock_run):
        mock_run.side_effect = self._mock_cleanifier_output
        sequences = Artifact.import_data(
            SampleData[SequencesWithQuality],
            self.get_data_path("single-end"),
        )
        index = Artifact.import_data(
            CleanifierIndex, self.get_data_path("index-filter")
        )

        observed = self.plugin.methods["filter_reads"](
            sequences=sequences, index=index, exclude=False
        ).filtered_sequences

        observed_format = observed.view(CasavaOneEightSingleLanePerSampleDirFmt)
        self._assert_fastq_matches(
            observed_format.manifest.loc["sample-a", "forward"],
            "expected-excluded-single.fastq",
        )
