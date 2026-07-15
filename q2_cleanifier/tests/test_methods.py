from pathlib import Path
import subprocess
from unittest.mock import patch

from qiime2.plugin.testing import TestPluginBase
from q2_types.feature_data import DNAFASTAFormat

from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._methods import build_index, fetch_index


class IndexMethodTests(TestPluginBase):
    package = "q2_cleanifier.tests"

    @staticmethod
    def _write_downloaded_index(cmd, **kwargs):
        directory = Path(cmd[cmd.index("--dir") + 1])
        (directory / "downloaded.info").write_bytes(b"metadata")
        (directory / "downloaded.filter").write_bytes(b"filter")

    @staticmethod
    def _write_built_index(cmd, **kwargs):
        prefix = Path(cmd[cmd.index("--index") + 1])
        prefix.with_suffix(".info").write_bytes(b"metadata")
        suffix = ".hash" if "--exact" in cmd else ".filter"
        prefix.with_suffix(suffix).write_bytes(b"payload")

    @patch("q2_cleanifier._methods.run_command")
    def test_fetch_index(self, mock_run):
        mock_run.side_effect = self._write_downloaded_index

        observed = fetch_index("probabilistic", verify_checksum=True)

        self.assertIsInstance(observed, CleanifierIndexDirFmt)
        observed.validate()
        self.assertEqual(
            {path.name for path in observed.path.iterdir()},
            {"index.info", "index.filter"},
        )
        cmd = mock_run.call_args.args[0]
        self.assertEqual(cmd[:2], ["cleanifier", "download"])
        self.assertEqual(cmd[cmd.index("--version") + 1], "probabilistic")
        self.assertIn("--checksum", cmd)
        self.assertEqual(
            mock_run.call_args.kwargs,
            {"capture_output": True, "text": True},
        )

    @patch("q2_cleanifier._methods.run_command")
    def test_fetch_index_without_checksum(self, mock_run):
        mock_run.side_effect = self._write_downloaded_index

        fetch_index("ribosomal", verify_checksum=False)

        self.assertNotIn("--checksum", mock_run.call_args.args[0])

    @patch("q2_cleanifier._methods.run_command")
    def test_build_probabilistic_index(self, mock_run):
        mock_run.side_effect = self._write_built_index
        sequences = DNAFASTAFormat(
            self.get_data_path("human-readable/reference-sequences.fasta"),
            mode="r",
        )

        observed = build_index(
            sequences,
            n_objects=100,
            kmer_size=21,
            bucket_size=4,
            fill=0.8,
            false_positive_bits=12,
            window_size=3,
        )

        observed.validate()
        cmd = mock_run.call_args.args[0]
        self.assertEqual(cmd[:2], ["cleanifier", "index"])
        self.assertEqual(cmd[cmd.index("--files") + 1], str(sequences))
        self.assertEqual(cmd[cmd.index("--nobjects") + 1], "100")
        self.assertEqual(cmd[cmd.index("--kmersize") + 1], "21")
        self.assertNotIn("--exact", cmd)
        self.assertTrue((observed.path / "index.filter").is_file())

    @patch("q2_cleanifier._methods.run_command")
    def test_build_exact_index(self, mock_run):
        mock_run.side_effect = self._write_built_index
        sequences = DNAFASTAFormat(
            self.get_data_path("human-readable/reference-sequences.fasta"),
            mode="r",
        )

        observed = build_index(sequences, n_objects=100, exact=True)

        self.assertIn("--exact", mock_run.call_args.args[0])
        self.assertTrue((observed.path / "index.hash").is_file())

    @patch("q2_cleanifier._methods.run_command")
    def test_cleanifier_failure_is_actionable(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(
            returncode=2,
            cmd=["cleanifier", "download"],
            stderr="network unavailable",
        )

        with self.assertRaisesRegex(
            RuntimeError, "exit code 2: network unavailable"
        ):
            fetch_index()

    @patch("q2_cleanifier._methods.run_command")
    def test_missing_index_output_is_reported(self, mock_run):
        with self.assertRaisesRegex(RuntimeError, "found 0"):
            fetch_index()

    def test_index_actions_are_registered(self):
        self.assertIn("fetch_index", self.plugin.methods)
        self.assertIn("build_index", self.plugin.methods)
