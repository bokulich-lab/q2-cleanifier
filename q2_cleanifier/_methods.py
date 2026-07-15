from pathlib import Path
import shutil
import subprocess
import tempfile

from q2_types.feature_data import DNAFASTAFormat

from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._utils import run_command


def _run_cleanifier(cmd):
    try:
        return run_command(cmd, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        detail = (error.stderr or error.stdout or "no diagnostic output").strip()
        raise RuntimeError(
            f"Cleanifier failed with exit code {error.returncode}: {detail}"
        ) from error


def _find_index_pair(directory):
    directory = Path(directory)
    pairs = []
    for info in directory.rglob("*.info"):
        for suffix in (".filter", ".hash"):
            payload = info.with_suffix(suffix)
            if payload.is_file():
                pairs.append((info, payload))

    if len(pairs) != 1:
        raise RuntimeError(
            "Cleanifier was expected to produce exactly one .info/.filter or "
            f".info/.hash pair, but found {len(pairs)} in {directory}."
        )
    return pairs[0]


def _normalize_index(source_directory):
    info, payload = _find_index_pair(source_directory)
    result = CleanifierIndexDirFmt()
    shutil.copyfile(info, result.path / "index.info")
    shutil.copyfile(payload, result.path / f"index{payload.suffix}")
    return result


def fetch_index(
    version: str = "probabilistic", verify_checksum: bool = True
) -> CleanifierIndexDirFmt:
    """Download and package an official Cleanifier index."""
    with tempfile.TemporaryDirectory(prefix="q2-cleanifier-download-") as tmpdir:
        cmd = ["cleanifier", "download", "--dir", tmpdir, "--version", version]
        if verify_checksum:
            cmd.append("--checksum")
        _run_cleanifier(cmd)
        return _normalize_index(tmpdir)


def build_index(
    sequences: DNAFASTAFormat,
    n_objects: int,
    kmer_size: int = 29,
    bucket_size: int = 4,
    fill: float = 0.88,
    false_positive_bits: int = 14,
    window_size: int = 2,
    exact: bool = False,
) -> CleanifierIndexDirFmt:
    """Build a custom Cleanifier index from reference sequences."""
    with tempfile.TemporaryDirectory(prefix="q2-cleanifier-index-") as tmpdir:
        prefix = str(Path(tmpdir) / "index")
        cmd = [
            "cleanifier",
            "index",
            "--index",
            prefix,
            "--files",
            str(sequences),
            "--nobjects",
            str(n_objects),
            "--kmersize",
            str(kmer_size),
            "--bucketsize",
            str(bucket_size),
            "--fill",
            str(fill),
            "--fpr",
            str(false_positive_bits),
            "--windowsize",
            str(window_size),
        ]
        if exact:
            cmd.append("--exact")
        _run_cleanifier(cmd)
        return _normalize_index(tmpdir)
