from pathlib import Path
import shutil
import tempfile

from q2_types.per_sample_sequences import (
    CasavaOneEightSingleLanePerSampleDirFmt,
)

from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._utils import _run_cleanifier


def _input_path(sequences, value):
    path = Path(value)
    if path.is_absolute() or path.exists():
        return path
    return sequences.path / path


def _move_output(source, destination):
    source = Path(source)
    if not source.is_file():
        raise RuntimeError(f"Cleanifier did not produce expected output {source}.")
    shutil.move(source, destination)


def filter_reads(
    sequences: CasavaOneEightSingleLanePerSampleDirFmt,
    index: CleanifierIndexDirFmt,
    threshold: float = 0.5,
    threads: int = 8,
    sensitive: bool = False,
) -> tuple[
    CasavaOneEightSingleLanePerSampleDirFmt,
    CasavaOneEightSingleLanePerSampleDirFmt,
]:
    """Return reads retained and removed by Cleanifier."""
    filtered_result = CasavaOneEightSingleLanePerSampleDirFmt()
    excluded_result = CasavaOneEightSingleLanePerSampleDirFmt()
    manifest = sequences.manifest
    paired = manifest["reverse"].notna().any()

    for sample_number, (sample_id, row) in enumerate(manifest.iterrows()):
        forward = _input_path(sequences, row["forward"])
        reverse = _input_path(sequences, row["reverse"]) if paired else None

        with tempfile.TemporaryDirectory(prefix="q2-cleanifier-filter-") as tmpdir:
            prefix = str(Path(tmpdir) / "filtered")
            cmd = [
                "cleanifier",
                "filter",
                "--index",
                str(index.path / "index"),
                "--fastq",
                str(forward),
            ]
            if paired:
                cmd.extend(["--pairs", str(reverse)])
            cmd.extend(
                [
                    "--prefix",
                    prefix,
                    "--threads",
                    str(threads),
                    "--compression",
                    "gz",
                    "--threshold",
                    str(threshold),
                    "--keep-host",
                ]
            )
            if sensitive:
                cmd.append("--sensitive")
            _run_cleanifier(cmd)

            for result, output_group in (
                (filtered_result, "keep"),
                (excluded_result, "filter"),
            ):
                forward_output = result.sequences.path_maker(
                    sample_id=sample_id,
                    barcode_id=sample_number,
                    lane_number=1,
                    read_number=1,
                )
                forward_source = (
                    f"{prefix}_1_{output_group}.fastq.gz"
                    if paired
                    else f"{prefix}_{output_group}.fastq.gz"
                )
                _move_output(forward_source, forward_output)

                if paired:
                    reverse_output = result.sequences.path_maker(
                        sample_id=sample_id,
                        barcode_id=sample_number,
                        lane_number=1,
                        read_number=2,
                    )
                    _move_output(f"{prefix}_2_{output_group}.fastq.gz", reverse_output)

    return filtered_result, excluded_result
