from pathlib import Path
import shutil
import tempfile

import pandas as pd

from q2_types.per_sample_sequences import (
    FastqManifestFormat,
    SingleLanePerSamplePairedEndFastqDirFmt,
    SingleLanePerSampleSingleEndFastqDirFmt,
    YamlFormat,
)

from q2_cleanifier._formats import CleanifierIndexDirFmt
from q2_cleanifier._methods import _run_cleanifier


def _input_path(reads, value):
    path = Path(value)
    if path.is_absolute() or path.exists():
        return path
    return reads.path / path


def _copy_metadata(reads, result):
    metadata = YamlFormat()
    source = reads.path / reads.metadata.pathspec
    metadata.path.write_bytes(source.read_bytes())
    result.metadata.write_data(metadata, YamlFormat)


def _move_output(source, destination):
    source = Path(source)
    if not source.is_file():
        raise RuntimeError(f"Cleanifier did not produce expected output {source}.")
    shutil.move(source, destination)


def _filter_reads(reads, index, paired, threshold, threads, sensitive):
    result_type = (
        SingleLanePerSamplePairedEndFastqDirFmt
        if paired
        else SingleLanePerSampleSingleEndFastqDirFmt
    )
    result = result_type()
    manifest = FastqManifestFormat()

    input_manifest = reads.manifest.view(pd.DataFrame)
    with manifest.open() as manifest_file:
        manifest_file.write("sample-id,filename,direction\n")
        for sample_number, (sample_id, row) in enumerate(
            input_manifest.iterrows()
        ):
            forward = _input_path(reads, row["forward"])
            reverse = _input_path(reads, row["reverse"]) if paired else None

            with tempfile.TemporaryDirectory(
                prefix="q2-cleanifier-filter-"
            ) as tmpdir:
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
                    ]
                )
                if sensitive:
                    cmd.append("--sensitive")
                _run_cleanifier(cmd)

                forward_output = result.sequences.path_maker(
                    sample_id=sample_id,
                    barcode_id=sample_number,
                    lane_number=1,
                    read_number=1,
                )
                forward_source = (
                    f"{prefix}_1_keep.fastq.gz"
                    if paired
                    else f"{prefix}_keep.fastq.gz"
                )
                _move_output(forward_source, forward_output)
                manifest_file.write(
                    f"{sample_id},{forward_output.name},forward\n"
                )

                if paired:
                    reverse_output = result.sequences.path_maker(
                        sample_id=sample_id,
                        barcode_id=sample_number,
                        lane_number=1,
                        read_number=2,
                    )
                    _move_output(f"{prefix}_2_keep.fastq.gz", reverse_output)
                    manifest_file.write(
                        f"{sample_id},{reverse_output.name},reverse\n"
                    )

    result.manifest.write_data(manifest, FastqManifestFormat)
    _copy_metadata(reads, result)
    return result


def filter_single(
    demultiplexed_sequences: SingleLanePerSampleSingleEndFastqDirFmt,
    index: CleanifierIndexDirFmt,
    threshold: float = 0.5,
    threads: int = 8,
    sensitive: bool = False,
) -> SingleLanePerSampleSingleEndFastqDirFmt:
    return _filter_reads(
        demultiplexed_sequences, index, False, threshold, threads, sensitive
    )


def filter_paired(
    demultiplexed_sequences: SingleLanePerSamplePairedEndFastqDirFmt,
    index: CleanifierIndexDirFmt,
    threshold: float = 0.5,
    threads: int = 8,
    sensitive: bool = False,
) -> SingleLanePerSamplePairedEndFastqDirFmt:
    return _filter_reads(
        demultiplexed_sequences, index, True, threshold, threads, sensitive
    )
