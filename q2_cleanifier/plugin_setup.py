# ----------------------------------------------------------------------------
# Copyright (c) 2026, Bokulich Lab.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from qiime2.plugin import (
    Bool,
    Choices,
    Citations,
    Float,
    Int,
    List,
    Plugin,
    Range,
    Str,
    TypeMatch,
)
from q2_types.feature_data import FeatureData, Sequence
from q2_types.per_sample_sequences import (
    PairedEndSequencesWithQuality,
    SequencesWithQuality,
)
from q2_types.sample_data import SampleData

from q2_cleanifier import __version__
from q2_cleanifier._formats import CleanifierIndexDirFmt, CleanifierIndexFileFmt
from q2_cleanifier._filtering import _collate_reads, _filter_reads, filter_reads
from q2_cleanifier._indexing import build_index, fetch_index
from q2_cleanifier._types import CleanifierIndex

citations = Citations.load("citations.bib", package="q2_cleanifier")

plugin = Plugin(
    name="cleanifier",
    version=__version__,
    website="https://gitlab.com/rahmannlab/cleanifier",
    package="q2_cleanifier",
    description=("Filter host or other contaminant reads with Cleanifier."),
    short_description="Cleanifier contamination removal for QIIME 2.",
    citations=[citations["Zentgraf-Schmitz-Rahmann-2025"]],
)

plugin.register_semantic_types(CleanifierIndex)
plugin.register_formats(CleanifierIndexFileFmt, CleanifierIndexDirFmt)
plugin.register_semantic_type_to_format(
    CleanifierIndex, artifact_format=CleanifierIndexDirFmt
)

plugin.methods.register_function(
    function=fetch_index,
    inputs={},
    parameters={
        "version": Str % Choices("probabilistic", "exact", "ribosomal"),
    },
    outputs=[("index", CleanifierIndex)],
    input_descriptions={},
    parameter_descriptions={
        "version": "Official Cleanifier index variant to download.",
    },
    output_descriptions={"index": "The downloaded Cleanifier index."},
    name="Fetch Cleanifier index",
    description="Download an official Cleanifier index.",
    citations=[
        citations["Zentgraf-Schmitz-Rahmann-2025"],
        citations["Schmitz-Zentgraf-Rahmann-2025-index"],
    ],
)

plugin.methods.register_function(
    function=build_index,
    inputs={"sequences": FeatureData[Sequence]},
    parameters={
        "n_objects": Int % Range(1, None),
        "kmer_size": Int % Range(1, 32),
        "bucket_size": Int % Range(1, None),
        "fill": Float % Range(0, 1, inclusive_start=False, inclusive_end=False),
        "false_positive_bits": Int % Range(1, None),
        "window_size": Int % Range(1, None),
        "exact": Bool,
    },
    outputs=[("index", CleanifierIndex)],
    input_descriptions={
        "sequences": "Reference sequences whose k-mers identify contaminants."
    },
    parameter_descriptions={
        "n_objects": "Estimated number of distinct k-mers to store.",
        "kmer_size": "Length of contiguous k-mers; Cleanifier supports up to 31.",
        "bucket_size": "Number of elements stored per Cuckoo bucket.",
        "fill": "Target load factor for the index.",
        "false_positive_bits": "Build a filter with false-positive rate 1/2^k.",
        "window_size": "Cleanifier Cuckoo-filter window size.",
        "exact": "Build an exact hash table instead of a probabilistic filter.",
    },
    output_descriptions={"index": "A custom Cleanifier index."},
    name="Build Cleanifier index",
    description="Build a custom contamination index.",
    citations=[citations["Zentgraf-Schmitz-Rahmann-2025"]],
)

_filter_parameters = {
    "threshold": Float % Range(0, 1, inclusive_end=True),
    "threads": Int % Range(1, None),
    "sensitive": Bool,
}
_filter_parameter_descriptions = {
    "threshold": "Fraction of covered bases at which a read is removed.",
    "threads": "Maximum Cleanifier worker threads per partition.",
    "sensitive": "Query every k-mer instead of sampling overlapping k-mers.",
}

T = TypeMatch([SequencesWithQuality, PairedEndSequencesWithQuality])
plugin.methods.register_function(
    function=_filter_reads,
    inputs={
        "sequences": SampleData[T],
        "index": CleanifierIndex,
    },
    parameters=_filter_parameters,
    outputs=[
        ("filtered_sequences", SampleData[T]),
        ("excluded_sequences", SampleData[T]),
    ],
    input_descriptions={
        "sequences": "Single- or paired-end reads to decontaminate.",
        "index": "Cleanifier index defining contaminant sequence content.",
    },
    parameter_descriptions=_filter_parameter_descriptions,
    output_descriptions={
        "filtered_sequences": "Reads not classified as contaminants.",
        "excluded_sequences": "Reads classified as contaminants.",
    },
    name="Filter a partition of reads",
    description="Filter one partition into clean and contaminant outputs.",
    citations=[citations["Zentgraf-Schmitz-Rahmann-2025"]],
)

plugin.methods.register_function(
    function=_collate_reads,
    inputs={"sequences": List[SampleData[T]]},
    parameters={},
    outputs=[("collated_sequences", SampleData[T])],
    input_descriptions={
        "sequences": "Sequence partitions with mutually exclusive samples."
    },
    output_descriptions={
        "collated_sequences": "All sequence partitions in one artifact."
    },
    name="Collate sequence partitions",
    description="Collate demultiplexed sequence partitions.",
)

plugin.pipelines.register_function(
    function=filter_reads,
    inputs={
        "sequences": SampleData[T],
        "index": CleanifierIndex,
    },
    parameters={
        **_filter_parameters,
        "num_partitions": Int % Range(1, None),
    },
    outputs=[
        ("filtered_sequences", SampleData[T]),
        ("excluded_sequences", SampleData[T]),
    ],
    input_descriptions={
        "sequences": "Single- or paired-end reads to decontaminate.",
        "index": "Cleanifier index defining contaminant sequence content.",
    },
    parameter_descriptions={
        **_filter_parameter_descriptions,
        "num_partitions": (
            "Number of sample partitions to process independently. Defaults "
            "to one partition per sample."
        ),
    },
    output_descriptions={
        "filtered_sequences": "Reads not classified as contaminants.",
        "excluded_sequences": "Reads classified as contaminants.",
    },
    name="Filter reads",
    description=(
        "Separate reads into clean and contaminant outputs with optional "
        "Parsl parallelization."
    ),
    citations=[citations["Zentgraf-Schmitz-Rahmann-2025"]],
)
