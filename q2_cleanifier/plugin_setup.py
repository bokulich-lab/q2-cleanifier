from qiime2.plugin import (
    Bool,
    Choices,
    Citations,
    Float,
    Int,
    Plugin,
    Range,
    Str,
)
from q2_types.feature_data import FeatureData, Sequence
from q2_types.per_sample_sequences import (
    PairedEndSequencesWithQuality,
    SequencesWithQuality,
)
from q2_types.sample_data import SampleData

from q2_cleanifier import __version__
from q2_cleanifier._formats import CleanifierIndexDirFmt, CleanifierIndexFileFmt
from q2_cleanifier._filter import filter_paired, filter_single
from q2_cleanifier._methods import build_index, fetch_index
from q2_cleanifier._types import CleanifierIndex

citations = Citations.load("citations.bib", package="q2_cleanifier")
cleanifier_citation = citations["Zentgraf-Schmitz-Rahmann-2025"]

plugin = Plugin(
    name="cleanifier",
    version=__version__,
    website="https://gitlab.com/rahmannlab/cleanifier",
    package="q2_cleanifier",
    description=(
        "Filter host or other contaminant reads with Cleanifier while retaining "
        "QIIME 2 artifact typing and provenance."
    ),
    short_description="Cleanifier contamination removal for QIIME 2.",
    citations=[cleanifier_citation],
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
        "verify_checksum": Bool,
    },
    outputs=[("index", CleanifierIndex)],
    input_descriptions={},
    parameter_descriptions={
        "version": "Official Cleanifier index variant to download.",
        "verify_checksum": "Verify the downloaded archive before importing it.",
    },
    output_descriptions={"index": "The downloaded Cleanifier index."},
    name="Fetch Cleanifier index",
    description="Download an official Cleanifier index and store it as an artifact.",
    citations=[
        cleanifier_citation,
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
    description="Build a custom contamination index from feature sequences.",
    citations=[cleanifier_citation],
)

_filter_parameters = {
    "threshold": Float % Range(0, 1, inclusive_end=True),
    "threads": Int % Range(1, None),
    "sensitive": Bool,
}
_filter_parameter_descriptions = {
    "threshold": "Fraction of covered bases at which a read is removed.",
    "threads": "Maximum number of Cleanifier worker threads.",
    "sensitive": "Query every k-mer instead of sampling overlapping k-mers.",
}

plugin.methods.register_function(
    function=filter_single,
    inputs={
        "demultiplexed_sequences": SampleData[SequencesWithQuality],
        "index": CleanifierIndex,
    },
    parameters=_filter_parameters,
    outputs=[("filtered_sequences", SampleData[SequencesWithQuality])],
    input_descriptions={
        "demultiplexed_sequences": "Single-end reads to decontaminate.",
        "index": "Cleanifier index defining contaminant sequence content.",
    },
    parameter_descriptions=_filter_parameter_descriptions,
    output_descriptions={
        "filtered_sequences": "Reads not classified as contaminants."
    },
    name="Filter single-end reads",
    description="Remove contaminating single-end reads with Cleanifier.",
    citations=[cleanifier_citation],
)

plugin.methods.register_function(
    function=filter_paired,
    inputs={
        "demultiplexed_sequences": SampleData[PairedEndSequencesWithQuality],
        "index": CleanifierIndex,
    },
    parameters=_filter_parameters,
    outputs=[
        ("filtered_sequences", SampleData[PairedEndSequencesWithQuality])
    ],
    input_descriptions={
        "demultiplexed_sequences": "Paired-end reads to decontaminate.",
        "index": "Cleanifier index defining contaminant sequence content.",
    },
    parameter_descriptions=_filter_parameter_descriptions,
    output_descriptions={
        "filtered_sequences": "Read pairs not classified as contaminants."
    },
    name="Filter paired-end reads",
    description="Remove contaminating paired-end read pairs with Cleanifier.",
    citations=[cleanifier_citation],
)
