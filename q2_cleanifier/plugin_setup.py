from qiime2.plugin import Citations, Plugin
from q2_types.feature_table import FeatureTable, Frequency

from q2_cleanifier import __version__
from q2_cleanifier._methods import duplicate_table

citations = Citations.load("citations.bib", package="q2_cleanifier")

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
    citations=[citations["Caporaso-Bolyen-2024"]],
)

plugin.methods.register_function(
    function=duplicate_table,
    inputs={"table": FeatureTable[Frequency]},
    parameters={},
    outputs=[("new_table", FeatureTable[Frequency])],
    input_descriptions={"table": "The feature table to be duplicated."},
    parameter_descriptions={},
    output_descriptions={"new_table": "The duplicated feature table."},
    name="Duplicate table",
    description="Create a copy of a feature table with a new UUID.",
    citations=[],
)
