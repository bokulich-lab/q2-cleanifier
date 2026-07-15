import pandas as pd
import pandas.testing as pdt

from qiime2.plugin.testing import TestPluginBase

from q2_cleanifier._methods import duplicate_table


class DuplicateTableTests(TestPluginBase):
    package = "q2_cleanifier.tests"

    def test_simple(self):
        in_table = pd.DataFrame([[1, 2], [3, 4]])
        pdt.assert_frame_equal(duplicate_table(in_table), in_table)
