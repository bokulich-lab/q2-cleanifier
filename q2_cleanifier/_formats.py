# ----------------------------------------------------------------------------
# Copyright (c) 2026, Bokulich Lab.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from qiime2.plugin import ValidationError, model


class CleanifierIndexFileFmt(model.BinaryFileFormat):
    def _validate_(self, level):
        if self.path.stat().st_size == 0:
            raise ValidationError(
                f"Cleanifier index component {self.path.name!r} is empty."
            )


class CleanifierIndexDirFmt(model.DirectoryFormat):
    """A normalized Cleanifier index pair.

    The directory contains ``index.info`` and exactly one data payload:
    ``index.filter`` for probabilistic indexes or ``index.hash`` for exact
    indexes. Normalizing the prefix lets actions consume downloaded and custom
    indexes through the same artifact class.
    """

    info = model.File("index.info", format=CleanifierIndexFileFmt)
    filter = model.File(
        "index.filter", format=CleanifierIndexFileFmt, optional=True
    )
    hash = model.File("index.hash", format=CleanifierIndexFileFmt, optional=True)

    def _validate_(self, level):
        payloads = sum(
            path.exists()
            for path in (self.path / "index.filter", self.path / "index.hash")
        )
        if payloads != 1:
            raise ValidationError(
                "A Cleanifier index must contain index.info and exactly one of "
                "index.filter or index.hash."
            )
