"""Errors raised for problems with the inputs of a QC run."""


class QcInputError(ValueError):
    """An input file (VCF, sample sheet or config) cannot be used.

    The message always says which file, where, and what to fix.
    """
