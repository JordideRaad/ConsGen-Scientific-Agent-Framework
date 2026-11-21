"""Errors raised for problems with the inputs of a QC run or with external tools."""


class QcInputError(ValueError):
    """An input file (VCF, sample sheet or config) cannot be used.

    The message always says which file, where, and what to fix.
    """


class ToolNotFoundError(RuntimeError):
    """A required external tool (such as PLINK 2) is not installed where we look for it.

    The message lists every place that was checked and how to install the tool.
    """


class ToolRunError(RuntimeError):
    """An external tool ran but reported an error; the message quotes its log."""


class SimConfigError(ValueError):
    """A simulation config cannot be used; the message names the setting and the fix."""
