"""Shared defaults for variant loading and collection-level annotation.

These constants are also available from the package root. A window only
applies when somatic loci are supplied. Pass None to load the full normal.
"""

from typing import Final

DEFAULT_ONLY_PASSING: Final = True
DEFAULT_GERMLINE_WINDOW_BP: Final = 10_000
DEFAULT_GERMLINE_OVERLAP: Final = "keep"
# Missing contigs yield Failure effects, other annotation errors propagate.
DEFAULT_RAISE_ON_ERROR: Final[bool | None] = None
