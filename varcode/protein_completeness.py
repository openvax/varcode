"""Boundaries established for a translated protein product."""

from enum import StrEnum


class ProteinCompleteness(StrEnum):
    """Whether the producer established the initiation and termination boundaries."""

    START_TO_STOP = "start_to_stop"
    PARTIAL_START = "partial_start"
    PARTIAL_END = "partial_end"
    PARTIAL_BOTH = "partial_both"
    UNKNOWN = "unknown"


def translated_completeness(coding, protein, table) -> ProteinCompleteness:
    """Classify translation from a mapped start, using the stop actually reached."""
    if not protein or coding[:3].upper() not in table.start_codons:
        return ProteinCompleteness.UNKNOWN
    stop = 3 * len(protein)
    if coding[stop : stop + 3].upper() in table.stop_codons:
        return ProteinCompleteness.START_TO_STOP
    return ProteinCompleteness.PARTIAL_END
