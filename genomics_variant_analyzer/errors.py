"""Typed exception hierarchy for the Genomics Variant Analyzer.

Every public entry point raises a subclass of :class:`GenomicsError` so
callers can catch one base type while still distinguishing validation,
parsing, persistence, and configuration failures.
"""
from __future__ import annotations


class GenomicsError(Exception):
    """Base class for all analyzer errors."""


class ValidationError(GenomicsError):
    """Input data failed a domain validation rule."""


class ParseError(GenomicsError):
    """A text file (VCF, FASTA, PED, TSV) could not be parsed."""

    def __init__(self, message: str, line_no: int | None = None) -> None:
        self.line_no = line_no
        prefix = f"line {line_no}: " if line_no is not None else ""
        super().__init__(prefix + message)


class NotFoundError(GenomicsError):
    """A requested record does not exist in the store."""


class DuplicateError(GenomicsError):
    """A record with the same identity already exists."""


class ConfigurationError(GenomicsError):
    """Invalid configuration (thresholds, weights, reference build)."""


class FilterSyntaxError(GenomicsError):
    """A filter expression could not be parsed."""


class PersistenceError(GenomicsError):
    """The SQLite store failed an operation."""
