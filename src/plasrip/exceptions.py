"""Custom exception hierarchy for PlasRiP."""

from __future__ import annotations


class PlasRipError(Exception):
    """Base class for all PlasRiP-specific errors."""


class PlasRipConfigError(PlasRipError):
    """Raised when configuration or argument values are invalid."""


class PlasRipDependencyError(PlasRipError):
    """Raised when an external dependency is missing or unusable."""


class PlasRipInputError(PlasRipError):
    """Raised when the user input files are missing or malformed."""


class PlasRipModelError(PlasRipError):
    """Raised when model files or model loading fail."""


class PlasRipDataError(PlasRipError):
    """Raised when bundled or reference data are missing or malformed."""


# Retrying another sample cannot repair a shared configuration or dependency.
FATAL_ERRORS = (PlasRipConfigError, PlasRipDependencyError, PlasRipModelError, PlasRipDataError)


def record_failures(table, failures) -> None:
    """Pass sample errors to the caller without changing TSV columns or result keys."""
    if failures:
        table.attrs["plasrip_failures"] = tuple(failures)


def batch_failures(table, missing=None) -> tuple[str, ...]:
    failures = table.attrs.get("plasrip_failures", ())
    if not failures and missing and table.empty:
        return (missing,)
    return failures
