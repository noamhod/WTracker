# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Exceptions of the package."""


class WTrackerError(Exception):
    """Base class of all the package errors."""


class ConfigError(WTrackerError):
    """A configuration is invalid: a wrong type, a missing or unknown key, or inconsistent values."""
