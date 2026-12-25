# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The printout of an alignment fit, kept at the end of the alignment layer the fit writes (the user, 25 Dec 2026: the
layer keeps, as comments, everything the fit printed - the tracks used, the parameters and their errors, the cost
evaluations, the fit status - and `wtracker align adopt` copies it into the job's iter<N>.toml with the rest; the next
steps read only the constants)."""
from __future__ import annotations

POINTER = "the fit's printout and the per-chip errors: at the end of this file"


class FitLog:
    """A log function that records every line it passes on to log."""

    def __init__(self, log=print):
        self.log, self.lines = log, []

    def __call__(self, *args, **kwargs):
        self.log(*args, **kwargs)
        self.lines.extend(" ".join(str(a) for a in args).split("\n"))


def comment_block(title: str, lines: list[str], output_root=None) -> str:
    """The lines as a block of TOML comments under a title (the leading and trailing empty lines dropped), with the
    output root written as <output_root> (the layers go into git: they name no machine's folders)."""
    lines = list(lines)
    if output_root is not None:
        from pathlib import Path
        roots = sorted({str(Path(output_root).expanduser()), str(Path(output_root).expanduser().resolve())}, key=len, reverse=True)
        for r in roots:
            lines = [ln.replace(r.rstrip("/") + "/", "<output_root>/") for ln in lines]
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return "\n".join(["", f"# ======== {title} ========"] + [("# " + ln).rstrip() for ln in lines]) + "\n"
