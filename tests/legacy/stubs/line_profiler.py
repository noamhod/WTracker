"""Stand-in for the line_profiler package: the old scripts/pickle_analyzer.py imports LineProfiler but never uses it."""


class LineProfiler:
    def __init__(self, *a, **k):
        pass
