# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The BDT cut of the analysis (CUTS.cut_bdt): after the shared-cluster removal, before the butterfly."""
from __future__ import annotations

import numpy as np

from .features import NAMES, track_inputs
from .model import FoldedBDT, resolve_model_path


class BDTCut:
    def __init__(self, cfg, output_root, log=print):
        path = resolve_model_path(cfg["cut_bdt_model"], output_root)
        self.model = FoldedBDT.load(path)
        self.model.check(cfg, cfg.job.name)
        self.wp = cfg["cut_bdt_wp"]
        self.threshold = self.model.threshold(self.wp)
        self.cols = [NAMES.index(n) for n in self.model.inputs]
        log(f"BDT cut: {self.model.meta['name']} ({path}) at the {100 * self.wp:g}% working point: score <= "
            f"{self.threshold:.5f}")

    def scores(self, tracks, trigger, geo) -> list:
        if not tracks:
            return []
        X = np.array([track_inputs(t, geo) for t in tracks], float)[:, self.cols]
        # one thread: for the few tracks of an event, starting the OpenMP threads costs 10x the scoring itself
        from threadpoolctl import threadpool_limits
        with threadpool_limits(1):
            return list(self.model.score(X, np.full(len(tracks), int(trigger))))
