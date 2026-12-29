# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""The noise scan names a wrong DETECTOR.det2stvchp instead of failing on an empty chip (a NaN threshold)."""
from wtracker.reco.noise import chip_map_problem
from wtracker.reco.pixels import noise_threshold

DETS = ["ALPIDE_0", "ALPIDE_1", "ALPIDE_2", "ALPIDE_3"]
E320_MAP = {"detectors": DETS, "det2stvchp": {"ALPIDE_0": [0, 8], "ALPIDE_1": [0, 6], "ALPIDE_2": [0, 4],
                                              "ALPIDE_3": [0, 2]}}
LAB_MAP = {"detectors": DETS, "det2stvchp": {d: [0, k] for k, d in enumerate(DETS)}}
LAB_FILE = {(0, 0): 4747, (0, 1): 6993, (0, 2): 7175, (0, 3): 4023}     # tree_Run2588.root, converted


def test_a_setup_copied_from_e320_on_the_lab_files_is_named():
    msg = chip_map_problem(E320_MAP, LAB_FILE, {"ALPIDE_0": 0, "ALPIDE_1": 0, "ALPIDE_2": 0, "ALPIDE_3": 7175},
                           3377, "tree_Run2588.root")
    assert msg.startswith("no hit of ALPIDE_0 (stave 0, chip 8), ALPIDE_1 (stave 0, chip 6), ALPIDE_2 (stave 0, "
                          "chip 4) in the 3377 events of tree_Run2588.root")
    assert "(0, 0): 4747, (0, 1): 6993, (0, 2): 7175, (0, 3): 4023" in msg
    assert "(0, 0), (0, 1), (0, 3) are not in the setup" in msg
    assert "ALPIDE_0 = [0, 8]" in msg and "No noise file was written" in msg


def test_the_right_map_a_switched_off_chip_and_unused_chips_pass():
    hits = {d: LAB_FILE[(0, k)] for k, d in enumerate(DETS)}
    assert chip_map_problem(LAB_MAP, LAB_FILE, hits, 3377, "f") is None
    # a chip that is off (no records at all): only reported by the scan
    off = dict(LAB_FILE)
    off.pop((0, 3))
    assert chip_map_problem(LAB_MAP, off, {**hits, "ALPIDE_3": 0}, 3377, "f") is None
    # chips of the file left out of the setup on purpose (ELI beam): fine while every chip of the setup has hits
    assert chip_map_problem(LAB_MAP, {**LAB_FILE, (1, 4): 100}, hits, 3377, "f") is None


def test_an_empty_chip_masks_nothing():
    zero = [0.0] * 11
    assert noise_threshold(zero, 0.05, 10.0, zero_suppression=True, log=lambda *a: None) == (0.0, 0.0, 1)
    assert noise_threshold(zero, 0.05, 10.0, zero_suppression=False, log=lambda *a: None) == (0.0, 0.0, 1)
