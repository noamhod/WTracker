"""The carrier boards in the event displays: ELI, and E320 cosmics drawn like ELI (the user, 25 Dec 2026), with the
beampipe and window left out for cosmics and their box fitted to the boards; E320 beam displays as before."""
from pathlib import Path


from wtracker.config import load

REPO = Path(__file__).resolve().parents[2]


def _boards(job, run):
    import wtracker.display.event as E
    from wtracker.geometry import Geometry
    cfg = load(REPO / "config" / "jobs" / f"{job}.toml", run=run)
    b = E.get_boards(cfg, Geometry(cfg))
    return cfg, b, E.disp_world(cfg, b), E.extrap_z(cfg, E.disp_world(cfg, b))


def test_e320_cosmics_drawn_like_eli():
    cfg, b, world, (z0, z1) = _boards("e320_cosmics_Dec2026", 1304)
    assert sorted(b) == sorted(cfg["detectors"]) and world != cfg["world"]
    assert world["z"][1] - world["z"][0] < 120 and (z0, z1) == tuple(world["z"])     # the stack, not the beam line


def test_e320_beam_and_eli_unchanged():
    cfg, b, world, (z0, z1) = _boards("e320_jun2026", 943)
    assert b == {} and world == cfg["world"] and (z0, z1) == (cfg["world"]["z"][0], cfg["world"]["z"][1] * 0.55)
    cfg, b, world, _ = _boards("eli_cosmics_dec2025_synced_wmatmap_2200MeV", 53)
    assert sorted(b) == sorted(cfg["detectors"]) and world == cfg["world"]
