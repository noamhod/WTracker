"""The configuration editor: views, checks and saving (on a copy of config/), and the server's access rules."""
import json
import shutil
import threading
import time
import urllib.request
from pathlib import Path

import pytest

from wtracker.config import load
from wtracker.config.job import Job
from wtracker.errors import ConfigError, WTrackerError
from wtracker.web import api

REPO = Path(__file__).resolve().parents[2]
JOB = "e320_jun2026"


@pytest.fixture
def cfgdir(tmp_path):
    d = tmp_path / "config"
    shutil.copytree(REPO / "config", d)
    return d


def keyof(view, path):
    return next(k for k in view["keys"] if k["path"] == path)


def test_every_job_is_listed_and_loads(cfgdir, tmp_path):
    jobs = api.list_jobs(cfgdir, tmp_path / "out")
    assert len(jobs) == len(list((cfgdir / "jobs").glob("*.toml")))
    assert not [j for j in jobs if "error" in j]
    assert not any(j["has_outputs"] for j in jobs)


def test_view_and_preview(cfgdir):
    jp = cfgdir / "jobs" / f"{JOB}.toml"
    v = api.job_view(jp, 943, cfgdir)
    assert v["run"] == 943 and v["facility"] == "E320" and v["error"] is None
    assert keyof(v, "RUN.facility")["choices"] == ["E320", "ELI-NP", "WLAB"]   # from config/facilities.toml
    k = keyof(v, "FIT.fit_method")
    assert k["value"] == '"MLE"' and k["editable"] and k["source"].startswith(("profiles/", "setups/", "job "))
    # the alignment constants are editable (into an alignment layer, see test_save_alignment_*); the stave keys show
    # every stave, the unset ones with their default
    mis = keyof(v, "ALIGNMENT.misalignment")
    assert mis["editable"] and set(mis["data"]) == set(v["detectors"])
    piv, dx = keyof(v, "ALIGNMENT.stavepivot"), keyof(v, "ALIGNMENT.deltax")
    assert dx["data"] == {"0": 0.0} and dx["source_before"] == "default (0, no move)"
    assert len(piv["data"]["0"]) == 3 and "centre" in piv["source_before"]
    assert v["alignment"]["file"] == "alignment/e320_jun2026.toml" and not v["alignment"]["in_place"]
    v = api.job_view(jp, 943, cfgdir, {"FIT.fit_kalman": "true", "CUTS.cut_chi2dof": "[0.0, 7.5]"})
    k = keyof(v, "FIT.fit_kalman")
    assert (k["value"], k["before"], k["source"]) == ("true", "false", "edited")
    assert keyof(v, "CUTS.cut_chi2dof")["value"] == "[0.0, 7.5]"
    # errors are returned, the view stays the job's
    for bad, word in (({"FIT.nokey": "1"}, "unknown key"), ({"FIT.fit_method": '"XYZ"'}, "fit_method"),
                      ({"RUN.nmax2process": "5"}, "per run")):
        v = api.job_view(jp, 943, cfgdir, bad)
        assert word in v["error"], (bad, v["error"])
    cmds = [c["step"] for c in api.commands(api.job_view(jp, 943, cfgdir))]
    assert cmds[0] == "beam quality" and "noise scan" not in cmds and "stave alignment" not in cmds
    eli = api.job_view(cfgdir / "jobs/eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", None, cfgdir)
    cmds = [c["step"] for c in api.commands(eli)]
    assert cmds[0] == "noise scan" and "beam quality" not in cmds and "stave alignment" in cmds
    # 23 Dec 2026, the user: no beam-quality step for E320 cosmics (reco reads no bad-trigger list for cosmics), no
    # noise scan for beam runs unless the job applies the noise mask
    cos = [c["step"] for c in api.commands({**api.job_view(jp, 943, cfgdir), "runtype": "cosmics"})]
    assert cos[0] == "noise scan" and "beam quality" not in cos
    # (23 Dec 2026: the beam profiles have no [NOISE] any more, so masking a beam job needs its keys too)
    assert "[NOISE]" in api.job_view(jp, 943, cfgdir, {"RUN.skipmasking": "false"})["error"]
    noise = {"RUN.skipmasking": "false", "NOISE.pTrim": "0.01", "NOISE.zeroSupp": "true", "NOISE.nSigma": "25.0"}
    masked = [c["step"] for c in api.commands(api.job_view(jp, 943, cfgdir, noise))]
    assert masked[:2] == ["beam quality", "noise scan"]


def test_save_in_place_and_as_new(cfgdir, tmp_path):
    out = tmp_path / "out"
    jp = cfgdir / "jobs" / f"{JOB}.toml"
    before = jp.read_text()
    with pytest.raises((ConfigError, WTrackerError), match="fit_method"):
        api.save(jp, {"FIT.fit_method": '"XYZ"'}, cfgdir, out)
    assert jp.read_text() == before
    # a new job: inputs_from the parent, the parent untouched
    msgs = []
    dst = api.save(jp, {"FIT.fit_kalman": "true"}, cfgdir, out, new_name=f"{JOB}_kalman", log=msgs.append)
    assert jp.read_text() == before
    # config/keys.toml follows: the new job sets fit_kalman
    assert "updated keys.toml" in msgs
    allk = (cfgdir / "keys.toml").read_text()
    assert f"jobs: {JOB}_kalman" in allk[allk.index("\nfit_kalman = ") - 400:allk.index("\nfit_kalman = ")]
    j = Job.load(dst)
    assert j.inputs_from == [JOB] + Job.load(jp).inputs_from and j.runs == Job.load(jp).runs
    assert load(dst, run=943)["fit_kalman"] is True and load(jp, run=943)["fit_kalman"] is False
    with pytest.raises(WTrackerError, match="exists"):
        api.save(jp, {"FIT.fit_kalman": "true"}, cfgdir, out, new_name=f"{JOB}_kalman")
    # changing the beam-quality cuts: the new job makes its own bad-trigger list
    msgs = []
    pmt = keyof(api.job_view(jp, 943, cfgdir), "BEAMQUALITY.pmt_direction")["value"]
    dst = api.save(jp, {"BEAMQUALITY.pmt_direction": pmt}, cfgdir, out, new_name=f"{JOB}_bq", log=msgs.append)
    assert Job.load(dst).inputs_from == [] and "bad-trigger" in msgs[0]
    # in place: refused when the job has outputs, unless confirmed
    (out / JOB).mkdir(parents=True)
    with pytest.raises(WTrackerError, match="has outputs"):
        api.save(jp, {"FIT.fit_kalman": "true"}, cfgdir, out)
    api.save(jp, {"FIT.fit_kalman": "true"}, cfgdir, out, overwrite=True, log=lambda *_: None)
    assert load(jp, run=943)["fit_kalman"] is True
    assert jp.read_text().startswith(before.split("\n")[0]) and "edited in `wtracker web`" in jp.read_text()


def test_server_requires_the_token_and_a_local_host(cfgdir, tmp_path):
    from http.server import ThreadingHTTPServer
    from wtracker.web.server import Editor, make_handler
    ed = Editor(cfgdir, tmp_path / "out")
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(ed))
    port = httpd.server_address[1]
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{port}"

    def get(path, headers=None, data=None):
        req = urllib.request.Request(base + path, headers=headers or {}, data=data)
        try:
            with urllib.request.urlopen(req) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            return e.code, e.read()
    try:
        code, page = get("/")
        assert code == 200 and ed.token.encode() in page
        assert get("/api/jobs")[0] == 403
        assert get("/api/jobs", {"X-WTracker-Token": "wrong"})[0] == 403
        assert get("/api/jobs", {"X-WTracker-Token": ed.token, "Host": "evil.example:80"})[0] == 403
        code, body = get("/api/jobs", {"X-WTracker-Token": ed.token})
        assert code == 200 and len(json.loads(body)) > 10
        code, body = get(f"/api/job?name={JOB}&run=943", {"X-WTracker-Token": ed.token})
        assert code == 200 and json.loads(body)["run"] == 943
        assert get("/api/job?name=../../etc/passwd", {"X-WTracker-Token": ed.token})[0] == 400
        # the page checks the server's API version (an older server running a newer page says "restart")
        from wtracker.web.server import API_VERSION
        code, body = get("/api/version", {"X-WTracker-Token": ed.token})
        assert code == 200 and json.loads(body)["api"] == API_VERSION and f"API_VERSION = {API_VERSION};".encode() in page
        code, body = get(f"/api/runs?name={JOB}", {"X-WTracker-Token": ed.token})
        assert code == 200 and json.loads(body)["catalog"]
        assert get(f"/api/backups?name={JOB}", {"X-WTracker-Token": ed.token})[0] == 200
        code, body = get("/api/save", {"X-WTracker-Token": ed.token, "Content-Type": "application/json"},
                         json.dumps({"name": JOB, "changes": {"FIT.fit_kalman": "true"}, "new_name": "web_test"}).encode())
        assert code == 200 and (cfgdir / "jobs/web_test.toml").exists()
        assert get("/api/save", {"Content-Type": "application/json"}, b"{}")[0] == 403
        # + New job: the options, a check (writes nothing), a create; the button sits next to the title
        assert b'<h1>WTracker configuration</h1>\n  <button id="newjob"' in page
        tok = {"X-WTracker-Token": ed.token, "Content-Type": "application/json"}
        code, body = get("/api/newjob", tok)
        assert code == 200 and "DIPOLE" in [b["section"] for b in json.loads(body)["layers"]["setup"]["blocks"]]
        spec = {"name": "web_new", "layers": {"setup": {"share": "eli_beam_sep2026"}, "profile": {"share": "eli_beam"},
                                             "alignment": {"share": "eli_cosmics_dec2025_synced_wmatmap_2200MeV"}},
                "catalog": {"share": "eli_beam_sep2026_merged", "runs": "1270"}}
        code, body = get("/api/newjob/check", tok, json.dumps({"spec": spec}).encode())
        assert code == 200 and list(json.loads(body)["files"]) == ["jobs/web_new.toml"] and not (cfgdir / "jobs/web_new.toml").exists()
        code, body = get("/api/newjob/create", tok, json.dumps({"spec": spec}).encode())
        assert code == 200 and json.loads(body)["job"] == "web_new" and (cfgdir / "jobs/web_new.toml").exists()
        code, body = get("/api/newjob/create", tok, json.dumps({"spec": spec}).encode())
        assert code == 400 and "exists" in json.loads(body)["error"]
        # runs come out again: of the job only (the catalog is shared with eli_beam_sep2026_merged, which lists 1270)
        code, body = get("/api/removeruns", tok, json.dumps({"name": "web_new", "runs": [1270], "from_catalog": True}).encode())
        assert code == 400 and "in the run list of eli_beam_sep2026_merged too" in json.loads(body)["error"]
        code, body = get("/api/removeruns", tok, json.dumps({"name": "web_new", "runs": [1270]}).encode())
        assert code == 200 and json.loads(body)["removed"] == [1270] and Job.load(cfgdir / "jobs/web_new.toml").runs == []
    finally:
        httpd.shutdown()
        httpd.server_close()


# ---------------------------------------------------------------- the run buttons
def _wait(task, seconds=60):
    import time
    t0 = time.time()
    while task.status == "running" and time.time() - t0 < seconds:
        time.sleep(0.05)
    return task


def test_runner_output_and_refusals(tmp_path):
    from wtracker.web import runner
    t = runner.Task(1, "j", None, "s", "wtracker x", [], tmp_path / "x.log", tmp_path)
    t.feed("first\nprog 10%\rprog 20%\r")
    assert t.view()["lines"] == ["first"] and t.view()["partial"] == "prog 20%"
    t.feed("prog 30%\ndone\r\nlast")       # the \r lines keep their last version; \r\n is a newline
    v = t.view()
    assert v["lines"] == ["first", "prog 30%", "done"] and v["partial"] == "last" and v["next"] == 3
    assert t.view(2)["lines"] == ["done"]
    assert runner.argvs("wtracker reco J --run 1 && wtracker analyze J") == [["wtracker", "reco", "J", "--run", "1"],
                                                                         ["wtracker", "analyze", "J"]]
    for bad in ("rm -rf /", "wtracker reco J && rm x", "", "wtracker a ; rm x && ls"):
        with pytest.raises(WTrackerError):
            runner.argvs(bad)


def test_runner_runs_stops_and_logs(tmp_path, monkeypatch):
    import sys
    from wtracker.web import runner
    r = runner.Runner(REPO, tmp_path / "out")
    ok = _wait(r.start("e320_jun2026", None, "help", "wtracker --help"))
    assert ok.status == "done" and ok.exit == 0
    assert any("usage: wtracker" in x for x in ok.view()["lines"]) and ok.view()["lines"][0] == "$ wtracker --help"
    assert ok.log_path.parent == tmp_path / "out/logs/web" and "usage: wtracker" in ok.log_path.read_text()
    bad = _wait(r.start("e320_jun2026", None, "bad", "wtracker nosuchcommand && wtracker --help"))
    assert bad.status == "failed" and bad.exit == 2
    assert not any("usage: wtracker [-h]" in x and "positional" in x for x in bad.view()["lines"])   # stopped after the first
    # a command that would run for a minute: Stop ends it (and its process group)
    monkeypatch.setattr(runner, "_program", lambda: [sys.executable, "-c",
                        "import time; print('started', flush=True); time.sleep(60)"])
    long = r.start("e320_jun2026", None, "long", "wtracker sleep")
    with pytest.raises(WTrackerError, match="already running"):
        r.start("e320_jun2026", None, "long", "wtracker sleep")
    import time
    t0 = time.time()
    while "started" not in long.view()["lines"] and time.time() - t0 < 30:
        time.sleep(0.05)
    with pytest.raises(WTrackerError, match="still running"):
        r.forget(long.id)
    long.stop()
    assert _wait(long, 20).status == "stopped" and time.time() - t0 < 20
    assert [t["id"] for t in r.list()] == [1, 2, 3]
    r.forget(long.id)
    assert [t["id"] for t in r.list()] == [1, 2]


def test_exit_button_stops_the_server_and_its_commands(cfgdir, tmp_path, monkeypatch):
    """The page's Exit button (the user, 29 Dec 2026): POST /api/exit stops `wtracker web` as Ctrl-C does. With a
    command started from the page still running it first returns it (the page asks), and stops only with force."""
    import re
    import socket
    from wtracker.web import server
    stopped, running = [], [{"id": 3, "job": JOB, "step": "reconstruction", "run": "943", "status": "running"}]
    monkeypatch.setattr(server.Runner, "list", lambda self: list(running))
    monkeypatch.setattr(server.Runner, "stop_all", lambda self: stopped.append(True))
    with socket.socket() as sk:
        sk.bind(("127.0.0.1", 0))
        port = sk.getsockname()[1]
    log = []
    th = threading.Thread(target=server.serve, args=(cfgdir, tmp_path / "out"), kwargs={"port": port, "log": log.append},
                          daemon=True)
    th.start()
    base = f"http://127.0.0.1:{port}"
    for _ in range(100):
        try:
            page = urllib.request.urlopen(base + "/").read().decode()
            break
        except OSError:
            time.sleep(0.05)
    token = re.search(r'const TOKEN = "([^"]+)"', page).group(1)
    assert '<button id="exit"' in page and "Exit</button>" in page

    def post(body, tok=token):
        req = urllib.request.Request(base + "/api/exit", data=json.dumps(body).encode(),
                                     headers={"X-WTracker-Token": tok, "Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req) as r:
                return r.status, json.loads(r.read())
        except urllib.error.HTTPError as e:
            return e.code, None
    assert post({}, tok="wrong")[0] == 403                       # another page cannot stop it
    code, r = post({})
    assert code == 200 and r == {"stopped": False, "running": running}
    time.sleep(0.2)
    assert th.is_alive() and not stopped                          # still serving: the page asks first
    code, r = post({"force": True})
    assert code == 200 and r["stopped"] is True
    th.join(5)
    assert not th.is_alive() and stopped == [True] and log[-1] == "stopped from the page (Exit)"
    with pytest.raises(OSError):
        urllib.request.urlopen(base + "/", timeout=2)


def test_server_runs_only_the_commands_of_the_card(cfgdir, tmp_path, monkeypatch):
    from wtracker.web.server import Editor
    ed = Editor(cfgdir, tmp_path / "out")
    started = []
    monkeypatch.setattr(ed.runner, "start", lambda job, run, step, cmd, jp=None: started.append((job, run, step, cmd, jp)) or
                        type("T", (), {"view": lambda self, since=0: {"cmd": cmd}})())
    assert ed.execute(JOB, "943", "reconstruction") == {"cmd": f"wtracker reco {JOB} --run 943"}
    job, run, step, cmd, jp = started[-1]
    assert (job, run, step) == (JOB, "943", "reconstruction") and jp == cfgdir / "jobs" / f"{JOB}.toml"   # a copied config/
    assert ed.execute(JOB, "", "reco + analysis")["cmd"] == f"wtracker reco {JOB} --run all && wtracker analyze {JOB} --run all"
    with pytest.raises(WTrackerError, match="no step"):
        ed.execute(JOB, "943", "rm -rf /")
    with pytest.raises(WTrackerError, match="no job"):
        ed.execute("../../etc/passwd", None, "reconstruction")


def test_runner_passes_the_output_root_of_the_page(tmp_path):
    from wtracker.web.server import Editor
    ed = Editor(REPO / "config", tmp_path / "elsewhere")
    assert ed.runner.pass_output_root
    t = _wait(ed.runner.start("e320_jun2026", None, "help", "wtracker reco --help"))
    assert t.view()["lines"][0] == f"$ wtracker reco --help --output-root {tmp_path / 'elsewhere'}" and t.status == "done"


def test_command_card_runs_and_input_status(cfgdir, tmp_path):
    """The runs field: parsed and checked against the catalog, the commands rebuilt from the numbers; the beam-quality
    step says for which runs the bad-trigger list exists (where reco finds it)."""
    from wtracker.web.server import Editor
    out = tmp_path / "out"
    ed = Editor(cfgdir, out)
    c = ed.commands(JOB, None)
    assert c["runs"] == "all" and c["error"] is None and len(c["run_list"]) == 8
    cmd = {x["step"]: x["cmd"] for x in c["commands"]}
    assert cmd["reconstruction"] == f"wtracker reco {JOB} --run all"
    assert cmd["event displays"] == f"wtracker displays serve {JOB} --run all"    # all the runs, one page
    assert cmd["combine runs"] == f"wtracker combine {JOB} --run all"            # the plots of the runs together, no fit
    assert c["commands"][0]["status"]["state"] == "missing" and c["commands"][0]["status"]["missing"] == "943,945,949,951,954-956,958"
    c = ed.commands(JOB, " 945 , 949,951 ")
    assert c["runs"] == "945,949,951" and {x["step"]: x["cmd"] for x in c["commands"]}["analysis"] == f"wtracker analyze {JOB} --run 945,949,951"
    for bad, word in (("943,9999", "not in the catalog"), ("x;rm -rf /", "not a run number"), ("950-940", "a range goes up")):
        c = ed.commands(JOB, bad)
        assert c["commands"] == [] and word in c["error"], (bad, c["error"])
        with pytest.raises(WTrackerError, match=word):
            ed.execute(JOB, bad, "reconstruction")
    # lists for two of the three runs (one made by this job, one by the job it takes its inputs from)
    for job, run in ((JOB, 945), ("parent", 949)):
        p = out / job / f"run_{run:07d}" / "beam_quality" / f"tree_Run{run}_BadTriggers.pkl"
        p.parent.mkdir(parents=True)
        p.write_bytes(b"")
    st = ed.commands(JOB, "945,949,951")["commands"][0]["status"]
    assert st["state"] == "partial" and st["missing"] == "949,951" and "945" in st["text"]
    jp = cfgdir / "jobs" / f"{JOB}.toml"
    jp.write_text(jp.read_text().replace("[job]\n", '[job]\ninputs_from = ["parent"]\n', 1))
    st = ed.commands(JOB, "945,949")["commands"][0]["status"]
    assert st["state"] == "exists" and "job parent" in st["text"] and "its own" in st["text"]
    assert ed.commands(JOB, "945")["commands"][0]["status"]["text"].count("refuses to overwrite") == 1
    # where the job's own folder has it: the --force variant, which the server runs as its own step (23 Dec 2026)
    bq = ed.commands(JOB, "945")["commands"][0]
    assert bq["force"] == {"step": "beam quality --force", "cmd": f"wtracker e320 beam-quality {JOB} --run 945 --force"}
    assert "force" not in ed.commands(JOB, "949")["commands"][0]          # only the parent job's: no --force
    started = []
    ed.runner.start = lambda job, run, step, cmd, jp=None: started.append(cmd) or type("T", (), {"view": lambda self, since=0: {}})()
    ed.execute(JOB, "945", "beam quality --force")
    assert started == [f"wtracker e320 beam-quality {JOB} --run 945 --force"]
    with pytest.raises(WTrackerError, match="no step"):
        ed.execute(JOB, "949", "beam quality --force")
    # not needed: the MC
    st = ed.commands("e320_mc_jun2026_HT1500", "")["commands"][0]["status"]
    assert st["state"] == "unneeded" and "simulation" in st["text"]


def test_command_card_set_values(cfgdir, tmp_path, monkeypatch):
    """The --set field: one SECTION.key=value per line, checked against the job for every run, rebuilt from the
    parsed values and added (quoted) to every command but the event displays; the runner splits them back."""
    from wtracker.web.runner import argvs
    from wtracker.web.server import Editor
    ed = Editor(cfgdir, tmp_path / "out")
    c = ed.commands(JOB, "943,945", sets="CUTS.cut_chi2dof=[0.2,  1]\n\n# a comment\nRUN.nmax2process=1000\n")
    assert c["error"] is None and c["sets"] == ["CUTS.cut_chi2dof=[0.2, 1]", "RUN.nmax2process=1000"]
    cmd = {x["step"]: x["cmd"] for x in c["commands"]}
    tail = "--run 943,945 --set 'CUTS.cut_chi2dof=[0.2, 1]' --set RUN.nmax2process=1000"
    assert cmd["reconstruction"] == f"wtracker reco {JOB} {tail}"
    assert cmd["reco + analysis"] == f"wtracker reco {JOB} {tail} && wtracker analyze {JOB} {tail}"
    assert cmd["event displays"] == f"wtracker displays serve {JOB} --run 943,945"     # no --set
    assert argvs(cmd["reco + analysis"])[1] == ["wtracker", "analyze", JOB, "--run", "943,945", "--set",
                                                "CUTS.cut_chi2dof=[0.2, 1]", "--set", "RUN.nmax2process=1000"]
    assert argvs("wtracker a --set 'X.y=\"p&&q\"' && wtracker b") == [["wtracker", "a", "--set", 'X.y="p&&q"'], ["wtracker", "b"]]
    for bad, word in (("CUTS.cut_chi2dof=[2, 1]", "min must be smaller"), ("FOO.bar=1", "not a key"),
                      ("CLUSTERSMULT.cls_mult_low=5", "is now SEED.seed_cls_mult_low"), ("nonsense", "SECTION.key=value"),
                      ('RUN.detevtlib="a&&b"', "not possible")):
        c = ed.commands(JOB, "943", sets=bad)
        assert c["commands"] == [] and word in c["error"], (bad, c["error"])
        with pytest.raises(WTrackerError, match=word):
            ed.execute(JOB, "943", "reconstruction", sets=bad)
    started = []
    monkeypatch.setattr(ed.runner, "start", lambda job, run, step, cmd, jp=None: started.append(cmd) or
                        type("T", (), {"view": lambda self, since=0: {"cmd": cmd}})())
    ed.execute(JOB, "943", "analysis", sets="CUTS.cut_maxcls=6")
    assert started == [f"wtracker analyze {JOB} --run 943 --set CUTS.cut_maxcls=6"]
    # the input status follows the --set values
    st = ed.commands(JOB, "943", sets="RUN.checkbadtriggers=false")["commands"][0]["status"]
    assert st["state"] == "unneeded" and "checkbadtriggers is off" in st["text"]


def test_save_alignment_goes_into_an_alignment_layer(cfgdir, tmp_path):
    """23 Dec 2026, the user: the alignment constants (per chip, per stave, GLOBALIGNMENT) are edited in the page. They
    go into the job's own alignment layer, never into a shared or fitted one (and never into the job file, which would
    hide the layer that `align adopt` puts in later)."""
    from wtracker.alignment.adopt import alignment_overrides
    from wtracker.config.job import Job, load
    out = tmp_path / "out"
    jp = cfgdir / "jobs" / "eli_beam_sep2026_merged.toml"
    shared = cfgdir / "alignment" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml"
    old_shared, cos = shared.read_text(), load(cfgdir / "jobs" / "eli_cosmics_dec2025_synced_wmatmap_2200MeV.toml", run=53)
    log = []
    api.save(jp, {"GLOBALIGNMENT.global_corr_dx": "0.05", "ALIGNMENT.deltax": "{0 = 0.0, 1 = 0.8}",
                  "FIT.fit_kalman": "true"}, cfgdir, out, log=log.append)
    own = cfgdir / "alignment" / "eli_beam_sep2026_merged.toml"
    job = Job.load(jp)
    assert job.layers[-1] == own and not alignment_overrides(job) and "fit_kalman = true" in jp.read_text()
    assert shared.read_text() == old_shared                                   # the shared, fitted layer is untouched
    c = load(jp, run=1270)
    assert c["global_corr_dx"] == 0.05 and c.values["deltax"] == {0: 0.0, 1: 0.8} and c["fit_kalman"]
    assert c.values["misalignment"] == cos.values["misalignment"]             # the rest of the layer is copied
    head = own.read_text().splitlines()[1]
    assert "by `wtracker web`" in head and "ALIGNMENT.deltax: 1 = 0.8" in head and "GLOBALIGNMENT.global_corr_dx = 0.05" in head
    assert any("now uses" in m for m in log)
    # the next save of the job edits its own layer in place (backed up); the job file stays as it is
    jtext = jp.read_text()
    v = api.job_view(jp, None, cfgdir)
    assert v["alignment"] == {"file": "alignment/eli_beam_sep2026_merged.toml", "target": "alignment/eli_beam_sep2026_merged.toml", "in_place": True}
    api.save(jp, {"GLOBALIGNMENT.global_corr_dy": "-0.02"}, cfgdir, out, log=lambda *a: None)
    assert jp.read_text() == jtext and load(jp, run=1270)["global_corr_dy"] == -0.02
    assert "alignment" in [b["which"] for b in api.backups_view(jp)]
    # a fitted layer named like the job (E320) is not the job's own: the copy is <job>_edited.toml
    ej = cfgdir / "jobs" / "e320_jun2026.toml"
    assert api.job_view(ej, None, cfgdir)["alignment"]["target"] == "alignment/e320_jun2026_edited.toml"
    # saved as a new job: a new layer for it, the job's own layer stays
    api.save(jp, {"ALIGNMENT.stavepivot": "{0 = [0.0, 27.4, 60.0], 1 = [0.05, 0.0, 30.0]}"}, cfgdir, out,
             new_name="eli_pivot", log=lambda *a: None)
    assert Job.load(cfgdir / "jobs" / "eli_pivot.toml").layers[-1] == cfgdir / "alignment" / "eli_pivot.toml"
    assert load(jp, run=1270).values["stavepivot"][1] == [0.05, 0.0, 47.2]


def test_stave_move_without_a_pivot_turns_about_the_stave_centre(cfgdir):
    from wtracker.config.job import load
    from wtracker.config.resolve import stave_centre
    jp = cfgdir / "jobs" / "e320_jun2026.toml"
    c = load(jp, run=943, set_items=["ALIGNMENT.deltathetaz={0 = 0.01}"])
    assert c["stave_move"][0]["on"] and c["stave_move"][0]["P"] == stave_centre(c.map, 0)
    assert c.values["stavepivot"] is None                                    # the map keeps what the files say


def test_command_card_reference_chips_and_adopt(cfgdir, tmp_path):
    """The chip alignment's --ref (the job's chips only), and the adopt step: the fitted layers of the job's output,
    into the job (its next iteration) or as a new job; in place refused while a command of the job runs."""
    from types import SimpleNamespace
    from wtracker.cli import main
    from wtracker.web.server import Editor
    out = tmp_path / "out"
    ed = Editor(cfgdir, out)
    rows = lambda c: {x["step"]: x for x in c["commands"]}   # noqa: E731
    r = rows(ed.commands(JOB, "943", ref="ALPIDE_4, ALPIDE_0"))
    assert r["chip alignment"]["cmd"] == f"wtracker align chips {JOB} --run 943 --ref ALPIDE_0,ALPIDE_4"
    assert r["chip alignment"]["ref"]["chosen"] == ["ALPIDE_0", "ALPIDE_4"] and len(r["chip alignment"]["ref"]["chips"]) == 5
    assert "alignment/chips_refALPIDE_0-ALPIDE_4/" in r["chip alignment"]["note"]
    assert "usually ALPIDE_0" in rows(ed.commands(JOB, "943"))["chip alignment"]["note"]
    bad = ed.commands(JOB, "943", ref="ALPIDE_9;rm -rf /")
    assert bad["commands"] == [] and "unknown reference chip" in bad["error"]
    a = r["adopt alignment"]
    assert a["cmd"] == "" and "no fitted layer" in a["note"] and "roll back alignment" not in r
    with pytest.raises(WTrackerError, match="no fitted layer"):
        ed.execute(JOB, "943", "adopt alignment")
    fit = out / JOB / "alignment" / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks_alignment.toml"
    fit.parent.mkdir(parents=True)
    shutil.copy(cfgdir / "alignment" / "e320_jun2026.toml", fit)
    a = rows(ed.commands(JOB, "943"))["adopt alignment"]
    assert a["cmd"] == f"wtracker align adopt {fit} {JOB} --in-place" and a["adopt"]["next"] == 1
    assert a["adopt"]["layers"][0]["id"] == "chips_refALPIDE_0/chips_refALPIDE_0_alltrks_alignment.toml"
    a = rows(ed.commands(JOB, "943", adopt={"mode": "new"}))["adopt alignment"]
    assert a["cmd"] == f"wtracker align adopt {fit} {JOB} --as {JOB}_iter1"
    for spec, word in (({"mode": "new", "name": "x y"}, "bad job name"), ({"mode": "new", "name": "e320_feb2025"}, "exists"),
                       ({"layer": "../../../etc/passwd"}, "no fitted layer"), ({"mode": "rm"}, "unknown adopt mode")):
        a = rows(ed.commands(JOB, "943", adopt=spec))["adopt alignment"]
        assert a["cmd"] == "" and word in a["error"], (spec, a)
        with pytest.raises(WTrackerError, match=word):
            ed.execute(JOB, "943", "adopt alignment", adopt=spec)
    started = []
    ed.runner.start = lambda job, run, step, cmd, jp=None: started.append(cmd) or type("T", (), {"view": lambda self, since=0: {}})()
    ed.execute(JOB, "943", "adopt alignment", adopt={"mode": "new", "name": "e320_mine"})
    ed.execute(JOB, "943", "chip alignment", ref="ALPIDE_0")
    assert started == [f"wtracker align adopt {fit} {JOB} --as e320_mine",
                       f"wtracker align chips {JOB} --run 943 --ref ALPIDE_0"]
    ed.runner.tasks[7] = SimpleNamespace(id=7, job=JOB, status="running", step="reconstruction")
    with pytest.raises(WTrackerError, match="still running"):
        ed.execute(JOB, "943", "adopt alignment")
    del ed.runner.tasks[7]
    # in place, as the run button does it: the job's next fits and pages go into iter1/
    assert main(["align", "adopt", str(fit), str(cfgdir / "jobs" / f"{JOB}.toml"), "--in-place", "--output-root", str(out)]) == 0
    r = rows(ed.commands(JOB, "943"))
    assert r["adopt alignment"]["adopt"]["iteration"] == 1 and r["adopt alignment"]["adopt"]["next"] == 2
    # the fit is the job's iteration 1 now: not offered again (24 Dec 2026), and the job can go back to iteration 0
    a = r["adopt alignment"]
    assert a["cmd"] == "" and "the job's alignment already: its iteration 1" in a["error"]
    assert a["adopt"]["layers"][0]["state"] == "adopted as iteration 1" and "No new fit since" in a["note"]
    b = r["roll back alignment"]
    assert b["cmd"] == f"wtracker align rollback {JOB} --to 0" and b["rollback"]["to"] == 0
    assert [(x["n"], x["current"]) for x in b["rollback"]["iterations"]] == [(0, False), (1, True)]
    assert "your other edits to the job stay" in b["note"] and f"Deleted: config/alignment/{JOB}/iter1.toml" in b["note"]
    assert b["warning"] == "deletes what came after iteration 0: 1 layer file"
    ed.execute(JOB, "943", "roll back alignment")
    assert started[-1] == f"wtracker align rollback {JOB} --to 0"
    ed.runner.tasks[7] = SimpleNamespace(id=7, job=JOB, status="running", step="reconstruction")
    with pytest.raises(WTrackerError, match="still running"):
        ed.execute(JOB, "943", "roll back alignment")
    del ed.runner.tasks[7]
    assert "alignment/iter1/chips_refnone/" in r["chip alignment"]["note"]
    assert ed.view(JOB)["alignment"]["file"] == f"alignment/{JOB}/iter1.toml"
    # an alignment edit in the editor stays in the job's folder of iterations, as a new file
    tgt, in_place = api.alignment_target(Job.load(cfgdir / "jobs" / f"{JOB}.toml"), cfgdir, JOB)
    assert tgt == cfgdir / "alignment" / JOB / "iter1_edited.toml" and not in_place


def test_command_card_cuts_of_the_combine_step_and_the_alignment(cfgdir, tmp_path):
    """The cuts field of the combine step (the user, 24 Dec 2026): CUTS lines passed as --set to combine and the
    alignment fits only; keys that combine cannot apply refused; cuts wider than those of a run's analysis refused
    (the analysis record) or warned about (no record: the reconstruction's). The card also says whose alignment
    the job uses."""
    from wtracker.io.paths import RunPaths
    from wtracker.web.server import Editor
    out = tmp_path / "out"
    ed = Editor(cfgdir, out)
    rows = lambda c: {x["step"]: x for x in c["commands"]}   # noqa: E731
    c = ed.commands(JOB, "943", cuts="# a comment\nCUTS.cut_chi2dof=[0.5, 3]\n\nCUTS.cut_strip = true")
    r = rows(c)
    extra = " --set 'CUTS.cut_chi2dof=[0.5, 3]' --set CUTS.cut_strip=true"
    assert r["combine runs"]["cmd"] == f"wtracker combine {JOB} --run 943" + extra
    assert r["chip alignment"]["cmd"].endswith(extra) and extra not in r["analysis"]["cmd"] and extra not in r["reconstruction"]["cmd"]
    assert r["combine runs"]["cuts"]["n"] == 2 and r["combine runs"]["cuts"]["now"].startswith("cut_chi2dof = [")
    assert "this step only; the job is unchanged" in r["chip alignment"]["note"]
    assert c["alignment"]["headline"] == "iteration 0 of this job (its first alignment)"
    assert c["alignment"]["layer"] == f"alignment/{JOB}.toml"
    for text, word in (("SEED.seed_min_layerpairs=3", "is not a CUTS key"), ("CUTS.cut_bdt_wp=0.2", "acts in the analysis only"),
                       ("CUTS.cut_RoI_btrfly=false", "is not applied by combine"), ("CUTS.cut_chi2dof=[1", "the cuts of the combine step, run 943")):
        r = rows(ed.commands(JOB, "943", cuts=text))
        assert r["combine runs"]["cmd"] == "" and word in r["combine runs"]["error"], (text, r["combine runs"])
        assert r["chip alignment"]["cmd"] == "" and r["reconstruction"]["cmd"]
        with pytest.raises(WTrackerError, match="cuts"):
            ed.execute(JOB, "943", "combine runs", cuts=text)
    # the run's records: the analysis kept chi2/dof in [0.2, 4]
    cfg = load(cfgdir / "jobs" / f"{JOB}.toml", run=943)
    d = RunPaths(out, JOB, 943, Path(cfg["inputfile"]), cfg["run_digits"], cfg["hfilesufx"]).dir / "config_used"
    d.mkdir(parents=True)
    (d / "tree_Run943_config.json").write_text(json.dumps({"config": {"cut_chi2dof": [0.2, 4.0]}}))
    r = rows(ed.commands(JOB, "943", cuts="CUTS.cut_chi2dof=[0.1, 3]"))
    assert r["combine runs"]["cmd"] and "left no record" in r["combine runs"]["warning"] and "run 943" in r["combine runs"]["warning"]
    (d / "tree_Run943_analysis.json").write_text(json.dumps({"config": {"cut_chi2dof": [0.2, 4.0]}}))
    r = rows(ed.commands(JOB, "943", cuts="CUTS.cut_chi2dof=[0.1, 3]"))
    assert r["combine runs"]["cmd"] == "" and "reaches outside the analysis window [0.2, 4.0]" in r["combine runs"]["error"]
    assert r["chip alignment"]["cmd"] == "" and r["stave alignment" if "stave alignment" in r else "chip alignment"]["error"]
    assert rows(ed.commands(JOB, "943", cuts="CUTS.cut_chi2dof=[0.3, 3]"))["combine runs"]["cmd"].endswith("--set 'CUTS.cut_chi2dof=[0.3, 3]'")


def test_command_card_says_where_the_job_is(cfgdir, tmp_path):
    """Each step's state from the job's output files (the user, 25 Dec 2026): done with the time of its newest
    output, to redo, missing; "next" on the first step still to do, "last run" on the newest."""
    import json
    import os
    from pathlib import Path
    from wtracker.io.paths import RunPaths, _plain
    from wtracker.web.server import Editor
    out = tmp_path / "out"
    ed = Editor(cfgdir, out)
    rows = lambda: {x["step"]: x.get("progress") for x in ed.commands(JOB, "943")["commands"]}   # noqa: E731
    r = rows()
    assert r["beam quality"]["state"] == "missing" and r["beam quality"]["current"]       # reco reads it: first
    assert r["reconstruction"]["state"] == "missing" and r["reconstruction"]["text"] == "not reconstructed yet: 943"
    cfg = load(cfgdir / "jobs" / f"{JOB}.toml", run=943)
    p = RunPaths(out, JOB, 943, Path(cfg["inputfile"]), cfg["run_digits"], cfg["hfilesufx"])
    p.config_used.parent.mkdir(parents=True)
    used = _plain(dict(cfg.map))          # as the reconstruction records it
    p.config_used.with_suffix(".json").write_text(json.dumps({"config": used}))
    trk = p.dir / f"{p.stem}_alltrks.pkl"
    trk.write_bytes(b"")
    os.utime(p.config_used.with_suffix(".json"), (1_800_000_000, 1_800_000_000))
    os.utime(trk, (1_800_000_100, 1_800_000_100))
    r = rows()
    assert r["reconstruction"]["state"] == "done" and r["analysis"]["state"] == "done" and r["analysis"]["last"]
    assert r["analysis"]["when"] == time.strftime("%Y-%m-%d %H:%M", time.localtime(1_800_000_100))
    assert r["combine runs"]["state"] == "missing" and r["combine runs"]["current"] and not r["analysis"]["current"]
    assert r["beam quality"]["state"] == "missing" and not r["beam quality"]["current"]   # reco ran: not the next
    os.utime(trk, (1_700_000_000, 1_700_000_000))            # the reconstruction is newer than the analysis
    r = rows()
    assert r["analysis"]["state"] == "stale" and r["analysis"]["current"] and r["reconstruction"]["last"]
    assert r["analysis"]["text"] == "older than the reconstruction: 943"


def test_a_run_type_does_not_list_the_block_it_does_without(cfgdir):
    """Cosmics jobs and non-E320 jobs have no [BEAMQUALITY], beam jobs no [NOISE] (the user, 25 Dec 2026): the page
    does not list the block; a job that sets it anyway still shows it."""
    from wtracker.config.schema import BEAMQUALITY_KEYS
    from wtracker.web.api import job_view
    sections = lambda job: {k["section"] for k in job_view(cfgdir / "jobs" / f"{job}.toml", None, cfgdir)["keys"]}   # noqa: E731
    cos = sections("e320_cosmics_Dec2026")
    assert "BEAMQUALITY" not in cos and "NOISE" in cos
    beam = sections(JOB)
    assert "NOISE" not in beam and "BEAMQUALITY" in beam
    eli = sections("eli_beam_sep2026_merged")       # ELI: no beam-quality selection (E320 only)
    assert "NOISE" not in eli and "BEAMQUALITY" not in eli
    prof = cfgdir / "profiles" / "e320_cosmics_Dec2026.toml"
    lines = [f'{k} = "0"' if k.endswith("_direction") else f"{k} = [0.0, 1.0]" for k in BEAMQUALITY_KEYS]
    prof.write_text(prof.read_text() + "\n[BEAMQUALITY]\n" + "\n".join(lines) + "\n")
    assert "BEAMQUALITY" in sections("e320_cosmics_Dec2026")


def test_event_displays_row_says_when_the_run_has_none(cfgdir, tmp_path):
    """`displays serve` on an empty folder looked stuck (the user, 25 Dec 2026): the row says how to make them; it
    serves all the runs of the runs field, as one page (the list of their events)."""
    from wtracker.web.server import Editor
    out = tmp_path / "out"
    ed = Editor(cfgdir, out)
    row = {x["step"]: x for x in ed.commands(JOB, "943,945")["commands"]}["event displays"]
    assert row["cmd"].endswith("--run 943,945") and "phone" in row["note"]
    assert row["run_label"] == "serve to network" and "Not needed for" in row["run_title"]
    assert row["warning"].startswith("the runs above have no event displays yet") and "plot_offline_evtdisp" in row["warning"]
    d = out / JOB / "run_0000945" / "event_displays"      # one run with a page is enough; the index is no page
    d.mkdir(parents=True)
    (d / "index.html").write_text("<html></html>")
    row = {x["step"]: x for x in ed.commands(JOB, "943,945")["commands"]}["event displays"]
    assert "warning" in row
    (d / "Run945_offline_7.html").write_text("<html></html>")
    row = {x["step"]: x for x in ed.commands(JOB, "943,945")["commands"]}["event displays"]
    assert "warning" not in row and "open" in row


def test_open_button_shows_the_event_displays_in_a_tab(cfgdir, tmp_path):
    """The user, 25 Dec 2026: a button next to the event displays command opens them in a new tab. The editor serves
    the event list of the runs field's runs under /displays/<job>/, and the files of the job's event_displays
    folders only."""
    from http.server import ThreadingHTTPServer
    from urllib.parse import parse_qs, urlparse
    from wtracker.web.server import Editor, make_handler
    out = tmp_path / "out"
    d = out / JOB / "run_0000945" / "event_displays"
    d.mkdir(parents=True)
    (d / "Run945_offline_7.html").write_text("<html><body>event 7</body></html>")
    (d / "plotly.min.js").write_text("// plotly")
    (out / JOB / "run_0000945" / "tracks.pkl").write_bytes(b"not a display")
    ed = Editor(cfgdir, out)
    row = {x["step"]: x for x in ed.commands(JOB, "943,945")["commands"]}["event displays"]
    u = urlparse(row["open"])
    assert u.path == f"/displays/{JOB}/" and parse_qs(u.query)["runs"] == ["943,945"]
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(ed))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"

    def get(path, headers=None):
        try:
            with urllib.request.urlopen(urllib.request.Request(base + path, headers=headers or {})) as r:
                return r.status, r.read(), r.headers.get("Content-Type")
        except urllib.error.HTTPError as e:
            return e.code, e.read(), None
    try:
        code, page, ctype = get(row["open"])          # no token: a tab opened from the page carries none
        assert code == 200 and ctype.startswith("text/html"), page
        assert b"run_0000945/event_displays/Run945_offline_7.html" in page and b"runs 943,945" in page
        assert b'rel="icon"' in page
        assert get(f"/displays/{JOB}/run_0000945/event_displays/Run945_offline_7.html")[1] == b"<html><body>event 7</body></html>"
        assert get(f"/displays/{JOB}/run_0000945/event_displays/plotly.min.js")[0] == 200
        assert get(f"/displays/{JOB}")[0] == 200                                    # redirected to the folder
        for bad in (f"/displays/{JOB}/run_0000945/tracks.pkl", f"/displays/{JOB}/run_0000945/event_displays/",
                    f"/displays/{JOB}/run_0000945/event_displays/..%2Ftracks.pkl", "/displays/no_such_job/",
                    f"/displays/{JOB}/?runs=999999"):
            assert get(bad)[0] == 404, bad
        assert get(row["open"], {"Host": "evil.example:80"})[0] == 403
    finally:
        httpd.shutdown()


def test_open_buttons_for_the_pdfs_of_each_step(cfgdir, tmp_path):
    """The user, 29 Dec 2026: an open button for the PDFs the steps make; one per run (and page) to choose from a
    list. The editor serves the PDFs under the output root only, read only, like the event displays."""
    from http.server import ThreadingHTTPServer
    from wtracker.config.job import Job
    from wtracker.io.paths import iter_dir
    from wtracker.web.server import Editor, make_handler
    out = tmp_path / "out"
    r943, r945 = out / JOB / "run_0000943", out / JOB / "run_0000945"
    for f in (r945 / "tree_Run945_allplots.pdf", r945 / "tree_Run945_allplots_dipole_exit_nocuts.pdf",
              r945 / "tree_Run945_multiplicities_vs_triggers.pdf",
              r945 / "tree_Run945_multiprocess_histograms_postprocessplots.pdf",
              r945 / "beam_quality" / "tree_Run945_trigger_analysis.pdf", r943 / "tree_Run943_allplots.pdf"):
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(b"%PDF-1.4 " + f.name.encode())
    (r945 / "tracks.pkl").write_bytes(b"not a pdf")
    comb = iter_dir(out / JOB / "combine", Job.load(cfgdir / "jobs" / f"{JOB}.toml")) / "combined"
    comb.mkdir(parents=True)
    (comb / "combined_alltrks.pdf").write_bytes(b"%PDF-1.4 combined")
    ali = comb.parent.parent.parent / "alignment" / comb.parent.name if comb.parent.name.startswith("iter") else out / JOB / "alignment"
    for f in (ali / "chips_refALPIDE_0" / "chips_refALPIDE_0_alltrks.pdf", ali / "staves_stave1" / "staves_alltrks.pdf",
              ali / "notes" / "x.pdf"):
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(b"%PDF-1.4")
    ed = Editor(cfgdir, out)
    rows = {x["step"]: x for x in ed.commands(JOB, "943,945")["commands"]}
    ana = rows["analysis"]["pdfs"]
    assert [(p["group"], p["label"]) for p in ana] == [
        ("run 943", "allplots.pdf"), ("run 945", "allplots.pdf"), ("run 945", "allplots_dipole_exit_nocuts.pdf"),
        ("run 945", "multiplicities_vs_triggers.pdf")]
    assert [p["label"] for p in rows["quick look"]["pdfs"]] == ["multiprocess_histograms_postprocessplots.pdf"]
    assert [p["label"] for p in rows["beam quality"]["pdfs"]] == ["trigger_analysis.pdf"]
    assert [(p["group"], p["label"]) for p in rows["combine runs"]["pdfs"]] == [("combined", "combined_alltrks.pdf")]
    assert [(p["group"], p["label"]) for p in rows["chip alignment"]["pdfs"]] == [("chips_refALPIDE_0", "chips_refALPIDE_0_alltrks.pdf")]
    assert "pdfs" not in rows["reconstruction"] and "stave alignment" not in rows     # one stave: no such step
    assert [Path(p).parent.name for p in api.job_pdfs(cfgdir / "jobs" / f"{JOB}.toml", out)["stave alignment"]] == ["staves_stave1"]
    # only the runs of the runs field
    assert [p["group"] for p in {x["step"]: x for x in ed.commands(JOB, "943")["commands"]}["analysis"]["pdfs"]] == ["run 943"]
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(ed))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"

    def get(path, headers=None):
        try:
            with urllib.request.urlopen(urllib.request.Request(base + path, headers=headers or {})) as r:
                return r.status, r.read(), r.headers.get("Content-Type")
        except urllib.error.HTTPError as e:
            return e.code, e.read(), None
    try:
        code, body, ctype = get(ana[2]["href"])        # no token: a tab opened from the page carries none
        assert code == 200 and ctype == "application/pdf" and body == b"%PDF-1.4 tree_Run945_allplots_dipole_exit_nocuts.pdf"
        assert get(rows["combine runs"]["pdfs"][0]["href"])[1] == b"%PDF-1.4 combined"
        for bad in (f"/files/{JOB}/run_0000945/tracks.pkl", f"/files/{JOB}/run_0000945/nothere.pdf",
                    f"/files/{JOB}/..%2F..%2Fconfig%2Fjobs%2F{JOB}.toml", "/files/..%2F" + "x.pdf", f"/files/{JOB}/"):
            assert get(bad)[0] == 404, bad
        assert get(ana[0]["href"], {"Host": "evil.example:80"})[0] == 403
    finally:
        httpd.shutdown()
