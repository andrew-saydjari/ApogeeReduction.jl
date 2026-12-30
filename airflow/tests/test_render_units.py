"""Tests for airflow/scripts/render_systemd_units.sh and the unit templates.
Stdlib only (needs bash + sed). Optional: `systemd-analyze --user verify`
on the rendered units when systemd-analyze is available."""

import os
import re
import shutil
import subprocess
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "scripts", "render_systemd_units.sh")
UNITS = ("airflow-standalone.service", "airflow-failure-notify.service",
         "mwm-tunnel.service", "ar-db-tunnel-watchdog.service",
         "ar-db-tunnel-watchdog.timer", "ar-airflow-watchdog.service",
         "ar-airflow-watchdog.timer")
REQ = ["--sshpass", "/opt/bin/sshpass", "--pass-file", "/home/u/pass_file"]


def render(outdir, *args):
    return subprocess.run(["bash", SCRIPT, *args, outdir],
                          capture_output=True, text=True)


def sections(path):
    """Unit file -> {section: {key: [values]}} (keys may repeat)."""
    out, cur = {}, None
    with open(path) as f:
        text = f.read().replace("\\\n", " ")
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        m = re.fullmatch(r"\[(\w+)\]", line)
        if m:
            cur = out.setdefault(m.group(1), {})
            continue
        k, _, v = line.partition("=")
        cur.setdefault(k, []).append(v)
    return out


class RenderUnits(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def test_render_defaults(self):
        r = render(self.d, *REQ)
        self.assertEqual(r.returncode, 0, r.stderr)
        for u in UNITS:
            with open(os.path.join(self.d, u)) as f:
                text = f.read()
            self.assertNotRegex(text, r"@[A-Z_]+@", u)
            # no %h in any directive (comments may mention it)
            directives = [ln for ln in text.splitlines()
                          if ln.strip() and not ln.lstrip().startswith("#")]
            self.assertFalse([ln for ln in directives if "%h" in ln], u)

        a = sections(os.path.join(self.d, "airflow-standalone.service"))
        self.assertEqual(a["Service"]["EnvironmentFile"],
                         ["/mnt/home/sdssv/airflow/airflow_env.sh"])
        self.assertEqual(a["Service"]["WorkingDirectory"],
                         ["/mnt/home/sdssv/airflow"])
        self.assertIn("mwm-tunnel.service", a["Unit"]["After"][0])
        # ordered after the tunnel, but a restart must never start it
        for key in ("Wants", "Requires", "BindsTo", "Upholds"):
            self.assertNotIn(key, a["Unit"])
        # never gives up (2026-12-25: 5 failed starts after a reboot)
        self.assertEqual(a["Unit"]["StartLimitIntervalSec"], ["0"])
        self.assertNotIn("StartLimitBurst", a["Unit"])
        self.assertEqual(a["Service"]["Restart"], ["always"])
        self.assertEqual(a["Service"]["RestartSec"], ["120"])
        # the output goes where it cannot stop the service from starting;
        # a failing exit recorder is ignored ("-")
        self.assertEqual(a["Service"]["StandardOutput"],
                         ["append:%t/airflow-standalone.out"])
        self.assertEqual(
            a["Service"]["ExecStopPost"],
            ["-/bin/bash /mnt/home/sdssv/gitcode/ApogeeReduction.jl/airflow/"
             "scripts/record_service_exit.sh %t/airflow-standalone.out "
             + os.path.expanduser("~/.local/state/apogee-airflow")])
        self.assertNotIn("StartLimitBurst", a["Service"])
        self.assertNotIn("StartLimitIntervalSec", a["Service"])

        n = sections(os.path.join(self.d, "airflow-failure-notify.service"))
        self.assertEqual(n["Service"]["EnvironmentFile"],
                         ["/mnt/home/sdssv/airflow/airflow_env.sh"])

        t = sections(os.path.join(self.d, "mwm-tunnel.service"))
        self.assertEqual(t["Unit"]["StartLimitBurst"], ["3"])
        self.assertEqual(t["Unit"]["StartLimitIntervalSec"], ["3600"])
        self.assertNotIn("StartLimitBurst", t["Service"])
        start = t["Service"]["ExecStart"][0]
        for frag in ("/opt/bin/sshpass -f /home/u/pass_file",
                     # nothing shared: no control socket to use or unlink
                     "-o ControlMaster=no", "-o ControlPath=none",
                     "ServerAliveInterval=30", "ServerAliveCountMax=3",
                     "-o ExitOnForwardFailure=yes",
                     "-L 63333:operations.sdss.org:5432", " -N "):
            self.assertIn(frag, start)
        self.assertTrue(start.endswith(" mwm"))
        for bad in ("ControlMaster=yes", "ControlMaster=auto",
                    "ControlPersist", "ControlPath=~", "ControlPath=/"):
            self.assertNotIn(bad, start)
        # the pre-start no longer touches any ssh master or socket; it only
        # refuses to start (before any login) when the port is taken
        pre = t["Service"]["ExecStartPre"][0]
        self.assertNotIn("/usr/bin/ssh", pre)  # runs no ssh itself
        self.assertNotIn("rm -f", pre)
        self.assertIn('ss -Hltn "sport = :63333"', pre)
        self.assertIn("already in use", pre)
        self.assertIn("exit 1", pre)
        directives = "\n".join(
            ln for ln in open(os.path.join(self.d, "mwm-tunnel.service"))
            if not ln.lstrip().startswith("#"))
        self.assertNotIn("reset-failed", directives)
        self.assertEqual(t["Service"]["Restart"], ["always"])
        self.assertEqual(t["Service"]["RestartSec"], ["300"])

        w = sections(os.path.join(self.d, "ar-db-tunnel-watchdog.service"))
        self.assertEqual(w["Service"]["Type"], ["oneshot"])
        # same environment as Airflow: PATH/psql, PGPASSFILE, SLACK_TOKEN
        self.assertEqual(w["Service"]["EnvironmentFile"],
                         ["/mnt/home/sdssv/airflow/airflow_env.sh"])
        self.assertEqual(
            w["Service"]["ExecStart"],
            ["/mnt/home/sdssv/uv_env/airflow_env/bin/python "
             "/mnt/home/sdssv/gitcode/ApogeeReduction.jl/airflow/scripts/"
             "db_tunnel_watchdog.py"])
        self.assertNotIn("Install", w)  # started by the timer only
        tm = sections(os.path.join(self.d, "ar-db-tunnel-watchdog.timer"))
        self.assertEqual(tm["Timer"]["OnUnitActiveSec"], ["10min"])
        self.assertEqual(tm["Timer"]["Unit"],
                         ["ar-db-tunnel-watchdog.service"])
        self.assertEqual(tm["Install"]["WantedBy"], ["timers.target"])

        w = sections(os.path.join(self.d, "ar-airflow-watchdog.service"))
        self.assertEqual(w["Service"]["Type"], ["oneshot"])
        self.assertEqual(w["Service"]["EnvironmentFile"],
                         ["/mnt/home/sdssv/airflow/airflow_env.sh"])
        self.assertEqual(
            w["Service"]["ExecStart"],
            ["/mnt/home/sdssv/uv_env/airflow_env/bin/python "
             "/mnt/home/sdssv/gitcode/ApogeeReduction.jl/airflow/scripts/"
             "airflow_watchdog.py"])
        self.assertNotIn("Install", w)  # started by the timer only
        tm = sections(os.path.join(self.d, "ar-airflow-watchdog.timer"))
        self.assertEqual(tm["Timer"]["OnBootSec"], ["10min"])
        self.assertEqual(tm["Timer"]["OnUnitActiveSec"], ["10min"])
        self.assertEqual(tm["Timer"]["Unit"], ["ar-airflow-watchdog.service"])
        self.assertEqual(tm["Install"]["WantedBy"], ["timers.target"])

    def test_overrides(self):
        r = render(self.d, *REQ, "--airflow-home", "/srv/af",
                   "--tunnel-host", "utah", "--db-forward",
                   "5433:db.example.org:5432")
        self.assertEqual(r.returncode, 0, r.stderr)
        a = sections(os.path.join(self.d, "airflow-standalone.service"))
        self.assertEqual(a["Service"]["EnvironmentFile"],
                         ["/srv/af/airflow_env.sh"])
        t = sections(os.path.join(self.d, "mwm-tunnel.service"))
        self.assertIn("-L 5433:db.example.org:5432 utah",
                      t["Service"]["ExecStart"][0])
        self.assertIn('"sport = :5433"', t["Service"]["ExecStartPre"][0])
        r = render(self.d, *REQ, "--repo", "/srv/arj", "--python",
                   "/usr/bin/python3", "--log-dir", "/srv/log")
        self.assertEqual(r.returncode, 0, r.stderr)
        w = sections(os.path.join(self.d, "ar-db-tunnel-watchdog.service"))
        self.assertEqual(w["Service"]["ExecStart"],
                         ["/usr/bin/python3 /srv/arj/airflow/scripts/"
                          "db_tunnel_watchdog.py"])
        a = sections(os.path.join(self.d, "airflow-standalone.service"))
        self.assertTrue(a["Service"]["ExecStopPost"][0].endswith(" /srv/log"))

    def test_condition_host(self):
        # ~/.config/systemd/user is on the shared home: every unit must be
        # pinned to one node by exactly one ConditionHost= in [Unit]
        for args, want in (
                (["--host", "ccalin051*"], "ccalin051*"),
                (["--host", "worker?.example.org"], "worker?.example.org"),
                ([], subprocess.run(["hostname", "-s"], capture_output=True,
                                    text=True).stdout.strip() + "*")):
            with self.subTest(args=args):
                r = render(self.d, *REQ, *args)
                self.assertEqual(r.returncode, 0, r.stderr)
                for u in UNITS:
                    path = os.path.join(self.d, u)
                    lines = [ln.strip() for ln in open(path)
                             if ln.strip().startswith("ConditionHost")]
                    self.assertEqual(lines, ["ConditionHost=" + want], u)
                    sec = sections(path)
                    self.assertEqual(sec["Unit"].get("ConditionHost"),
                                     [want], u)
                    for name, keys in sec.items():
                        if name != "Unit":
                            self.assertNotIn("ConditionHost", keys, u)

    def test_refusals(self):
        cases = [
            [],                                        # no --sshpass etc.
            ["--sshpass", "/opt/sshpass"],             # no --pass-file
            REQ + ["--airflow-home", "relative/dir"],  # not absolute
            REQ + ["--env-file", "/a b/env"],          # whitespace
            REQ + ["--db-forward", "63333"],           # malformed -L
            REQ + ["--bogus", "x"],
            REQ + ["--repo", "rel/repo"],              # not absolute
            REQ + ["--python", "/a b/python"],         # whitespace
            REQ + ["--log-dir", "rel/log"],            # not absolute
            REQ + ["--host", ""],                      # empty
            REQ + ["--host", "*"],                     # matches every node
            REQ + ["--host", "!ccalin051*"],           # negation
            REQ + ["--host", "|ccalin051*"],           # trigger condition
            REQ + ["--host", "cca lin051"],            # whitespace
            REQ + ["--host", "ccalin051/x"],           # not a host glob
        ]
        for args in cases:
            with self.subTest(args=args):
                self.assertNotEqual(render(self.d, *args).returncode, 0)

    @unittest.skipUnless(shutil.which("systemd-analyze"),
                         "systemd-analyze not available")
    def test_systemd_analyze_verify(self):
        self.assertEqual(render(self.d, *REQ).returncode, 0)
        r = subprocess.run(
            ["systemd-analyze", "--user", "verify",
             *[os.path.join(self.d, u) for u in UNITS]],
            capture_output=True, text=True, timeout=60)
        # executables named by the units need not exist on a CI runner;
        # only syntax/semantic complaints about the files themselves count
        problems = [ln for ln in r.stderr.splitlines()
                    if "is not executable" not in ln
                    and "No such file" not in ln
                    and "Failed to prepare filename" not in ln
                    and "Command " not in ln and ln.strip()]
        self.assertEqual(problems, [], r.stderr)


if __name__ == "__main__":
    unittest.main()
