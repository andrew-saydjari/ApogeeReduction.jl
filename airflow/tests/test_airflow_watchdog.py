"""Tests for the Airflow liveness watchdog (scripts/airflow_watchdog.py) and
the service's exit recorder (scripts/record_service_exit.sh). Stdlib only,
fakes only: no systemctl or Slack is ever run."""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import airflow_watchdog as W  # noqa: E402

RECORDER = os.path.join(HERE, "..", "scripts", "record_service_exit.sh")
MIN, HOUR = 60.0, 3600.0
STALE = 30 * MIN


def obs(unit="active", up=1000 * MIN, hb=5 * MIN):
    return {"unit": unit, "unit_text": str(unit), "active_s": up,
            "heartbeat_s": hb}


class FakeEnv:
    """unit: ActiveState, or None when systemctl fails. `up`/`hb`: when the
    unit became active / the heartbeat was written (absolute; None = no
    file). `on_action` runs at a start/restart."""

    def __init__(self, unit="active", t=1_000_000.0, up_for=1000 * MIN,
                 hb_age=5 * MIN, action_rc=0, on_action=None):
        self.unit, self.t = unit, t
        self.up = t - up_for
        self.hb = None if hb_age is None else t - hb_age
        self.action_rc, self.on_action = action_rc, on_action
        self.calls = []

    def run(self, argv, timeout, extra_env=None):
        assert argv[:2] == ["systemctl", "--user"], argv
        assert argv[-1] == "airflow-standalone.service", argv
        self.calls.append(argv)
        if argv[2] == "show":
            if self.unit is None:
                return 1, "Failed to connect to bus"
            return 0, (f"Result=x\nNRestarts=3\nActiveState={self.unit}\n"
                       f"SubState=y\nActiveEnterTimestampMonotonic="
                       f"{(self.up - 5000) * 1e6:.0f}")
        if argv[2] == "reset-failed":
            return 0, ""
        assert argv[2] == "--job-mode=ignore-requirements", argv
        if self.on_action:
            self.on_action(self)
        return self.action_rc, "" if self.action_rc == 0 else "boom"

    def now(self):
        return self.t

    def monotonic(self):   # another epoch than now()
        return self.t - 5000

    def heartbeat_mtime(self):
        return self.hb

    def actions(self):
        return [c[3] if c[2].startswith("--") else c[2]
                for c in self.calls if c[2] != "show"]


class Decide(unittest.TestCase):
    def check(self, o, want, was_down=False):
        self.assertEqual(W.decide(o, was_down, STALE), want)

    def test_healthy(self):
        self.check(obs(), (W.HEALTHY, None))
        self.check(obs(hb=30 * MIN), (W.HEALTHY, None))
        # just restarted, last heartbeat still recent
        self.check(obs(up=1 * MIN, hb=9 * MIN), (W.HEALTHY, None))

    def test_unit_not_active(self):
        for unit in ("inactive", "failed"):
            self.check(obs(unit, up=None), (W.DOWN, W.START))
        for unit in ("activating", "deactivating"):
            self.check(obs(unit, up=None), (W.DOWN, None))

    def test_stale_heartbeat(self):
        self.check(obs(hb=31 * MIN), (W.DOWN, W.RESTART))
        # fresh start after a long outage: not flagged yet
        self.check(obs(up=5 * MIN, hb=100 * HOUR), (W.STARTING, None))
        self.check(obs(up=31 * MIN, hb=100 * HOUR), (W.DOWN, W.RESTART))

    def test_unreadable_heartbeat_never_restarts(self):
        self.check(obs(hb=None), (W.DOWN, None))
        self.check(obs(up=5 * MIN, hb=None), (W.STARTING, None))

    def test_recovery_needs_a_heartbeat_since_the_start(self):
        self.check(obs(up=1 * MIN, hb=9 * MIN), (W.STARTING, None),
                   was_down=True)
        self.check(obs(up=9 * MIN, hb=1 * MIN), (W.HEALTHY, None),
                   was_down=True)

    def test_systemctl_unusable(self):
        self.check(obs(None, up=None), (W.HEALTHY, None))
        self.check(obs(None, up=None, hb=31 * MIN), (W.DOWN, None))


class Tick(unittest.TestCase):
    def setUp(self):
        self.state, self.posted, self.slack_ok = {}, [], True
        self.save_ok = True

    def tick(self, env):
        def post(text):
            self.posted.append(text)
            return self.slack_ok

        def save(st):
            if self.save_ok:
                self.saved = json.loads(json.dumps(st))
            return self.save_ok

        self.posted, before = [], len(env.actions())
        W.tick(self.state, env, post, save, log=lambda *_: None)
        if self.save_ok:
            self.state = self.saved
        return env.actions()[before:]

    def test_healthy_is_silent(self):
        self.assertEqual(self.tick(FakeEnv()), [])
        self.assertEqual(self.posted, [])
        self.assertIsNone(self.state["outage"])

    def test_failed_unit_started_then_recovery(self):
        def started(e):
            e.unit, e.up = "active", e.t
        env = FakeEnv("failed", hb_age=5 * HOUR, on_action=started)
        self.assertEqual(self.tick(env), ["reset-failed", "start"])
        self.assertEqual(len(self.posted), 1)
        self.assertIn("DOWN", self.posted[0])
        self.assertIn("start issued", self.posted[0])
        env.t += 5 * MIN                      # active, no heartbeat yet
        self.assertEqual(self.tick(env), [])
        self.assertEqual(self.posted, [])
        env.t += 5 * MIN
        env.hb = env.t - 1 * MIN
        self.tick(env)
        self.assertEqual(len(self.posted), 1)
        self.assertIn("back", self.posted[0])
        self.assertIsNone(self.state["outage"])
        self.tick(env)
        self.assertEqual(self.posted, [])

    def test_start_is_retried_every_tick(self):
        env = FakeEnv("inactive", action_rc=1)
        self.assertEqual(self.tick(env), ["reset-failed", "start"])
        self.assertIn("start FAILED", self.posted[0])
        env.t += 10 * MIN
        self.assertEqual(self.tick(env), ["reset-failed", "start"])
        self.assertEqual(self.posted, [])

    def test_hung_restart_at_most_once_per_2h(self):
        env = FakeEnv(hb_age=1 * HOUR)
        times = []
        for i in range(25):                   # 4 h of ticks, no help
            if self.tick(env):
                times.append(i * 10)
            env.t += 10 * MIN
        self.assertEqual(times, [0, 120, 240])
        self.assertNotIn("reset-failed", env.actions())

    def test_no_restart_when_its_time_cannot_be_saved(self):
        self.save_ok = False
        self.assertEqual(self.tick(FakeEnv(hb_age=1 * HOUR)), [])
        self.assertEqual(len(self.posted), 1)
        # a start has no limit to lose
        self.assertEqual(self.tick(FakeEnv("failed")),
                         ["reset-failed", "start"])

    def test_restart_time_is_saved_before_the_restart(self):
        env = FakeEnv(hb_age=1 * HOUR)
        env.on_action = lambda e: self.assertEqual(
            self.saved["last_restart"], e.t)
        self.assertEqual(self.tick(env), ["restart"])

    def test_reminder_every_6h(self):
        env = FakeEnv("activating")
        n = []
        for i in range(6 * 12 + 1):
            self.assertEqual(self.tick(env), [])
            if self.posted:
                n.append(i * 10 / 60)
            env.t += 10 * MIN
        self.assertEqual(n, [0, 6, 12])
        self.assertIn("STILL", self.posted[0])

    def test_unaccepted_posts_are_retried(self):
        self.slack_ok = False
        env = FakeEnv("activating")
        for _ in range(2):
            self.tick(env)
            self.assertIn("DOWN", self.posted[0])
            env.t += 10 * MIN
        self.slack_ok = True
        self.tick(env)
        self.assertIn("DOWN", self.posted[0])
        self.tick(env)
        self.assertEqual(self.posted, [])
        # the recovery too
        self.slack_ok = False
        env.unit, env.up, env.hb = "active", env.t - 5 * MIN, env.t
        for ok in (False, True):
            self.slack_ok = ok
            self.tick(env)
            self.assertIn("back", self.posted[0])
        self.tick(env)
        self.assertEqual(self.posted, [])

    def test_outage_during_a_slack_outage_is_still_reported(self):
        self.slack_ok = False
        env = FakeEnv("activating")
        self.tick(env)
        self.slack_ok = True
        env.t += 10 * MIN
        env.unit, env.up, env.hb = "active", env.t - 5 * MIN, env.t
        self.tick(env)
        self.assertEqual(len(self.posted), 1)
        self.assertIn("down since", self.posted[0])

    def test_down_again_before_the_recovery_was_posted(self):
        env = FakeEnv("activating")
        self.tick(env)
        self.slack_ok = False
        env.unit, env.up, env.hb = "active", env.t - 5 * MIN, env.t
        self.tick(env)
        self.assertIsNotNone(self.state["outage"]["recovered"])
        self.slack_ok, env.unit = True, "activating"
        self.tick(env)                        # the same outage goes on
        self.assertIsNone(self.state["outage"]["recovered"])
        self.assertEqual(self.posted, [])

    def test_crash_loop_does_not_flap(self):
        env = FakeEnv("activating")
        self.tick(env)
        env.t += 10 * MIN                     # caught in its 13 s alive
        env.unit, env.up, env.hb = "active", env.t - 5, env.t - 15 * MIN
        self.tick(env)
        self.assertEqual(self.posted, [])
        self.assertIsNone(self.state["outage"]["recovered"])


class Script(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.state = os.path.join(self.d, "state.json")
        self.capture = os.path.join(self.d, "out")
        self.posted = []

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_main(self, env, *args):
        return W.main(["--state", self.state, "--capture", self.capture,
                       *args], env=env,
                      post=lambda t: self.posted.append(t) or True)

    def test_tick_exits_0_and_names_the_host(self):
        self.assertEqual(self.run_main(FakeEnv("activating")), 0)
        self.assertRegex(self.posted[0],
                         r"^\[[\w-]+\] APOGEE Airflow watchdog: ")
        self.run_main(FakeEnv("activating"))
        self.assertEqual(len(self.posted), 1)

    def test_probe_only_changes_nothing(self):
        for env, rc in ((FakeEnv("failed"), 1), (FakeEnv(hb_age=HOUR), 1),
                        (FakeEnv(), 0)):
            self.assertEqual(self.run_main(env, "--probe-only"), rc)
            self.assertEqual(env.actions(), [])
        self.assertEqual(self.posted, [])
        self.assertEqual(os.listdir(self.d), [])

    def test_unwritable_state_does_not_crash(self):
        self.state = os.path.join(self.d, "missing", "state.json")
        self.assertEqual(self.run_main(FakeEnv("activating")), 0)
        self.assertEqual(len(self.posted), 1)

    def test_trim_capture_under_a_live_writer(self):
        with open(self.capture, "ab", buffering=0) as writer:
            writer.write(b"x" * 900 + b"tail")
            self.assertFalse(W.trim_capture(self.capture, 1000, 100))
            writer.write(b"y" * 200)
            self.assertTrue(W.trim_capture(self.capture, 1000, 100))
            writer.write(b"new")
        with open(self.capture, "rb") as f:
            self.assertEqual(f.read(), b"y" * 100 + b"new")
        self.assertFalse(W.trim_capture(self.capture + ".none"))


class RecordExit(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.capture = os.path.join(self.d, "out")
        self.logdir = os.path.join(self.d, "a", "logs")

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def record(self, result, output="".join(f"line {i}\n"
                                            for i in range(500))):
        if output is not None:
            with open(self.capture, "w") as f:
                f.write(output)
        r = subprocess.run(
            ["bash", RECORDER, self.capture, self.logdir],
            capture_output=True, text=True,
            env={**os.environ, "SERVICE_RESULT": result,
                 "EXIT_CODE": "exited", "EXIT_STATUS": "1"})
        self.assertEqual((r.returncode, r.stderr), (0, ""))
        self.assertFalse(os.path.exists(self.capture))

    def log(self):
        (name,) = os.listdir(self.logdir)
        return os.path.join(self.logdir, name)

    def test_failure_is_recorded_privately(self):
        self.record("exit-code")
        with open(self.log()) as f:
            text = f.read()
        self.assertIn("result=exit-code exit=exited/1", text)
        self.assertIn("line 499\n", text)
        self.assertNotIn("line 399\n", text)
        self.assertEqual(os.stat(self.log()).st_mode & 0o077, 0)
        self.assertTrue(os.path.exists(self.capture + ".prev"))

    def test_clean_stop_records_nothing(self):
        self.record("success")
        self.assertFalse(os.path.exists(self.logdir))
        self.assertTrue(os.path.exists(self.capture + ".prev"))

    def test_missing_capture(self):
        self.record("exit-code", output=None)
        self.assertGreater(os.path.getsize(self.log()), 0)

    def test_log_is_bounded(self):
        os.makedirs(self.logdir)
        self.record("exit-code")
        with open(self.log(), "a") as f:
            f.write("z" * 1_100_000)
        self.record("exit-code", output="w" * 1_000_000)
        self.assertLessEqual(os.path.getsize(self.log()), 524288)
        with open(self.log()) as f:
            self.assertTrue(f.read().endswith("w\n"))


if __name__ == "__main__":
    unittest.main()
