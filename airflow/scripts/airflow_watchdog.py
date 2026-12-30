#!/usr/bin/env python3
"""Airflow liveness watchdog: one tick, run every 10 min by
ar-airflow-watchdog.timer (airflow/systemd/ar-airflow-watchdog.*.in; install:
airflow/INSTALL.md step 4).

airflow-standalone.service restarts forever, so it never stays `failed` and
its OnFailure= alert cannot fire; this script is what notices an outage. Each
tick looks at the unit (`systemctl --user show`) and at the age of the
heartbeat file the apogee_heartbeat DAG touches every 10 min
(ar_common.AR_HEARTBEAT_FILE):

  unit inactive/failed          down; reset-failed + start
  unit activating/deactivating  down; systemd is already on it, no action
  unit active, heartbeat stale  down (hung scheduler); restart, at most once
                                per --restart-hours
  ... but active for less than  starting: neither down nor recovered
      the stale limit
  heartbeat file unreadable     down; no action (a restart does not bring a
                                missing filesystem back)

After an outage, "recovered" needs a heartbeat written since the unit's last
start, so the short active window of a crash loop does not count.

Slack (ar_common.slack_post; SLACK_TOKEN from the environment, channel
AR_SLACK_ALERT_CHANNEL, default prod): one message when it goes down, one
when it recovers, a reminder every --remind-hours in between. A message that
Slack did not accept is tried again on the next tick.

It never touches the tunnel units: their start limit protects a password.
airflow-standalone.service no longer has Wants=mwm-tunnel.service;
--job-mode=ignore-requirements makes sure that a start here could not start
the tunnel even if it did.

State: a small JSON file, by default $XDG_RUNTIME_DIR/ar-airflow-watchdog.json
(host-local; override with AR_AIRFLOW_WATCHDOG_STATE or --state). Each tick
also keeps the service's output capture bounded (trim_capture). Stdlib only.

    airflow_watchdog.py               # one tick (what the timer runs)
    airflow_watchdog.py --probe-only  # show what it sees: no systemctl
                                      # action, no Slack, no file written;
                                      # exit 0 iff healthy
"""

import argparse
import os
import socket
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "dags"))

import ar_common as C  # noqa: E402
from db_tunnel_watchdog import load_state, save_state  # noqa: E402

AIRFLOW_UNIT = "airflow-standalone.service"
JOB_MODE = "--job-mode=ignore-requirements"
SYSTEMCTL_TIMEOUT_S = 200   # a restart may wait for TimeoutStopSec=120
CAPTURE_MAX_BYTES = 20 * 1024 * 1024
CAPTURE_KEEP_BYTES = 1024 * 1024

HEALTHY, STARTING, DOWN = "healthy", "starting", "down"
START, RESTART = "start", "restart"


class WatchdogEnv:
    """The side effects of a tick (tests substitute a fake)."""

    def __init__(self):
        self.run = C.TunnelEnv().run

    def now(self) -> float:
        return time.time()

    def monotonic(self) -> float:
        return time.monotonic()

    def heartbeat_mtime(self):
        """mtime of the heartbeat file, None if it cannot be read."""
        try:
            return os.stat(C.AR_HEARTBEAT_FILE).st_mtime
        except OSError:
            return None


def observe(env) -> dict:
    """-> {"unit": ActiveState or None if systemctl cannot answer,
    "unit_text", "active_s": s since the unit became active or None,
    "heartbeat_s": heartbeat age in s or None}"""
    rc, out = env.run(
        ["systemctl", "--user", "show", "-p", "ActiveState", "-p", "SubState",
         "-p", "Result", "-p", "NRestarts", "-p",
         "ActiveEnterTimestampMonotonic", AIRFLOW_UNIT], timeout=30)
    st = dict(ln.split("=", 1) for ln in out.splitlines() if "=" in ln)
    unit = st.get("ActiveState") if rc == 0 else None
    active_s = None
    if unit is None:
        text = f"unknown (systemctl rc={rc}: {out})"
    else:
        text = (f"{unit}/{st.get('SubState')}, result {st.get('Result')}, "
                f"{st.get('NRestarts')} automatic restarts")
        if unit == "active":
            entered = int(st.get("ActiveEnterTimestampMonotonic") or 0) / 1e6
            active_s = max(0.0, env.monotonic() - entered)
    mtime = env.heartbeat_mtime()
    return {"unit": unit, "unit_text": text, "active_s": active_s,
            "heartbeat_s": None if mtime is None else env.now() - mtime}


def describe(obs: dict) -> str:
    hb = ("unreadable" if obs["heartbeat_s"] is None
          else f"{obs['heartbeat_s'] / 60:.0f} min old")
    up = ("" if obs["active_s"] is None
          else f", active for {obs['active_s'] / 60:.0f} min")
    return f"{AIRFLOW_UNIT} is {obs['unit_text']}{up}; heartbeat {hb}"


def decide(obs: dict, was_down: bool, stale_s: float):
    """-> (verdict, action or None). Pure; see the module docstring."""
    unit, hb, up = obs["unit"], obs["heartbeat_s"], obs["active_s"]
    fresh = hb is not None and hb <= stale_s
    if unit is None:   # systemctl unusable: the heartbeat alone decides
        return (HEALTHY if fresh else DOWN), None
    if unit in ("inactive", "failed"):
        return DOWN, START
    if unit != "active":
        return DOWN, None
    if fresh and (not was_down or hb <= up):
        return HEALTHY, None
    if up <= stale_s:
        return STARTING, None
    return DOWN, (RESTART if hb is not None else None)


def act(action: str, env) -> str:
    """Run the systemctl action -> what was done, for the message."""
    if action == START:
        # clears a leftover `failed`; harmless when there is none
        env.run(["systemctl", "--user", "reset-failed", AIRFLOW_UNIT],
                timeout=30)
    rc, out = env.run(["systemctl", "--user", JOB_MODE, action, AIRFLOW_UNIT],
                      timeout=SYSTEMCTL_TIMEOUT_S)
    at = C._fmt_ts(env.now())
    return (f"{action} issued at {at}" if rc == 0
            else f"{action} FAILED at {at} (rc={rc}: {out})")


def tick(state, env, post, save, stale_s=1800.0, restart_s=7200.0,
         remind_s=21600.0, log=print) -> dict:
    """One run -> new state.

    state: {"last_restart": ts or None, "outage": None or {"since": ts,
            "last_action": str, "announced": bool, "last_post": ts,
            "recovered": ts or None}}
    post(text) -> True iff Slack accepted; save(state) -> True iff written.
    The outage record is dropped only once its recovery has been posted, so
    an outage that began and ended while Slack was unreachable is still
    reported."""
    state = {"last_restart": None, "outage": None, **(state or {})}
    now = env.now()
    obs = observe(env)
    outage = state["outage"]
    was_down = bool(outage) and not outage.get("recovered")
    verdict, action = decide(obs, was_down, stale_s)
    seen = describe(obs)
    log(f"{verdict}: {seen}")

    if verdict == DOWN:
        if not outage:
            outage = state["outage"] = {
                "since": now, "last_action": "none", "announced": False,
                "last_post": None, "recovered": None}
        outage["recovered"] = None
    elif verdict == HEALTHY and was_down:
        outage["recovered"] = now

    if action == RESTART:
        last = state["last_restart"]
        if last is not None and now - last < restart_s:
            log(f"no restart: the last one was at {C._fmt_ts(last)}")
            action = None
        else:
            state["last_restart"] = now
    # The restart time is on disk before the restart, or there is no restart:
    # otherwise the once-per-N-hours limit could be lost.
    if not save(state) and action == RESTART:
        log("no restart: the state file cannot be written")
        action = None
    if action:
        outage["last_action"] = act(action, env)
        log(outage["last_action"])

    if outage:
        since = C._fmt_ts(outage["since"])
        text = None
        if outage["recovered"]:
            text = (f":white_check_mark: Airflow is back (down since {since}, "
                    f"seen healthy {C._fmt_ts(outage['recovered'])}). "
                    f"{seen}. Last watchdog action: {outage['last_action']}.")
        elif not outage["announced"]:
            text = (f":rotating_light: Airflow is DOWN, no dailies will run "
                    f"(first seen {since}). {seen}. Watchdog action: "
                    f"{outage['last_action']}.")
        elif now - outage["last_post"] >= remind_s:
            text = (f":rotating_light: Airflow is STILL down (since {since}). "
                    f"{seen}. Last watchdog action: "
                    f"{outage['last_action']}.")
        if text and post(text):
            if outage["recovered"]:
                state["outage"] = None
            else:
                outage["announced"], outage["last_post"] = True, now
        elif text:
            log("Slack did not accept the message; retrying next tick")
    save(state)
    return state


def trim_capture(path: str, max_bytes: int = CAPTURE_MAX_BYTES,
                 keep_bytes: int = CAPTURE_KEEP_BYTES) -> bool:
    """Cut the live output capture to its last keep_bytes once it exceeds
    max_bytes -> True if cut. In place: systemd opened it O_APPEND, so the
    service just goes on writing at the new end (lines written during the
    cut may be lost)."""
    try:
        if os.path.getsize(path) <= max_bytes:
            return False
        with open(path, "rb") as f:
            f.seek(-keep_bytes, os.SEEK_END)
            tail = f.read(keep_bytes)
        os.truncate(path, 0)
        with open(path, "ab") as f:
            f.write(tail)
        return True
    except OSError as e:
        if not isinstance(e, FileNotFoundError):
            print(f"WARNING: cannot trim {path}: {e}")
        return False


def runtime_path(name: str) -> str:
    return os.path.join(os.environ.get("XDG_RUNTIME_DIR") or
                        f"/run/user/{os.getuid()}", name)


def main(argv=None, env=None, post=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--state", default=None,
                    help="state file [$XDG_RUNTIME_DIR/ar-airflow-watchdog.json]")
    ap.add_argument("--capture", default=None,
                    help="service output capture to keep bounded "
                         "[$XDG_RUNTIME_DIR/airflow-standalone.out]")
    ap.add_argument("--stale-min", type=float, default=30,
                    help="heartbeat age that counts as stale [%(default)s min]")
    ap.add_argument("--restart-hours", type=float, default=2,
                    help="at most one restart of a hung service per this many "
                         "hours [%(default)s]")
    ap.add_argument("--remind-hours", type=float, default=6,
                    help="Slack reminder interval while down [%(default)s]")
    ap.add_argument("--probe-only", action="store_true",
                    help="print what it sees and the saved state; no "
                         "systemctl action, no Slack, no file written")
    args = ap.parse_args(argv)
    path = (args.state or os.environ.get("AR_AIRFLOW_WATCHDOG_STATE") or
            runtime_path("ar-airflow-watchdog.json"))
    env = env or WatchdogEnv()
    state = load_state(path)

    if args.probe_only:
        obs = observe(env)
        outage = state.get("outage")
        verdict, action = decide(
            obs, bool(outage) and not outage.get("recovered"),
            args.stale_min * 60)
        print(f"probe: {verdict}: {describe(obs)}")
        print(f"a real tick would do: {action or 'nothing'}"
              + (" (subject to the restart limit)" if action == RESTART
                 else ""))
        print(f"watchdog state ({path}): {state or 'none yet'}")
        return 0 if verdict == HEALTHY else 1

    host = socket.gethostname().split(".")[0]
    send = post or (lambda text: C.slack_post(
        text, channel=C.AR_SLACK_ALERT_CHANNEL))

    def save(st) -> bool:
        try:
            save_state(path, st)
            return True
        except OSError as e:
            print(f"WARNING: cannot save state to {path}: {e}")
            return False

    trim_capture(args.capture or runtime_path("airflow-standalone.out"))
    tick(state, env, lambda t: send(f"[{host}] APOGEE Airflow watchdog: {t}"),
         save, stale_s=args.stale_min * 60, restart_s=args.restart_hours * 3600,
         remind_s=args.remind_hours * 3600)
    return 0


if __name__ == "__main__":
    sys.exit(main())
