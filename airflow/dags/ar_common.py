"""Shared helpers for the ApogeeReduction.jl Airflow DAGs (card O3).

Everything here is import-safe at DAG-parse time: no secrets are required to
parse, and nothing talks to Slack/Slurm/the filesystem until a task actually
runs. Secrets (SLACK_TOKEN, PUBLIC_URL_SLUG) come from the environment of the
Airflow *worker* process (see airflow/INSTALL.md for how they get there).

Slack posting uses stdlib urllib against chat.postMessage so the DAGs have no
hard dependency on apache-airflow-providers-slack or an Airflow Connection.
"""

from __future__ import annotations

import csv
import glob
import json
import os
import re
import time
import urllib.request
from datetime import datetime, timezone

# ---------------------------------------------------------------------------
# Parse-time configuration (env overridable; all have production defaults)
# ---------------------------------------------------------------------------

# Repo checkout the DAG drives. Production: the sdssv service-account clone.
# For staging/tests point AR_REPO at a personal worktree.
AR_REPO = os.environ.get(
    "AR_REPO", "/mnt/home/sdssv/gitcode/ApogeeReduction.jl")

# Production daily output root (nightly products land in <outdir>/apred/<mjd>).
AR_OUTDIR = os.environ.get("AR_OUTDIR", "/mnt/ceph/users/sdssv/work/daily/")

# arMADGICS checkout (run_all.sh default is the sibling of the AR repo).
AR_MADGICS_DIR = os.environ.get(
    "AR_MADGICS_DIR",
    os.path.join(os.path.dirname(AR_REPO.rstrip("/")), "arMADGICS.jl") + "/")

# Execution mode default: "slurm" wraps the chain in a single sbatch of
# scripts/daily/run_all.sh (production dailies, as run historically — AKS's
# explicit call 2026-09-03: he launches the Airflow instance himself, so the
# automation chain is human-initiated and consistent with cluster
# conventions). "local" runs the chain directly on this node (ccalin051) —
# used for testing (AR_AIRFLOW_MODE=local).
AR_MODE_DEFAULT = os.environ.get("AR_AIRFLOW_MODE", "slurm")

# Worker cap for local mode (feeds --workers_per_node and AR_LOCAL_WORKERS).
AR_WORKERS_DEFAULT = int(os.environ.get("AR_WORKERS_DEFAULT", "16"))

# Slack channels: PROD is the posting default (restored 2026-09-03 per AKS —
# ar_main.py always posted to #apogee-reduction-jl), and as of the 2026-09-06
# promotion the deployed airflow_env.sh sets AR_SLACK_CHANNEL to prod
# explicitly, so both the env and the default now say prod. Export
# AR_SLACK_CHANNEL=C07KQ7BJY5P (dev), or pass conf {"slack_channel": ...},
# to demote these routine posts when testing. Note that this knob does NOT
# move the outage alerts (airflow-failure-notify.service,
# check_airflow_heartbeat.sh) — those read AR_SLACK_ALERT_CHANNEL and
# default to prod, so "the orchestrator is down" cannot land in dev.
SLACK_CHANNEL_DEV = "C07KQ7BJY5P"   # apogee-reduction-jl-dev
SLACK_CHANNEL_PROD = "C08B7FKMP16"  # apogee-reduction-jl
AR_SLACK_CHANNEL = os.environ.get("AR_SLACK_CHANNEL", SLACK_CHANNEL_PROD)

# Metrics table location (N1 seed). Schema: airflow/README.md + metrics dir.
AR_METRICS_DIR = os.environ.get(
    "AR_METRICS_DIR", "/mnt/ceph/users/sdssv/work/daily/metrics/")

# Heartbeat file the apogee_heartbeat DAG touches; lives on ceph so the
# cross-machine watchdog (airflow/scripts/check_airflow_heartbeat.sh) can see
# it from any node.
AR_HEARTBEAT_FILE = os.environ.get(
    "AR_HEARTBEAT_FILE",
    os.path.join(AR_METRICS_DIR, "airflow_heartbeat.txt"))

RAW_ROOT = "/mnt/ceph/users/sdssv/raw/APOGEE"
SDSSCORE_DIR = os.path.join(RAW_ROOT, "sdsscore")

# Telescope-log mirror (ported from the production ar_main.py update.sync_logs
# task): nightly .log.html pages rsynced here, publicly served through the
# public_www slug dir (public_www/<PUBLIC_URL_SLUG>/apogee_logs -> this dir).
APOGEE_LOGS_DIR = "/mnt/ceph/users/sdssv/work/apogee_logs"

JULIA_VERSION = "1.11.0"  # keep in sync with run_all.sh

# almanac: run from a LOCAL git clone with an editable-install env, exactly
# like the AR/arM pipelines (AKS 2026-09-04). This replaces the uvx
# commit-pin: update.repo pulls the clone daily, invocations log
# `git rev-parse HEAD` for provenance, and the uvx wheel-cache trap (source
# string unchanged -> stale cached build served) cannot occur. One-time
# setup in INSTALL.md (clone + `uv pip install -e`).
ALMANAC_DIR = os.environ.get(
    "ALMANAC_DIR", "/mnt/home/sdssv/gitcode/almanac")
ALMANAC_BIN = os.environ.get(
    "ALMANAC_BIN", "/mnt/home/sdssv/uv_env/almanac_env/bin/almanac")

# Production deployment branch (AKS 2026-09-08). All three pipeline clones
# (AR, arMADGICS, almanac) are checked out on this branch, NOT on main.
#
# Why: `update.repo` git-pulls each clone every morning, so while the clones
# tracked main, any merge to main reached production the next morning with no
# validation step. That is how the 2026-09-08 daily broke — the LCO
# calibration guard merged to main while GAIN_READ_CAL_DIR still pointed at
# the directory the guard rejects, and the two arrived in production together.
#
# Promotion is now explicit and manual: validate, then fast-forward the branch
#     git push origin main:airflow-prod
# and the next `update.repo` picks it up. Nothing else moves production.
# update.repo asserts each clone is actually on this branch and fails loudly
# otherwise, so a clone left on main is reported rather than silently pulled.
PROD_BRANCH = os.environ.get("AR_PROD_BRANCH", "airflow-prod")

CALDIR_DARKS = "/mnt/ceph/users/sdssv/work/asaydjari/2025_07_31/outdir_ref/"
CALDIR_FLATS = "/mnt/ceph/users/sdssv/work/asaydjari/2025_07_31/outdir_ref/"
# 2026-09-06: repointed from 2025_07_31/pass_clean/, whose LCO gain and
# read-noise maps were byte-identical copies of APO's (Utah notebook cell 29
# read `outlst_apo` while writing the `lco` files). Every LCO reduction from
# 2025-06-11 to 2026-09-06 ran its 2D error model on APO detector constants.
# This directory carries APO's maps unchanged (all six bit-identical to the
# old set) plus LCO's real recovered maps; provenance in its MANIFEST.md.
# ar3D.assert_calib_map_telescope_specific hard-fails on the old directory.
GAIN_READ_CAL_DIR = "/mnt/ceph/users/sdssv/work/asaydjari/2026_09_06/pass_clean/"

# Exposure-type classifier artifact. A calibration input like the three paths
# above, and configured in the same place for the same reason: swapping the
# model is a config change here, not a code change in ApogeeReduction.
#
# THE VERSION IS PINNED (v6). Never a glob and never "newest wins": the class
# list, feature layout and decision thresholds all belong to one trained forest,
# and a reduction has to be able to say which forest judged it. Retraining means
# editing this line deliberately.
#
# Set to "" to disable the post-2D exposure-type check. A path that does not
# exist is a hard error at pipeline.jl startup, never a silent skip.
#
# 2026-09-08: MOVED here from 2026_07_14/meta/, a dated analysis directory that
# was a natural scratch-cleanup target. The move was verified byte-identical
# (md5 d669241f030817ab4e68bfd32b117c0d, 175,330,224 bytes) and the OLD PATH NO
# LONGER EXISTS, so any caller still pointing at it fails loudly at startup
# rather than silently skipping the check. See mved.txt in the old directory.
# Only the v6 artifact moved; v1-v5 and the sweep outputs stay behind.
#
# 2026-09-13: v7 — retrained on pass-1 features with twilight-census ground
# truth (training manifest: metadata/exposure_classifier_training_manifest_v7.csv,
# tooling: scripts/classifier/). The v7 artifact must be copied into cal_ref/
# before this config lands (hard error at startup otherwise, by design).
EXP_CLASS_MODEL = ("/mnt/ceph/users/sdssv/work/asaydjari/cal_ref/"
                   "exposure_classifier/exposure_classifier_rf_v7.jld2")

# Comb-measured chip-transform calibration (HDF5 built by
# scripts/cal/chip_transform/build_chip_transform.jl): the sky-line wavelength fit
# fixes the R/B chip scales to the comb's per-fiber values instead of 1. ON by
# default, like EXP_CLASS_MODEL; set to "none" to turn it off deliberately (chip scale 1;
# also the bootstrap mode for rebuilding the file from scratch, see the README below).
# A path that does not exist or cannot be read is a hard error at pipeline_2d_1d.jl
# startup, never a silent fallback. Rebuild before each release (see the README in
# scripts/cal/chip_transform/) and point this at the new versioned file.
CHIP_TRANSFORM_CAL = ("/mnt/ceph/users/sdssv/work/asaydjari/cal_ref/"
                      "chip_transform/chiptransform_pass1dr21_v2_allblock.h5")

# ---------------------------------------------------------------------------
# Robustness knobs (2026-11-17 restart after the 09-26 -> 11-17 outage)
# ---------------------------------------------------------------------------
#
# All are parse-time, env-overridable (set them in airflow_env.sh). A value
# that does not parse falls back to the default with a warning in the DAG
# processor log, rather than breaking the DAG import (a broken import would
# silently stop ALL scheduling, which is worse than a default timeout).


def parse_duration_s(text) -> int:
    """Parse a duration with a unit into whole seconds.

    Accepts PostgreSQL-style units: ``ms``, ``s``, ``min``, ``h``, ``d``
    (e.g. ``"5h"``, ``"300min"``, ``"90s"``), optionally with a space before
    the unit. A bare number is REJECTED on purpose: PostgreSQL reads a bare
    statement_timeout as milliseconds, Airflow reads seconds, and guessing
    wrong here is a 1000x error. Zero and negative values are rejected too:
    zero disables statement_timeout in PostgreSQL, which is the failure mode
    these knobs exist to prevent."""
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(ms|s|min|h|d)\s*", str(text))
    if not m:
        raise ValueError(
            f"duration {text!r}: expected a number with a unit "
            "(ms, s, min, h, d), e.g. '5h' or '300min'")
    scale = {"ms": 0.001, "s": 1, "min": 60, "h": 3600, "d": 86400}
    seconds = float(m.group(1)) * scale[m.group(2)]
    if seconds < 1:
        raise ValueError(f"duration {text!r} must be at least 1 s")
    return int(round(seconds))


def pg_statement_timeout_option(text) -> str:
    """The PGOPTIONS fragment that sets a server-side statement_timeout.

    Normalized to integer milliseconds (PostgreSQL's native unit) so the
    server never has to parse our unit spelling."""
    return f"-c statement_timeout={parse_duration_s(text) * 1000}"


def check_almanac_timeouts(statement_timeout_s: int,
                           execution_timeout_s: int) -> None:
    """The statement timeout must fire before the task's execution_timeout:
    a statement_timeout produces a clear PostgreSQL error in almanac.log,
    whereas execution_timeout just SIGTERMs the task (the "rc -15, no
    message" failure seen on 2026-11-17)."""
    if statement_timeout_s >= execution_timeout_s:
        raise ValueError(
            f"almanac statement_timeout ({statement_timeout_s} s) must be "
            f"shorter than its execution_timeout ({execution_timeout_s} s)")


def _env_duration_s(name: str, default: str) -> int:
    raw = os.environ.get(name, default)
    try:
        return parse_duration_s(raw)
    except ValueError as e:
        print(f"WARNING: {name}={raw!r} ignored ({e}); using {default}")
        return parse_duration_s(default)


def _env_int(name: str, default: int, minimum: int = 0) -> int:
    raw = os.environ.get(name, str(default))
    try:
        val = int(raw)
        if val < minimum:
            raise ValueError(f"must be >= {minimum}")
        return val
    except ValueError as e:
        print(f"WARNING: {name}={raw!r} ignored ({e}); using {default}")
        return default


def _almanac_timeouts() -> tuple[int, int]:
    """(statement_timeout_s, execution_timeout_s) from env, defaults if the
    pair is inconsistent."""
    stmt = _env_duration_s("AR_ALMANAC_STATEMENT_TIMEOUT",
                           ALMANAC_STATEMENT_TIMEOUT_DEFAULT)
    exe = _env_duration_s("AR_ALMANAC_EXECUTION_TIMEOUT",
                          ALMANAC_EXECUTION_TIMEOUT_DEFAULT)
    try:
        check_almanac_timeouts(stmt, exe)
    except ValueError as e:
        print(f"WARNING: {e}; using the defaults "
              f"{ALMANAC_STATEMENT_TIMEOUT_DEFAULT} / "
              f"{ALMANAC_EXECUTION_TIMEOUT_DEFAULT}")
        stmt = parse_duration_s(ALMANAC_STATEMENT_TIMEOUT_DEFAULT)
        exe = parse_duration_s(ALMANAC_EXECUTION_TIMEOUT_DEFAULT)
    return stmt, exe


# almanac timeouts, chosen from the measured lookup timings (DAILY_OPS
# 2026-11-17): the slow step is ONE statement, the APOGEE-ID lookup
# (create_apogee_id_lookup), which takes ~40 s warm, 11-40 min on the
# partly-warm September nights, and an estimated 3.5-4 h fully cold (after
# the 2026-11-16 DB restart). Nights without old-catalogid targets finish
# in 6-19 s.
#   statement_timeout 5h  : above the worst cold estimate (4 h) with 25 %
#                           margin, so a legitimate cold run completes; it
#                           only fires for a statement that is truly stuck
#                           server-side, with a clear PostgreSQL error.
#   execution_timeout 6h  : the statement budget plus 1 h for the rest of
#                           almanac (confSummary parsing, other queries,
#                           HDF5 write). Revisit (e.g. 1h / 45min) once the
#                           DB-side covering index or precomputed lookup
#                           lands and the cold case is gone.
#   retries 1, 10 min     : one retry covers a transient tunnel drop; the
#                           first attempt has partly warmed the DB cache,
#                           so the retry is faster, not a repeat.
# Note the outer bound: dagrun_timeout (20 h) covers both observatories, so
# two worst-case almanac attempts on each would exceed it. In practice the
# LCO lookup warms the cache for APO (same query).
ALMANAC_STATEMENT_TIMEOUT_DEFAULT = "5h"
ALMANAC_EXECUTION_TIMEOUT_DEFAULT = "6h"
ALMANAC_STATEMENT_TIMEOUT_S, ALMANAC_EXECUTION_TIMEOUT_S = _almanac_timeouts()
ALMANAC_PGOPTIONS = pg_statement_timeout_option(
    f"{ALMANAC_STATEMENT_TIMEOUT_S}s")
ALMANAC_RETRIES = _env_int("AR_ALMANAC_RETRIES", 1)
ALMANAC_RETRY_DELAY_S = _env_duration_s("AR_ALMANAC_RETRY_DELAY", "10min")

# Python of the almanac env (has h5py) — runs the almanac output check.
ALMANAC_PYTHON = os.environ.get(
    "ALMANAC_PYTHON", os.path.join(os.path.dirname(ALMANAC_BIN), "python"))

# Startup race (2026-11-17): runs launched ~20 s after `airflow standalone`
# started failed in update.repo after "Pre Execute", before running any
# command — most likely before the API server (which Airflow 3 tasks talk
# to) was ready. The first tasks of the run are idempotent (git pull
# --ff-only, sdsscore update.sh, rsync, pure-Python setup), so they retry:
# 3 x 60 s rides out a slow API-server start; a genuine failure (clone on
# the wrong branch, ...) is reported ~3 min later than before.
STARTUP_RETRIES = _env_int("AR_STARTUP_RETRIES", 3)
STARTUP_RETRY_DELAY_S = _env_duration_s("AR_STARTUP_RETRY_DELAY", "60s")

# Stale runs (2026-11-17): the scheduled run of 2026-09-27 was still
# 'running' when the service came back 51 days later and resumed. A
# SCHEDULED run whose logical date is older than this fails fast in
# stale_run_guard, before update/setup do anything. 36 h lets a run that
# was delayed by an outage of up to a day still go (the 7 am run of day D
# is still processed by early evening of D+1), but never a previous
# night's run on top of today's. Manual triggers are never stale: they are
# how past nights are re-run on purpose. 0 disables the guard.
STALE_RUN_MAX_AGE_H = _env_int("AR_STALE_RUN_MAX_AGE_H", 36)


def stale_run_reason(run_type, logical_date, now,
                     max_age_h: float) -> str | None:
    """Why this run must not proceed, or None if it may.

    Only runs whose type is 'scheduled' are checked (``run_type`` may be a
    DagRunType enum or its string value); manual, backfill and asset runs
    pass. ``logical_date`` and ``now`` must be timezone-aware."""
    rt = str(getattr(run_type, "value", run_type) or "").lower()
    if rt != "scheduled" or not max_age_h or max_age_h <= 0:
        return None
    if logical_date is None:
        return None
    age_h = (now - logical_date).total_seconds() / 3600.0
    if age_h <= max_age_h:
        return None
    return (f"stale scheduled run: logical date {logical_date.isoformat()} "
            f"is {age_h:.1f} h old (limit {max_age_h} h, "
            "AR_STALE_RUN_MAX_AGE_H). This run outlived an outage; it is "
            "failed without running anything so it cannot run on top of "
            "today's run. To process that night, trigger a fresh run: "
            "airflow dags trigger apogee_daily --logical-date <now ISO> "
            "--run-id manual__rerun_<MJD>_<stamp> --conf "
            "'{\"mjd\": <MJD>, \"almanac_clobber\": true}' "
            "(see airflow/INSTALL.md, 'Re-running a failed night').")


# Slurm job verdict. Accounting (slurmdbd) lags the queue: a job can leave
# `squeue` while `sacct` still reports RUNNING for a few seconds. A single
# sacct call right after the job left the queue therefore produced false
# failures (2026-11-26: APO job 7548417 COMPLETED 0:0 at 15:18:06 UTC, the
# task failed at 15:18:10 with "ended in state RUNNING"). The verdict now
# re-queries sacct until the state is terminal, at most every
# SACCT_SETTLE_POLL_S (cluster rule: never repeat a Slurm command with less
# than a 30 s sleep), for up to SACCT_SETTLE_TIMEOUT_S.
SACCT_MIN_POLL_S = 30
SACCT_SETTLE_POLL_S = max(SACCT_MIN_POLL_S,
                          _env_int("AR_SACCT_SETTLE_POLL_S", 30))
SACCT_SETTLE_TIMEOUT_S = _env_int("AR_SACCT_SETTLE_TIMEOUT_S", 600)

# Job states after which accounting will not change again. Anything else
# (RUNNING, PENDING, COMPLETING, REQUEUED, RESIZING, SUSPENDED, empty output,
# a failed sacct call, ...) means "not settled yet".
SLURM_TERMINAL_STATES = frozenset({
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED",
})

SACCT_STATE_CMD = ["sacct", "-n", "-X", "-P", "-o", "State,ExitCode"]


class SlurmStateUnsettled(RuntimeError):
    """The job left the queue but sacct never reported a terminal state."""


def parse_sacct_state(stdout: str) -> tuple[str | None, str | None]:
    """(state, exit_code) from `sacct -n -X [-P] -o State,ExitCode` output.

    Handles the parsable form ("CANCELLED by 1234|0:0") and the
    whitespace-aligned form ("CANCELLED by 1234   0:0"). The state is the
    first word with any truncation '+' removed ("CANCELLED by 1234" ->
    "CANCELLED"). Uses the last non-empty line (the latest record if sacct
    ever returns several). Returns (None, None) for empty output."""
    lines = [ln.strip() for ln in (stdout or "").splitlines() if ln.strip()]
    if not lines:
        return None, None
    line = lines[-1]
    if "|" in line:
        fields = [f.strip() for f in line.split("|")]
        state_field = fields[0]
        exit_code = (fields[1] or None) if len(fields) > 1 else None
    else:
        toks = line.split()
        state_field = line
        exit_code = toks[-1] if len(toks) > 1 and ":" in toks[-1] else None
    words = state_field.split()
    if not words:
        return None, exit_code
    return words[0].rstrip("+").upper(), exit_code


def _default_runner(argv):
    import subprocess
    return subprocess.run(argv, capture_output=True, text=True)


def wait_for_sacct_terminal(job_id, runner=None, sleep=time.sleep,
                            timeout_s: float | None = None,
                            poll_s: float | None = None,
                            log=print) -> tuple[str, str | None, str]:
    """Query sacct for `job_id` until its State is terminal.

    Returns (state, exit_code, raw_line). The first query is immediate;
    after an unsettled answer it sleeps `poll_s` (never below
    SACCT_MIN_POLL_S) and re-queries, up to `timeout_s` of total sleeping.
    Raises SlurmStateUnsettled if no terminal state was seen.

    `runner(argv)` must return an object with returncode/stdout/stderr
    (subprocess.CompletedProcess); `sleep(s)` is injectable for tests."""
    runner = runner or _default_runner
    timeout_s = SACCT_SETTLE_TIMEOUT_S if timeout_s is None else timeout_s
    poll_s = max(SACCT_MIN_POLL_S,
                 SACCT_SETTLE_POLL_S if poll_s is None else poll_s)
    argv = ["sacct", "-j", str(job_id)] + SACCT_STATE_CMD[1:]
    waited = 0.0
    last = ""
    while True:
        res = runner(argv)
        out = (getattr(res, "stdout", "") or "").strip()
        if getattr(res, "returncode", 0) != 0:
            log(f"sacct for job {job_id} failed (rc={res.returncode}): "
                f"{(getattr(res, 'stderr', '') or '').strip()}")
            state, exit_code = None, None
        else:
            state, exit_code = parse_sacct_state(out)
        last = out.splitlines()[-1].strip() if out else ""
        if state in SLURM_TERMINAL_STATES:
            return state, exit_code, last
        if waited + poll_s > timeout_s:
            raise SlurmStateUnsettled(
                f"Slurm job {job_id} left the queue but its accounting state "
                f"never settled within {timeout_s:.0f} s (last sacct: "
                f"{last or 'no output'!r}); final state UNKNOWN/unsettled — "
                f"check `sacct -j {job_id}`")
        log(f"job {job_id}: sacct state not settled yet "
            f"({last or 'no output'!r}); re-checking in {poll_s:.0f} s")
        sleep(poll_s)
        waited += poll_s


def slurm_job_verdict(job_id, **kwargs) -> str:
    """Wait for a terminal sacct state and return job_id on success
    (COMPLETED with exit code 0:0); raise RuntimeError naming the real
    terminal state otherwise. kwargs go to wait_for_sacct_terminal."""
    log = kwargs.get("log", print)
    state, exit_code, raw = wait_for_sacct_terminal(job_id, **kwargs)
    log(f"job {job_id} final: {raw}")
    if state == "COMPLETED" and exit_code == "0:0":
        return str(job_id)
    raise RuntimeError(f"Slurm job {job_id} ended in state {state} "
                       f"(exit {exit_code or '?'})")


# DB tunnel. The almanac DB (operations.sdss.org:5432) is reached through
# localhost:<port>, forwarded by the mwm-tunnel.service systemd user unit:
# ONE foreground ssh with the forward on its command line and no connection
# sharing (ControlPath=none), so no other ssh invocation can break it. What
# the daily needs is the DB port, so that is what is checked: a real
# `select 1` through it (tunnel_check task, ar-db-tunnel-watchdog timer;
# check_tunnel() below). DB user/name must match the account's
# ~/.almanac/config.yaml (password from ~/.pgpass or PGPASSFILE, inherited
# from the environment exactly as almanac sees it).
TUNNEL_UNIT = os.environ.get("AR_TUNNEL_UNIT", "mwm-tunnel.service")
DB_FORWARD_PORT = _env_int("AR_DB_FORWARD_PORT", 63333, minimum=1)
DB_REMOTE = os.environ.get("AR_DB_REMOTE", "operations.sdss.org:5432")
DB_USER = os.environ.get("AR_DB_USER", "sdss")
DB_NAME = os.environ.get("AR_DB_NAME", "sdss5db")
PSQL_BIN = os.environ.get("AR_PSQL", "psql")
# tunnel_check: Airflow retries for the transient verdicts (see check_tunnel)
TUNNEL_CHECK_RETRIES = _env_int("AR_TUNNEL_CHECK_RETRIES", 2)
TUNNEL_CHECK_RETRY_DELAY_S = _env_duration_s("AR_TUNNEL_CHECK_RETRY_DELAY",
                                             "10min")
# Outage-class alerts (the tunnel watchdog) use the alert channel knob, like
# airflow-failure-notify.service and check_airflow_heartbeat.sh.
AR_SLACK_ALERT_CHANNEL = os.environ.get("AR_SLACK_ALERT_CHANNEL",
                                        SLACK_CHANNEL_PROD)

# Hints appended to failure notifications for tasks whose fix needs a human.
FAILURE_HINTS = {
    "tunnel_check": (f"The DB tunnel (localhost:{DB_FORWARD_PORT}) is not "
                     "answering `select 1`; the task log says why (unit "
                     "failed / port closed / DB rejecting the query) and "
                     "whether it already restarted the tunnel once. It is "
                     f"owned by the systemd user unit `{TUNNEL_UNIT}` on "
                     f"ccalin051: `systemctl --user status {TUNNEL_UNIT}`, "
                     f"`journalctl --user -u {TUNNEL_UNIT} -n 50`. If the "
                     "unit is failed (start limit; e.g. a changed password) "
                     "nothing restarts it automatically: fix the cause, then "
                     f"`systemctl --user reset-failed {TUNNEL_UNIT}` and "
                     f"`systemctl --user start {TUNNEL_UNIT}`."),
    "stale_run_guard": ("A scheduled run outlived an outage and was failed "
                        "on purpose without running anything. To process "
                        "that night, trigger a fresh run with conf "
                        "{\"mjd\": N, \"almanac_clobber\": true} "
                        "(INSTALL.md, 'Re-running a failed night')."),
    "update_sdsscore": ("sdsscore git pull failed — check "
                        f"{SDSSCORE_DIR} (submodule auth / disk)."),
    "almanac": ("almanac failed. A slow run is NOT a hang: the APOGEE-ID "
                "lookup can sit at 0% CPU for hours on a cold DB cache "
                "(check pg_stat_activity for DataFileRead before killing "
                "anything). rc -15 / SIGTERM with no error = the task's "
                "execution_timeout; 'canceling statement due to statement "
                "timeout' in almanac.log = the PGOPTIONS statement_timeout. "
                "Re-run the night with a fresh trigger, conf "
                "{\"mjd\": N, \"almanac_clobber\": true} (INSTALL.md, "
                "'Re-running a failed night'). Exit 127 means "
                "the PATH in airflow_env.sh doesn't match the account "
                "running Airflow (first-night finding 2026-09-04); "
                "otherwise check the DB tunnel (port 63333), "
                "~/.almanac/config.yaml + ~/.pgpass identity, and whether "
                "confSummary files exist: sdsscore staleness, an "
                "uninitialized new config-range submodule, or an "
                "upstream-empty range repo (seen for lco 10021XXX)."),
}


# ---------------------------------------------------------------------------
# DB tunnel: probe, check with one bounded self-heal, watchdog state machine
# ---------------------------------------------------------------------------
# Shared by the DAG's tunnel_check task and airflow/scripts/
# db_tunnel_watchdog.py (the ar-db-tunnel-watchdog systemd timer). Every side
# effect goes through a TunnelEnv, so the logic is tested with fakes.
#
# Restart rules (retries must never lock the Utah account):
#  * only `systemctl --user restart <unit>`, never sshpass/ssh directly, so
#    the unit's start limit (3 starts/h) bounds every login attempt;
#  * never when the unit is `failed` (start limit hit, or a hard failure),
#    and never `reset-failed`: that is a human decision after fixing the
#    cause (typically a changed password);
#  * never while systemd itself is cycling the unit (auto-restart pending);
#  * never when the port answers and the DB rejects the login (credentials:
#    the tunnel is fine);
#  * at most one per call, and none if one of these tools restarted the unit
#    within TUNNEL_RESTART_COOLDOWN_S (a host-local stamp file under
#    $XDG_RUNTIME_DIR, shared by the task and the watchdog).
TUNNEL_RESTART_COOLDOWN_S = 15 * 60
TUNNEL_RESTART_WAIT_S = 60
TUNNEL_RESTART_POLL_S = 5
WATCHDOG_RESTART_COOLDOWN_S = 3600

TV_OK = "ok"
TV_PSQL_MISSING = "psql_missing"
TV_DB_REJECTED = "db_rejected"      # port open, the DB refuses login/query
TV_QUERY_FAILED = "query_failed"    # port open, query fails otherwise
TV_PORT_CLOSED = "port_closed"      # unit active, nothing on the port
TV_UNIT_INACTIVE = "unit_inactive"
TV_UNIT_FAILED = "unit_failed"      # incl. start-limit-hit
TV_UNIT_CYCLING = "unit_cycling"    # systemd auto-restart pending
TV_UNIT_UNKNOWN = "unit_unknown"    # systemctl unusable / unit not found
# Only a human can fix these: no Airflow retry, the watchdog gives up.
TUNNEL_HUMAN_VERDICTS = frozenset({TV_PSQL_MISSING, TV_DB_REJECTED,
                                   TV_UNIT_FAILED, TV_UNIT_UNKNOWN})

_DB_REJECT_RE = re.compile(
    r"password authentication failed|no password supplied|"
    r"role \S+ does not exist|database \S+ does not exist|"
    r"permission denied|pg_hba\.conf", re.I)


def tunnel_restart_stamp_path() -> str:
    base = os.environ.get("XDG_RUNTIME_DIR") or "/tmp"
    return os.path.join(base, "ar-db-tunnel-last-restart")


class TunnelEnv:
    """The side effects of the tunnel check (tests substitute a fake)."""

    def __init__(self, stamp_path: str | None = None):
        self.stamp_path = stamp_path or tunnel_restart_stamp_path()

    def which(self, name):
        import shutil
        return shutil.which(name)

    def run(self, argv, timeout, extra_env=None):
        """-> (returncode, stdout+stderr stripped). The environment is
        inherited (PGPASSFILE etc. exactly as the caller has it)."""
        import subprocess
        env = dict(os.environ)
        env.update(extra_env or {})
        try:
            r = subprocess.run(argv, capture_output=True, text=True,
                               timeout=timeout, env=env)
        except subprocess.TimeoutExpired:
            return 124, f"timed out after {timeout} s"
        except OSError as e:
            return 127, str(e)
        return r.returncode, ((r.stdout or "") + (r.stderr or "")).strip()

    def port_open(self, port) -> bool:
        import socket
        try:
            with socket.create_connection(("localhost", port), timeout=5):
                return True
        except OSError:
            return False

    def sleep(self, s):
        time.sleep(s)

    def now(self) -> float:
        return time.time()

    def last_restart(self):
        try:
            with open(self.stamp_path) as f:
                return float(f.read().strip())
        except (OSError, ValueError):
            return None

    def mark_restart(self):
        try:
            with open(self.stamp_path, "w") as f:
                f.write(f"{self.now():.0f}\n")
        except OSError as e:
            print(f"WARNING: cannot write {self.stamp_path}: {e}")


class TunnelResult:
    def __init__(self, ok, verdict, message, restarted=False):
        self.ok, self.verdict, self.message = ok, verdict, message
        self.restarted = restarted

    @property
    def retryable(self) -> bool:
        return not self.ok and self.verdict not in TUNNEL_HUMAN_VERDICTS

    def __repr__(self):
        return (f"TunnelResult(ok={self.ok}, verdict={self.verdict!r}, "
                f"restarted={self.restarted})")


def probe_db(env, port: int | None = None) -> tuple[str, str]:
    """`select 1` through localhost:<port> with psql (10 s connect, 15 s
    statement, 30 s wall clock) -> (verdict, detail). Never touches ssh."""
    port = port or DB_FORWARD_PORT
    if not env.which(PSQL_BIN):
        return TV_PSQL_MISSING, f"{PSQL_BIN} not found on PATH"
    rc, out = env.run(
        [PSQL_BIN, "-X", "-w", "-At", "-h", "localhost", "-p", str(port),
         "-U", DB_USER, "-d", DB_NAME, "-c", "select 1"],
        timeout=30,
        extra_env={"PGCONNECT_TIMEOUT": "10",
                   "PGOPTIONS": "-c statement_timeout=15000"})
    if rc == 0 and out.strip() == "1":
        return TV_OK, "1"
    detail = f"rc={rc}: {out}"
    if not env.port_open(port):
        return TV_PORT_CLOSED, detail
    if _DB_REJECT_RE.search(out or ""):
        return TV_DB_REJECTED, detail
    return TV_QUERY_FAILED, detail


def unit_state(env, unit: str | None = None) -> dict:
    """systemctl --user show -> {LoadState, ActiveState, SubState, Result},
    or {"error": ...} when systemctl cannot answer."""
    unit = unit or TUNNEL_UNIT
    rc, out = env.run(["systemctl", "--user", "show", "-p", "LoadState",
                       "-p", "ActiveState", "-p", "SubState", "-p", "Result",
                       unit], timeout=30)
    if rc != 0:
        return {"error": f"systemctl rc={rc}: {out}"}
    st = dict(ln.split("=", 1) for ln in out.splitlines() if "=" in ln)
    if "ActiveState" not in st:
        return {"error": f"unexpected systemctl output: {out!r}"}
    return st


def _unit_kind(st: dict) -> str:
    if "error" in st or st.get("LoadState") not in (None, "loaded"):
        return "unknown"
    a, s = st.get("ActiveState"), st.get("SubState")
    if a == "failed":
        return "failed"
    if a == "activating" and s == "auto-restart":
        return "cycling"
    if a in ("active", "inactive", "activating"):
        return a
    return "other"  # deactivating, reloading, ...


def _tunnel_failure(verdict, detail, unit, port, restarted, st):
    kind = _unit_kind(st) if st is not None else None
    if verdict in (TV_PSQL_MISSING, TV_DB_REJECTED):
        pass
    elif kind == "failed":
        verdict = TV_UNIT_FAILED
    elif kind == "cycling":
        verdict = TV_UNIT_CYCLING
    elif kind == "unknown":
        verdict = TV_UNIT_UNKNOWN
    elif kind == "inactive":
        verdict = TV_UNIT_INACTIVE
    journal = f"journalctl --user -u {unit} -n 50"
    msgs = {
        TV_PSQL_MISSING: (
            f"{PSQL_BIN} not found on PATH (needed for the DB check; set "
            "AR_PSQL or fix PATH in airflow_env.sh)."),
        TV_DB_REJECTED: (
            f"localhost:{port} is reachable but the DB rejected the query "
            f"({detail}). The tunnel is fine, so it was not restarted; "
            f"check the DB identity: user {DB_USER} / db {DB_NAME} "
            "(~/.almanac/config.yaml) and the PGPASSFILE / ~/.pgpass entry."),
        TV_QUERY_FAILED: (
            f"localhost:{port} accepts connections but select 1 fails "
            f"({detail}): the forward is up, the far end is not answering "
            "(operations.sdss.org via the Utah host, or the DB itself)."),
        TV_PORT_CLOSED: (
            f"{unit} is active but nothing answers on localhost:{port}: the "
            "forward is missing. If the installed unit predates the -L "
            "forward, reinstall it from airflow/systemd. If the journal "
            "says the port is already in use, find the holder with "
            f"`ss -ltnp 'sport = :{port}'` (typically an old ssh master), "
            f"stop it, then `systemctl --user restart {unit}`. {journal}"),
        TV_UNIT_INACTIVE: (
            f"{unit} is inactive (stopped): `systemctl --user start "
            f"{unit}`; {journal}"),
        TV_UNIT_FAILED: (
            f"{unit} is FAILED (Result={(st or {}).get('Result', '?')}): "
            "systemd stopped retrying (start limit 3 starts/h). Most likely "
            "a changed Utah password (pass file), an ssh config/host-key "
            "problem, or the port held by another process. It is NOT "
            "restarted automatically (protects the Utah account): fix the "
            f"cause, then `systemctl --user reset-failed {unit} && "
            f"systemctl --user start {unit}`. {journal}"),
        TV_UNIT_CYCLING: (
            f"{unit} keeps exiting and systemd will start it again in up to "
            f"5 min (at most 3 starts/h, then it stays failed): {journal} "
            "(authentication, network, or port already in use)."),
        TV_UNIT_UNKNOWN: (
            f"cannot read the state of {unit} with systemctl --user "
            f"({(st or {}).get('error') or 'LoadState=' + str((st or {}).get('LoadState'))}): "
            "is the unit installed, and does this process run under the "
            "account's systemd user manager?"),
    }
    head = (f"DB tunnel check FAILED [{verdict}]: select 1 through "
            f"localhost:{port} did not return 1 (last: {detail}). ")
    tail = (f" Restarted {unit} once in this check: "
            f"{'yes, without success' if restarted else 'no'}.")
    return TunnelResult(False, verdict, head + msgs[verdict] + tail,
                        restarted)


def check_tunnel(env, allow_restart: bool = True, unit: str | None = None,
                 port: int | None = None, log=print) -> TunnelResult:
    """Pass iff `select 1` through localhost:<port> returns 1. Otherwise at
    most ONE `systemctl --user restart <unit>` (see the restart rules
    above), a wait of up to TUNNEL_RESTART_WAIT_S for the port to answer,
    and a verdict that says which part is broken."""
    unit = unit or TUNNEL_UNIT
    port = port or DB_FORWARD_PORT
    verdict, detail = probe_db(env, port)
    if verdict == TV_OK:
        return TunnelResult(True, TV_OK, f"tunnel OK: select 1 through "
                            f"localhost:{port} returned 1")
    log(f"select 1 through localhost:{port} failed [{verdict}]: {detail}")
    if verdict in (TV_PSQL_MISSING, TV_DB_REJECTED):
        return _tunnel_failure(verdict, detail, unit, port, False, None)

    st = unit_state(env, unit)
    kind = _unit_kind(st)
    log(f"{unit}: {st}")
    restarted = False
    if kind in ("active", "inactive"):
        last = env.last_restart()
        if not allow_restart:
            log(f"not restarting {unit}: restarts are disabled for this "
                "check (an earlier try already had its one restart)")
        elif last is not None and env.now() - last < TUNNEL_RESTART_COOLDOWN_S:
            log(f"not restarting {unit}: it was restarted "
                f"{env.now() - last:.0f} s ago by the tunnel check or the "
                f"watchdog (cooldown {TUNNEL_RESTART_COOLDOWN_S} s)")
        else:
            log(f"restarting {unit} once: systemctl --user restart {unit}")
            env.mark_restart()
            rc, out = env.run(["systemctl", "--user", "restart", unit],
                              timeout=90)
            restarted = True
            if rc != 0:
                log(f"systemctl --user restart {unit} returned {rc}: {out}")
    if kind in ("active", "inactive", "activating"):
        waited = 0
        while waited < TUNNEL_RESTART_WAIT_S:
            env.sleep(TUNNEL_RESTART_POLL_S)
            waited += TUNNEL_RESTART_POLL_S
            verdict, detail = probe_db(env, port)
            if verdict == TV_OK:
                how = (f"after restarting {unit}" if restarted
                       else f"after waiting {waited} s")
                return TunnelResult(True, TV_OK, f"tunnel OK {how}: select "
                                    f"1 through localhost:{port} returned "
                                    "1", restarted)
            if verdict in (TV_PSQL_MISSING, TV_DB_REJECTED):
                break
        st = unit_state(env, unit)
    return _tunnel_failure(verdict, detail, unit, port, restarted, st)


def watchdog_tick(state: dict | None, env, unit: str | None = None,
                  port: int | None = None, log=print):
    """One run of the tunnel watchdog -> (new_state, alerts).

    state: {"status": healthy|broken|gave_up, "since": ts,
            "episode_restarts": n, "last_watchdog_restart": ts,
            "verdict": str}
    Rules: alerts only on transitions (healthy -> broken, broken ->
    gave_up, broken/gave_up -> healthy; a same-tick self-heal is one
    message). At most one watchdog restart per failure episode and at most
    one per WATCHDOG_RESTART_COOLDOWN_S overall (plus check_tunnel's shared
    cooldown and its never-when-failed rules). After giving up it never
    restarts again until the tunnel is seen healthy."""
    unit = unit or TUNNEL_UNIT
    st = dict(state or {})
    status = st.get("status", "healthy")
    now = env.now()
    episode_restarts = 0 if status == "healthy" else int(
        st.get("episode_restarts", 0))
    last_wd = st.get("last_watchdog_restart")
    may_restart = (status != "gave_up" and episode_restarts == 0 and
                   (last_wd is None or
                    now - last_wd >= WATCHDOG_RESTART_COOLDOWN_S))
    r = check_tunnel(env, allow_restart=may_restart, unit=unit, port=port,
                     log=log)
    if r.restarted:
        last_wd = now
    alerts = []
    if r.ok:
        if status in ("broken", "gave_up"):
            alerts.append(
                f":white_check_mark: DB tunnel healthy again ({r.message}); "
                f"it had been {status.replace('_', ' ')} since "
                f"{_fmt_ts(st.get('since'))}.")
        elif r.restarted:
            alerts.append(
                f":wrench: DB tunnel was not answering select 1; the "
                f"watchdog restarted {unit} once and it is healthy again.")
        new = {"status": "healthy",
               "since": st.get("since", now) if status == "healthy" else now,
               "episode_restarts": 0, "last_watchdog_restart": last_wd,
               "verdict": TV_OK}
        return new, alerts

    episode_restarts += int(r.restarted)
    give_up = (r.verdict in TUNNEL_HUMAN_VERDICTS or
               (episode_restarts >= 1 and not r.restarted and
                r.verdict != TV_UNIT_CYCLING))
    new_status = "gave_up" if give_up or status == "gave_up" else "broken"
    new = {"status": new_status,
           "since": now if status == "healthy" else st.get("since", now),
           "episode_restarts": episode_restarts,
           "last_watchdog_restart": last_wd, "verdict": r.verdict}
    human = (":sos: DB tunnel needs a human: the watchdog will not restart "
             f"{unit} again until it is healthy. {r.message}")
    if status == "healthy":
        alerts.append(human if new_status == "gave_up" else
                      f":rotating_light: DB tunnel broken. {r.message}")
    elif status == "broken" and new_status == "gave_up":
        alerts.append(human)
    return new, alerts


def _fmt_ts(ts) -> str:
    if not ts:
        return "?"
    return datetime.fromtimestamp(float(ts), timezone.utc).strftime(
        "%Y-%m-%d %H:%M UTC")


# ---------------------------------------------------------------------------
# Night / path resolution
# ---------------------------------------------------------------------------

def current_mjd() -> float:
    """UTC MJD right now (no astropy needed)."""
    return time.time() / 86400.0 + 40587.0


def mjd_of(dt) -> float:
    """UTC MJD of a tz-aware datetime — stdlib equivalent of
    astropy `Time(dt).mjd` as used by ar_main.py."""
    return dt.timestamp() / 86400.0 + 40587.0


def night_date_str(mjd: int) -> str:
    """Civil UTC date (YYYY-MM-DD) on which the night's MJD began."""
    from datetime import date, timedelta as td
    return str(date(1858, 11, 17) + td(days=int(mjd)))


def _ctx_get(context, key):
    """context[key] or None: Airflow 3 omits data_interval_* for runs
    without a data interval, and Context objects may raise KeyError."""
    try:
        return context.get(key)
    except (KeyError, AttributeError):
        try:
            return context[key]
        except (KeyError, TypeError):
            return None


def run_reference_time(context, now=None):
    """(datetime, source) the run's night arithmetic is based on:
    data_interval_start (scheduled runs: the trigger time on this
    CronTriggerTimetable instance), else logical_date, else the dag_run's
    run_after, else now (UTC). A manual `airflow dags trigger` without
    --logical-date has no data interval in Airflow 3."""
    for key in ("data_interval_start", "logical_date"):
        val = _ctx_get(context, key)
        if val is not None:
            return val, key
    dag_run = _ctx_get(context, "dag_run")
    for key in ("run_after", "logical_date"):
        val = getattr(dag_run, key, None)
        if val is not None:
            return val, f"dag_run.{key}"
    return (now or datetime.now(timezone.utc)), "now"


def date_label_from_mjd(mjd: int) -> str:
    """setup.date_mjd's label for a given night MJD.

    Same convention as the scheduled arithmetic: a run at time T processes
    mjd = int(mjd(T)) - 1 and labels it (T in America/New_York) - 2 days.
    For the 7 am ET trigger that label is the civil date on which MJD-1
    began, e.g. mjd 61360 (run of 2026-11-17) -> '2026-11-15'."""
    return night_date_str(int(mjd) - 1)


def compute_date_label(context, now=None) -> tuple[str, str]:
    """(label, source description) for setup.date_mjd: from conf `mjd`
    when given (>= 0), else ar_main.py's
    (reference time in America/New_York - 2 days)."""
    from datetime import timedelta as td
    from zoneinfo import ZoneInfo
    params = _ctx_params(context)
    try:
        override = int(params.get("mjd", -1))
    except (TypeError, ValueError):
        override = -1
    if override >= 0:
        return date_label_from_mjd(override), f"param mjd={override}"
    ref, src = run_reference_time(context, now=now)
    label = (ref.astimezone(ZoneInfo("America/New_York"))
             - td(days=2)).strftime("%Y-%m-%d")
    return label, f"{src}={ref}"


def public_log_url(tele: str, mjd: int) -> str | None:
    """Public exposure-list URL for a night, built from PUBLIC_URL_SLUG.

    Ported from ar_main.py's initial_notification, which interpolated
    SLACK_TOKEN into the URL back when the public_www dir was named after
    the token; the dir is now named after the decoupled PUBLIC_URL_SLUG,
    and public_www/<slug>/apogee_logs symlinks to APOGEE_LOGS_DIR.
    """
    slug = os.environ.get("PUBLIC_URL_SLUG", "")
    if not slug:
        return None
    return (f"https://users.flatironinstitute.org/~asaydjari/{slug}/"
            f"apogee_logs/{tele}/{mjd}/{mjd}.log.html")


def both_observatories_done(mjd: int, run_kind: str,
                            metrics_dir: str | None = None) -> bool:
    """True when daily_metrics.csv holds clean rows for BOTH observatories
    for this mjd/run_kind — the metrics-backed implementation behind the
    single completion_notification at the end of the serial DAG."""
    metrics_dir = metrics_dir or AR_METRICS_DIR
    path = os.path.join(metrics_dir, "daily_metrics.csv")
    seen = set()
    try:
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                if (row.get("mjd") == str(mjd)
                        and row.get("run_kind") == run_kind
                        and row.get("n_steps_failed") == "0"
                        # a skipped observatory must not count as done
                        and row.get("n_steps") not in ("0", "", None)):
                    seen.add(row.get("tele"))
    except OSError:
        return False
    return {"apo", "lco"} <= seen


def night_paths(tele: str, mjd: int, outdir: str) -> dict:
    outdir = outdir if outdir.endswith("/") else outdir + "/"
    runname = f"allobs_{tele}_{mjd}"
    return {
        "tele": tele,
        "mjd": mjd,
        "outdir": outdir,
        "runname": runname,
        "raw_dir": f"{RAW_ROOT}/{tele}/{mjd}/",
        "almanac_file": f"{outdir}almanac/{runname}.h5",
        "runlist": f"{outdir}almanac/runlist_{runname}.h5",
        "logdir": f"{outdir}logs/{tele}_{mjd}/",
        "steps_csv": f"{outdir}logs/{tele}_{mjd}/steps.csv",
        "apred_dir": f"{outdir}apred/{mjd}/",
        "plots_dir": f"{outdir}plots/{mjd}/",
    }


def raw_night_status(tele: str, mjd: int) -> str:
    """'ready' | 'no_data' | 'incomplete' for the raw mirror of a night."""
    raw_dir = f"{RAW_ROOT}/{tele}/{mjd}"
    if not os.path.isdir(raw_dir):
        return "no_data"
    frames = glob.glob(os.path.join(raw_dir, "a?R-*.apz"))
    if not frames:
        return "no_data"
    # transfer-complete marker written at the end of the nightly transfer
    if not os.path.exists(os.path.join(raw_dir, f"{mjd}.md5sum")):
        return "incomplete"
    return "ready"


def raw_sync_has_run(tele: str, mjd: int) -> bool:
    """True when the nightly Utah->CCA sync round that would have carried
    this night has demonstrably already completed, so a frameless night dir
    means the observatory took no APOGEE data (not that the transfer is
    late). Evidence, either of: the OTHER observatory's transfer-complete
    marker for the SAME mjd, or this observatory's marker for a LATER night
    (mjd+1/mjd+2 — the run processes yesterday's night, so the next night's
    data normally landed this same morning). Verified live on lco 61284/
    61285 (du Pont took no APOGEE exposures; Utah canonical + staging dirs
    both empty while apo delivered normally)."""
    other = "lco" if tele == "apo" else "apo"
    if os.path.exists(f"{RAW_ROOT}/{other}/{mjd}/{mjd}.md5sum"):
        return True
    for later in (mjd + 1, mjd + 2):
        if os.path.exists(f"{RAW_ROOT}/{tele}/{later}/{later}.md5sum"):
            return True
    return False


# ---------------------------------------------------------------------------
# Slack (N3)
# ---------------------------------------------------------------------------

def slack_post(text: str, channel: str | None = None,
               token: str | None = None) -> bool:
    """Post to Slack chat.postMessage; degrade to a log line without a token.

    Returns True iff Slack accepted the message.
    """
    token = token or os.environ.get("SLACK_TOKEN", "")
    channel = channel or AR_SLACK_CHANNEL
    if not token:
        print(f"[slack degraded to log] channel={channel} text={text}")
        return False
    payload = json.dumps({"channel": channel, "text": text}).encode()
    req = urllib.request.Request(
        "https://slack.com/api/chat.postMessage",
        data=payload,
        headers={"Authorization": f"Bearer {token}",
                 "Content-Type": "application/json; charset=utf-8"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            body = json.loads(resp.read().decode())
    except Exception as e:  # network problems must not crash callbacks
        print(f"[slack post failed: {e}] text={text}")
        return False
    if not body.get("ok"):
        print(f"[slack API error: {body.get('error')}] text={text}")
        return False
    print(f"[slack posted] channel={channel} ts={body.get('ts')}")
    return True


def _ctx_params(context) -> dict:
    try:
        return dict(context.get("params") or {})
    except Exception:
        return {}


def notify_task_failure(context):
    """default_args on_failure_callback for the daily DAGs (N3).

    Respects params['slack_mode']: only 'full' posts to Slack; 'summary_only'
    and 'off' degrade to log lines (used by smoke tests so a run produces at
    most ONE Slack message, from the summary task).
    """
    p = _ctx_params(context)
    ti = context.get("task_instance") or context.get("ti")
    task_id = getattr(ti, "task_id", "?")
    dag_id = getattr(ti, "dag_id", "?")
    try_number = getattr(ti, "try_number", "?")
    mjd = p.get("mjd", "?")
    try:  # prefer the resolved night over the raw param (-1 = auto);
        # tasks live in per-observatory TaskGroups, so derive the group's
        # resolve_night task id from this task's prefix.
        grp = task_id.split(".")[0] if "." in str(task_id) else None
        if grp in ("apo", "lco"):
            paths = ti.xcom_pull(task_ids=f"{grp}.resolve_night")
            if paths:
                mjd = paths.get("mjd", mjd)
    except Exception:
        pass
    # hints are keyed by the bare task name (group prefixes stripped)
    hint = FAILURE_HINTS.get(str(task_id).split(".")[-1], "")
    label = "[TEST] " if p.get("test_label") else ""
    text = (f"{label}:rotating_light: `{dag_id}` task `{task_id}` FAILED "
            f"(mjd={mjd}, try={try_number}). :picard_facepalm: {hint}")
    if p.get("slack_mode", "full") == "full":
        slack_post(text, channel=p.get("slack_channel") or None)
    else:
        print(f"[slack suppressed by slack_mode={p.get('slack_mode')}] {text}")


def notify_dag_failure(context):
    """DAG-level on_failure_callback (fires on run failure/timeout).

    NOTE (Airflow 3): sla_miss_callback was REMOVED in Airflow 3.0, so the
    SLA layer here is (a) dagrun_timeout -> this callback, and (b) the
    cross-machine watchdog script checking metrics freshness (INSTALL.md).
    """
    p = _ctx_params(context)
    dag_run = context.get("dag_run")
    dag_id = getattr(dag_run, "dag_id", "?")
    run_id = getattr(dag_run, "run_id", "?")
    label = "[TEST] " if p.get("test_label") else ""
    text = (f"{label}:rotating_light: DAG run `{dag_id}` `{run_id}` failed "
            f"or timed out (dagrun_timeout is the Airflow-3 SLA substitute).")
    if p.get("slack_mode", "full") == "full":
        slack_post(text, channel=p.get("slack_channel") or None)
    else:
        print(f"[slack suppressed by slack_mode={p.get('slack_mode')}] {text}")


# ---------------------------------------------------------------------------
# Local-mode step command builder
# ---------------------------------------------------------------------------

def xn(key: str, tele: str) -> str:
    """Jinja accessor into the observatory group's resolve_night xcom."""
    return (f"{{{{ ti.xcom_pull(task_ids='{tele}.resolve_night')"
            f"['{key}'] }}}}")


STEP_PREAMBLE = r"""set -uo pipefail
# Scrub any inherited Slurm context so Julia pipelines take the local
# addprocs() branch, never SlurmClusterManager.
unset SLURM_NTASKS SLURM_JOB_ID SLURM_NNODES SLURM_CPUS_ON_NODE 2>/dev/null || true
# Slack from inside the Julia steps only in 'full' mode (plot_all/relFlux/
# dashboard post whenever a token is present).
if [ "{{ params.slack_mode }}" != "full" ]; then unset SLACK_TOKEN; fi
export SLACK_CHANNEL="{{ params.slack_channel }}"
export JULIA_NUM_THREADS=1
export OMP_NUM_THREADS=1
export AR_LOCAL_WORKERS="{{ params.workers }}"
LOGDIR="%(logdir)s"
mkdir -p "$LOGDIR"
"""


def step_cmd(step: str, cmd: str, tele: str,
             skip_exit_codes: dict | None = None,
             announce: str | None = None) -> str:
    """Wrap a chain step: log to <logdir>/<step>.log, append
    '<step>,<rc>,<wall_s>' to steps.csv (N1 raw material), tail the log into
    the Airflow log, propagate rc. skip_exit_codes maps a tool exit code to
    99 (BashOperator's skip_on_exit_code) so e.g. 'no exposures' skips
    cleanly instead of failing.

    announce: text echoed into the AIRFLOW task log before the step starts
    (the step's own output only reaches the Airflow log at the end, as a
    tail). Must not contain double quotes."""
    remap = ""
    for code, _ in (skip_exit_codes or {}).items():
        remap += f'if [ "$rc" -eq {code} ]; then rc=99; fi\n'
    preamble = STEP_PREAMBLE % {"logdir": xn("logdir", tele)}
    if announce:
        if '"' in announce:
            raise ValueError("announce text must not contain double quotes")
        preamble += (f'echo "$(date -u +%FT%TZ) {step}: {announce}"\n'
                     f'echo "{step}: full log (follow with tail -f): '
                     f'$LOGDIR/{step}.log"\n')
    return (
        preamble
        + f'START=$(date +%s)\n'
        + f'nice -n 10 {cmd} > "$LOGDIR/{step}.log" 2>&1\n'
        + 'rc=$?\n'
        + 'END=$(date +%s)\n'
        + remap
        + f'echo "{step},$rc,$((END-START))" >> "$LOGDIR/steps.csv"\n'
        + f'echo "--- last 40 lines of {step}.log ---"\n'
        + f'tail -n 40 "$LOGDIR/{step}.log"\n'
        + 'exit $rc\n')


def julia(script_rel: str, args: str) -> str:
    """A julia invocation matching run_all.sh conventions."""
    return (f"julia +{JULIA_VERSION} --project={AR_REPO} "
            f"{AR_REPO}/{script_rel} {args}")


# ---------------------------------------------------------------------------
# N1 metrics
# ---------------------------------------------------------------------------

NIGHT_METRICS_FIELDS = [
    "ts_utc", "run_kind", "dag_id", "run_id", "tele", "mjd", "mode",
    "workers", "n_steps", "n_steps_failed", "total_wall_s",
    "warn_no_wavecal", "warn_no_relflux", "warn_other",
    "n_ar2D", "n_ar2Dcal", "n_ar1Dcal", "n_ar1Dunical", "n_plots",
    "dashboard_ok",
]

STEP_METRICS_FIELDS = ["ts_utc", "run_id", "tele", "mjd", "step",
                       "exit_code", "wall_s"]


def _append_csv(path: str, fields: list[str], row: dict):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow(row)


def read_steps_csv(steps_csv: str) -> list[dict]:
    rows = []
    if os.path.exists(steps_csv):
        with open(steps_csv) as f:
            for line in f:
                parts = line.strip().split(",")
                if len(parts) == 3:
                    rows.append({"step": parts[0],
                                 "exit_code": int(parts[1]),
                                 "wall_s": int(parts[2])})
    return rows


WARN_CLASSES = {
    "warn_no_wavecal": re.compile(r"No wavecal found", re.I),
    "warn_no_relflux": re.compile(r"Could not find any useful relfluxing",
                                  re.I),
}


def census_warnings(logdir: str, since: float | None = None) -> dict:
    """Warning census over the night's step logs. `since` (epoch seconds):
    only logs modified at/after it are counted — step logs persist across
    retriggers of a night (only steps.csv is rotated), so without this a
    rerun's census would include stale logs from failed earlier attempts
    (cousin of the steps.csv phantom-failure bug, 2026-09-04)."""
    counts = {"warn_no_wavecal": 0, "warn_no_relflux": 0, "warn_other": 0}
    for log in sorted(glob.glob(os.path.join(logdir, "*.log"))):
        try:
            if since is not None and os.path.getmtime(log) < since:
                continue
            with open(log, errors="replace") as f:
                for line in f:
                    low = line.lower()
                    if "warning" not in low and "warn:" not in low:
                        continue
                    for key, rx in WARN_CLASSES.items():
                        if rx.search(line):
                            counts[key] += 1
                            break
                    else:
                        counts["warn_other"] += 1
        except OSError:
            pass
    return counts


def product_counts(paths: dict) -> dict:
    apred = paths["apred_dir"]
    plots = paths["plots_dir"]
    tele = paths["tele"]

    # apred/<mjd>/ is shared by both observatories, so count only this
    # observatory's products (filenames carry the telescope).
    def n(prefix):
        return len(glob.glob(os.path.join(apred, f"{prefix}_{tele}_*")))

    return {
        "n_ar2D": n("ar2D"),
        "n_ar2Dcal": n("ar2Dcal"),
        "n_ar1Dcal": n("ar1Dcal"),
        "n_ar1Dunical": n("ar1Dunical"),
        # plots/<mjd>/ is also shared by both observatories (found live on
        # lco 61286: its row counted apo's 1,135 plots too) — filter by the
        # telescope carried in every plot filename.
        "n_plots": len(glob.glob(os.path.join(plots, f"*_{tele}_*.png"))),
        "dashboard_ok": int(os.path.exists(
            os.path.join(plots, "dashboard.html"))),
    }


def collect_night_metrics(paths: dict, context) -> dict:
    """Assemble the per-night metrics row + step rows; append both tables."""
    p = _ctx_params(context)
    dag_run = context.get("dag_run")
    run_id = getattr(dag_run, "run_id", "?")
    dag_id = getattr(dag_run, "dag_id", "?")
    ts = datetime.now(timezone.utc).isoformat(timespec="seconds")

    steps = read_steps_csv(paths["steps_csv"])
    start = getattr(dag_run, "start_date", None)
    warn = census_warnings(paths["logdir"],
                           since=start.timestamp() if start else None)
    prod = product_counts(paths)

    metrics_dir = p.get("metrics_dir") or AR_METRICS_DIR
    row = {
        "ts_utc": ts, "run_kind": p.get("run_kind", "daily"),
        "dag_id": dag_id, "run_id": run_id,
        "tele": paths["tele"], "mjd": paths["mjd"],
        "mode": p.get("mode", AR_MODE_DEFAULT),
        "workers": p.get("workers", AR_WORKERS_DEFAULT),
        "n_steps": len(steps),
        "n_steps_failed": sum(1 for s in steps
                              if s["exit_code"] not in (0, 99)),
        "total_wall_s": sum(s["wall_s"] for s in steps),
        **warn, **prod,
    }
    _append_csv(os.path.join(metrics_dir, "daily_metrics.csv"),
                NIGHT_METRICS_FIELDS, row)
    for s in steps:
        _append_csv(os.path.join(metrics_dir, "step_metrics.csv"),
                    STEP_METRICS_FIELDS,
                    {"ts_utc": ts, "run_id": run_id, "tele": paths["tele"],
                     "mjd": paths["mjd"], **s})
    print("metrics row:", json.dumps(row))
    return row
