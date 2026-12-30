#!/usr/bin/env bash
# ExecStopPost= of airflow-standalone.service: keep the reason of a failed
# exit somewhere readable (the account cannot read the systemd journal).
#
#   record_service_exit.sh CAPTURE LOGDIR
#
# CAPTURE is the service's stdout+stderr (StandardOutput=append:, on the
# host-local tmpfs). On failure, a dated line with systemd's
# $SERVICE_RESULT/$EXIT_CODE/$EXIT_STATUS and the end of CAPTURE go to
# LOGDIR/service_exits.<host>.log, which is cut to its last 512 KiB when it
# passes 1 MiB. CAPTURE then becomes CAPTURE.prev (one generation), so every
# start begins with an empty file. Files are private (umask 077): the output
# can contain Airflow's generated UI password.
set -u
umask 077
capture="$1"
logdir="$2"

if [ "${SERVICE_RESULT:-unknown}" != success ]; then
  mkdir -p "$logdir"
  log="$logdir/service_exits.$(hostname -s).log"
  {
    echo "=== $(date '+%Y-%m-%d %H:%M:%S %Z') result=${SERVICE_RESULT:-?}" \
         "exit=${EXIT_CODE:-?}/${EXIT_STATUS:-?}, last output:"
    [ ! -f "$capture" ] || tail -n 100 "$capture" | tail -c 16384
    echo
  } >> "$log"
  if [ "$(stat -c %s "$log")" -gt 1048576 ]; then
    tail -c 524288 "$log" > "$log.tmp" && mv -f "$log.tmp" "$log"
  fi
fi
[ ! -f "$capture" ] || mv -f "$capture" "$capture.prev"
