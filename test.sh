#!/usr/bin/env bash
# Run the varcode test suite with a memory- and CPU-aware pytest-xdist
# worker count. Running several suites concurrently can exhaust memory,
# so we cap workers at min(cpu_reserve, available_RAM / PER_WORKER_GB).
# xdist is optional — fall back to serial pytest when it isn't installed.
#
# Each run gets its own pytest --basetemp under $TMPDIR, removed when the
# tests pass and kept (with its path logged) when they fail. pytest's default
# keeps only the three newest $TMPDIR/pytest-of-$USER/pytest-N directories,
# so other runs on the same machine could delete a running suite's tmp_path
# directories (#718). A --basetemp passed as an argument or in
# PYTEST_ADDOPTS is used instead.
#
# When pytest-xdist is installed, --dist=worksteal is added unless --dist or
# -d is already supplied, preventing large tail benchmarks from stranding on a
# single worker (#747). On Python 3.12+, COVERAGE_CORE defaults to sysmon
# (PEP 669) when unset to avoid CTracer overhead on whole-cohort fixtures.
#
# Tunables (env vars):
#   PER_WORKER_GB    per-worker memory budget in GB (default: 1.5)
#   TEST_SH_MIN      floor on workers (default: 1)
#   TEST_SH_MAX      hard ceiling on workers (default: unset)

set -eo pipefail

PER_WORKER_GB="${PER_WORKER_GB:-1.5}"
TEST_SH_MIN="${TEST_SH_MIN:-1}"
TEST_SH_MAX="${TEST_SH_MAX:-0}"

log() { printf '[test.sh] %s\n' "$*" >&2; }

case "$(uname -s)" in
    Darwin) OS=macos ;;
    Linux)  OS=linux ;;
    *)      OS=unknown ;;
esac

cpu_count() {
    local n=""
    if command -v getconf >/dev/null 2>&1; then
        n=$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)
    fi
    if [[ -z "$n" && "$OS" == "macos" ]]; then
        n=$(sysctl -n hw.logicalcpu 2>/dev/null || true)
    fi
    if [[ -z "$n" && -r /proc/cpuinfo ]]; then
        n=$(grep -c '^processor' /proc/cpuinfo 2>/dev/null || true)
    fi
    if [[ -z "$n" || "$n" -lt 1 ]]; then n=1; fi
    echo "$n"
}

cpu_cap() {
    local c="$1"
    if   (( c <= 1 )); then echo 1
    elif (( c <= 3 )); then echo $(( c - 1 ))
    else                    echo $(( c - 2 ))
    fi
}

mac_available_bytes() {
    local page_size
    page_size=$(sysctl -n hw.pagesize 2>/dev/null) || return 1
    vm_stat 2>/dev/null | awk -v ps="$page_size" '
        /Pages free/        { gsub(/\./, "", $3); free     = $3 }
        /Pages inactive/    { gsub(/\./, "", $3); inactive = $3 }
        /Pages speculative/ { gsub(/\./, "", $3); spec     = $3 }
        END { print (free + inactive + spec) * ps }
    '
}

linux_available_bytes() {
    [[ -r /proc/meminfo ]] || return 1
    awk '
        /^MemAvailable:/ { print $2 * 1024; found=1; exit }
        END              { if (!found) exit 1 }
    ' /proc/meminfo
}

available_bytes() {
    case "$OS" in
        macos) mac_available_bytes ;;
        linux) linux_available_bytes ;;
        *)     return 1 ;;
    esac
}

CPUS=$(cpu_count)
CPU_CAP=$(cpu_cap "$CPUS")

avail=""
if avail=$(available_bytes 2>/dev/null) && [[ -n "$avail" ]]; then
    MEM_CAP=$(awk -v b="$avail" -v g="$PER_WORKER_GB" 'BEGIN {
        n = int(b / 1024^3 / g)
        if (n < 1) n = 1
        print n
    }')
    AVAIL_GB=$(awk -v b="$avail" 'BEGIN { printf "%.1f", b / 1024^3 }')
    mem_note="ram_free=${AVAIL_GB}GB mem_cap=${MEM_CAP}"
else
    MEM_CAP=$CPU_CAP
    mem_note="ram_free=? (probe unavailable) mem_cap=cpu_cap"
fi

if (( CPU_CAP < MEM_CAP )); then WORKERS=$CPU_CAP; else WORKERS=$MEM_CAP; fi
if (( TEST_SH_MAX > 0 && WORKERS > TEST_SH_MAX )); then WORKERS=$TEST_SH_MAX; fi
if (( WORKERS < TEST_SH_MIN )); then WORKERS=$TEST_SH_MIN; fi

BASETEMP=""
BASETEMP_FLAGS=()
case " $* ${PYTEST_ADDOPTS:-} " in
    *" --basetemp"*) ;;
    *)
        tmp_root="${TMPDIR:-/tmp}"
        BASETEMP=$(mktemp -d "${tmp_root%/}/varcode-pytest.XXXXXX")
        BASETEMP_FLAGS=(--basetemp "$BASETEMP")
        ;;
esac

COV_FLAGS=(--cov=varcode/ --cov-report=term-missing)
case " $* ${PYTEST_ADDOPTS:-} " in
    *" --no-cov "*)
        COV_FLAGS=()
        ;;
    *)
        if [[ -z "${COVERAGE_CORE:-}" ]] && python -c "import sys; raise SystemExit(sys.version_info < (3, 12))" 2>/dev/null; then
            export COVERAGE_CORE=sysmon
        fi
        ;;
esac

XDIST_FLAGS=()
if python -c "import xdist" 2>/dev/null; then
    XDIST_FLAGS=(-n "$WORKERS")
    case " $* ${PYTEST_ADDOPTS:-} " in
        *" --dist"*|*" -d "*) ;;
        *) XDIST_FLAGS+=(--dist=worksteal) ;;
    esac
    log "platform=${OS} cpus=${CPUS} cpu_cap=${CPU_CAP} ${mem_note} per_worker=${PER_WORKER_GB}GB"
    log "workers=${WORKERS} coverage_core=${COVERAGE_CORE:-default} → python -m pytest ${XDIST_FLAGS[*]} ${BASETEMP_FLAGS[*]} ${COV_FLAGS[*]} tests $*"
else
    log "platform=${OS} cpus=${CPUS} coverage_core=${COVERAGE_CORE:-default} (pytest-xdist not installed; running serial)"
    log "→ python -m pytest ${BASETEMP_FLAGS[*]} ${COV_FLAGS[*]} tests $*"
fi

status=0
python -m pytest "${XDIST_FLAGS[@]}" "${BASETEMP_FLAGS[@]}" \
    "${COV_FLAGS[@]}" tests "$@" || status=$?
if [[ -n "$BASETEMP" ]]; then
    if (( status == 0 )); then
        rm -rf -- "$BASETEMP"
    else
        log "kept this run's temporary files in $BASETEMP"
    fi
fi
exit "$status"
