"""Verify how test.sh invokes pytest, using a stand-in python on PATH."""

import os
from pathlib import Path
import subprocess

import pytest

TEST_SH = Path(__file__).resolve().parents[1] / "test.sh"

# Records pytest's arguments, COVERAGE_CORE, and whether the --basetemp
# directory exists while "pytest" runs, then exits with $PYTEST_STATUS.
# "python -c" handles test.sh's xdist and Python >= 3.12 probes.
STAND_IN_PYTHON = """#!/bin/sh
if [ "$1" = "-c" ]; then
    case "$2" in
        *xdist*) exit "$PROBE_STATUS" ;;
        *version_info*) exit "$SYSMON_STATUS" ;;
    esac
    exit 1
fi
printf "%s\\n" "$@" > "$PYTHON_ARGS"
printf "%s" "${COVERAGE_CORE:-}" > "$PYTHON_ARGS.coverage-core"
previous=""
for argument in "$@"; do
    if [ "$previous" = "--basetemp" ] && [ -d "$argument" ]; then
        : > "$PYTHON_ARGS.basetemp-existed"
    fi
    previous="$argument"
done
exit "$PYTEST_STATUS"
"""


def run_test_script(
        tmp_path, *arguments, probe_status=1, sysmon_status=0, pytest_status=0, **environment):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    interpreter = bin_dir / "python"
    interpreter.write_text(STAND_IN_PYTHON)
    interpreter.chmod(0o755)
    unrelated_pytest = bin_dir / "pytest"
    unrelated_pytest.write_text('#!/bin/sh\nexit 99\n')
    unrelated_pytest.chmod(0o755)
    temp_root = tmp_path / "tmp"
    temp_root.mkdir()
    args_file = tmp_path / "python-args"
    env = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ["PATH"],
               PROBE_STATUS=str(probe_status), SYSMON_STATUS=str(sysmon_status),
               PYTEST_STATUS=str(pytest_status),
               PYTHON_ARGS=str(args_file), TMPDIR=str(temp_root),
               TEST_SH_MAX="1", TEST_SH_MIN="1", PER_WORKER_GB="1.5")
    env.pop("PYTEST_ADDOPTS", None)
    env.pop("COVERAGE_CORE", None)
    env.update(environment)
    result = subprocess.run(["bash", str(TEST_SH), *arguments],
                            env=env, capture_output=True, text=True)
    coverage_core = (tmp_path / "python-args.coverage-core").read_text()
    return result, args_file.read_text().splitlines(), temp_root, coverage_core


def test_failed_lock_acquisition_never_starts_pytest(tmp_path):
    # Simulate an interrupted waiter using a private lock file. A failed
    # helper must not let the test process run alongside the lock holder.
    waiter = tmp_path / "python3"
    waiter.write_text("#!/bin/sh\nexit 143\n")
    waiter.chmod(0o755)
    interpreter = tmp_path / "python"
    interpreter.write_text(STAND_IN_PYTHON)
    interpreter.chmod(0o755)
    args_file = tmp_path / "args"
    env = dict(os.environ, CI="", GITHUB_ACTIONS="", OPENVAX_TEST_LOCK_OWNER="",
               TEST_SH_ALLOW_CONCURRENT="0", OPENVAX_TEST_LOCK_FILE=str(tmp_path / "lock"),
               PATH=str(tmp_path) + os.pathsep + os.environ["PATH"],
               PYTHON_ARGS=str(args_file), PYTEST_STATUS="0")
    result = subprocess.run(["bash", str(TEST_SH)], env=env, capture_output=True, text=True)
    assert result.returncode == 143
    assert "failed to acquire the shared test lock" in result.stderr
    assert not args_file.exists()


@pytest.mark.parametrize("has_xdist", [False, True])
def test_test_script_uses_one_interpreter(tmp_path, has_xdist):
    result, args, _, _ = run_test_script(
        tmp_path, "-k", "a or b", probe_status=0 if has_xdist else 1, pytest_status=17)
    assert result.returncode == 17, result.stderr
    assert args[:2] == ["-m", "pytest"]
    assert "-n" not in args
    assert "--dist=worksteal" not in args
    assert "--max-worker-restart=0" not in args
    assert args[-2:] == ["-k", "a or b"]


@pytest.mark.parametrize("bad_args", [
    ["-n", "auto"],
    ["-nauto"],
    ["-n", "logical"],
    ["--numprocesses=auto"],
    ["-n", "99"],
])
def test_unsafe_xdist_worker_override_is_refused(tmp_path, bad_args):
    result = subprocess.run(
        ["bash", str(TEST_SH), *bad_args],
        env=dict(os.environ, TEST_SH_MAX="1", TEST_SH_MIN="1", TEST_SH_ALLOW_CONCURRENT="1"),
        capture_output=True,
        text=True,
    )
    assert result.returncode == 64
    assert "refusing -n" in result.stderr


@pytest.mark.parametrize("pytest_status", [0, 1])
def test_each_run_gets_its_own_temp_directory(tmp_path, pytest_status):
    # pytest's shared $TMPDIR/pytest-of-$USER keeps only three runs, so other
    # runs could delete this one's tmp_path directories (#718).
    result, args, temp_root, _ = run_test_script(tmp_path, pytest_status=pytest_status)
    assert result.returncode == pytest_status, result.stderr
    assert args.count("--basetemp") == 1
    basetemp = Path(args[args.index("--basetemp") + 1])
    assert basetemp.parent == temp_root
    assert basetemp.name.startswith("varcode-pytest.")
    assert (tmp_path / "python-args.basetemp-existed").exists()
    # Removed after passing tests; kept, with its path logged, after failures.
    assert basetemp.exists() is (pytest_status != 0)
    kept = "kept this run's temporary files in %s\n" % basetemp
    assert (kept in result.stderr) is (pytest_status != 0)


@pytest.mark.parametrize("arguments,environment", [
    (["--basetemp", "CHOSEN"], {}),
    (["--basetemp=CHOSEN"], {}),
    ([], {"PYTEST_ADDOPTS": "-q --basetemp=CHOSEN"}),
])
def test_a_chosen_basetemp_is_used_instead(tmp_path, arguments, environment):
    chosen = str(tmp_path / "chosen")
    arguments = [a.replace("CHOSEN", chosen) for a in arguments]
    environment = {k: v.replace("CHOSEN", chosen) for k, v in environment.items()}
    result, args, temp_root, _ = run_test_script(tmp_path, *arguments, **environment)
    assert result.returncode == 0, result.stderr
    assert [a for a in args if a.startswith("--basetemp")] == [
        a for a in arguments if a.startswith("--basetemp")]
    assert list(temp_root.iterdir()) == []


@pytest.mark.parametrize("arguments,environment", [
    (["--dist", "loadfile"], {}),
    (["--dist=load"], {}),
    (["-d"], {}),
    ([], {"PYTEST_ADDOPTS": "--dist=each"}),
])
def test_explicit_xdist_distribution_is_not_overridden(tmp_path, arguments, environment):
    result, args, _, _ = run_test_script(
        tmp_path, *arguments, probe_status=0, TEST_SH_MIN="2", TEST_SH_MAX="2", **environment)
    assert result.returncode == 0, result.stderr
    assert "-n" in args
    assert "--dist=worksteal" not in args


@pytest.mark.parametrize("sysmon_status,environment,expected", [
    (0, {}, "sysmon"),
    (1, {}, ""),
    (0, {"COVERAGE_CORE": "ctrace"}, "ctrace"),
    (1, {"COVERAGE_CORE": "ctrace"}, "ctrace"),
])
def test_coverage_core_defaults_to_sysmon_on_python_312_plus(
        tmp_path, sysmon_status, environment, expected):
    result, _, _, coverage_core = run_test_script(
        tmp_path, sysmon_status=sysmon_status, **environment)
    assert result.returncode == 0, result.stderr
    assert coverage_core == expected


def test_two_slots_enable_bounded_parallelism(tmp_path):
    result, args, _, _ = run_test_script(tmp_path, probe_status=0, TEST_SH_MIN="2", TEST_SH_MAX="2")
    assert result.returncode == 0, result.stderr
    assert args[args.index("-n") + 1] == "2"
    assert "--dist=worksteal" in args
    assert "--max-worker-restart=0" in args
