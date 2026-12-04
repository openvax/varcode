#!/bin/bash
set -o errexit

PYTHON_BIN="${PYTHON:-python}"
PYTHON_EXE="$("${PYTHON_BIN}" -c 'import sys; print(sys.executable)')"
"${PYTHON_BIN}" -m ruff check varcode/ tests/
"${PYTHON_BIN}" -m ty check --python "${PYTHON_EXE}" --error-on-warning

echo 'Passes ruff and ty checks'
