# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Shared pytest fixtures for the varcode test suite."""

import pytest

import varcode
import varcode.reference as _reference
from pyensembl import cached_release as _cached_release


# Match the suite's shared GRCh38 fixtures in tests/data.py. Choosing a test
# reference must not inspect .db (which can download missing files) or depend
# on unrelated installations in the user's cache (#493). CI and CONTRIBUTING
# explicitly install release 81; tests needing another release select it.
_original_reference_resolver = _reference.get_genome_for_ensembl_reference_name


def _resolve_test_reference(reference_name):
    if reference_name == "GRCh38":
        return _cached_release(81)
    return _original_reference_resolver(reference_name)


_reference.get_genome_for_ensembl_reference_name = _resolve_test_reference


def pytest_addoption(parser):
    parser.addoption(
        "--annotator",
        action="store",
        default=None,
        help="Run the test suite under a registered custom annotator name.",
    )


@pytest.fixture(autouse=True)
def annotator_scope(request):
    """When ``--annotator=<name>`` is passed on the CLI, temporarily
    set it as the default for every test. Otherwise no-op.
    """
    name = request.config.getoption("--annotator")
    if name is not None:
        with varcode.use_annotator(name):
            yield
    else:
        yield


def pytest_configure(config):
    """Refresh installed indexes once before collection and xdist worker startup."""
    import os

    if hasattr(config, "workerinput") or config.option.collectonly or "PYTEST_CURRENT_TEST" in os.environ:
        return

    from pathlib import Path

    from pyensembl import EnsemblRelease

    manifest = Path(__file__).resolve().parents[1] / ".github" / "ensembl-releases.txt"
    releases = (line.split() for line in manifest.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#"))
    for species, release in releases:
        with EnsemblRelease(int(release) if release.isdigit() else release, species=species) as genome:
            # Missing or read-only installations may be intentional. Never download here.
            state = genome.inspect_data()
            if not state["installed"]:
                continue
            database = state["files"]["gtf_index"].path
            if os.access(database, os.W_OK) and os.access(os.path.dirname(database), os.W_OK):
                genome.upgrade_index()
