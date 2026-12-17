# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#         http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

from varcode import Variant
from varcode.effects import PrematureStop, effect_priority


def test_STAT1_stop_gain_at_exon_boundary():
    # Preserve the stop-gain ranking while retaining splice alternatives.
    stat1_variant = Variant("2", "191872291", "G", "A", "GRCh37")
    effects = stat1_variant.effects()
    top_effect = effects.top_priority_effect()
    assert isinstance(top_effect, PrematureStop)
    assert any("exon_skip" in c.mechanisms for c in top_effect.candidates)
    assert effect_priority(top_effect) == effect_priority(
        PrematureStop(stat1_variant, top_effect.transcript, 0, "Q", "")
    )
