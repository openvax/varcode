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

"""Command-line interface package for Varcode."""

from .effect_args import EffectRequest, add_effect_annotation_args, effect_request_from_args
from .variant_args import (
    add_germline_args,
    add_variant_args,
    collection_raise_on_error_from_args,
    germline_context_from_args,
    make_variants_parser,
    variant_collection_from_args,
)

__all__ = [
    "EffectRequest",
    "add_effect_annotation_args",
    "effect_request_from_args",
    "add_germline_args",
    "add_variant_args",
    "collection_raise_on_error_from_args",
    "germline_context_from_args",
    "make_variants_parser",
    "variant_collection_from_args",
]
