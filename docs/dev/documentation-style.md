# Documentation style

Write for someone annotating genomic variants, inspecting predicted transcripts
and proteins, and interpreting uncertainty. Follow the
[mhctools writing guide](https://github.com/openvax/mhctools/blob/fd4f3d6/docs/dev/documentation-style.md)
and its [quiet typography](https://github.com/openvax/mhctools/blob/fd4f3d6/docs/stylesheets/docs.css).
The site uses [MkDocs](https://www.mkdocs.org/) with
[Material](https://squidfunk.github.io/mkdocs-material/) and
[mkdocstrings](https://mkdocstrings.github.io/).

## Structure

- The [home page](../index.md) introduces Varcode, shows installation and a
  short first-run example, and routes readers to task guides.
- [Getting started](../getting_started.md) walks from reference setup through
  single-variant and file annotation, saving results, and coordinate rules.
- Task guides explain one workflow at a time (splice variants, structural
  variants, germline context, phasing, transforms, noncanonical ORFs).
- Reference pages provide complete signatures, parameters, return contracts,
  and effect classes.

Use descriptive headings organized around reader tasks. Avoid repeating the
sidebar in the page body. Use compact comparison tables with short cells; move
long explanations below the table or onto a linked reference page.

## Prose and literal syntax

Keep scientific qualifications beside the result they constrain: predictions
are per transcript, priority ordering reflects severity rather than likelihood,
`None` means unknown rather than unchanged, and predicted proteins are not
evidence of expression.

Use ordinary text for biological concepts, units, and library names; link
library names on first use in a section and in comparison tables. Reserve
inline code for literal API symbols, parameters, fields, values, and commands.

| Use code | Use ordinary text |
|---|---|
| `Variant`, `load_vcf()`, `effects()` | Varcode, [PyEnsembl](https://github.com/openvax/pyensembl), [Isovar](https://github.com/openvax/isovar) |
| `genome=81`, `transcript_filter=`, `parse_structural_variants=True` | Reference assembly, Ensembl release, transcript biotype |
| `mutant_protein_sequence`, `candidates`, `short_description` | Missense substitution, frameshift, splice donor, exon skip |
| `None`, `"p.L159M"`, `"GRCh38:81"` | 1-based genomic coordinates, 0-based Python offsets, amino acids |
| `varcode effects --genome GRCh38 --vcf variants.vcf` | Command-line interface, CSV summary |

Do not combine bold and inline code styling just to emphasize a field or symbol
name; explain it in a sentence or give it a row in a table.

## Describing variant consequences

Write “complex variant” in reader-facing text. Keep caller codes in raw
records and machine-readable fields.

Use the [structural variant terminology](../structural_variants.md#interpret-a-structural-call).
Name the specific information available, such as breakpoint locations,
breakend orientations, adjacencies, exon intervals or splice sites.
Reserve *allele structure* for the arrangement of DNA segments. When two
calls are equivalent, say whether they share an allele sequence, transcript
structure, transcript sequence or protein product. State separately which
properties remain unknown.

## Examples and presentation

Prefer complete, copyable examples with imports and pinned reference releases
(for example Ensembl 81 for GRCh38). Keep reader-facing examples exercised by
`tests/test_documentation_examples.py`, which runs code blocks directly from
the Markdown files.

Use the site's system-font stylesheet (`docs/stylesheets/docs.css`), readable
line lengths, and restrained headings. Add a callout only when the reader needs
a distinct note or warning to use an example safely. Preserve existing page
URLs and linked heading anchors when reorganizing content.

## Checks

Before submitting documentation changes, run from the repository root:

```bash
./lint.sh
./test.sh tests/test_documentation_examples.py
mkdocs build --strict
```

Review the built first-run and API reference pages with `mkdocs serve` at both
desktop and narrow widths, checking long signatures and tables. See
[API and documentation maintenance](api-quality.md) for docstring and typing
conventions.
