"""Validate biallelic, exonic SNV records from Ensembl VEP JSON output."""

import json

from .effect_candidates import EffectCandidate
from .effects import EffectCollection, Unresolved
from .effects.codon_tables import codon_table_for_transcript
from .mutant_transcript import resolve_variant_edit
from .variant import Variant


def validate_coding_change(tx, edit, row):
    """Check optional one-based coding coordinates and translated single codons."""
    fields = ("cds_start", "cds_end", "protein_start", "protein_end", "codons", "amino_acids")
    if not any(key in row for key in fields):
        return
    if not tx.contains_start_codon or not tx.coding_sequence:
        raise ValueError("VEP coding fields require a resolved coding start")
    offset = edit.cdna_start - min(tx.start_codon_spliced_offsets)
    protein, base = divmod(offset, 3)
    codon = tx.coding_sequence[3 * protein:3 * protein + 3]
    if offset < 0 or len(codon) != 3 or set(codon) - set("ACGT"):
        raise ValueError("VEP coding position outside a resolved codon")
    alt = codon[:base] + edit.alt_bases + codon[base+1:]
    table = codon_table_for_transcript(tx)
    ref_aa, alt_aa = (table.forward_table.get(c, "*") for c in (codon, alt))
    expected = {
        "cds_start": offset + 1, "cds_end": offset + 1,
        "protein_start": protein + 1, "protein_end": protein + 1,
        "codons": f"{codon}/{alt}",
        "amino_acids": ref_aa if ref_aa == alt_aa else f"{ref_aa}/{alt_aa}",
    }
    for key, value in expected.items():
        if key in row:
            observed = row[key]
            if key == "codons" and isinstance(observed, str):
                observed = observed.upper()
            if type(observed) is not type(value) or observed != value:
                raise ValueError(f"VEP {key} disagrees with {tx.id}")


def import_vep_json(variant: Variant, record: str | bytes, *, release: int) -> EffectCollection:
    """Bind one native Ensembl VEP JSON line to a known SNV and its transcripts.

    Parameters
    ----------
    variant : Variant
        Biallelic forward-reference SNV with an installed Ensembl annotation.
    record : str or bytes
        One VEP JSON object with assembly_name, one-based closed genomic
        coordinates and exonic transcript_consequences with cDNA positions.
    release : int
        Ensembl cache release used by the producer. This value must match
        the annotation on the supplied variant.

    Returns
    -------
    EffectCollection
        One externally sourced candidate per transcript interpretation in
        producer order, including repeated interpretations. Each Unresolved
        wrapper leaves Varcode's protein prediction unknown. Candidate evidence
        contains the original JSON, row index and native fields. Scores retain
        their VEP meanings. No RNA evidence or probability is inferred.

    Raises
    ------
    ValueError
        Unsupported variant, missing transcript interpretation, incompatible
        release, allele, transcript, position or sequence. No partial import.
    """
    raw = record.decode("utf-8") if isinstance(record, bytes) else record
    data = json.loads(raw)
    genome = variant.genome
    if not isinstance(data, dict) or not variant.is_snv or set(variant.ref + variant.alt) - set("ACGT"):
        raise ValueError("Expected one VEP JSON object for a biallelic SNV")
    if (type(release) is not int or genome.annotation_name != "ensembl"
            or str(genome.annotation_version) != str(release) or data.get("assembly_name") != variant.reference_name):
        raise ValueError("VEP assembly or annotation release mismatch")
    expected = {"seq_region_name": variant.contig, "start": variant.start, "end": variant.end,
                "strand": 1, "allele_string": f"{variant.ref}/{variant.alt}"}
    if any(type(data.get(k)) is not type(v) or data[k] != v for k, v in expected.items()):
        raise ValueError("VEP genomic position, strand or alleles disagree with the variant")
    rows = data.get("transcript_consequences")
    if not isinstance(rows, list) or not rows:
        raise ValueError("Expected nonempty VEP transcript_consequences")
    effects = []
    for index, row in enumerate(rows):
        if not isinstance(row, dict) or not isinstance(row.get("transcript_id"), str):
            raise ValueError(f"Missing VEP transcript identity at row {index}")
        terms = row.get("consequence_terms")
        if not isinstance(terms, list) or not terms or not all(isinstance(t, str) and t for t in terms):
            raise ValueError(f"Invalid VEP consequence_terms at row {index}")
        tx = genome.transcript_by_id(row["transcript_id"])
        if (tx.id != row["transcript_id"] or tx.contig != variant.contig or tx.gene_id != row.get("gene_id")
                or row.get("variant_allele") != variant.alt or type(row.get("strand")) is not int
                or row["strand"] != (1 if tx.strand == "+" else -1) or not tx.sequence):
            raise ValueError(f"Incompatible VEP transcript or allele at row {index}")
        resolved = resolve_variant_edit(variant, tx, tx.sequence)
        if resolved is None:
            raise ValueError(f"Incompatible reference sequence or non-exonic allele on {tx.id}")
        edit, _ = resolved
        if any(type(row.get(k)) is not int or row[k] != edit.cdna_start + 1 for k in ("cdna_start", "cdna_end")):
            raise ValueError(f"VEP cDNA position disagrees with {tx.id}")
        validate_coding_change(tx, edit, row)
        effect = Unresolved(variant, tx, "external_annotation", details={"consequence_terms": terms})
        effect.candidates = (EffectCandidate(effect, source="ensembl.vep", evidence={
            "evidence_kind": "external_annotation", "release": release, "record": raw,
            "row_index": index, "transcript_consequence": row,
        }),)
        effects.append(effect)
    return EffectCollection(effects, distinct=False, sort_key=False, annotator="ensembl.vep",
                            annotator_version=str(release))
