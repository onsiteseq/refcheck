#!/usr/bin/env bash
# Reference templates, NOT a script to run. Copy only the relevant command and supply actual paths.
# REFCHECK_ROOT: directory containing lakefile.toml, not the installed skill directory.
# OUT must be a new output directory. Stop rather than overwriting existing evidence.
return 0 2>/dev/null || exit 0

# Marker checks. Add --locus-table cytb=4 only when required by that locus's biology.
"$REFCHECK_ROOT/.lake/build/bin/refcheck" markers \
  --fasta "$FASTA" --gff "$GFF" --markers "$MARKERS" --table 1 --out "$OUT"

# Genome-position checks. Add --genbank "$GENBANK" for annotated residue assertions.
# Add --circular only when the supplied reference represents a circular genome.
"$REFCHECK_ROOT/.lake/build/bin/refcheck" genome \
  --fasta "$FASTA" --claims "$CLAIMS_TSV" --out "$OUT"

# Explicit versioned protein assertions; INPUT contains reference_claims.json.
python3 -I -B "$REFCHECK_ROOT/cloud/release_audit.py" --input "$INPUT" --out "$OUT" \
  --claims-bin "$REFCHECK_ROOT/.lake/build/bin/refcheck_claims" \
  --smoke "$REFCHECK_ROOT/.lake/build/bin/refcheck_smoke"

# Generic CLI report coverage; not the platform protein/integrity wrapper's summary schema.
python3 -I -B "$SKILL_DIR/scripts/report_scope.py" "$OUT/summary.json"
