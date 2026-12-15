# Explain evidence and its limits

A helpful response has five parts:

1. **Question:** which explicit assertion is being compared with which exact files?
2. **Execution:** command, exit code, checker version/hash, input hashes and output path.
3. **Findings:** `kind`, locus/marker, expected and observed value; reference the actual TSV.
4. **Coverage:** all four counts and any excluded claim types. A set of checks is not a count
   of unique markers or independent samples. Nonempty/all-supported here says nothing about
   assertions left out before the checker was called.
5. **Next step:** curator review of a numbering/reference/strand issue, provision of missing
   annotation, or a declared supported subset. Do not offer an automatic phenotype decision.

## Required distinctions

- `mismatch`: supplied assertion disagrees with supplied sequence/annotation; the source paper
  is not automatically wrong.
- `not_found`: the required evidence/identifier did not resolve; not biological gene absence.
- `unsupported`: implementation cannot check that representation; not a successful check.
- Execution error: malformed inputs, failed process, missing report or inconsistent counters;
  report it separately rather than fabricating one of the biological outcomes.
- Injected error: useful regression control, not an error independently discovered in a catalogue.
- Adapter defect: field/coordinate conversion bug, not a source-database error.

Historical WHO summary has PASS with 210 unsupported HGVS and 48,739 unsupported VCF rows.
Keep the original result intact, but do not present it as whole-catalogue PASS. The helper
returns a separate INCOMPLETE scoped status in that case. The helper is ordinary tested
Python code, not a newly proved Lean component or a complete release gate.

## Protein/release wrapper is different

`cloud/release_audit.py` wraps protein comparison or byte integrity and writes a platform
step summary. It is not the generic CLI's `counts` schema, and `report_scope.py` rejects it.
Read its protein MATCH/MISMATCH/UNRESOLVED/UNSUPPORTED counts and report scope explicitly;
do not relabel an integrity PASS as a reference-residue result.

## No extra service

The skill contains instructions, references, templates and one report helper. It does not
call an LLM/API, ship model weights, launch background agents, or install a checker. An
assistant that already supports instruction skills supplies its own execution environment.
No agent-following or usability benchmark has been performed; deterministic helper tests
are not evidence that an agent always follows these instructions correctly.
