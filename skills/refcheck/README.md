# RefCheck instruction skill — 0.1.0

An optional agent-facing entry point to the existing local checker: choose the interface,
prepare explicit assertions, execute the checker, explain coverage. No new LLM/API service,
model weights, caller or biological interpretation engine is introduced.

## Install from a reviewed local copy

For Claude Code, copy this entire directory into a **new** project-local
`.claude/skills/refcheck/` directory or user-local `~/.claude/skills/refcheck/` directory.
Inspect any existing target first; do not overwrite a different skill. Restart/reload the
client if needed for discovery. The skill name is `refcheck`; use `/refcheck` in a client
that has discovered it, or ask it to check reference–catalogue consistency. Other clients
can use the same `SKILL.md` only if they support this format; their discovery was not tested.

This repository does not install the skill globally. It does not register it in the current
conversation's skill list. Lean and the RefCheck checkout are separate prerequisites.
Give the agent the actual checker source path and your data paths; relative paths inside
an installed skill refer to the skill, not automatically to the checker repository.

Examples:

- «Запусти три случая Alternaria и объясни отличие PASS, MISMATCH и INCOMPLETE».
- «Проверь эту таблицу маркеров по этому FASTA/GFF; не меняй исходные утверждения».
- «В отчёте PASS, но есть unsupported. Что именно проверено, а что нет?»

## Included files

- `SKILL.md`: short operating instructions and boundaries.
- `references/`: interface selection and evidence interpretation.
- `templates/commands.sh`: non-executing command examples with explicit placeholders.
- `scripts/report_scope.py`: read-only coverage helper for generic `refcheck` CLI summaries.

The helper preserves the original verdict and emits a separate conservative `scoped_status`:
exit 0 = nonempty/all-supported reported consistency; 1 = mismatch; 3 = missing/unsupported;
2 = invalid or wrong report format. It is not a full pre-build gate: it does not prove the
report against input files, enumerate assertions omitted upstream, or validate phenotype.
See `references/reporting.md` for the difference from protein/release wrapper reports.

Deterministic tests cover the helper against actual recorded Alternaria and WHO results,
malformed counts and incorrect schemas. They do not evaluate how reliably an LLM follows
the skill; no such agent benchmark or claim of new biological accuracy is made.

The design follows the lightweight instruction/reference/template pattern illustrated by
[Clair-skills](https://github.com/HKU-BAL/Clair-skills). The text and helper here were written
for RefCheck, not copied from that repository. Public RefCheck licensing remains undecided;
including a skill does not grant a new license to the project or its source data.
