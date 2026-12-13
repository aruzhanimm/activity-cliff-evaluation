# Documentation

Paths quoted inside these documents are **relative to the repository root**, not to the file
they appear in.

## Read in this order

| # | file | what it is |
|---|---|---|
| 1 | **`CONTRIBUTIONS.md`** | **Start here.** Original contributions, replications of published work, negative results and limitations — four strictly separated lists. A claim appears in exactly one of them, and every entry carries the partition it was measured on, how many cells it rests on, and the file it can be checked against. |
| 2 | `docs/reports/FINAL_INDEPENDENT_AUDIT.md` | The independent audit that closed the research phase: what was checked, what was wrong, what was repaired. |
| 3 | `DERIVATIONS.md` | Every mathematical step, with each assumption stated at the point where it is used. |
| 4 | `PROTOCOLS.md` | The experimental protocol as executed, at methods-section detail. |
| 5 | `REPRODUCIBILITY.md` | Environments, data hashes, the command sequence, and the evidence that the artefacts are complete and correctly joined. |
| 6 | `KNOWN_DISCREPANCIES.md` | Small differences between tables that report the same quantity, each traced to its cause, with a statement of which file to quote. |

## Pre-registrations

`protocols/` holds the three protocols as they were written **before** the frozen test evaluation
ran:

| file | scope |
|---|---|
| `PROTOCOL.md` | the frozen test evaluation, its endpoints, and deviation D1 (the withdrawal of the graph family) |
| `PROTOCOL_FRONTIER.md` | deviation amplification |
| `PROTOCOL_NDSE.md` | the stratification comparison. **Section 8 records the one correction made to a protocol after the fact**: the sizing rule originally called "prospective" was found to depend on the evaluated labels indirectly, and a genuinely leakage-free rule was added |

Where a protocol and `PROTOCOLS.md` differ, the protocol governs.

## Reports

`reports/` holds the full research record. These are working scientific documents rather than
polished prose, and they are kept because the corrections in them are part of the result.

| file | what it is |
|---|---|
| `FINAL_RESEARCH_REPORT.md` | the research report |
| `FINAL_INDEPENDENT_AUDIT.md` | the independent audit |
| `FINDINGS.md` | every finding with its partition and its interval |
| `PROVENANCE.md` | which partition every reported number came from. Read before quoting any number |
| `RESEARCH_HISTORY.md` | all 26 corrections made during the study, each with its reason |
| `LEAKAGE_AUDIT.md` | every way information could have crossed a partition boundary, including the two that did |
| `LITERATURE_REVIEW.md` | the prior-art search, including the search that found the closest prior work |
| `REVIEW_ASSESSMENT.md` | the project's own assessment of what a reviewer would reject |

## Bibliography

`references.bib` holds 45 entries. **43 were generated directly from a Crossref or DataCite
record** retrieved on 2026-12-13; `references_verified.json` is the retrieval evidence, including
the four hand-made edits, each documented under `_post_processing`. No DOI appears in the file
that did not resolve. Two entries — the RDKit toolkit and the MoleculeACE software repository —
have no DOI, were written by hand, and are marked as such at the end of the file.

Entries most easily mis-cited:

* `harish2026roughness` — the closest prior work, and a **preprint**. It defines the
  neighbourhood-dispersion statistic used here, which is therefore not this project's.
* `hu2026cliffsplit` — reports a fourth-to-first quartile ratio of **mean absolute error**, not
  root-mean-square error, and on different datasets.
* `alamri2026` — compares cliff error against **global** error, so it contains no cliff/non-cliff
  ratio. Cite it for the applicability-domain finding and the cliff-label leak.

## Environments

`environments/` records the exact package sets of the two environments used: the pinned Linux
environment the frozen evaluation ran in, and the macOS environment the analysis and figures ran
in. They differ in scikit-learn, and `REPRODUCIBILITY.md` section 1 reports the measured effect
of that difference.
