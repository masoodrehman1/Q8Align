# JOSS preparation and eligibility record

**Status as of 28 December 2026: DRAFT ONLY — DO NOT SUBMIT YET**

This branch contains an initial JOSS-format software paper draft (paper.md) and bibliography (paper.bib). It is intentionally separate from main and does not modify the frozen q8align-v2.1.0-rc1 tag or Zenodo archive.

## JOSS requirements checked

- JOSS has no submission fee and no publication fee.
- Current paper format requires 750–1,750 words and the sections Summary, Statement of need, State of the field, Software design, Research impact statement, AI usage disclosure, Acknowledgements, and References.
- Paper and BibTeX file must be hosted with the software in the Git repository.
- Software must be under an OSI-approved open-source licence, fully documented, installable, testable, and have an obvious research application.
- Current pre-review gates require more than six months of public development history with active iteration, research use, and good open-source practices. JOSS uses repository history and commit distribution; a bulk upload shortly before submission is not enough.

Official guidance:
- https://joss.readthedocs.io/en/latest/submitting.html
- https://joss.readthedocs.io/en/latest/paper.html
- https://joss.readthedocs.io/en/latest/review_criteria.html
- https://joss.readthedocs.io/en/latest/review_checklist.html

## Current blockers and actions

1. **Public development history:** GitHub reports that the public Q8Align repository was created on 28 December 2026. It cannot meet the more-than-six-month public-history gate now. The earliest calendar date after six months is 29 June 2027, assuming the repository remains public and shows meaningful, active development throughout that period. This date alone does not confer eligibility.
2. **Iterative open development:** Continue real development in small, dated commits over the coming months. Do not manufacture commits or backdate history. Maintain versioned releases/changelog entries that correspond to actual changes.
3. **Research use and impact:** Current public evidence is mainly the developer-run 300-query benchmark described in docs/REPRODUCIBILITY.md. No external research-group adoption, third-party integration, or peer-reviewed paper using Q8Align is currently documented. Preserve complete inputs, commands, versions, outputs, analysis scripts, and truth-score files for the benchmark, and publish an auditable research-use package where licensing permits.
4. **Independent use:** Arrange for at least one independent colleague to install the tagged release from the public instructions, run the documented examples and tests, and record any issues. Do not describe this as independent review unless the colleague actually performs and documents it.
5. **Community files:** Draft CONTRIBUTING.md, CODE_OF_CONDUCT.md, and SUPPORT.md files have been added to this JOSS-preparation branch. They are not yet on main. Review the policies for fit and completeness, then merge them into main when appropriate; keep the issue tracker and contact details functional.
6. **Rust package identity:** Cargo.toml retains the historical package name rgea_v13_parasail_verify and version 0.1.0, while the project release is named Q8Align 2.1.0-rc1. Explain this deliberately or correct it in a later versioned release without rewriting the frozen 2.1.0-rc1 source/tag.
7. **AI disclosure:** The project record identifies OpenAI ChatGPT, DeepSeek, and Anthropic Claude, but does not preserve exact historical model/version identifiers or complete prompt logs for all tools. The disclosure in paper.md is transparent about this gap; the author must confirm completeness and add any reliable version details before submission.
8. **Scientific verification:** The paper deliberately limits the stated theorem to canonical DNA, the fixed offset-zero Q8 partition, and +2/-3/-4 linear-gap Smith–Waterman scoring. Independent specialist review of the proof-to-code correspondence and the stated scope remains outstanding. Do not claim external proof verification.
9. **Paper evidence:** This draft's performance paragraph uses finite developer-run measurements. Keep the historical benchmark executable SHA distinct from the GitHub release binary SHA, and ensure the complete benchmark inputs and analysis are publicly reproducible before relying on the results as JOSS impact evidence.
10. **Final JOSS paper audit:** Recount the paper to ensure it remains within 750–1,750 words, build the PDF with JOSS tooling, check every citation and link, and update the text to match the software version under review.

## Submission decision

Do not submit until the public-history and other pre-review gates are genuinely met. The JOSS editor may desk-reject a submission that fails any mandatory gate, even if the paper itself is well formatted. Continue development openly and reassess the current checklist shortly before submission.
