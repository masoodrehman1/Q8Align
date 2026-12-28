---
title: "Q8Align: score-aware filtering for thresholded DNA local alignment"
authors:
  - name: "Masood Ur Rehman"
    affiliation: "1"
    email: "maasoodrehman@gmail.com"
affiliations:
  - name: "Independent Researcher, Pakistan"
    index: 1
date: 28 December 2026
bibliography: paper.bib
---

## Summary

Q8Align is a command-line research tool for a focused DNA-sequence task: deciding whether a target sequence can reach a user-specified local-alignment score against a query under a fixed scoring model. Rather than calculating a complete local alignment for every query–target pair, Q8Align first applies a conservative, score-aware filter. A target is rejected only when the filter's lower-bound certificate shows that the requested score cannot be reached. Targets that survive the filter are passed to exact Smith–Waterman verification. A surviving target is therefore a candidate, not automatically a qualifying match.

The software is implemented in Rust and accepts FASTA query and target files. It includes scalar audit functionality and an optional Parasail-based SIMD verification path for eligible x86-64 processors. Its current documented theorem and implementation scope is deliberately narrow: canonical DNA symbols (A, C, G, T), a fixed offset-zero partition into non-overlapping 8-base query blocks, Smith–Waterman local alignment, match score +2, mismatch score -3, and a linear gap cost of -4 per gap character. It is not a general-purpose aligner, a statistical homology detector, or a predictor of biological function. The source, Linux x86-64 release candidate, user guide, and reproducibility record are archived on [Zenodo](https://doi.org/10.5281/zenodo.25721390) [@Rehman2026Q8Align].

## Statement of need

Smith–Waterman local alignment provides an optimal local-alignment score under a specified scoring system, but computing dynamic programming for every target can be expensive when a study needs only a threshold decision across many query–target pairs [@SmithWaterman1981]. General search tools such as BLASTN are designed for sequence-similarity searching and use seed-and-extension heuristics and statistical significance reporting [@Altschul1990; @Camacho2009]. SIMD libraries such as Parasail accelerate exact pairwise alignment kernels and are useful for verification, but they do not by themselves provide Q8Align's threshold-specific rejection certificate [@Daily2016].

Q8Align addresses workloads in which researchers already have a query and a set of DNA targets and need to identify which targets could attain a specified Smith–Waterman score under one fixed scoring model. The intended users are bioinformatics researchers evaluating bounded candidate sets, algorithm developers studying exact filtering, and users who need an auditable distinction between a certified rejection and a candidate requiring exact verification. The program is not intended to replace BLASTN for general database search, to report E-values, or to support arbitrary scoring matrices and gap models.

The need is therefore not for another general aligner. It is for a reproducible implementation of a specific one-sided filter-and-verify strategy, where the filter can reduce the number of exact alignments without treating a heuristic seed failure as proof that a target is below threshold.

## State of the field

The problem builds on optimal local alignment [@SmithWaterman1981], SIMD implementations of pairwise alignment [@Daily2016], and earlier lossless filtering approaches. Q-gram filters have been studied as a way to reduce the search space while preserving matches under stated constraints [@Rasmussen2006]. STELLAR combines lossless filtering with exact verification for epsilon-matches [@Kehr2011]. BLASTN remains a widely used general-purpose sequence-similarity search tool [@Altschul1990; @Camacho2009].

These tools address related but different objectives. Parasail supplies fast exact alignment routines; BLASTN provides a broad heuristic search workflow; and q-gram-based systems such as STELLAR target their own formal match definitions and parameterizations. Q8Align does not claim that filtering, q-grams, or filter-and-verify architecture are new. Its software contribution is an implementation of a particular score-loss lower bound for thresholded Smith–Waterman decisions under the documented Q8 partition and scoring assumptions, together with a command-line workflow and explicit survivor verification. This narrow design is useful only when those assumptions match the user's task. Where they do not, researchers should use a general aligner or a method designed for their scoring model.

## Software design

Q8Align partitions the query at offset zero into complete, non-overlapping 8-mers. An exact occurrence of a query block in a target is represented as an anchor, and the difference between its target coordinate and query-block coordinate defines an anchor diagonal. For a query of length n and threshold T, the implementation uses the perfect-match score 2n to derive a score-loss budget, 2n - T. It then computes lower bounds on the loss required to connect separated intact anchors. For a bridge spanning m intervening query blocks with signed diagonal change Δ, the documented bridge lower bound is

\[
\gamma(m,\Delta)=\max(5m-\Delta,\;4\Delta,\;-6\Delta).
\]

A dynamic-programming procedure finds a minimum-cost compatible anchor chain. Prefix, suffix, and no-intact-block cases are included in the rejection condition. A target is rejected only when the lower bounds rule out both an affordable intact-anchor chain and the all-block escape case. Otherwise it remains a candidate for exact verification. The derivation and assumptions are described in the repository's algorithm overview; the paper does not extend the result to alternative partitions or scoring systems.

The design trades generality for a compact certificate and specialized implementation. A fixed block size and fixed scoring model make the bridge-cost calculation explicit, but prevent users from freely changing substitution and gap parameters. The implementation also includes packed two-bit target handling, dense and sparse hit-processing paths, multiword scanning, and an optional restricted Stage-0 screen. Stage-0 is available only for a documented subset of parameter combinations; it does not broaden the theorem's scope. The Parasail verifier uses the AVX2 Scan-16 path on supported x86-64 systems, while scalar audit modes provide a separate execution route. Exact verification remains essential because the filter is one-sided: it aims to avoid false rejection, not to certify a positive score for every survivor.

## Research impact statement

The software has been used by its developer in a recorded evaluation comparing Q8Align V2.1 with a BLASTN-plus-candidate-verification pipeline. The matched experiment comprised 300 controlled query/database comparisons in six cohorts, with query lengths of 1,024 and 2,048 nucleotides. The recorded truth set contained 30,000 query–target local Smith–Waterman scores generated with Parasail under the stated +2/-3/-4 scoring model. In that finite benchmark, Q8Align was faster in all 300 paired comparisons; the median paired BLASTN/Q8Align time ratio was 4.76. Setup-inclusive aggregate times were 11.48 seconds for Q8Align and 85.59 seconds for the comparator pipeline, a ratio of 7.46. These are measurements of the specified implementations, datasets, and process boundaries, not a universal performance claim or an independent validation of the mathematical derivation. The historical benchmark executable has a different recorded identity from the newly built GitHub release executable; the project reproducibility record distinguishes them.

At the time of this draft, no external research-group adoption, third-party integration, or peer-reviewed publication using Q8Align has been documented. The public Zenodo archive and reproducibility documentation make the release inspectable, but independent installation and use by other researchers remain important next steps. The benchmark summary and software archive should not be interpreted as evidence of broad external impact.

## AI usage disclosure

Generative AI tools were used during Q8Align development, documentation, and manuscript preparation. OpenAI ChatGPT was used for iterative technical discussion, code and script drafting/debugging support, test planning, interpretation discussions, literature triage, and manuscript organization and editing; GPT-6 assisted with this JOSS draft and the final manuscript revision. DeepSeek was used for supplementary technical discussion and review of selected project materials. Anthropic Claude was also used during the project. The exact model/version identifiers and complete session-level prompts for earlier ChatGPT use, DeepSeek, and Claude were not systematically retained; no more specific attribution is made where the project record is incomplete.

The author reviewed and selected material incorporated into the project and takes responsibility for the software, research records, mathematical claims, and manuscript. Computational tests and benchmark runs were executed by the author; AI tools did not generate the experimental observations or Parasail truth scores. AI assistance does not replace independent review of the algorithm, proofs, or performance claims. The author should confirm that this disclosure covers every AI tool used before submission.

## Acknowledgements

This work received no external or institutional funding. The author acknowledges the Parasail developers for the alignment library used in verification and truth-score generation, and the NCBI BLAST+ developers for the external comparison software. Their work is cited above. The author declares no relevant financial or non-financial competing interests.

## References
