# Release status - 28 December 2026

This is a public source release candidate. The repository was created and the initial source commit was pushed to https://github.com/masoodrehman1/Q8Align on 28 December 2026. No tagged GitHub Release or DOI has yet been created.

| Item | Status |
|---|---|
| Exact V2.1 source snapshot | Included; SHA-256 verification passes |
| Companion weighted-bridge module | Included; SHA-256 verification passes |
| Cargo manifest and lockfile | Included from the archived V2.1 project |
| User guide and algorithm overview | Included |
| CI workflow | Configured; hosted GitHub Actions result must be checked |
| Tag-based release workflow | Configured; not yet triggered |
| Q8Align-authored code licence | MIT approved by author on 28 December 2026; operative `LICENSE` included |
| Third-party notices | Parasail notices included; full transitive dependency inventory remains required before binary redistribution |
| Local compiled executable | Built on the author's WSL/Linux environment on 28 December 2026; SHA-256: `febe731532412ff3ba78aa49dbcf93b5a7f485173874255f05aa2d19207723b3` |
| Local build/test result | 8 Rust unit tests and scripted self-tests/FASTA CLI smoke tests passed |
| GitHub binary Release | Pending dependency licence inventory and CI review |
| DOI/archive | Pending tagged public versioned release |
| Funding declaration | Author confirmed no specific external or institutional funding on 28 December 2026 |
| Competing-interest declaration | Author confirmed no relevant financial or non-financial competing interests on 28 December 2026 |

The local executable hash identifies this newly built binary. It is not evidence that the binary is byte-identical to any historical benchmark executable. The local test results are finite project tests, not independent verification or proof of universal correctness.

The GitHub release workflow is configured to build and publish a Linux x86-64 binary when a `q8align-v*` tag is pushed. Do not create such a tag until the complete transitive dependency licence inventory has been generated, reviewed, and required upstream notices have been preserved. The workflow's generated binary will be a new CI build and must be identified by its own checksum.

The MIT grant applies only to Q8Align-authored code the author owns or is authorized to license; it does not alter third-party terms.

## Author statements update

On 28 December 2026, the author confirmed no external/institutional funding and no relevant financial or non-financial competing interests. The manuscript contains a CRediT-style contribution statement based on the project record and a separate generative-AI declaration identifying OpenAI ChatGPT, DeepSeek, and Anthropic Claude, including documented uses where available and the incomplete historical model-version/session log. See `AUTHOR_DECLARATIONS_CONFIRMED.md` and `AI_USAGE_DISCLOSURE.md`. The author should add any AI service used outside the preserved project record before journal submission.
