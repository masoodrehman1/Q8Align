# Release status - 28 December 2026

This is a public source release candidate. The repository is available at https://github.com/masoodrehman1/Q8Align. No tagged GitHub Release or DOI has yet been created.

| Item | Status |
|---|---|
| Exact V2.1 source snapshot | Included; SHA-256 verification passes |
| Companion weighted-bridge module | Included; SHA-256 verification passes |
| Cargo manifest and lockfile | Included from the archived V2.1 project |
| User guide and algorithm overview | Included |
| GitHub Actions CI | **PASS** - run #5, commit `aba6535b3fb099b3635d6967d4bcc63ca7ee2354`, 28 December 2026 |
| Frozen source identity | **PASS** - checked by CI and local script |
| Automated dependency licence report | **PASS** - target `x86_64-unknown-linux-gnu`; 36 active packages; 36 report entries; zero missing/extra |
| Tag-based release workflow | Configured to rerun source, licence, and packaged build/test checks; not yet triggered |
| Q8Align-authored code licence | MIT approved by author on 28 December 2026; operative `LICENSE` included |
| Third-party notices | Parasail notices included; generated per-dependency licence texts/report included in `THIRD_PARTY_LICENSES.html` |
| Local compiled executable | Built on the author's WSL/Linux environment on 28 December 2026; SHA-256: `febe731532412ff3ba78aa49dbcf93b5a7f485173874255f05aa2d19207723b3` |
| Local build/test result | 8 Rust unit tests and scripted self-tests/FASTA CLI smoke tests passed |
| GitHub binary Release | Pending tagged release workflow run |
| DOI/archive | Pending versioned GitHub release |

The local executable hash identifies this newly built binary. It is not evidence that the binary is byte-identical to any historical benchmark executable or to a future GitHub Actions build. The local test results and hosted CI are finite software checks, not independent proof or a demonstration of universal correctness.

The automated dependency licence check verifies reproducibility of the generated report and its package/version coverage against the active Cargo tree for the specified Linux target. It is not a legal opinion, an ownership determination, or a substitute for reviewing upstream terms and notices.

The MIT grant applies only to Q8Align-authored code the author owns or is authorized to license; it does not alter third-party terms.

## Author statements update

On 28 December 2026, the author confirmed no external/institutional funding and no relevant financial or non-financial competing interests. The manuscript contains a CRediT-style contribution statement based on the project record and a separate generative-AI declaration identifying OpenAI ChatGPT, DeepSeek, and Anthropic Claude, including documented uses where available and the incomplete historical model-version/session log. See `AUTHOR_DECLARATIONS_CONFIRMED.md` and `AI_USAGE_DISCLOSURE.md`. The author should add any AI service used outside the preserved project record before journal submission.
