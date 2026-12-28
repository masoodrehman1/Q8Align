# Third-party software notices

Q8Align V2.1 depends directly on `parasail-rs = 0.9.2`, which in turn uses `libparasail-sys` and the Parasail C library. The published crate metadata identifies `parasail-rs 0.9.2` and `libparasail-sys 0.2.1` as BSD-3-Clause licensed; the original Parasail C library uses a similar Battelle BSD-style licence. Keep the complete upstream licence files and notices with any source or binary redistribution. See the upstream crate documentation and `libparasail-sys` repository for version-specific notices. See also Daily (2016) for the Parasail citation.

## Automated dependency licence inventory

`THIRD_PARTY_LICENSES.html` is generated with `cargo-about 0.9.3` from the committed `Cargo.lock`, `about.toml`, and `about.hbs`. It lists the licence texts and the package/version entries associated with each licence for the target `x86_64-unknown-linux-gnu`. The configuration includes normal, transitive, build, and development dependencies for that target.

The CI check in `scripts/check_licenses.sh` regenerates the report, compares it with the committed report, and compares the report's unique package/version entries with the active Cargo dependency tree. GitHub Actions CI run #5 passed on 28 December 2026: 36 active Cargo packages, 36 packages in the report, zero missing, and zero extra entries. The target-specific check should be rerun whenever the lockfile, target, dependency features, or licence configuration changes.

This automated report is a reproducibility and package-coverage check, not a legal opinion. It relies on the licence metadata and texts resolved by the dependency tooling. Review applicable upstream terms and preserve any additional notices required for the exact binary distribution. This report does not relicense dependencies.

## parasail-rs 0.9.2 - BSD 3-Clause

Copyright (c) 2024 Nicolas S. Buitrago

Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDER AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

## libparasail-sys 0.2.1 - BSD 3-Clause and original Parasail C code

The `libparasail-sys` crate is identified as BSD-3-Clause. The underlying Parasail C library is identified as using a similar Battelle BSD-style licence. For the complete upstream source/binary notices, use the licence files distributed with the exact dependency sources resolved in `Cargo.lock`; do not replace the original files with this summary.

The Parasail C library notice includes:

Copyright (c) 2015, Battelle Memorial Institute

1. Battelle Memorial Institute (hereinafter Battelle) hereby grants permission to any person or entity lawfully obtaining a copy of this software and associated documentation files (hereinafter “the Software”) to redistribute and use the Software in source and binary forms, with or without modification. Such person or entity may use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and may permit others to do so, subject to the following conditions:
   - Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimers.
   - Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimers in the documentation and/or other materials provided with the distribution.
   - Other than as used herein, neither the name Battelle Memorial Institute or Battelle may be used in any form whatsoever without the express written consent of Battelle.
   - Redistributions of the software in any form, and publications based on work performed using the software should include the following citation as a reference: Daily, Jeff. (2016). “Parasail: SIMD C library for global, semi-global, and local pairwise sequence alignments.” BMC Bioinformatics, 17(1), 81. doi:10.1186/s12859-016-0930-z.
2. THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

## Citation

Daily, J. (2016). Parasail: SIMD C library for global, semi-global, and local pairwise sequence alignments. *BMC Bioinformatics*, 17, 81. https://doi.org/10.1186/s12859-016-0930-z
