# Publishing this release candidate to GitHub

The author approved MIT for Q8Align-authored code, and the operative `LICENSE` is included. This does not relicense third-party code or dependencies. Complete the transitive dependency licence inventory before attaching a compiled binary.

A local Git repository was prepared for this release candidate in the workspace used to create the accompanying Git bundle. The downloadable source ZIP intentionally excludes `.git` metadata. Choose one of the two routes below.

## Route A: use the Git bundle (preserves the prepared commit)

1. Create an empty public GitHub repository named `q8align`. Do not initialize it with a README, licence, or .gitignore.
2. Download `Q8Align_V2_1_Public_Release_Candidate_2026-12-28.bundle`.
3. Clone the bundle and push it:

```bash
git clone Q8Align_V2_1_Public_Release_Candidate_2026-12-28.bundle q8align
cd q8align
git remote add origin https://github.com/YOUR_GITHUB_USERNAME/q8align.git
git push -u origin main
```

## Route B: use the source ZIP

After extracting the source ZIP, initialize a new Git repository and push it:

```bash
git init -b main
git add .
git commit -m "Prepare Q8Align V2.1 source release candidate"
git remote add origin https://github.com/YOUR_GITHUB_USERNAME/q8align.git
git push -u origin main
```

Replace `YOUR_GITHUB_USERNAME` with the correct GitHub account name. Do not paste a password or personal access token into scripts or chat; authenticate using GitHub's normal browser/device flow.

## Run CI before making a release

After pushing, open the repository's Actions tab and confirm that `q8align-ci` passes. The workflow targets Ubuntu 24.04 x86-64; it does not establish support for other platforms. The local environment used to assemble this package did not have Rust/Cargo, so the CI workflow has not yet been executed.

After CI passes, the tag `q8align-v2.1.0-rc1` can trigger the release workflow:

```bash
git tag q8align-v2.1.0-rc1
git push origin q8align-v2.1.0-rc1
```

The workflow will build and test a new Linux x86-64 binary and attach it with its SHA-256 file and notices to a GitHub Release. The new binary is not asserted to match the archived benchmark executable byte-for-byte.

## Archive and cite

After the release exists, connect the repository to Zenodo or another suitable archive and create a version DOI. Then update `CITATION.cff` and the SoftwareX manuscript metadata with the actual repository URL, commit hash, release tag, binary checksum, and DOI.
