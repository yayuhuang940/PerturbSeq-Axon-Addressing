# GitHub upload guide

This folder is already organized as a GitHub-ready repository. No remote has been pushed; run the commands below after reviewing the checklist.

## 1. Recommended repository name

`PerturbSeq-Axon-Addressing` (public or private; choose according to journal policy).

## 2. Final checks before `git push`

- [ ] Read `docs/KNOWN_ISSUES_AND_FIXES.md`; confirm Figure 1I label/order.
- [ ] Add a `LICENSE` file (e.g. MIT for code; CC-BY-4.0 for documentation) if appropriate.
- [ ] Complete `CITATION.cff` authors/title/DOI.
- [ ] Fill accession numbers/DOIs and data-provider names in `docs/DATA_AVAILABILITY.md`.
- [ ] Confirm no restricted raw data or personal paths/secrets are included. The repo already excludes `.h5ad`, `.npz`, `.rds`, `.tif`, `.xlsx` and large matrix files via `.gitignore`.
- [ ] Optional: add `data/` large matrices via Git LFS or Zenodo and link in `DATA_AVAILABILITY.md`.
- [ ] Review the final `README.md` figure previews and relative links.

## 3. Create and push

```bash
cd PerturbSeq_AxonAddressing_github

git init
git branch -M main
git add .
git status                       # inspect files; ensure no large/unwanted files
git commit -m "Organize Figure 1-2 analysis code and documentation"

# Create an empty repo on GitHub first (web UI), then:
git remote add origin https://github.com/<USER>/PerturbSeq-Axon-Addressing.git
git push -u origin main
```

Using GitHub CLI:

```bash
gh repo create PerturbSeq-Axon-Addressing --private --source=. --remote=origin --push
```

## 4. Files to keep out of git

`.gitignore` already excludes raw/processed single-cell matrices, Stereo-seq `.h5ad`/`.npz`, TIFF/PSD/AI source art, large CSVs (`>25 MB`), local env and temp files. The GitHub-ready repo includes only the curated small tables listed in `docs/DATA_AVAILABILITY.md`.

If a file is >100 MB, do not commit it directly; use Git LFS or external archive (Zenodo/OSF/GEO).

## 5. After push

1. Check the rendered README page and figure previews.
2. Confirm all relative links in `README.md` and `docs/*.md` resolve.
3. Add topics: `neuroscience`, `single-cell`, `stereo-seq`, `axon-guidance`, `perturb-seq`, `developmental-biology`.
4. Link the repository from the manuscript Code Availability statement; add a DOI (Zenodo release) for the code snapshot if required.
5. If the journal requires double-blind review, keep the repo private until acceptance and share an anonymized archive instead.

## 6. Suggested release tag

```bash
git tag -a v1.0-figures1-2 -m "Code snapshot for Figures 1-2"
git push origin v1.0-figures1-2
```
