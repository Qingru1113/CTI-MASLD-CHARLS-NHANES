# Publishing checklist

The repository is in publishable form. Two items require the release
environment and cannot be supplied here:

0. **Before the local run**: confirm the ten 2019 public-use LMF `.dat`
   files listed in `config/nhanes_lmf_files.csv` are in
   `$CTI_DATA_DIR/nhanes/`, alongside the NHANES XPT files. If they are
   missing, `R/nhanes/02_mortality_lmf.R` stops immediately with the expected
   filenames instead of producing an empty `death` object.

1. Repository URL and commit hash are filled in DATA_AVAILABILITY.md, docs/METHODS_MAP.md and CITATION.cff. Add the Zenodo DOI to those files after archiving, then commit, push and tag v1.0.0.
   `DATA_AVAILABILITY.md`, `docs/METHODS_MAP.md` and `CITATION.cff`.
2. Run `Rscript run_all.R` once with `CTI_DATA_DIR` pointing at the public
   source files, confirm `checks.R` reports no failures, then
   `renv::snapshot()` and commit `renv.lock`.

Then create an **empty** public repository on GitHub (do **not** tick
"Add a README file", "Add .gitignore" or "Choose a license", because this
repository already contains all three), and push from Git Bash:

```bash
cd /d/cti_masld_public                     # Git Bash path for D:\cti_masld_public
git init
git config user.name  "YOUR_GITHUB_USERNAME"
git config user.email "YOUR_GITHUB_EMAIL"
git add .
git commit -m "Frozen analytic code for CTI-MASLD"
git branch -M main
git remote add origin https://github.com/YOUR_GITHUB_USERNAME/REPO_NAME.git
git push -u origin main
```

GitHub no longer accepts an account password over HTTPS. When prompted,
use your GitHub username and a **personal access token (classic, `repo`
scope)** as the password. Alternatively, use GitHub Desktop, which signs in
through the browser and needs no token.

After the first push, record the commit hash (`git log -1 --format=%H`),
create a Zenodo DOI linked to the repository, and substitute the three
placeholders in `DATA_AVAILABILITY.md`, `docs/METHODS_MAP.md`,
`docs/RELEASE_AUDIT.md` and `CITATION.cff`. The occurrences inside this
checklist are instructions, not placeholders to replace. Then:

```bash
git add . && git commit -m "Fill repository URL, commit hash and Zenodo DOI"
git push
git tag -a v1.0.0 -m "Frozen release"
git push origin v1.0.0
```

Verify `docs/RELEASE_AUDIT.md` before pushing. Do not commit `output/`,
`*.rds`, `*.RData`, `*.xlsx`, `*.xpt`, `*.XPT`, any downloaded source files,
or the `CTI_DATA_DIR` data folder (keep it **outside** the repository).
`.gitignore` already excludes all of these.
