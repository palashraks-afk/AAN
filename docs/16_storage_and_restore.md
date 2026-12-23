# Storage cleanup and how to restore (2026-12-23)

The large data folders `D:\AAN_data` (41 GB) and `C:\AAN_ref` (6.6 GB) can be deleted from the computer. Everything needed to get back to the same state is here.

## Kept in the repository
- All code, pre-registrations, results tables, figures, the report and abstract PDFs (as before).
- `backup_data/`: a zip of the results that take hours to recompute (gene-level scores and cluster results for every trait, covariate tables, heritability results, logs), split into three parts under GitHub's 100 MB limit. `MANIFEST.json` has checksums, `CONTENTS.txt` lists the 575 files.

## Restore the results
    python scripts/restore_backup.py                  # into D:/AAN_data/derived
    python scripts/restore_backup.py --dest <folder>  # or elsewhere

## Download again (not in the backup)
Follow `docs/09_new_machine_setup.md`, Option B: `scripts/download_decodeme.py` (about 2 GB, MD5 checked), `scripts/make_panel.py` then `scripts/download_panel.py` (about 8.5 GB), the brain atlas (about 300 MB), MAGMA 1.10 and the 1000 Genomes reference from https://cncr.nl/research/magma/, European LD scores from the Zenodo mirror, and GTEx / HPA / gnomAD / Reactome files. Python packages: `pip install -r requirements.lock`.
The intermediate files left out of the backup (SNP input, annotation, per-chromosome batches, about 17 GB) are rebuilt by `scripts/run_magma.py` and `scripts/run_everything.py`.
