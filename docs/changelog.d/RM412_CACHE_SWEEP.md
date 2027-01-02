- **A corpus run drops each genome's cache entries as it goes** (RM412, `scripts/exome_share.py`). Measuring a
  file leaves a rewritten copy and its parquet spills behind, and the run measures each file once and never
  returns to it, so the entries are dead weight that fills the disk: the first run over the PGP-HMS corpus died
  after 85 of 195 files, when `/cache` reached 100% and 35 files failed with "No space left on device". Each
  file's own entries now go through `just_vcf.clear_cache(source=...)` once its row is written, which keeps the
  run's footprint flat. A sweep that itself fails is reported and does not stop the measuring. Scripts only.
