# Nigeria study archive

The external archive is `../pypsa-earth_archive/2026-12-07_consolidation/`, relative to the repository root used for this study. The archive keeps each original basename under its experiment and date. The `nigeria-wacc-consistency` branch also preserves the original tracked files as they appeared before consolidation.

| Original repository path | Directory under the archive root |
|---|---|
| `results_archive_20261016/` | `2026-10-16/legacy-results/` |
| `results_presplit_20261015/` | `2026-10-15/pre-split/` |
| `results_preretire_20261015/` | `2026-10-15/pre-retirement/` |
| `scenarios_archive_20261007_202614/`, `scenarios_backup_20261007_224602/` | `2026-10-07/scenario-drafts/` |
| Seven `backup_nigeria_*` research snapshot directories | `2026-10/research-backups/` |
| Original `NIGERIA_WACC_RUN_GUIDE.md` | `2026-12-07/obsolete-guide/` |
| `data/nigeria_four_horizon/atb_2025.csv` (exploratory ATB download) | `2026-12-07/atb-exploration/` |

`files.tsv` in the archive records the original and archived path, logical and allocated sizes and SHA-256 for every moved file. Original and archived bytes were verified before removing each original file. The inventory covers 180 files and about 836 MiB of allocated space moved out of the working tree. The archive is on the same volume. Removing disposable bytecode, test caches and Finder metadata reclaimed about 0.80 MiB before checks regenerated some cache files.

To recover a file, look up its original and archived paths in `files.tsv`, verify the archived copy against its SHA-256, then copy it to the original path. Review any file already at the destination before restoring, particularly the old run guide whose path now points to the current guide. Keep the archive copy intact.

The B2 prepared and pre-prepare networks, historical 2024 template, weather and profile caches, plant and cost inputs, all frozen preliminary cases and all files tracked by protected fingerprints stay in their original locations. The local `results/nigeria_authoritative_v1/organisation/` directory holds the dependency closure, complete workspace inventory and a copy of the archive file list. See the [model guide](NIGERIA_MODEL_GUIDE.md) for physical-cache recovery and current workflow instructions.
