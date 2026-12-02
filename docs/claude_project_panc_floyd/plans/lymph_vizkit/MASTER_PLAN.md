# Lymph Vizkit Strategy B plan — MASTER_PLAN (2026-03-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../../README.md`](../../README.md), [`../../01_facts_and_corrections.md`](../../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25 — Claude Code instruction set requested by Justin ("master plan + individual phase files"). **Status 2026-11-24: not started** — no `study_config.yaml`, `configs/` or `feature/lymph-vizkit` work exists in the repo. File paths, function names and line counts describe the March 2026 codebase; `00_globals.R` alone has since grown to ~143 KB and new modules exist (`mod_inflammation_*`, `01_runtime_data_backend.R`, `donor_composition.R`). Re-audit every grep target before executing. Palette in examples is the superseded #2ca02c/#ffcc00/#9467bd; use `DONOR_COLORS` from `00_globals.R`.

**File mapping.** The plan below names nine files under `docs/implementation/`. They were delivered as five files, all in this folder: `PHASE_1_CONFIG.md`, `PHASE_2_DATA_MODEL.md`, `PHASE_3_to_7.md` (data loading, UI, statistics, trajectory + spatial, AI + viewer) and `PHASE_8_and_9.md` (pipeline, testing + docs). Background: [`generalization_assessment_2026-03-06.md`](generalization_assessment_2026-03-06.md). Before Phase 5, read [`../../02_statistics_and_methods.md`](../../02_statistics_and_methods.md): the plan assumes the superseded `value ~ donor_status + islet_diam_um` model.

---

# Lymph Vizkit: Strategy B Implementation Master Plan

## Purpose

This document is the master plan for refactoring Islet Explorer into Lymph Vizkit — a configurable, tissue-agnostic framework for structure-level analysis of multiplexed imaging data. Claude Code should read this document first, then execute individual phase files in order. Each phase has its own validation criteria that must pass before proceeding to the next.

## Branch Strategy

```bash
git checkout -b feature/lymph-vizkit
```

All work happens on this single branch. Commit after each phase passes validation.

## Architecture Overview

The refactoring replaces all hardcoded islet/T1D-specific references with values read from a YAML configuration file (`study_config.yaml`). The islet dataset becomes the default configuration — existing functionality must not break. The generalized framework is called "Lymph Vizkit"; specific instantiations (e.g., the islet analysis) are named in the config.

## Phase Execution Order

| Phase | Name | Est. Hours | Dependencies | Validation |
|-------|------|-----------|--------------|------------|
| 1 | Config schema + loader | 8–12 | None | Config loads; app starts with default islet config |
| 2 | Data model abstraction | 15–20 | Phase 1 | All keying, region parsing, diameter computation driven by config |
| 3 | Data loading generalization | 10–15 | Phase 2 | H5AD and Excel loading work with arbitrary column names from config |
| 4 | UI generalization | 12–18 | Phase 3 | Sidebar labels, filter groups, color palettes all config-driven |
| 5 | Statistics generalization | 5–8 | Phase 3 | Statistical model uses configurable group/size variable names |
| 6 | Trajectory + Spatial generalization | 8–12 | Phase 4 | Default markers, root selection, phenotype colors from config |
| 7 | AI assistant + Viewer | 3–5 | Phase 4 | System prompts and default channels from config |
| 8 | Pipeline scripts parameterization | 15–25 | Phase 2 | Pipeline accepts config; produces correct H5AD for any config |
| 9 | Testing + documentation | 8–12 | All | End-to-end test with islet config; docs updated |

## Critical Constraints

1. **No regression**: The app with the default islet config must behave identically to the current app at every phase boundary. Test by loading the production H5AD and verifying Plot, Statistics, Trajectory, Spatial, and Viewer tabs all render correctly.

2. **Config-first, not flag-first**: Do not add boolean flags like `is_islet_mode`. Every domain-specific value should come from the config file. If a feature only makes sense for one tissue type, gate it on whether the relevant config section exists, not on a tissue-type string.

3. **Preserve the module boundary**: Each Shiny module pair (mod_X_ui.R / mod_X_server.R) should receive config values through function arguments or a shared reactive, not by reading the YAML directly. Only `00_globals.R` and `data_loading.R` should parse the config file.

4. **Column name indirection**: Never compare a column name to a literal string like `"Donor Status"` or `"islet_diam_um"`. Instead, reference `config$groups$column` or `config$structure$size_metric`. Build a lookup table in globals that maps semantic roles to actual column names.

5. **File naming**: Rename app-level files and directories from `islet` to `lvk` (Lymph Vizkit) only in Phase 9. During Phases 1–8, keep existing file names to avoid breaking imports and symlinks.

## Config File Location

```
app/shiny_app/study_config.yaml     # Active config (loaded by app)
configs/islet_explorer.yaml          # Islet-specific config (reference/default)
configs/example_glomerulus.yaml      # Example config for kidney glomeruli (docs only)
configs/example_tumor_nest.yaml      # Example config for tumor nests (docs only)
```

The app loads `study_config.yaml` on startup. Deployment-specific configs are symlinked or copied to this path.

## Per-Phase Instruction Files

Each phase has a dedicated instruction file:

```
docs/implementation/PHASE_1_CONFIG.md
docs/implementation/PHASE_2_DATA_MODEL.md
docs/implementation/PHASE_3_DATA_LOADING.md
docs/implementation/PHASE_4_UI.md
docs/implementation/PHASE_5_STATISTICS.md
docs/implementation/PHASE_6_TRAJECTORY_SPATIAL.md
docs/implementation/PHASE_7_AI_VIEWER.md
docs/implementation/PHASE_8_PIPELINE.md
docs/implementation/PHASE_9_TESTING_DOCS.md
```

Claude Code should read and execute one phase file at a time, validate, commit, then proceed.
