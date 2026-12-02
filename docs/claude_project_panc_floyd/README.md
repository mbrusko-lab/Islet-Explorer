# Panc_Floyd claude.ai project — archived results (Oct 2025 – May 2026)

This folder is the export of the **Panc_Floyd** claude.ai project, which ran alongside Islet Explorer development from October 2025 to May 2026 and was retired on 2026-11-24. Development now happens in Claude Code sessions in this repo, so everything from the project that could still be useful — results, decisions, corrections, plans, research, drafts and figures — is collected here. Nothing in this folder is loaded, sourced or served by the app.

**Read this first:** these files describe the app as it was between October 2025 and May 2026. The current app (20 donors, PubApps production, typing v27) is described in the repo [`README.md`](../../README.md), [`CLAUDE.md`](../../CLAUDE.md) and [`docs/workflow_user_guide.md`](../workflow_user_guide.md). Where this archive and those files disagree, those files win. Every historical number below carries its date.

## Results summary

The project produced four kinds of result.

**1. A methodologically sound statistics design, verified against the code.** The most consequential finding was a correction: early manuscript drafts described the primary test as a size-adjusted regression (`value ~ donor_status + islet_diam_um`), but the Statistics tab actually fits `lmerTest::lmer(value ~ donor_status + (1 | case_id_f))` — a linear mixed model with a donor random intercept, Satterthwaite degrees of freedom, `emmeans` pairwise contrasts and an ICC. A May 2026 review judged this correct for islets nested in 15 donors and catalogued six pseudoreplication safeguards (donor random intercept, donor-mean sensitivity test, Cohen's d on donor means, donor-aggregated per-bin tests with a coverage rule, covariate models fit on donor-level data, BH-FDR). Its stated limitations — no random slope, Gaussian residuals on proportions and counts, no section-level effect — were addressed in part after the project: `utils_stats.R` now has `size_companion_models()` (per-donor random slopes for diameter and status × diameter, split-plot logic) and `age_group_companion_model()`. Details: [`02_statistics_and_methods.md`](02_statistics_and_methods.md).

**2. A verified record of how images were served, and a standing recommendation.** After two contradictory drafts, the uploaded `islet-explorer.conf` and `viewer_helpers.R` settled the March 2026 workstation architecture: nginx on :8080 served `/islet-explorer/local_images/` directly from disk (`alias` + `Accept-Ranges: bytes`) and reverse-proxied everything else to Shiny Server on :3838, because Shiny Server could not handle Avivator's Range requests against multi-GB OME-TIFFs. The project's consistent recommendation for public serving was OME-TIFF → OME-Zarr on object storage with CORS and a CDN. That recommendation was **not adopted**: PubApps production keeps OME-TIFF and has Apache serve the image aliases directly (`ProxyPass ... !`), the same branching pattern with Apache in nginx's place, measured at an exact 16-byte `206` and about 60 MB/s on campus in October 2026. Details and remaining options: [`03_image_serving_and_deployment.md`](03_image_serving_and_deployment.md).

**3. Manuscript drafts and positioning research.** The project went from three publication ideas, through a Nature Methods Brief Communication plan, to a priority-establishing preprint. The latest Islet Explorer draft (2026-03-17, ~7,900 words with figure-generation instructions and a deployment appendix) is reconstructed in [`manuscripts/`](manuscripts/) with its known errors flagged at the top; a parallel Lymph Vizkit framework preprint (2026-03-06, 40 references) is there too. Four research reports — Nature Methods positioning, a seven-tool gap analysis (CyLinter, MCMICRO, Cecelia, Vitessce, Squidpy, CellxGene, AnnoSpat), the Lymph Vizkit reference list and a Shiny scaling toolkit survey — are in [`research/`](research/), and the March 2026 Figure 1a architecture diagram is in [`figures/`](figures/). An April 2026 analysis of what the app can do that other tools cannot, and which improvements are quantifiable, is in `02_statistics_and_methods.md` §3.

**4. Two implementation plans written for Claude Code.** The Lymph Vizkit "Strategy B" plan (master plan + nine phases, 120–180 h, YAML-config-driven generalisation to any core/periphery tissue structure) is in [`plans/lymph_vizkit/`](plans/lymph_vizkit/) and has not been started. The five-layer scaling plan for PhenoCycler/Xenium-sized data (DuckDB + Parquet, OME-Zarr on MinIO, rdeck/Vitessce WebGL rendering, mirai + ExtendedTask, scattermore) is condensed in [`plans/scaling_five_layer_2026-04-06.md`](plans/scaling_five_layer_2026-04-06.md); only its data layer has an equivalent in the repo today (the embedded DuckDB-over-Parquet release backend in `R/01_runtime_data_backend.R`).

Facts that changed during the project (donor and islet counts, palette, H5AD size, data source, framework) and every correction Justin made are logged in [`01_facts_and_corrections.md`](01_facts_and_corrections.md). Ideas and open items, each with its status against today's repo, are in [`04_ideas_and_open_items.md`](04_ideas_and_open_items.md). A dated index of all eleven chats with links is in [`05_chat_index.md`](05_chat_index.md).

## How to use this archive in a Claude Code session

- Treat it as **history and rationale**, not instructions. Before acting on any plan here, re-audit file paths and function names against the current tree; the codebase has changed substantially since May 2026.
- Every manuscript claim must trace to current code or data. That was Justin's standing rule throughout the project (see `01_facts_and_corrections.md` §3): ask rather than infer.
- For image-serving questions, start from `03_image_serving_and_deployment.md` §4 (current state) and `deploy/README.md`; the project's standing instruction was always to suggest the most efficient way to serve large pyramidal images and multiplex data in a browser.

## Folder map

| Path | Contents |
|---|---|
| `01_facts_and_corrections.md` | Dataset and architecture facts by date; correction log; working rules |
| `02_statistics_and_methods.md` | Mixed-model review, pseudoreplication safeguards, limitations, quantifiable advantages |
| `03_image_serving_and_deployment.md` | Mar 2026 nginx/Shiny Server configuration, public-deployment plan, current PubApps state, options |
| `04_ideas_and_open_items.md` | Publication ideas, feature ideas, generalisation and scaling ideas, with current status |
| `05_chat_index.md` | All project chats with dates, links, outputs and status |
| `manuscripts/` | Islet Explorer preprint draft 2026-03-17 (`.md` + `.docx`); Lymph Vizkit preprint draft 2026-03-06 |
| `plans/lymph_vizkit/` | Strategy B master plan and phase files (Claude Code format), plus the generalisation assessment |
| `plans/scaling_five_layer_2026-04-06.md` | Condensed five-layer scaling plan with status |
| `research/` | Four research reports with source lists |
| `figures/fig1a_architecture_2026-03-17.svg` | Figure 1a draft: offline pipeline + branching runtime (workstation era) |

## What was deliberately not copied

Code from the October 2025 vitessceR experiment (GeoJSON → "obsSegmentations" converter, demo Shiny app) was not copied: the app moved to Avivator, and the converter wrote a JSON layout that was never validated against the Vitessce schema. Its OME-TIFF channel-name fix is already covered by `scripts/annotate_ome_tiff_channels.py`, and OME-Zarr conversion by `scripts/convert_to_omezarr.sh`. The December 2025 Python Panel evaluation and launch guide were not copied because the Panel app no longer exists. The 2026-03-25 deployment-strategy `.docx` is summarised in `03_image_serving_and_deployment.md` rather than reproduced, because PubApps superseded it. Links to all of these are in `05_chat_index.md`.
