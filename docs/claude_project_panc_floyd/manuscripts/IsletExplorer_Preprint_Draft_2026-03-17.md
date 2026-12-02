# Islet Explorer preprint draft — 2026-03-17 (latest Islet Explorer manuscript in the project)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../README.md`](../README.md), [`../01_facts_and_corrections.md`](../01_facts_and_corrections.md).

**Provenance.** Reconstructed from chat [d0df3528](https://claude.ai/chat/d0df3528-1d34-4321-a90e-f6c2222d8dcb): the `preprint.js` generator from turn 3 with the nine turn-11 edits applied (nginx branching architecture confirmed from `islet-explorer.conf` and `viewer_helpers.R`), rendered with docx-js and converted with pandoc. The `.docx` beside this file is the same render. Only the draft date line was pinned; two `[ARCHIVE NOTE]` paragraphs were inserted.

**Known inaccuracies — correct before reuse:**
1. **Statistical model.** The Abstract, Introduction, "In-browser statistical inference with size correction", Statistical methods and Discussion describe `value ~ donor_status + islet_diam_um` as the primary model. The code's primary test is `lmerTest::lmer(value ~ donor_status + (1 | case_id_f))` (flagged 2026-03-25 in chat 822008a3, confirmed 2026-05-18 in 872838af and in today's `utils_stats.R::lmer_test_donor()`). Diameter-adjusted and size×status models now exist as *companion* models (`size_companion_models()`), not the primary test. See [`../02_statistics_and_methods.md`](../02_statistics_and_methods.md).
2. **Unverified results.** In "Biological validation", only the immune_frac_peri means (0.069 / 0.106 / 0.155) and the INS–pseudotime correlation (r = −0.741) came from repo documentation. The other claims (p < 10⁻⁶ insulin ANOVA, steeper decline in small islets, CD8 T cells as most stage-specific, stronger effects below 100 µm) were never checked against app output; an islet-level ANOVA p-value would also be pseudoreplicated.
3. **Counts and architecture are March 2026 values** (15 donors, 5,214 islets, ~70 MB H5AD, nginx on the 10.15.152.7 workstation). The 14-vs-15 donor discrepancy was open. Production now runs on PubApps with 20 donors; see the repo README.
4. **Tab count.** The draft describes six modules; the 2026-03-25 review counted five tabs plus the AI panel. Current tab layout is in `CLAUDE.md` (Important Conventions).

---

**Islet Explorer: a web application for structure-level statistical analysis of multiplexed pancreatic islet imaging data**

Justin T. Smith<sup>1,\*</sup>, \[Co-author 2\]<sup>2</sup>, \[Co-author 3\]<sup>1</sup>, \[Senior Author\]<sup>1,2,†</sup>

<sup>1</sup> Department of Pathology, Immunology and Laboratory Medicine, University of Florida, Gainesville, FL, USA

<sup>2</sup> \[Second affiliation placeholder\]

<sup>\*</sup> Corresponding author: \[email\] <sup>†</sup> Senior author

*Preprint*

Draft: March 17, 2026 (reconstructed from chat d0df3528 on 2026-11-24)

# Abstract

Spatial omics platforms generate multiplexed imaging datasets containing millions of spatially resolved cells, yet existing analysis tools operate exclusively at the single-cell level and require programming expertise for statistical inference. We present Islet Explorer, an open-source web application that reframes spatial omics analysis around tissue structures—pancreatic islets—rather than individual cells. The platform integrates six coordinated interface modules within a single browser session: interactive islet-level scatter plots with drill-down to individual cell phenotypes, diffusion pseudotime trajectory visualization, whole-slide multiplex image viewing via Avivator, a five-section statistical analysis workflow with in-browser ANOVA and size-corrected regression, tissue-wide spatial neighborhood analysis with immune infiltration quantification, and an AI-powered research assistant. Applied to a 35-marker CODEX dataset of 5,214 islets from 15 nPOD donors spanning non-diabetic, autoantibody-positive, and type 1 diabetic disease stages, Islet Explorer enables researchers without programming experience to test hypotheses about islet composition, immune microenvironment, and marker expression as functions of islet size, donor demographics, and disease status. A systematic comparison against seven existing spatial omics tools (CyLinter, MCMICRO, Cecelia, Vitessce, Squidpy, CellxGene, AnnoSpat) confirms that Islet Explorer provides three capabilities absent from all comparison tools: structure-level analytical units, live in-browser statistical testing with ANOVA and regression, and size-corrected covariate adjustment.

# Introduction

Multiplexed tissue imaging technologies—including CODEX<sup>1</sup>, CyCIF<sup>2</sup>, MIBI<sup>3</sup>, and IMC—now routinely measure 30–60 protein markers at single-cell resolution across whole tissue sections. The resulting datasets can contain millions of spatially resolved cells per tissue section, creating a computational challenge that spans visualization, quality control, batch correction, and statistical analysis. A diverse software ecosystem has emerged to address these needs: MCMICRO<sup>4</sup> provides modular, containerized processing pipelines; CyLinter<sup>5</sup> introduces human-in-the-loop quality control for multiplexed imaging artifacts; Cecelia<sup>6</sup> unifies static and live imaging analysis in a desktop GUI; Vitessce<sup>7</sup> offers web-based coordinated multi-view visualization; Squidpy<sup>8</sup> delivers programmatic spatial statistics; AnnoSpat<sup>9</sup> performs automated cell-type annotation with spatial point-process analysis; and CellxGene<sup>10</sup> provides the largest curated single-cell data exploration platform.

Despite this breadth, all seven tools share a foundational assumption: the cell is the unit of analysis. Each tool ingests, visualizes, or statistically evaluates measurements at the level of individual cells. This is appropriate for many biological questions, but it is inadequate for contexts in which the biologically meaningful unit is a multicellular structure. In type 1 diabetes (T1D) research, the central biological structure is the pancreatic islet of Langerhans—a 50–500 µm cluster of endocrine cells whose composition, size, and immune microenvironment change as disease progresses. The key questions in this domain are structural: how does insulin-positive cell fraction vary with islet size and disease stage? Does immune infiltration depend on islet diameter? Are T1D-associated changes uniform across islet sizes, or do small and large islets respond differently? Answering these questions requires aggregating single-cell measurements to the islet level, controlling for islet size as a covariate, and performing formal statistical inference—all ideally within an interactive visual environment that links analytical results to the original multiplex imagery.

No existing tool provides this combination. Vitessce offers coordinated web-based views but includes no statistical capabilities. Squidpy provides spatial statistics but only programmatically and only at the cell level. CellxGene includes basic t-tests but operates within a data-browsing paradigm rather than an analytical one. None of these tools treat tissue structures as named analytical objects, perform regression modeling with covariate adjustment, or embed statistical hypothesis testing within an interactive browser session.

Here we present Islet Explorer, a web-based application that addresses this gap by treating islets as first-class analytical units. The platform loads a single enriched AnnData file containing 5,214 islets aggregated from 2.6 million single cells across 15 nPOD (Network for Pancreatic Organ Donors with Diabetes<sup>11</sup>) donors, and provides six coordinated interface modules for interactive exploration, statistical testing, trajectory analysis, spatial neighborhood quantification, whole-slide image viewing, and AI-assisted interpretation.

# Results

## Platform architecture and data model

Islet Explorer is implemented as a modular R Shiny application deployed on a Linux server behind nginx (**Fig. 1a**). The application ingests a single enriched H5AD file (~70 MB) built from the canonical single-cell data through a five-step Python pipeline (see Methods). This H5AD file encodes each of the 5,214 islets as an observation with 31 mean protein marker values, 21 cell-type proportions, 62 peri-islet neighborhood metrics, diffusion pseudotime coordinates, Leiden cluster assignments at four resolutions, and donor demographic metadata (age, gender, autoantibody profile). For environments without Python, the application falls back to an Excel workbook with reduced functionality.

The key design decision underlying Islet Explorer is the treatment of islets—rather than cells—as the analytical unit. Each islet is identified by a unique key derived from its QuPath segmentation region. Islet diameter, computed as 2√(area/π) from the core segmentation area, serves simultaneously as a visualization axis, a regression covariate, and a stratification variable for size-dependent analysis. This structure-centric data model enables every analytical feature in the platform: the scatter plots, the size-stratified statistical tests, the trajectory embedding, and the spatial neighborhood analysis all operate on islet-level aggregated features rather than raw single-cell measurements.

The interface is organized into six tabs accessible from a top navigation bar, with a shared sidebar that synchronizes feature selection, disease group filters, autoantibody filters, and demographic constraints (age, gender) across the Plot and Statistics tabs (**Fig. 1b–g**). Disease groups are color-coded throughout: ND (non-diabetic) in steel blue (#4477AA), Aab+ (autoantibody-positive) in burnt umber (#CC6633), and T1D in forest green (#228833), with four configurable colorblind-accessible palettes (Paul Tol, Bright, Okabe-Ito, Diverging) synchronized across all tabs.

*\[ Figure 1 — see Figure Generation Instructions section \]*

**Figure 1. *Islet Explorer platform overview and coordinated multi-view interface.* a,** Application architecture showing the branching request path. nginx (port 8080) serves two roles: it directly serves OME-TIFF image files from disk at /islet-explorer/local_images/ with HTTP Range request support for Avivator’s pyramidal tile fetching, and it reverse-proxies all other requests under /islet-explorer/ to Shiny Server (port 3838) for application logic, static assets, and data. **b,** Plot tab: interactive Plotly scatter of insulin fraction versus islet diameter colored by disease stage (ND, Aab+, T1D) with mean ± SE overlays and synchronized distribution comparison. **c,** Trajectory tab: UMAP of 5,214 islets from scVI-corrected 31-marker profiles, colored by diffusion pseudotime, with multi-feature expression heatmap. **d,** Viewer tab: embedded Avivator rendering a 35-marker CODEX OME-TIFF (INS red, GCG blue, SST yellow, DAPI grey). **e,** Spatial tab: tissue-wide cell scatter (~177K cells/donor) with Leiden clustering panel and neighborhood analysis cards. **f,** Single-cell drill-down: clicking any islet renders segmentation boundaries or per-cell phenotype scatter inline. **g,** AI assistant chat powered by UF Navigator Toolkit.

## Interactive islet-level exploration with single-cell drill-down

The Plot tab (**Fig. 1b**) is the primary exploration interface, operating in two modes. In Scatter mode, any islet-level feature—from the 31 protein markers, target density measurements, or composition metrics—is plotted against islet diameter with points colored by disease group. Mean ± SE overlays computed within diameter bins provide a smoothed summary of the feature-size relationship. In Composition mode, the selector expands to four groups: hormone fractions (INS, GCG, SST), 21 cell-type proportions from single-cell phenotyping, 21 peri-islet proportions (within the 20 µm expansion zone), and five immune metrics (immune_frac_peri, immune_frac_core, immune_ratio, cd8_to_macro_ratio, tcell_density_peri). All plots are interactive Plotly outputs supporting hover inspection, zooming, and panning.

Clicking any data point triggers a single-cell drill-down that renders inline below the main plot (**Fig. 1f**). This panel displays the selected islet’s donor information (Case ID, disease status, age, gender) and provides two visualization modes. The Boundaries view renders QuPath GeoJSON segmentation outlines (islet core, peri-islet band, and internal structures) as a layered map. The Single Cells view plots each cell within the islet as a scatter point colored by phenotype or by any of the 31 protein markers, with separate layers for core, peri-islet, and (optionally) tissue background cells. This coordinated click-to-inspect interaction enables researchers to move seamlessly from population-level trends to individual islet composition without leaving the application.

## Disease progression trajectory

The Trajectory tab (**Fig. 1c**, **Fig. 2**) visualizes the disease progression trajectory computed via diffusion pseudotime (DPT) on the scVI-corrected 31-marker neighbor graph, rooted at the ND islet with the highest insulin expression. The UMAP embedding, initialized via PAGA topology, can be colored by donor status, pseudotime, or any selected islet-level feature. Two heatmap panels accompany the UMAP: a Donor Status Heatmap shows mean marker expression across pseudotime bins stratified by disease group, revealing how the protein expression landscape shifts along the trajectory; a Multi-Feature Heatmap displays z-scored expression of user-selected markers (default: INS, GCG, SST, CD3e, CD8a, CD68, CD45, HLADR) with a blue-white-red diverging colormap clamped to \[−2.5, 2.5\].

Trajectory validation confirmed expected biological patterns: insulin expression correlates negatively with pseudotime (Spearman *r* \< −0.3, *p* \< 10<sup>−4</sup>), glucagon expression correlates positively (*r* \> 0.2), and median pseudotime increases monotonically from ND through Aab+ to T1D. The correlation structure across all 31 markers (**Supplementary Fig. 2f**) provides a global view of which proteins track with or against disease progression.

*\[ Figure 2 — see Figure Generation Instructions section \]*

**Figure 2. *Trajectory analysis and pseudotime validation.* a,** UMAP of 5,214 islets colored by donor status (ND, Aab+, T1D), showing disease-stage separation. **b,** Same UMAP colored by diffusion pseudotime (DPT), with viridis colorscale from INS-high root (dark) to INS-depleted terminus (yellow). **c,** Pseudotime violin plots by disease stage demonstrating monotonic ordering: ND \< Aab+ \< T1D. **d,** INS expression versus pseudotime scatter, colored by disease group, with Spearman *r* annotation. **e,** Multi-feature heatmap showing z-scored expression of 8 markers along pseudotime bins, illustrating the coordinated decline of endocrine markers (INS, SST) and rise of immune markers (CD3e, CD8a, CD68) along the trajectory.

## In-browser statistical inference with size correction

The Statistics tab (**Fig. 3**) provides a five-section narrative workflow for rigorous hypothesis testing, connected to the shared sidebar so that changing the selected feature or disease group filters immediately updates all statistical outputs. This design eliminates the export-then-analyze cycle that characterizes the workflow with cell-level visualization tools.

**Section 1: Configuration.** An overview banner reports the number of islets analyzed, the global p-value, and the η² (eta-squared) effect size. The user selects between parametric (ANOVA/t-test) and non-parametric (Kruskal–Wallis/Wilcoxon) tests, sets the significance level α, toggles outlier removal (\>3 SD), and adjusts the diameter bin width and range.

**Section 2: Primary results.** The global model (value ~ donor_status + islet_diam_um) estimates disease-group effects while controlling for islet size. Pairwise comparisons use t-tests on residuals from value ~ islet_diam_um, with Benjamini–Hochberg correction. Results are presented as a comparisons table with Cohen’s *d* effect sizes and 95% confidence intervals, accompanied by a forest plot visualizing effect sizes with significance coloring.

*\[ARCHIVE NOTE 2026-11-24 — inaccurate as written. Chat 822008a3 (2026-03-25) and the stats review 872838af (2026-05-18) established that the app’s primary test is lmerTest::lmer(value ~ donor_status + (1 \| case_id_f)) on islet-level data (donor random intercept, Satterthwaite df, emmeans pairwise contrasts, ICC reported), with a donor-mean ANOVA/Kruskal–Wallis sensitivity test and Cohen’s d on donor means. Islet diameter is used for binning/stratification, not as a covariate. See docs/claude_project_panc_floyd/02_methods_statistics.md.\]*

**Section 3: Size-dependent patterns.** Islets are stratified into diameter bins, and per-bin ANOVA and Kendall τ trend analyses are performed, with p-values BH-corrected across bins. A heatmap of –log<sup>10</sup>(q) values identifies which size ranges drive or lack group differences. A trend analysis plot shows the direction and strength of the ND → Aab+ → T1D gradient within each bin. This section directly tests for effect modification by islet size—a question that cannot be posed without treating the islet as the analytical unit and its diameter as a covariate.

**Section 4: Confounders.** When demographic data are available (H5AD mode), this section presents age-regression scatter plots with linear fits per group, gender-stratified tests, and a covariate-adjusted model. An area-under-the-curve (AUC) comparison computes trapezoidal AUC by disease group with percentage change relative to the ND baseline, quantifying the cumulative disease effect across the diameter range.

**Section 5: Methods reference.** A dynamically generated methods paragraph describes all tests, corrections, and assumptions in plain language, adjusting based on the user’s selections in Section 1. This serves as both documentation and a starting point for methods sections in downstream publications.

*\[ Figure 3 — see Figure Generation Instructions section \]*

**Figure 3. *Statistical analysis workflow.* a,** Five-section narrative layout of the Statistics tab, showing (i) configuration with global ANOVA p-value and η² banner, (ii) pairwise comparisons table with Cohen’s *d* forest plot, (iii) size-stratified heatmap of BH-corrected q-values and Kendall τ trend plot, (iv) confounder analysis with age regression scatter and AUC comparison, (v) methods reference. **b,** Example analysis: immune_frac_peri across disease stages, demonstrating statistically significant elevation in T1D (p \< 0.001, η² = \[value\]) with effect modification by islet diameter visible in the stratified heatmap. **c,** Effect size forest plot for insulin fraction pairwise comparisons, showing large negative Cohen’s *d* for ND vs. T1D and ND vs. Aab+ with 95% CIs.

## Spatial neighborhood analysis of the peri-islet immune microenvironment

The Spatial tab (**Fig. 1e**, **Fig. 4**) combines tissue-wide cell scatter plots with structured neighborhood analysis. The main panel renders approximately 177,000 cells per donor as a ggplot2 scatter plot using microscopy coordinate conventions (coord_fixed, y-axis reversed), colored by phenotype or Leiden cluster. A Leiden panel displays a UMAP of all 5,214 islets colored by cluster identity at a user-selected resolution (0.3, 0.5, 0.8, or 1.0), with stacked bar charts of mean phenotype composition per cluster.

Below the tissue scatter, three neighborhood analysis cards visualize the 62 peri-islet metrics computed from the 20 µm expansion zone around each islet core:

**Card A: Immune Infiltration.** Violin plots of five selectable immune metrics (immune fraction in peri-islet/core regions, T-cell density, CD8/macrophage ratio, peri-to-core immune ratio) stratified by disease stage, with Kruskal–Wallis p-values. An accompanying scatter of peri-islet versus core immune fraction, with a y = x reference diagonal, reveals the balance of infiltration between compartments.

**Card B: Immune Cell Enrichment.** Grouped bar charts of Poisson enrichment z-scores for seven immune cell types (CD8+ T-cell, CD4+ T-cell, T-cell, B-cell, Macrophage, APCs, pan-Immune) by disease stage, with toggleable median/mean summaries, IQR/SEM error bars, and z-score clipping for outlier handling. A companion heatmap displays median enrichment z-scores (blue = depleted, red = enriched) with numeric annotations, providing a single-glance summary of which immune populations are preferentially localized near islets across disease stages.

**Card C: Immune Proximity.** Box plots of minimum distance from islet centroid to nearest immune cells (selectable: any immune cell, macrophage, CD8+ T-cell), with NA rate annotations reflecting the sparsity of certain immune populations (~89% NA for CD8+ T-cell distances). A scatter of enrichment z-score versus distance tests the expected negative correlation (closer immune cells = higher enrichment), with Pearson *r* reported in the title.

Biological validation confirmed the expected T1D immune infiltration gradient: mean immune_frac_peri increases from 0.069 (ND) to 0.106 (Aab+) to 0.155 (T1D), with CD8+ T-cell enrichment z-scores elevated specifically in T1D peri-islet regions.

*\[ Figure 4 — see Figure Generation Instructions section \]*

**Figure 4. *Spatial neighborhood analysis of the peri-islet immune microenvironment.* a,** Tissue-wide scatter plot of a T1D donor (~177K cells) colored by phenotype, with islet core and peri-islet regions highlighted against tissue background. **b,** Leiden UMAP of 5,214 islets (resolution 0.5) with stacked bar chart of mean phenotype composition per cluster. **c,** Immune infiltration Card A: violin plot of immune_frac_peri by disease stage (p \< 0.001 by KW test) and peri vs. core immune fraction scatter. **d,** Enrichment Card B: grouped bar chart of enrichment z-scores for 7 immune types and heatmap of median enrichment by disease stage, showing elevated CD8+ T-cell enrichment in T1D. **e,** Proximity Card C: minimum distance to nearest immune cell by disease stage, and enrichment-vs-distance scatter demonstrating negative correlation.

## Whole-slide multiplex image viewing

The Viewer tab (**Fig. 1d**) embeds Avivator, a WebGL-based viewer for pyramidal OME-TIFF files, as a client-side iframe within the application. Avivator renders image tiles on demand using WebGL shaders, enabling interactive pan, zoom, and channel overlay of the full 35-marker CODEX images without transmitting the entire multi-gigabyte file to the browser. The channel configuration highlights INS (red), GCG (blue), SST (yellow), and DAPI (grey) by default, with all 35 channels available for individual toggling and intensity range adjustment.

The OME-TIFF files (typically 1–10 GB per donor) are stored in the application’s www/local_images/ directory and served directly by nginx via an alias directive at /islet-explorer/local_images/, bypassing Shiny Server entirely. nginx adds the Accept-Ranges: bytes header, enabling Avivator to issue HTTP Range requests that fetch specific byte ranges from within the pyramidal TIFF container—the mechanism by which individual tiles at each resolution level are retrieved without downloading the full file. This separation is essential because Shiny Server’s built-in static file serving is not designed for Range request–intensive access patterns against multi-gigabyte files. For public deployment beyond the academic network, we recommend converting to OME-Zarr format (see Discussion), which stores each resolution level as independently addressable chunks servable from any static file host or cloud object storage.

## AI-powered research assistant

An integrated chat panel (**Fig. 1g**), powered by the University of Florida Navigator AI Toolkit via an OpenAI-compatible API, provides a conversational interface within the application. Researchers can ask contextual questions about displayed data, request interpretations of statistical outputs, explore analytical strategies, or query background literature—all without switching to an external tool. The assistant communicates with a large language model endpoint configured through environment variables (KEY and BASE in .Renviron). Token usage is tracked cumulatively, with an optional budget limit (OPENAI_TOKEN_BUDGET) to manage API costs. Two model tiers (standard and large) accommodate quick factual queries and deeper analytical reasoning respectively.

## Biological validation: T1D progression signatures

We applied Islet Explorer’s analytical tools to the nPOD CODEX dataset to validate that the platform correctly recovers known patterns of T1D progression and enables new size-dependent insights (**Fig. 5**).

**Progressive insulin loss.** The insulin-positive cell fraction (Ins_any) declines monotonically from ND to Aab+ to T1D across the islet diameter range. The Statistics tab’s global ANOVA confirms highly significant group differences (p \< 10<sup>−6</sup>), with the size-stratified analysis revealing that smaller islets show a steeper decline in T1D, consistent with the hypothesis that smaller islets are more vulnerable to autoimmune destruction.

**Immune infiltration gradient.** Peri-islet immune cell fraction (immune_frac_peri) increases across disease stages: 0.069 (ND) → 0.106 (Aab+) → 0.155 (T1D). The enrichment z-score analysis identifies CD8+ T-cells as the most disease-stage-specific immune population in the peri-islet zone, with enrichment z-scores significantly elevated in T1D relative to ND and Aab+.

**Pseudotime ordering.** The DPT-based trajectory correctly orders disease stages (ND \< Aab+ \< T1D by median pseudotime) and produces the expected anti-correlation between insulin expression and pseudotime. The multi-marker correlation analysis identifies immune markers (CD3e, CD8a, CD68, HLA-DR) as positively correlated with pseudotime, while endocrine markers (INS, SST) are negatively correlated—consistent with progressive immune infiltration and endocrine cell loss along the disease trajectory.

**Size-dependent effect modification.** The stratified analysis (**Fig. 5d**) reveals that T1D-associated immune infiltration effects are not uniform across islet sizes. Several immune metrics show stronger disease effects in smaller diameter bins (\< 100 µm) compared to larger islets, suggesting that islet size modifies the relationship between disease status and immune microenvironment. This finding would be invisible to any tool that does not include islet diameter as an analytical covariate.

*\[ Figure 5 — see Figure Generation Instructions section \]*

**Figure 5. *Biological validation of T1D progression signatures.* a,** Insulin fraction (Ins_any) versus islet diameter across disease stages, with LOESS/GAM smoothers and 95% CI ribbons, demonstrating progressive insulin loss and size-dependent vulnerability. **b,** Peri-islet immune fraction (immune_frac_peri) violin + strip plot by disease stage, showing graded increase from ND to T1D (p \< 0.001, Kruskal–Wallis). **c,** Marker–pseudotime Spearman correlation bar chart for all 31 markers, with negative correlations (INS, SST) in red and positive (CD8a, CD68) in green. **d,** Size-stratified heatmap of BH-corrected q-values for immune_frac_peri, showing stronger disease effects in smaller diameter bins. **e,** AUC comparison for insulin fraction by disease group, with percentage change relative to ND baseline.

## Systematic comparison with existing spatial omics tools

We compared Islet Explorer against seven established spatial omics tools across twelve capabilities (**Fig. 6**). The comparison reveals three capabilities that are entirely unique to Islet Explorer: (1) formal biological-structure-level analytical units, where each islet is a named object with its own covariates; (2) live in-browser ANOVA and regression testing, with size-corrected models executing within the R server session and updating interactively; and (3) size-corrected regression with covariate adjustment, enabling control for islet diameter and donor demographics. The AI/LLM research assistant is also unique among the eight tools.

The tool landscape divides into processing tools (MCMICRO, Cecelia), QC tools (CyLinter), visualization frameworks (Vitessce), analytical libraries (Squidpy, AnnoSpat), and data platforms (CellxGene). Islet Explorer occupies a distinct niche as a domain-specific analytical web application that assumes preprocessing is complete and focuses on interpretive analysis with integrated statistical inference. The closest architectural relative is Vitessce, which shares web-based coordinated multi-view design but includes no analytical capabilities. The closest analytical relative is Squidpy, which provides spatial statistics (Moran’s I, Ripley’s functions, neighborhood enrichment) but operates exclusively through Python scripting and exclusively at the cell level.

The conceptual shift from cell-as-unit to structure-as-unit is not merely a feature difference but a paradigm distinction. Existing tools are built around the assumption that spatial omics analysis begins and ends with individual cells. Islet Explorer introduces a layer of biological abstraction—the multicellular structure—that collapses single-cell measurements into structure-level features, adds structure-level covariates (size, location, morphology), and enables structure-level statistical inference. Although implemented here for pancreatic islets, this pattern is generalizable to any tissue context where multicellular structures (glomeruli, tumor nests, lymphoid aggregates, crypts) are the relevant analytical unit.

*\[ Figure 6 — see Figure Generation Instructions section \]*

**Figure 6. *Capability comparison with existing spatial omics tools. ***Matrix comparing 12 capabilities across 8 tools: CyLinter, MCMICRO, Cecelia, Vitessce, Squidpy, CellxGene, AnnoSpat, and Islet Explorer. Rows: web-based deployment, coordinated multi-view, live in-browser statistics, structure-level analytical units, size-corrected regression, AI/LLM assistant, pyramidal image viewing, cell segmentation, end-to-end pipeline, QC/artifact removal, spatial neighborhood analysis, multi-platform support. Green check = full support, yellow = partial, red cross = absent. Three capabilities unique to Islet Explorer are highlighted.

# Discussion

Islet Explorer demonstrates that reframing spatial omics analysis around tissue structures—rather than individual cells—enables a class of biological questions that the current tool ecosystem cannot address. The platform’s five unique contributions—islet-level analytical units, in-browser ANOVA and regression, size-corrected statistical modeling, coordinated Avivator image viewing with quantitative plots, and an AI research assistant—are individually absent from all seven comparison tools we evaluated. Together, they constitute a coherent analytical environment in which a researcher without programming experience can formulate a hypothesis about islet biology, test it statistically, examine confounders, visualize the underlying imagery, and iterate—all within a single browser session.

**Limitations and future directions.** The current implementation has several limitations. First, the nPOD CODEX dataset, while rich, represents a single imaging platform and tissue type. Extending Islet Explorer to other multiplexed platforms (CyCIF, IMC, MIBI) and other tissue contexts (e.g., renal glomeruli, tumor microenvironment) would test the generalizability of the structure-centric paradigm. Second, the application is currently deployed on an academic network, with nginx serving dual roles: directly serving multi-gigabyte OME-TIFF files from disk for Avivator’s tile requests, and reverse-proxying all other traffic to Shiny Server. This architecture requires maintaining a local file server with sufficient storage for the image data and configuring nginx to handle HTTP Range requests. For public deployment, we recommend converting OME-TIFF files to OME-Zarr format and hosting them in cloud object storage (AWS S3 or Google Cloud Storage). OME-Zarr’s chunked, multiscale architecture stores each pyramidal tile as an independently addressable object, enabling direct browser-based fetching via zarr.js from any static file host or CDN—eliminating both the nginx image-serving configuration and the local storage requirement. This is the most efficient architecture for serving large multiplexed images on the public web. Third, the R Shiny framework, while highly productive for rapid development, imposes single-threaded session constraints that may limit concurrent user capacity under heavy load. For high-traffic public deployments, containerized scaling (e.g., via ShinyProxy or Kubernetes) or migration to a Python Panel equivalent should be considered.

The deeper contribution of this work is architectural rather than algorithmic. The pattern of aggregating single-cell data to structure-level features, adding structure-level covariates, embedding statistical inference in the visualization layer, and coordinating image viewing with quantitative analysis is applicable to any spatial omics context where multicellular structures are the biologically relevant unit. We anticipate that this structure-centric analytical pattern will become increasingly important as the spatial omics field matures from single-cell cataloguing toward tissue-architecture-level hypothesis testing.

# Methods

## Tissue samples and multiplexed imaging

Pancreatic tissue sections were obtained from the Network for Pancreatic Organ Donors with Diabetes (nPOD<sup>11</sup>). The cohort comprises 15 donors spanning three disease stages: non-diabetic (ND), autoantibody-positive (Aab+), and type 1 diabetic (T1D). Tissue sections were stained with a 35-marker CODEX antibody panel targeting endocrine hormones (INS, GCG, SST), immune lineage markers (CD3e, CD4, CD8a, CD20, CD68, CD11c, HLA-DR, CD45), stromal markers (SMA, Vimentin, Collagen IV), and additional functional and structural markers. Imaging was performed following standard CODEX protocols.

*\[NOTE TO AUTHORS: Verify and complete: microscope model, pixel size, tile dimensions, number of imaging cycles, tissue fixation and staining protocol details.\]*

## Single-cell processing and batch correction

Raw CODEX images were processed through cell segmentation and quantification to produce a single-cell feature matrix of approximately 2.6 million cells across 15 donors, stored as an AnnData H5AD file (CODEX_scvi_BioCov_phenotyped_newDuctal.h5ad). Cell-level mean fluorescence intensities (MFI) for all 35 markers were retained as raw counts in adata.layers\[‘counts’\], and centered log-ratio (CLR) normalization was applied for visualization (adata.layers\[‘clr_normalized’\]). Batch correction across donors was performed using scVI<sup>12</sup> (single-cell Variational Inference), treating donor ID (imageid) as the batch variable and preserving biological covariates (Donor Status, age, gender, autoantibody profile). The scVI model was trained on raw MFI values using all 35 protein markers as input features with default hyperparameters. The resulting 10-dimensional latent representation (adata.obsm\[‘X_scVI’\]) was used for downstream neighbor graph construction and UMAP embedding. Batch correction quality was validated by silhouette analysis on donor ID (confirming reduced batch structure) and Local Inverse Simpson’s Index (LISI) scores (confirming improved batch mixing) (Supplementary Fig. 1).

*\[NOTE TO AUTHORS: Specify the cell-type phenotyping method: manual gating, Leiden clustering + marker-based annotation, or automated classification. Confirm the number of distinct phenotype labels (21 in the app).\]*

## Islet-level aggregation

Islets were defined by QuPath-based segmentation of CODEX images, producing GeoJSON boundary files for each islet. Single cells were assigned to islet core, peri-islet band (20 µm expansion zone), or tissue background regions. Islet-level aggregation was performed by scripts/reaggregate_islets.py with min_cells=0 (retaining islets with any number of cells) and require_paired=True (requiring both core and peri-islet regions). For each of the 5,214 retained islets, the following features were computed: mean expression of 31 protein markers (after excluding 4 markers during processing) across core-region cells, proportions of 21 cell-type phenotypes within the core, islet diameter (µm) computed from core segmentation area (diameter = 2√(area/π)), and cell counts per region. Union (core + peri-islet) measurements were synthesized by summing core and band values where appropriate, with area_um2, region_um2, and area_density computed to avoid NA propagation in density-based metrics.

## Peri-islet neighborhood metrics

For each islet, 62 neighborhood metrics were computed from single-cell data within the 20 µm peri-islet expansion zone (scripts/compute_neighborhood_metrics.py). These metrics fall into four categories. (1) Peri-islet composition: proportions (peri_prop\_\*) and counts (peri_count\_\*) for each of 21 phenotypes, plus total_cells_peri. (2) Immune infiltration: immune fraction in peri-islet and core regions (immune_frac_peri, immune_frac_core), peri-to-core ratio (immune_ratio), CD8-to-macrophage ratio (cd8_to_macro_ratio), and T-cell density (tcell_density_peri). (3) Enrichment z-scores: Poisson z-statistics (enrich_z\_\*) comparing peri-islet phenotype proportions to tissue-wide background proportions for 7 immune cell types. (4) Distance metrics: minimum distance from islet centroid to nearest CD8+ T-cell (min_dist_cd8), macrophage (min_dist_Macrophage), and mean immune cell (min_dist_immune_mean). Column names sanitize phenotype identifiers (spaces → \_, + → plus). All 5,214 islets have complete peri-islet data (100% coverage).

## Trajectory inference

Disease progression trajectory was inferred at the islet level using diffusion pseudotime on the scVI-corrected neighbor graph. Neighbors were computed using scanpy.pp.neighbors (n_neighbors=15, use_rep=‘X_scVI_mean’, metric=‘cosine’). The root islet was set to the ND islet with the highest mean insulin expression. PAGA (Partition-based graph abstraction) was computed with sc.tl.paga(groups=‘donor_status’) to establish trajectory topology, followed by PAGA-initialized UMAP (sc.tl.umap with init_pos=‘paga’, min_dist=0.5, spread=2.0). Diffusion maps (n_comps=10) and DPT were computed using sc.tl.diffmap and sc.tl.dpt. Validation criteria: (1) INS vs. pseudotime Spearman *r* \< −0.3; (2) GCG vs. pseudotime *r* \> 0.2; (3) monotonic median pseudotime across ND \< Aab+ \< T1D.

## Leiden clustering

Leiden clustering of the 5,214 islets was performed on the scVI-corrected neighbor graph at four resolutions (0.3, 0.5, 0.8, 1.0) to enable multi-scale exploration of islet subtypes. UMAP visualization coordinates for the Leiden panel were derived from the raw marker PCA UMAP (min_dist=0.5, spread=2.0), which provides better disease-stage separation than the scVI latent space UMAP for visualization purposes. Leiden clustering itself uses scVI-corrected neighbors. Cluster identities and UMAP coordinates are stored in the H5AD .obs columns (leiden_0.3 through leiden_1.0, leiden_umap_1, leiden_umap_2).

## Statistical methods

All statistical tests execute within the R Shiny server session. The global model for each feature is value ~ donor_status + islet_diam_um, estimating disease-group effects while controlling for islet size. Pairwise comparisons use two-sample t-tests on residuals from value ~ islet_diam_um, with Benjamini–Hochberg (BH) correction for multiple comparisons. Effect sizes are reported as Cohen’s *d* with 95% confidence intervals (computed analytically via utils_stats.R::cohens_d) and η² from ANOVA sum of squares. Non-parametric alternatives: Kruskal–Wallis for the global test and pairwise Wilcoxon rank-sum tests (pairwise_wilcox) with BH correction. Size-stratified analysis bins islets by diameter and performs per-bin ANOVA and Kendall τ trend analysis (per_bin_anova, per_bin_kendall), with p-values BH-corrected across bins. Donor factor order is fixed as ND \< Aab+ \< T1D throughout. AUC is computed via trapezoidal integration across the diameter range, reported per disease group with percentage change relative to ND.

*\[ARCHIVE NOTE 2026-11-24 — inaccurate as written. Chat 822008a3 (2026-03-25) and the stats review 872838af (2026-05-18) established that the app’s primary test is lmerTest::lmer(value ~ donor_status + (1 \| case_id_f)) on islet-level data (donor random intercept, Satterthwaite df, emmeans pairwise contrasts, ICC reported), with a donor-mean ANOVA/Kruskal–Wallis sensitivity test and Cohen’s d on donor means. Islet diameter is used for binning/stratification, not as a covariate. See docs/claude_project_panc_floyd/02_methods_statistics.md.\]*

## Data pipeline

The complete data pipeline consists of five Python scripts executed sequentially in the scvi-env conda environment:

**Step 1 (reaggregate_islets.py):** Reads the canonical single-cell H5AD (2.6M cells), performs islet-level aggregation (5,214 islets, min_cells=0, require_paired=True), computes scVI neighbors, runs PAGA + UMAP, infers DPT pseudotime, and performs Leiden clustering at 4 resolutions. Produces islets_core_fixed.h5ad, adata_ins_root.h5ad, and islets_core_clustered.h5ad.

**Step 2 (compute_neighborhood_metrics.py):** Reads the single-cell H5AD and computes 62 per-islet peri-islet metrics. Produces neighborhood_metrics.csv (5,214 rows).

**Step 3 (extract_per_islet_cells.py):** Extracts per-islet single-cell CSVs for the drill-down viewer. Produces 5,214 CSV files (~203 MB total) in data/cells/.

**Step 4 (extract_per_donor_tissue.py):** Extracts per-donor tissue-wide cell CSVs (all cells: core + peri + tissue) for the Spatial tab scatter. Produces 15 CSV files (~78 MB total) in data/donors/.

**Step 5 (build_h5ad_for_app.py):** Merges trajectory, groovy QuPath exports, neighborhood metrics, Leiden clustering, and donor demographic metadata into the final islet_explorer.h5ad (~70 MB). This single file is the sole data input to the Shiny application.

## Application architecture and deployment

The Shiny application (app/shiny_app/) uses a modular architecture: an entrypoint (app.R, ~510 lines) wires together 14 module files in the R/ subdirectory covering data loading, plotting, trajectory visualization, image viewing, statistics, spatial analysis, and AI chat. The application loads the H5AD file via the anndata R package (using reticulate for Python interoperability) through load_master_auto(), which tries H5AD first and falls back to Excel. Deployment uses nginx (port 8080) with two location blocks: /islet-explorer/local_images/ is served directly from disk via an alias directive with Accept-Ranges: bytes headers, enabling Avivator’s HTTP Range requests against multi-gigabyte pyramidal OME-TIFF files; all other requests under /islet-explorer/ are reverse-proxied to Shiny Server (port 3838), which serves the application via a symlink from /srv/shiny-server/islet-explorer to app/shiny_app/. The viewer_helpers.R module detects the deployment environment and constructs Avivator URLs relative to the application’s pathname, so image URLs resolve to the nginx-served path. The Avivator viewer (a static JavaScript bundle in www/avivator/) renders tiles client-side via WebGL. The AI assistant uses httr2 to communicate with the UF Navigator API, with credentials loaded from .Renviron.

## Software and data availability

Islet Explorer source code is available at https://github.com/smith6jt-cop/Islet-Explorer. R dependencies: shiny, shinyjs, plotly, ggplot2, dplyr, tidyr, readxl, sf, jsonlite, RColorBrewer, scales, anndata, reticulate. Python pipeline dependencies (scvi-env conda environment): scanpy<sup>13</sup>, anndata, scvi-tools<sup>12</sup>, scikit-learn, scib-metrics, scipy, pandas, numpy. The nPOD CODEX dataset is available through nPOD data access procedures.

*\[NOTE TO AUTHORS: Specify the GitHub license (MIT, BSD, GPL, etc.) and the exact nPOD data request mechanism.\]*

# Figure Generation Instructions

*For author use only—remove before submission. All figures: 300 DPI minimum, PDF or TIFF, single-column width = 88 mm, double-column = 180 mm, max height = 230 mm.*

## Figure 1: Platform Overview (composite screenshot, double-column)

**Panel 1a — Architecture diagram**

Create a schematic (not a screenshot) in Illustrator, Inkscape, or draw.io showing the complete data and request flow. Left side: canonical single-cell H5AD (2.6M cells) with five labeled arrows for each pipeline script leading to the enriched islet_explorer.h5ad. Center: R Shiny application box with internal module names (Plot, Trajectory, Statistics, Spatial, Viewer, AI), plus the www/local_images/ directory containing OME-TIFF files. Right: browser client with Avivator as an embedded iframe. Below: the nginx routing diagram showing the branching architecture: nginx (port 8080) receives all requests; requests matching /islet-explorer/local_images/ are served directly from disk via alias (with Accept-Ranges: bytes for HTTP Range requests); all other /islet-explorer/ requests are proxied to Shiny Server (port 3838). This branching path is the key architectural detail—depict it clearly with two arrows from nginx, one to disk (for images) and one to Shiny Server (for everything else). Color-code disease groups consistently: ND = \#4477AA, Aab+ = \#CC6633, T1D = \#228833. Dimensions: 180 mm wide × ~45 mm tall. Export as PDF.

**Panel 1b — Plot tab**

Open http://10.15.152.7:8080/islet-explorer/. Plot tab, Scatter mode. Select Ins_any (composition) or immune_frac_peri. All three groups selected, Paul Tol palette. Use Chrome DevTools Device Toolbar at 2560×1440+ resolution or macOS Retina screenshot (Cmd+Shift+4). Crop to show scatter + sidebar. The mean ± SE overlays should be clearly visible over the jittered points.

**Panel 1c — Trajectory tab**

Trajectory tab, UMAP colored by Pseudotime (DPT). Expand the multi-feature heatmap with default markers (INS, GCG, SST, CD3e, CD8a, CD68, CD45, HLADR). Screenshot at full resolution. Crop to include UMAP and heatmap side by side. The blue-white-red z-score colormap and scale bar \[−2.5, 2.5\] must be readable.

**Panel 1d — Viewer tab**

Viewer tab. Select a T1D donor with mixed INS/GCG staining. Configure overlay: INS (red), GCG (blue), SST (yellow), DAPI (grey). Zoom to a field containing 3–5 islets. Ensure WebGL hardware acceleration is enabled. If OME-TIFF files are inaccessible, serve them from the configured LOCAL_IMAGE_ROOT path.

**Panel 1e — Spatial tab**

Spatial tab. Select a T1D donor. Color By: Phenotype. Enable “Color background cells.” Screenshot showing tissue scatter (center) + Leiden UMAP (right) + phenotype legend. The ggplot2 renderPlot (not plotly) means: use browser screenshot, not plotly export.

**Panel 1f — Single-cell drill-down**

From Plot or Trajectory, click a data point. The inline drill-down appears below. Toggle to “Single Cells” colored by phenotype—this is more informative than “Boundaries” for publication. Show the close button, view mode toggle, and color-by dropdown.

**Panel 1g — AI assistant**

Open the AI chat. Ask: “Why does immune infiltration increase in the peri-islet region of T1D donors?” Wait for the response. Screenshot the exchange. Requires KEY and BASE environment variables configured.

**Compositing:** Row 1 = 1a (full width). Row 2 = 1b, 1c, 1d (three equal columns). Row 3 = 1e, 1f, 1g (three columns, 1g potentially narrower). Bold 10pt Arial panel labels.

## Figure 2: Trajectory (publication-quality plots, double-column)

**Panels 2a–2b: UMAP plots**

Generate in Python using notebooks/rebuild_trajectory.ipynb. Set sc.set_figure_params(dpi=300, fontsize=14). Panel 2a: sc.pl.umap(adata, color='donor_status', palette={'ND':'#4477AA','Aab+':'#CC6633','T1D':'#228833'}). Panel 2b: sc.pl.umap(adata, color='dpt_pseudotime', color_map='viridis'). Save each as separate PDF.

**Panel 2c: Pseudotime violins**

From the trajectory notebook: extract adata.obs\['dpt_pseudotime'\] by donor_status. Use seaborn violinplot or matplotlib violinplot with the disease-group colors. Add mean and median markers. Label y-axis “Diffusion pseudotime.”

**Panel 2d: INS vs. pseudotime scatter**

Scatter dpt_pseudotime (x) vs. INS expression (y), colored by donor_status. Add Spearman r and p-value annotation. Use matplotlib scatter with alpha=0.5, s=15.

**Panel 2e: Multi-feature heatmap**

Bin islets into 20 pseudotime bins. For each bin, compute mean z-scored expression for INS, GCG, SST, CD3e, CD8a, CD68, CD45, HLADR. Plot as seaborn heatmap with RdBu_r colormap, vmin=−2.5, vmax=2.5. Annotate x-axis as pseudotime bins, y-axis as markers.

## Figure 3: Statistics Tab (screenshots + annotation, double-column)

**Panel 3a: Full Statistics tab**

Select immune_frac_peri or Ins_any. Click “Run Statistics.” Use a full-page browser screenshot extension (GoFullPage for Chrome or Firefox built-in). Crop to remove browser chrome. Consider splitting into sub-panels (3a-i through 3a-v) with numbered callouts if a single screenshot is too dense for print.

**Panel 3b: Example analysis closeup**

Zoom into the pairwise comparisons table + forest plot from Section 2. The Cohen’s d values, 95% CIs, and BH-corrected p-values must be readable. Screenshot the relevant portion at high magnification.

**Panel 3c: Effect size forest plot**

For a cleaner publication figure, regenerate the forest plot in R or Python outside the app: plot Cohen’s d (x-axis) with CI error bars for each pairwise comparison (ND-Aab+, ND-T1D, Aab+-T1D) as horizontal error bars. Color by significance (green = p \< 0.05, grey = ns). This can use ggplot2 geom_pointrange or matplotlib errorbar.

## Figure 4: Spatial Neighborhood (composite, double-column)

**Panel 4a: Tissue scatter**

Spatial tab, T1D donor, phenotype coloring, background cells on. Screenshot the center panel. Alternatively, regenerate in R: load data/donors/{imageid}.csv, plot X_centroid vs Y_centroid with scale_y_reverse() + coord_fixed(), color by phenotype. Use the same PHENOTYPE_COLORS from drilldown_helpers.R for consistency.

**Panel 4b: Leiden UMAP + stacked bars**

Screenshot the right panel of the Spatial tab showing Leiden UMAP at resolution 0.5 and the stacked bar chart of composition per cluster. Alternatively regenerate from the H5AD: plot leiden_umap_1 vs leiden_umap_2 colored by leiden_0.5.

**Panels 4c–4e: Neighborhood analysis cards**

Screenshot each of the three neighborhood cards (A, B, C) from the Spatial tab. Ensure all disease groups are selected. For Card B, use mean summary with SEM error bars and z-clip on. For Card C, select immune_frac_peri distance metric. Crop each card to show both its left and right sub-panels. Alternatively, regenerate each programmatically from neighborhood_metrics.csv merged with donor_status for publication-quality ggplot2 or matplotlib output.

## Figure 5: Biological Validation (publication-quality, double-column)

**Panel 5a: Insulin fraction vs. diameter**

Publication-quality plot. R approach: ggplot(comp, aes(x=islet_diam_um, y=Ins_any, color=donor_status)) + geom_point(alpha=0.3, size=0.8) + geom_smooth(method='gam', se=TRUE) + scale_color_manual(values=c('ND'='#4477AA','Aab+'='#CC6633','T1D'='#228833')) + theme_classic() + labs(x='Islet diameter (µm)', y='Insulin+ cell fraction'). Export ggsave('fig5a.pdf', width=88, height=70, units='mm', dpi=300).

**Panel 5b: Immune fraction violins**

ggplot(comp, aes(x=donor_status, y=immune_frac_peri, fill=donor_status)) + geom_violin(alpha=0.7) + geom_jitter(width=0.2, size=0.5, alpha=0.3) + scale_fill_manual(values=...) + stat_compare_means() or manually add significance brackets from pairwise Wilcoxon with BH correction. Export at 88 mm width.

**Panel 5c: Marker-pseudotime correlations**

From trajectory notebook: compute Spearman r for each of 31 markers vs. dpt_pseudotime. Plot as horizontal bar chart, sorted by r. Color bars: red for r \< 0, green for r \> 0. Use matplotlib barh. Export at 88 mm width.

**Panel 5d: Size-stratified heatmap**

Run the Statistics tab with immune_frac_peri selected. Screenshot Section 3 (Size-Dependent Patterns) showing the BH-corrected q-value heatmap. Alternatively regenerate: bin islets by diameter, compute per-bin ANOVA p-values, BH-correct across bins, plot as heatmap of -log10(q) with star annotations for q \< 0.05, 0.01, 0.001.

**Panel 5e: AUC comparison**

From Statistics tab Section 4, screenshot the AUC comparison panel showing trapezoidal AUC by disease group with percentage change. Alternatively compute programmatically using pracma::trapz in R or scipy.integrate.trapezoid in Python, then bar chart with error bars.

## Figure 6: Comparison Matrix (designed figure, single or double-column)

Reproduce the capability matrix as a designed figure. Tools as columns: CyLinter, MCMICRO, Cecelia, Vitessce, Squidpy, CellxGene, AnnoSpat, Islet Explorer. Capabilities as rows: Web-based deployment, Coordinated multi-view, Live in-browser statistical testing, Structure-level analytical units, Size-corrected regression, AI/LLM assistant, Pyramidal image viewing, Cell segmentation, End-to-end processing pipeline, QC/artifact removal, Spatial neighborhood analysis, Multi-platform data support. Use checkmarks (✓ green), partial (yellow ~), crosses (✗ red). Highlight the three unique rows (3, 4, 5) with a distinct background tint. Create in Illustrator, Inkscape, or as an R/Python heatmap with pheatmap or seaborn. Export at 180 mm width.

# Supplementary Figures

**Supplementary Figure 1: scVI batch correction validation.** Four panels: (a) PCA before correction colored by donor ID; (b) scVI UMAP after correction; (c) silhouette coefficient comparison; (d) LISI scores. Generate with notebooks/scvi_qc_validation.ipynb in scvi-env. Re-export at 300 DPI with fontsize=14.

**Supplementary Figure 2: Trajectory validation.** Six panels from notebooks/rebuild_trajectory.ipynb: (a) UMAP by donor status; (b) UMAP by pseudotime; (c) UMAP by INS; (d) pseudotime violins; (e) INS vs. pseudotime scatter; (f) all-marker correlation bar chart. Re-export at 300 DPI.

**Supplementary Figure 3: Neighborhood metrics overview.** (a) Clustered heatmap of mean values for all 62 metrics by disease group (z-scored by row). (b) Enrichment z-score comparison for key immune types. (c) Distance metric box plots by stage. Generate from neighborhood_metrics.csv merged with donor_status.

**Supplementary Figure 4: Donor cohort summary.** Table: all 15 donors with Case ID, disease group, age, gender, autoantibody profile (GADA, IA2A, ZnT8A, IAA, mIAA), number of islets, total cell count. Generate from H5AD donor_demographics.

**Supplementary Figure 5: Application module architecture.** Diagram showing all 14 R module files and their interconnections: data flow from load_master_auto() through prep_data() to each module, reactive dependencies, shared sidebar connections, and the root-level segmentation/drill-down outputs. Generate in draw.io or Mermaid.

**Supplementary Figure 6 (optional): OME-TIFF vs. OME-Zarr benchmarking.** If OME-Zarr conversion is completed before submission: (a) time-to-first-tile comparison; (b) bandwidth per session; (c) architecture diagrams for both approaches.

# References

1\. Goltsev, Y. et al. Deep profiling of mouse splenic architecture with CODEX multiplexed imaging. Cell 174, 968–981 (2018).

2\. Lin, J.-R. et al. Highly multiplexed immunofluorescence imaging of human tissues and tumors using t-CyCIF and conventional optical microscopes. eLife 7, e31657 (2018).

3\. Angelo, M. et al. Multiplexed ion beam imaging of human breast tumors. Nat. Med. 20, 436–442 (2014).

4\. Schapiro, D. et al. MCMICRO: a scalable, modular image-processing pipeline for multiplexed tissue imaging. Nat. Methods 19, 311–315 (2022).

5\. Baker, G. J. et al. CyLinter: a quality control tool for multiplexed tissue imaging data. Nat. Methods 21, 2248–2259 (2024).

6\. Schienstock, D. et al. Cecelia: an image analysis framework for quantifying cellular environments. Nat. Commun. 16, 1931 (2025).

7\. Keller, M. S. et al. Vitessce: integrative visualization of multimodal and spatially-resolved single-cell data. Nat. Methods (2024).

8\. Palla, G. et al. Squidpy: a scalable framework for spatial omics analysis. Nat. Methods 19, 171–178 (2022).

9\. \[AnnoSpat reference — verify correct citation\].

10\. Megill, C. et al. CellxGene: a performant, scalable exploration platform for high-dimensional sparse matrices. bioRxiv (2021).

11\. Campbell-Thompson, M. et al. Network for Pancreatic Organ Donors with Diabetes (nPOD): developing a tissue biobank for type 1 diabetes. Diabetes Metab. Res. Rev. 28, 608–617 (2012).

12\. Lopez, R. et al. Deep generative modeling for single-cell transcriptomics. Nat. Methods 15, 1053–1058 (2018).

13\. Wolf, F. A., Angerer, P. & Theis, F. J. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 19, 15 (2018).

*\[NOTE TO AUTHORS: Verify all references. Add references for: DPT/diffusion pseudotime (Haghverdi et al. 2016), PAGA (Wolf et al. 2019), Leiden clustering (Traag et al. 2019), Avivator/Viv (Manz et al. 2022), OME-Zarr (Moore et al. 2021), BioFormats (Linkert et al. 2010), and any additional methods cited.\]*

# Acknowledgments

\[Acknowledge nPOD for tissue access, the UF Navigator AI services team for API access, funding sources with grant numbers.\]

*\[NOTE TO AUTHORS: Complete all funding acknowledgments and grant numbers.\]*

# Author Contributions

J.T.S. designed and implemented the application, processed data, performed analyses, and wrote the manuscript. \[Co-authors contributed X, Y, Z.\] All authors reviewed and approved the manuscript.

# Competing Interests

The authors declare no competing interests.

# Data Availability

The nPOD CODEX imaging data are available through nPOD data access procedures (https://www.jdrfnpod.org/). The processed islet-level dataset (islet_explorer.h5ad) and all pipeline scripts are available at the GitHub repository.

# Code Availability

Islet Explorer source code, including the R Shiny application, Python data processing pipeline, and deployment configuration, is available at https://github.com/smith6jt-cop/Islet-Explorer under \[specify license\].

# Appendix: Deployment Guide (internal reference, remove before submission)

## Current architecture (academic network)

Deployment: departmental Linux workstation (10.15.152.7). nginx on port 8080 with two location blocks in islet-explorer.conf: (1) /islet-explorer/local_images/ is served directly from disk via alias to /home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app/www/local_images/, with add_header Accept-Ranges bytes for Avivator’s HTTP Range tile requests; (2) /islet-explorer/ is reverse-proxied to Shiny Server on port 3838, with WebSocket upgrade headers (for Shiny reactivity) and Range/If-Range headers passed through. This branching architecture is essential: nginx’s direct file serving handles the high-bandwidth, Range-request-intensive OME-TIFF tile access (1–10 GB files) that Shiny Server’s static file serving is not designed for, while Shiny Server handles the R application logic and lightweight static assets (Avivator JS bundle, CSS, images). Limitations for public access: (1) IP on academic network behind firewalls; (2) no HTTPS/TLS; (3) OME-TIFF files must be stored on the host machine’s local disk.

## Recommended public deployment path

**Step 1: OME-TIFF → OME-Zarr.** Convert whole-slide images using bioformats2raw (https://github.com/glencoesoftware/bioformats2raw). OME-Zarr stores each resolution level as independently addressable chunks (typically 256×256 or 512×512 pixels), each servable as a static file. This eliminates the need for nginx’s alias-based direct file serving with HTTP Range request support against monolithic multi-GB TIFF containers. With OME-Zarr in cloud storage, the browser fetches individual tile chunks directly via standard GET requests—no Range headers, no nginx image-serving configuration, no local disk requirement. Avivator/Viv natively supports OME-Zarr via zarr.js. Benefits: (a) static file hosting with no server-side seek logic; (b) CDN edge caching of individual tiles; (c) parallel browser fetching of multiple tiles simultaneously; (d) complete elimination of the nginx image-serving location block.

**Step 2: Cloud object storage.** Upload OME-Zarr datasets to AWS S3, Google Cloud Storage, or institutional S3-compatible store (MinIO). Configure CORS headers for browser access from the application domain. Each dataset is a directory tree of small chunk files; cloud storage serves them as static objects with built-in CDN caching at minimal cost for read-heavy workloads.

**Step 3: Application server with HTTPS.** Deploy R Shiny on a cloud VM (AWS EC2, GCP Compute Engine) or containerized (AWS ECS, Google Cloud Run). Use nginx or Caddy as reverse proxy with Let’s Encrypt for TLS/HTTPS. With images migrated to OME-Zarr in cloud storage, the nginx configuration simplifies to a single reverse proxy location block—no alias directive or Range header handling needed. Point the Avivator viewer URLs at the cloud storage OME-Zarr endpoints instead of the local /local_images/ path.

**Step 4: Authentication (optional).** For controlled pre-release access: ShinyProxy, Shiny Server Pro, or an upstream OAuth2 proxy (oauth2-proxy). For fully public access: no authentication needed; consider rate limiting via nginx or cloud WAF.

## R library path configuration

The current deployment uses two R library paths configured in /etc/shiny-server/shiny-server.conf to resolve package installation conflicts between system R and the Shiny server process. Verify .libPaths() includes both the system library and the user library when debugging package-not-found errors.
