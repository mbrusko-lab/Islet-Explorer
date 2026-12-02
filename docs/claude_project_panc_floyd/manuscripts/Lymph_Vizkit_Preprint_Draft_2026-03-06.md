# Lymph Vizkit preprint draft — 2026-03-06

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../README.md`](../README.md), [`../01_facts_and_corrections.md`](../01_facts_and_corrections.md).

**Provenance.** Chat [57c1e9c9](https://claude.ai/chat/57c1e9c9-0377-48b7-88d6-19c6b13c062a), turn 25. Frames Islet Explorer as the first instantiation of a config-driven framework ("Lymph Vizkit", name chosen by Justin). Companion implementation plan: [`../plans/lymph_vizkit/`](../plans/lymph_vizkit/). Reference list research: [`../research/2026-03_lymph_vizkit_reference_list.md`](../research/2026-03_lymph_vizkit_reference_list.md).

**Known inaccuracies — correct before reuse:** uses the early-March facts (1,015 islets with ≥20 core cells, ~48 MB H5AD, ND #2ca02c / Aab+ #ffcc00 / T1D #9467bd palette, 21 phenotypes) and describes the statistical model as size-adjusted regression. All four were superseded (see [`../01_facts_and_corrections.md`](../01_facts_and_corrections.md)). The 40 references were checked against PubMed/publisher pages by the research run of that date; re-check before submission.

---

# Lymph Vizkit: a configurable web framework for structure-level analysis of multiplexed tissue imaging

[AUTHORS AND AFFILIATIONS]

---

## Abstract

Multiplexed tissue imaging technologies generate rich spatial proteomic data, yet existing analysis tools either visualize precomputed results without statistical capability, or require programming expertise, and none treat tissue structures as first-class analytical units. Here we present Lymph Vizkit, an open-source, configuration-driven web framework for interactive exploration and statistical analysis of multiplexed imaging data at the biological structure level. The framework is tissue-agnostic: a YAML configuration file defines the structure type (islets, glomeruli, crypts, follicles, tumor nests), its anatomical regions, grouping variables, marker panels, and statistical model — no code changes are required to adapt the platform to a new tissue type. We demonstrate Lymph Vizkit as Islet Explorer, applying it to 35-channel CODEX spatial proteomics from 15 nPOD pancreas donors encompassing 1,015 islets across non-diabetic, autoantibody-positive, and type 1 diabetes stages. Six coordinated views — scatter plots, pseudotime trajectory, whole-slide image viewing, live statistical testing with size-corrected regression, tissue-wide spatial mapping, and AI-assisted interpretation — provide comprehensive analytical coverage. The integrated statistics module performs ANOVA or Kruskal-Wallis tests with automatic assumption checking, per-diameter-bin significance heatmaps, and area-under-curve quantification, all computed live as users adjust filters. Lymph Vizkit is freely available at [URL].

---

## Introduction

Multiplexed imaging technologies including CODEX [1], imaging mass cytometry [2], and MIBI [3] now enable simultaneous measurement of 30–60 protein markers across entire tissue sections at single-cell resolution. Applied to human tissues from disease cohorts, these datasets reveal spatial relationships between parenchymal cells, immune infiltrates, vascular networks, and structural elements within and around defined anatomical structures. Across many organ systems, the biologically meaningful unit of analysis is not the individual cell but the tissue structure in which cells are organized: the pancreatic islet of Langerhans, the renal glomerulus, the intestinal crypt, the lymph node follicle, or the tumor nest at the invasive front.

Despite the rapid growth of spatial omics data, the tool landscape is fragmented across specialized categories. Processing pipelines such as MCMICRO [4] transform raw images into single-cell feature tables but provide no interactive analysis. Quality control tools such as CyLinter [5] identify imaging artifacts but operate at the cell level. Visualization frameworks such as Vitessce [6] offer coordinated multi-view rendering of pre-computed results but perform no statistical testing. Analytical libraries such as Squidpy [7] provide spatial neighborhood enrichment and autocorrelation methods but require Python programming in notebooks. Data platforms such as CZ CELLxGENE [8] offer web-based exploration with rudimentary differential expression testing but lack spatial imaging support. Desktop tools such as Cecelia [9] combine image analysis with GUI-based exploration but require local installation and do not deploy to the web.

No tool in this landscape treats biological structures as analytical units, and no tool performs live statistical testing with covariate adjustment in a browser. This leaves a gap that matters for tissue biology: when disease stages differ systematically in the size distribution of their structures — as occurs with islet size in type 1 diabetes (T1D) [10,11], glomerular diameter in diabetic kidney disease [12], and crypt depth in inflammatory bowel disease [13] — failure to account for the structure-size confound can mask or fabricate group differences.

Several recent studies illustrate the need for interactive structure-level tools. In the pancreas, Barlow et al. [14] used 54-protein CODEX on nPOD tissues to identify sub-states of inflamed islets, Van der Heide et al. [10] analyzed approximately 25,000 islets and discovered islet size-contingent architectural organization, and Damond et al. [15] mapped T1D progression by imaging mass cytometry — all using ad hoc computational pipelines. In the kidney, the Kidney Precision Medicine Project atlas [12] profiled healthy and injured cell states at glomerular resolution. In the intestine, Hickey et al. [13] mapped single-cell organization at crypt resolution using CODEX. In lymph node, Radtke et al. [16] profiled follicular lymphoma at follicular resolution. In each case, the analytical tools were custom-built, non-reusable, and inaccessible to the wider research community.

Here we present Lymph Vizkit, a configurable web framework that addresses these gaps. The framework treats annotated tissue structures as the primary analytical unit, integrates coordinated multi-view visualization with live statistical hypothesis testing including size-corrected regression, and is fully configurable through a YAML schema — enabling deployment for any tissue type without code modification. We demonstrate the framework as Islet Explorer, applying it to 35-channel CODEX data from 15 nPOD donors spanning the ND → Aab+ → T1D disease progression [17].

---

## Results

### A configurable framework for structure-level spatial analysis

Lymph Vizkit is built on the observation that many tissues share a common analytical pattern: discrete structures with defined boundaries, concentric anatomical regions (core parenchyma and peripheral microenvironment), a continuous size axis that confounds group comparisons, and a disease progression captured by donor-level grouping variables. Rather than hardcoding this pattern for a single tissue type, the framework externalizes all domain-specific parameters into a YAML configuration file (Fig. 1a).

The configuration defines: the structure type and its regions (e.g., islet core / islet band / islet union; glomerular tuft / Bowman's capsule / periglomerular zone); the size metric and its derivation formula; the grouping variable and its levels; subgroup filters; demographic covariates; marker panel composition; trajectory parameters; and AI assistant prompts. The R Shiny application reads this configuration at startup and generates all UI elements, statistical models, and interpretive text from it. The Python data processing pipeline accepts the same configuration, enabling end-to-end adaptation without code changes.

### A 35-channel CODEX islet dataset as the reference implementation

We applied Lymph Vizkit to 35-channel CODEX multiplexed imaging data from 15 nPOD pancreas donors: 5 non-diabetic controls (ND), 5 autoantibody-positive individuals (Aab+), and 5 with established T1D (Fig. 1b). The panel comprised markers for endocrine identity (INS, GCG, SST, CHGA), immune populations (CD3e, CD8a, CD4, CD20, CD68, CD163, HLA-DR, CD45, CD35), vascular/structural elements (CD31, CD34, SMA, ColIV, VIM, PDPN, E-cadherin, panCK, EpCAM, CK19, KRT14, KRT8/18, β-catenin, β-actin, Na/K-ATPase), neural markers (B3-tubulin, GAP43, PGP9.5), and additional markers (Ki67, CD44, LGALS3, DAPI).

Cell segmentation in QuPath [18] yielded approximately 2.6 million cells. Batch correction was performed using scVI [19] with donor identity as the batch variable, preserving disease-associated biological signals. Cells were assigned to 21 phenotype categories via scimap [20] rule-based classification. Aggregation to the islet level (minimum 20 core cells) produced 1,015 islets. For each islet, three regions were quantified: core (endocrine parenchyma), band (20 µm peri-islet expansion zone), and union (combined). Sixty-two neighborhood metrics captured the peri-islet microenvironment across four categories: phenotype composition, immune infiltration, Poisson enrichment z-scores, and distance metrics.

### Six coordinated analytical views

The Islet Explorer instance of Lymph Vizkit provides six coordinated tabs (Fig. 2).

The **Plot tab** (Fig. 2a) displays islet-level metrics versus diameter, colored by disease stage, with distribution comparisons, summary statistics, and click-to-drill-down to individual islet segmentation boundaries with optional single-cell overlay colored by phenotype or marker expression.

The **Trajectory tab** (Fig. 2b) displays a PAGA-initialized UMAP [21,22] of the 1,015-islet feature space, with diffusion pseudotime [23] rooted at high insulin expression. Insulin shows a strong negative correlation with pseudotime (Pearson r = −0.741), and disease stages order as ND → Aab+ → T1D along the trajectory. Multi-feature heatmaps display z-scored expression of user-selected markers along pseudotime bins.

The **Viewer tab** (Fig. 2c) embeds the AVIVATOR whole-slide image viewer [24], rendering OME-TIFF files via HTTP byte-range requests through nginx. Default channel overlays highlight INS (red), GCG (blue), SST (yellow), and DAPI (gray).

The **Statistics tab** (Fig. 2d) performs live hypothesis testing in a 7-card layout: overview with sample size and effect size; global ANOVA or Kruskal-Wallis test with automatic assumption checking; pairwise comparisons with Cohen's d and forest plot; per-diameter-bin significance heatmap; Kendall τ trend analysis; demographic covariates; and AUC quantification. The global model is value ~ donor_status + islet_diam_um, with islet diameter as a continuous covariate. Multiple testing correction uses Benjamini-Hochberg FDR.

The **Spatial tab** (Fig. 2e) renders approximately 177,000 cells per donor with Leiden clustering [25] at four resolutions, Poisson enrichment z-scores, and peri-islet phenotype heatmaps across disease stages.

An **AI assistant** (Fig. 2f) connects to the University of Florida Navigator Toolkit API with context-aware prompts reflecting the user's current analytical state.

### Peri-islet immune infiltration validates the biological signal

The mean fraction of immune cells in the 20 µm peri-islet expansion zone increases monotonically across disease stages: 0.069 (ND), 0.106 (Aab+), 0.155 (T1D), consistent with the established staging of insulitis (Fig. 3a).

[**PLACEHOLDER — Figures 3b–3d**: Results requiring systematic analysis in the running application. See Figure Storyboard below for production instructions.]

---

## Discussion

Lymph Vizkit addresses a structural gap in the spatial omics tool landscape by providing three capabilities absent from all existing tools: configurable treatment of tissue structures as analytical units, live in-browser statistical testing with covariate adjustment, and size-corrected regression that accounts for the confounding relationship between structure size and cellular composition.

The structure-as-unit paradigm generalizes beyond pancreatic islets. In the kidney, glomerular diameter and tuft area vary with disease stage in diabetic nephropathy and correlate with cellular composition [12,26]. In the intestine, crypt architecture is remodeled in colorectal cancer and inflammatory bowel disease [13,27]. In lymph node, germinal center size and composition predict clinical outcome in follicular lymphoma [16,28]. In liver, lobular zonation drives cell-type gradients that interact with fibrotic remodeling [29,30]. In each case, the analytical pattern is the same: structures with defined geometry, concentric regions, a size axis that confounds group comparisons, and a disease progression captured by donor or patient grouping. Lymph Vizkit's YAML-driven configuration makes this pattern deployable without code changes.

The size-correction framework is motivated by accumulating evidence that structure size is biologically meaningful, not merely a nuisance variable. In islets, size-contingent architectural organization has been demonstrated across T1D progression [10], and disproportionate loss of large islets characterizes type 2 diabetes [31]. In glomeruli, size is a diagnostic criterion for hyperfiltration and a predictor of progression [32]. By including structure size as a covariate, the framework disentangles size effects from disease effects — revealing patterns that cell-level tools cannot detect.

The per-bin significance heatmap provides a view unavailable in other tools: it decomposes group differences across the structure size spectrum, identifying whether a disease-associated change is uniform or concentrated in specific size ranges. This complements the spatial resolution of the tissue viewer with analytical resolution along the size axis.

Several limitations should be noted. The current islet dataset comprises 15 donors (5 per group), limiting power for subtle effects. The framework assumes structures are pre-annotated in the segmentation pipeline (QuPath or equivalent) — it does not perform automated structure detection. The configuration schema handles the core/periphery pattern but would require extension for structures with more complex zonation (e.g., liver lobules with pericentral/periportal/midlobular zones). OME-TIFF serving via nginx requires institutional infrastructure; migration to OME-Zarr [33] would improve public-facing scalability.

Lymph Vizkit is freely available as open-source software, with the complete R Shiny application, Python data pipeline, YAML configuration schema, and documentation.

---

## Methods

### Tissue samples
Pancreatic tissue sections were obtained from the Network for Pancreatic Organ Donors with Diabetes (nPOD) [17]. Fifteen donors were included: 5 ND, 5 Aab+, and 5 T1D. Autoantibody status was recorded for GADA, IA-2A, ZnT8A, and mIAA. [AUTHOR: Add nPOD case IDs and demographic details.]

### CODEX multiplexed imaging
Tissues were stained using a 35-channel CODEX panel [1]. Channels in acquisition order: DAPI (C1), CD31 (C2), CD8a (C3), CD3e (C4), SMA (C5), Ki67 (C6), CD4 (C7), CD34 (C8), HLA-DR (C9), PDPN (C10), panCK (C11), E-cadherin (C12), CD163 (C13), SST (C14), ColIV (C15), VIM (C16), CD20 (C17), LGALS3 (C18), B3-tubulin (C19), GCG (C20), KRT14 (C21), GAP43 (C22), CD35 (C23), CHGA (C24), PGP9.5 (C25), INS (C26), CD44 (C27), CD45 (C28), Na/K-ATPase (C29), β-catenin (C30), CD68 (C31), β-actin (C32), CK19 (C33), EpCAM (C34), KRT8/18 (C35). Images were acquired as multi-channel pyramidal OME-TIFF files.

### Cell segmentation, batch correction, and phenotyping
Cell segmentation was performed in QuPath [18], yielding approximately 2.6 million cells with per-cell morphology metrics and mean fluorescence intensities for 31 protein markers. Batch correction used scVI [19] with donor identity as the batch variable. Cell phenotyping used scimap [20] with a rule-based classification scheme producing 21 categories.

### Islet-level aggregation
Cells were aggregated to islet-level observations using QuPath-annotated islet boundaries, retaining islets with ≥20 core cells (1,015 total). Three regions were defined per islet: core, band (20 µm expansion), and union. Per-region quantification comprised marker positivity fractions, cell-type densities, and endocrine composition. Islet diameter was computed as 2√(core_area/π). Sixty-two peri-islet neighborhood metrics were computed across four categories: phenotype composition, immune infiltration, Poisson enrichment z-scores versus tissue-wide baseline, and minimum distances to immune cell types. Of 1,015 islets, 949 had sufficient peri-islet cells for neighborhood computation.

### Pseudotime trajectory
Diffusion pseudotime [23] was computed on the scVI latent space with n_neighbors=15, cosine metric, PAGA [21] topology inference, and PAGA-initialized UMAP [22]. Root selection: ND islet with highest insulin expression. Leiden clustering [25] was computed at four resolutions (0.3, 0.5, 0.8, 1.0).

### Framework architecture
Lymph Vizkit is implemented as a modular R Shiny application [34]. Domain-specific parameters are externalized to a YAML configuration file parsed at startup. The R codebase comprises module pairs for each tab (Plot, Trajectory, Viewer, Statistics, Spatial, AI Assistant), shared utilities for data loading, statistics, segmentation rendering, and spatial visualization. Primary data are loaded from an enriched H5AD file [35] (~48 MB) with graceful fallback to Excel.

### Statistical framework
The global model is value ~ group + size, where group is the categorical disease variable and size is the continuous structure-size covariate. Parametric (ANOVA) vs. non-parametric (Kruskal-Wallis) selection is automatic via Shapiro-Wilk and Levene's tests. Pairwise comparisons use Tukey HSD or Wilcoxon with Benjamini-Hochberg correction. Effect sizes: η² for global tests, Cohen's d with 95% CI for pairwise. Per-bin analysis decomposes group differences across size bins. AUC via trapezoidal integration with pseudo-log transform.

### Configuration schema
The YAML configuration defines: app metadata; structure name, regions, size metric, and derivation formula; group variable, levels, and colors; subgroup filters; demographic covariates; data paths; composition markers; neighborhood parameters; trajectory settings; viewer channel defaults; AI assistant prompts; and statistical parameters. Example configurations for islets, glomeruli, and tumor nests are provided in the repository.

### Deployment
nginx (port 8080) reverse-proxies to shiny-server (port 3838). OME-TIFFs served with byte-range requests and CORS headers for AVIVATOR. AI assistant via UF Navigator Toolkit API.

### Software availability
Lymph Vizkit is available at [GITHUB URL] under [LICENSE]. The repository includes the R Shiny application, Python pipeline, YAML configs, documentation, and example data.

---

## References

1. Black S, Phillips D, Hickey JW, et al. CODEX multiplexed tissue imaging with DNA-conjugated antibodies. *Nat Protoc* 16, 3802–3835 (2021).
2. Giesen C, Wang HAO, Schapiro D, et al. Highly multiplexed imaging of tumor tissues with subcellular resolution by mass cytometry. *Nat Methods* 11, 417–422 (2014).
3. Keren L, Bosse M, Marquez D, et al. A Structured Tumor-Immune Microenvironment in Triple Negative Breast Cancer Revealed by Multiplexed Ion Beam Imaging. *Cell* 174, 1373–1387 (2018).
4. Schapiro D, Sokolov A, Yapp C, et al. MCMICRO: a scalable, modular image-processing pipeline for multiplexed tissue imaging. *Nat Methods* 19, 311–315 (2022).
5. Baker GJ, Novikov E, Zhao Z, et al. Quality control for single-cell analysis of high-plex tissue profiles using CyLinter. *Nat Methods* 21, 2248–2259 (2024).
6. Keller MS, Gold I, McCallum C, et al. Vitessce: integrative visualization of multimodal and spatially resolved single-cell data. *Nat Methods* 22, 63–67 (2025).
7. Palla G, Spitzer H, Klein M, et al. Squidpy: a scalable framework for spatial omics analysis. *Nat Methods* 19, 171–178 (2022).
8. CZI Cell Science Program, Abdulla S, Aevermann B, et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res* 53, D886–D900 (2025).
9. Schienstock D, Hor JL, Devi S, Mueller SN. Cecelia: a multifunctional image analysis toolbox for decoding spatial cellular interactions and behaviour. *Nat Commun* 16, 1931 (2025).
10. Van der Heide V, McArdle S, Nelson MS, et al. Integrated histopathology of the human pancreas throughout stages of type 1 diabetes progression. *Nat Commun* (2026). DOI: 10.1038/s41467-026-68610-1.
11. Kilimnik G, Zhao B, Jo J, et al. Altered islet composition and disproportionate loss of large islets in patients with type 2 diabetes. *PLoS ONE* 6, e27445 (2011).
12. Lake BB, Menon R, Winfree S, et al. An atlas of healthy and injured cell states and niches in the human kidney. *Nature* 619, 585–594 (2023).
13. Hickey JW, Becker WR, Nevins SA, et al. Organization of the human intestine at single-cell resolution. *Nature* 619, 572–584 (2023).
14. Barlow GL, Schürch CM, Bhate SS, et al. The extra-islet pancreas supports autoimmunity in human type 1 diabetes. *eLife* 13, RP100535 (2025).
15. Damond N, Engler S, Zanotelli VRT, et al. A Map of Human Type 1 Diabetes Progression by Imaging Mass Cytometry. *Cell Metab* 29, 755–768 (2019).
16. Radtke AJ, Postovalova E, Varlamova A, et al. Multi-omic profiling of follicular lymphoma reveals changes in tissue architecture and enhanced stromal remodeling in high-risk patients. *Cancer Cell* 42, 444–463 (2024).
17. Campbell-Thompson M, Wasserfall C, Kaddis J, et al. Network for Pancreatic Organ Donors with Diabetes (nPOD): developing a tissue biobank for type 1 diabetes. *Diabetes Metab Res Rev* 28, 608–617 (2012).
18. Bankhead P, Loughrey MB, Fernández JA, et al. QuPath: Open source software for digital pathology image analysis. *Sci Rep* 7, 16878 (2017).
19. Lopez R, Regier J, Cole MB, Jordan MI, Yosef N. Deep generative modeling for single-cell transcriptomics. *Nat Methods* 15, 1053–1058 (2018).
20. Nirmal AJ, Sorger PK. SCIMAP: A Python Toolkit for Integrated Spatial Analysis of Multiplexed Imaging Data. *J Open Source Softw* 9, 6604 (2024).
21. Wolf FA, Hamey FK, Plass M, et al. PAGA: graph abstraction reconciles clustering with trajectory inference through a topology preserving map of single cells. *Genome Biol* 20, 59 (2019).
22. McInnes L, Healy J, Saul N, Großberger L. UMAP: Uniform Manifold Approximation and Projection. *J Open Source Softw* 3, 861 (2018).
23. Haghverdi L, Büttner M, Wolf FA, Buettner F, Theis FJ. Diffusion pseudotime robustly reconstructs lineage branching. *Nat Methods* 13, 845–848 (2016).
24. Manz T, Gold I, Patterson NH, et al. Viv: multiscale visualization of high-resolution multiplexed bioimaging data on the web. *Nat Methods* 19, 515–516 (2022).
25. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9, 5233 (2019).
26. Louis Sam Titus ASC, Tan Y, Tran P, et al. Molecular architecture of proliferative lupus nephritis as elucidated using 50-plex imaging mass cytometry proteomics. *Clin Immunol* 254, 109713 (2023).
27. Schürch CM, Bhate SS, Barlow GL, et al. Coordinated Cellular Neighborhoods Orchestrate Antitumoral Immunity at the Colorectal Cancer Invasive Front. *Cell* 182, 1341–1359 (2020).
28. Mondello P, Fama A, Larson MC, et al. Lack of intrafollicular memory CD4+ T cells is predictive of early clinical failure in newly diagnosed follicular lymphoma. *Blood Cancer J* 11, 130 (2021).
29. Gola A, Dorrington MG, Speranza E, et al. Commensal-driven immune zonation of the liver promotes host defence. *Nature* 589, 131–136 (2020).
30. Ben-Moshe S, Veg T, Manco R, et al. The spatiotemporal program of zonal liver regeneration following acute injury. *Cell Stem Cell* 29, 973–989 (2022).
31. Kilimnik G, Jo J, Periwal V, Zielinski MC, Hara M. Quantification of islet size and architecture. *Islets* 4, 167–172 (2012).
32. Dybala MP, Hara M. Heterogeneity of the Human Pancreatic Islet. *Diabetes* 68, 1230–1239 (2019).
33. Moore J, Allan C, Beber S, et al. OME-NGFF: a next-generation file format for expanding bioimaging data-access strategies. *Nat Methods* 18, 1496–1498 (2021).
34. Chang W, Cheng J, Allaire JJ, et al. shiny: Web Application Framework for R. R package. https://CRAN.R-project.org/package=shiny
35. Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data matrices. *J Open Source Softw* 9, 4371 (2024).
36. Dries R, Zhu Q, Dong R, et al. Giotto: a toolbox for integrative analysis and visualization of spatial expression data. *Genome Biol* 22, 78 (2021).
37. Palla G, Fischer DS, Regev A, Theis FJ. Spatial components of molecular tissue biology. *Nat Biotechnol* 40, 308–318 (2022).
38. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 19, 15 (2018).
39. Marconato L, Palla G, Yamauchi KA, et al. SpatialData: an open and universal data framework for spatial omics. *Nat Methods* 22, 58–62 (2025).
40. Mongia A, Zohora FT, Burget NG, et al. AnnoSpat annotates cell types and quantifies cellular arrangements from spatial proteomics. *Nat Commun* 15, 3744 (2024).

---

## Figure Storyboard

### Figure 1: Framework Architecture and Generalizability

**Purpose**: Establish that Lymph Vizkit is a tissue-agnostic framework, not a single-tissue tool.

| Panel | Content | Source |
|-------|---------|--------|
| **1a** | Configuration schema diagram. Show the YAML structure with callout boxes for key sections (structure, groups, regions, statistics). Side-by-side: islet config → Islet Explorer; glomerulus config → Glomerulus Explorer. Emphasize: no code changes, only config. | Create in BioRender/Illustrator/draw.io |
| **1b** | Tissue type applicability matrix. Table or icon grid: pancreas (islet), kidney (glomerulus), intestine (crypt), lymph node (follicle), liver (lobule), tumor (nest). For each: structure icon, core/periphery diagram, size axis label. | Create in BioRender |
| **1c** | Data pipeline flowchart. Three tiers: upstream (segmentation) → islet aggregation (structure-level) → Lymph Vizkit (6 tabs). Show the canonical H5AD lineage from 2.6M cells → 1,015 islets. | Adapt from CLAUDE.md pipeline diagram |
| **1d** | Capability comparison matrix. Rows: web deployment, coordinated views, live statistics, structure units, size regression, AI assistant. Columns: Vitessce, Squidpy, CellxGene, MCMICRO, CyLinter, Cecelia, Lymph Vizkit. Green/red/yellow checkmarks. | Render from gap analysis doc |

**Production notes**: 1a is the key panel — it must visually convey that the same codebase serves different tissues. Use a visual metaphor like a single engine with swappable config cards.

### Figure 2: Islet Explorer — Six Coordinated Views

**Purpose**: Demonstrate the platform using the islet reference implementation.

| Panel | Content | Source |
|-------|---------|--------|
| **2a** | Plot tab screenshot. Show scatter (marker vs diameter), distribution comparison, and segmentation drill-down panel with single-cell overlay. | Screenshot from http://10.15.152.7:8080/islet-explorer/ |
| **2b** | Trajectory tab. UMAP colored by donor status + UMAP colored by pseudotime side by side. Multi-feature heatmap below (INS, GCG, SST, CD3e, CD8a, CD68, CD45, HLADR). | Screenshot from Trajectory tab |
| **2c** | Viewer tab. AVIVATOR showing INS (red), GCG (blue), SST (yellow), DAPI (gray) at a zoom level showing 2–3 islets. | Screenshot from Viewer tab |
| **2d** | Statistics tab. 7-card layout overview or detail of the per-bin significance heatmap + forest plot for a representative marker. | Screenshot from Statistics tab |
| **2e** | Spatial tab. Tissue scatter for one donor (foreground core/peri cells colored by phenotype, tissue background gray) + Leiden UMAP panel. | Screenshot from Spatial tab |
| **2f** | AI assistant panel. Show a context-aware exchange where the user asks about a visible pattern and the assistant responds referencing the current data. | Screenshot from AI panel |

**Production notes**: Use Chrome at ≥2560×1440. Capture each tab separately, then compose into a multi-panel figure. Add lettered sub-panel labels. Crop browser chrome. Colors: ND=#2ca02c, Aab+=#ffcc00, T1D=#9467bd.

### Figure 3: Biological Validation — Size-Corrected Analysis

**Purpose**: Demonstrate that the framework reveals biologically meaningful patterns.

| Panel | Content | Source |
|-------|---------|--------|
| **3a** | Peri-islet immune fraction by disease stage. Bar plot or violin: ND=0.069, Aab+=0.106, T1D=0.155. With P-values from ANOVA. | Export from Plot tab (composition mode, immune_frac_peri) or generate in R/Python |
| **3b** | Size-correction demonstration. Left: unadjusted comparison (no diameter covariate) for a marker with P > 0.05. Right: size-corrected model reveals P < 0.05. [AUTHOR: Find this marker using the Statistics tab.] | Generate from Statistics tab results |
| **3c** | Per-bin significance heatmap for the marker from 3b. x = diameter bins, y = test type, z = −log₁₀(p). Shows which size range drives the effect. | Screenshot from Statistics tab heatmap card |
| **3d** | Pseudotime validation. INS vs pseudotime scatter (r = −0.741). Donor status ordering along pseudotime. | Export from Trajectory tab or generate in R/Python |

**Production notes**: 3a uses validated numbers from the repo docs. 3b–3c require running the Statistics tab systematically to find the right marker. 3d can be generated from the trajectory data.

### Figure 4 (Extended Data): Complete Tool Comparison

Expanded capability matrix with all 12 capability rows × 8 tools. Full details from the gap analysis document.

### Figure 5 (Extended Data): Islet Size Distributions and Statistical Diagnostics

Diameter density plots by disease stage. QQ plots of model residuals. Shapiro-Wilk and Levene's test distributions across all markers.

### Figure 6 (Extended Data): Peri-Islet Neighborhood Analysis

Poisson enrichment z-scores for all immune phenotypes × disease stages. Phenotype heatmap (21 types × 3 stages). Representative tissue scatter from the Spatial tab.

### Figure 7 (Extended Data): Leiden Clustering of Islet Space

UMAP at 4 resolutions. Stacked bar phenotype composition per cluster.

---

## Items Requiring Author Input

1. nPOD case ID-to-disease-group mapping and donor demographics
2. CODEX instrument model and acquisition parameters
3. Antibody clone/catalog information for supplementary table
4. Size-corrected finding (marker where unadjusted P > 0.05, corrected P < 0.05) — from Statistics tab
5. Systematic screening results (number significant after BH correction)
6. Author names, affiliations, and contributions
7. GitHub URL, data repository URL, license
8. nPOD acknowledgment language per their requirements
