# Research report: how Islet Explorer fills gaps left by seven spatial-omics tools

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Content below is reproduced as generated at the time; it is a historical record, not a description of the current app. Current state: repo `README.md`, `CLAUDE.md`, `docs/workflow_user_guide.md`. Index and corrections: [`../README.md`](../README.md), [`../01_facts_and_corrections.md`](../01_facts_and_corrections.md).

**Provenance.** Chat 57c1e9c9, turn 5. Compares CyLinter, MCMICRO, Cecelia, Vitessce, Squidpy, CellxGene and AnnoSpat. HPAP mentions refer to the dataset attribution that was later corrected to nPOD, or to AnnoSpat's HPAP use. Sources: `2026-03_seven_tools_gap_analysis_sources.txt`. The repo's `docs/competitive_landscape.md` (Feb 2026, 25 tools) is the broader companion.

---

# How Islet Explorer fills the gaps left by seven spatial omics tools

**No existing spatial omics tool combines web-based coordinated visualization, integrated statistical testing, and biological-structure-level analysis in a single application.** CyLinter, MCMICRO, and Cecelia each address critical stages of the multiplexed imaging workflow — quality control, end-to-end processing, and GUI-based analysis respectively — yet all three operate fundamentally at the single-cell level and lack in-browser statistical inference. When these tools are evaluated alongside Vitessce, Squidpy, CellxGene, and AnnoSpat, a clear capability vacuum emerges: Islet Explorer occupies a unique niche by treating islets as first-class analytical units, embedding live ANOVA and size-corrected regression directly in the browser, and linking AVIVATOR image viewing with quantitative plots in a coordinated multi-view interface.

---

## CyLinter: the quality gatekeeper for multiplexed tissue data

CyLinter, published as a **full research article in Nature Methods (2024, Vol. 21, pp. 2248–2259)** by Gregory Baker and colleagues at Harvard Medical School's Laboratory of Systems Pharmacology, is the field's first dedicated quality control tool that integrates pixel-level image review with single-cell data filtering. Its publication contains **6 main figures, 6 extended data figures, and 8 supplementary figures** — a notably figure-rich strategy designed to exhaustively catalog imaging artifacts (tissue folds, antibody aggregates, air bubbles, stitching errors) and demonstrate their downstream effects on UMAP embeddings.

The tool's scope is **primarily QC, with secondary analysis capabilities**. Its core workflow walks users through ROI-based artifact removal, nuclear intensity filtering, cell area gating, cycle correlation checks, and channel outlier pruning — culminating in a novel **metaQC module** that uses unsupervised clustering to correct for human gating bias. Beyond QC, CyLinter includes PCA, HDBSCAN clustering, cell-state gating, and frequency statistics, making it more than a pure preprocessing tool. Its unique contribution is the human-in-the-loop paradigm: computer-assisted review where researchers draw ROIs directly on Napari-rendered images while simultaneously viewing density histograms and UMAP embeddings. The tool demonstrated its value by salvaging otherwise uninterpretable clinical trial data from the TOPACIO study, where **84% of cells** required removal due to artifacts.

CyLinter is a **Python desktop application** using Napari as its image viewer, installed via Conda. It is platform-agnostic, supporting **CODEX, CyCIF, IMC, MIBI, mIHC, MxIF, 4i, IBEX, and Immuno-SABER** through standard TIFF/OME-TIFF inputs. It does provide coordinated linking between plots and images — flagged outlier cells appear as scatter points at their spatial coordinates in Napari — but this linking is narrowly scoped to QC gating rather than general exploratory analysis. It performs no live statistical testing beyond frequency statistics, does not treat biological structures as analytical units, supports no regression or covariate adjustment, and includes no AI/LLM assistant.

## MCMICRO: the modular pipeline that connects the ecosystem

MCMICRO was published as a **Brief Communication in Nature Methods (2022, Vol. 19, pp. 311–315)** by Schapiro, Sokolov, Yapp, and 24 co-authors from the Harvard LSP and Human Tumor Atlas Network. Its publication strategy was deliberately compact — just **2 main figures and 5 supplementary figures** — reflecting its positioning as infrastructure rather than a novel analytical method. Figure 1 uses a distinctive **puzzle-piece visual metaphor** to convey modularity, while Figure 2 demonstrates cross-platform generalizability with processed whole-slide images from CODEX, MxIF, CyCIF, and mIHC.

The scope is **end-to-end computational processing**, transforming raw image tiles into single-cell feature tables. Its module catalog is extensive: **ASHLAR** for stitching and registration, **BaSiC** for illumination correction, **Coreograph** for TMA dearraying, segmentation via **UnMICST, Ilastik, Mesmer, Cellpose, or Cypository**, watershed processing via **S3segmenter**, quantification via **MCQuant**, and downstream analysis through **SCIMAP, FastPG, naivestates, Scanpy, or FlowSOM**. CyLinter itself is integrated as MCMICRO's QC module. The competitive positioning strategy emphasizes **modularity over monolithism** — each component is a containerized Docker module that users can swap, and the pipeline orchestrates them via Nextflow.

MCMICRO is **command-line driven**, deployable on local workstations, HPC clusters (SLURM), cloud platforms (AWS, GCP), Galaxy, and the Seven Bridges Cancer Genomics Cloud. It includes **Auto-Minerva** for optional web-based image viewing, but this is a standalone viewer without coordinated plot linking. The pipeline supports **all BioFormats-compatible inputs** and outputs pyramidal OME-TIFF and CSV feature tables. It performs no interactive statistical testing, has no structure-level analysis, no regression capabilities, and no AI assistant. With **239 citations** by early 2026, MCMICRO has become the de facto standard processing pipeline for multiplexed tissue imaging.

## Cecelia: the all-in-one GUI bridging static and live imaging

Cecelia, published in **Nature Communications (2025, Vol. 16, Article 1931)** by Schienstock et al. from the University of Melbourne's Doherty Institute, is the most architecturally ambitious of the three tools. Its **5 main figures** progress systematically from framework overview through 3D static image analysis, multiplexed platform demonstrations (IBEX, CODEX, Xenium), live-cell behavioral profiling, and structural flow analysis — a design strategy showcasing breadth of application rather than depth in any single domain.

Cecelia's scope is genuinely **all-in-one**: it handles image import and Bio-Formats-to-OME-Zarr conversion, Cellpose-based segmentation, flow-cytometry-style population gating via flowWorkspace, Leiden/DBSCAN/K-Means clustering, Delaunay triangulation and radius-based spatial neighborhood analysis, and full napari-based visualization — all within a unified GUI. Its most distinctive feature is **hybrid architecture**: an R/Shiny frontend (69.7% of codebase) handles data management, plotting, and statistical analysis, while a Python/napari backend (29.6%) handles image rendering, connected via a Jupyter kernel with JSON-based bidirectional communication. This enables **coordinated multi-view linking** between quantitative gating plots and the napari image viewer.

Uniquely among these tools, Cecelia also handles **live-cell 4D imaging** with Bayesian cell tracking, Hidden Markov Model behavioral clustering, and flow field analysis — capabilities targeting immunologists studying dynamic cell interactions. The paper demonstrates two-sided t-tests and two-way ANOVA with Tukey's comparisons, though these appear embedded in analytical workflows rather than exposed as interactive GUI elements. Cecelia partially addresses structure-level analysis through K-Means-derived cell regions and niche frequency analysis, but does not formalize biological structures as named analytical units. It is a **desktop application** (R package + conda environment), with Docker support for Windows, and includes no size-corrected regression or AI assistant.

## The seven-tool capability matrix reveals clear gaps

The table below maps key capabilities across all seven comparison tools and Islet Explorer:

| Capability | CyLinter | MCMICRO | Cecelia | Vitessce | Squidpy | CellxGene | AnnoSpat | Islet Explorer |
|---|---|---|---|---|---|---|---|---|
| **Web-based deployment** | ✗ Desktop | ✗ CLI/HPC | ✗ Desktop | ✓ | ✗ Library | ✓ | ✗ CLI | ✓ |
| **Coordinated multi-view** | Partial | ✗ | ✓ | ✓ | ✗ | Limited | ✗ | ✓ |
| **Live in-browser statistical testing** | ✗ | ✗ | ✗ | ✗ | ✗ | Partial (t-test) | ✗ | ✓ (ANOVA, regression) |
| **Structure-level analytical units** | ✗ | ✗ | Partial | ✗ | ✗ | ✗ | ✗ | ✓ (islets) |
| **Size-corrected regression** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ | ✓ |
| **AI/LLM assistant** | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ | ✓ |
| **Pyramidal image viewing** | Via Napari | Via Minerva | Via Napari/Zarr | Via Viv | Via Napari | ✗ | ✗ | Via AVIVATOR |
| **Cell segmentation** | ✗ | ✓ | ✓ | ✗ | ✗ | ✗ | ✗ | ✗ |
| **End-to-end processing pipeline** | ✗ | ✓ | ✓ | ✗ | ✗ | ✗ | ✗ | ✗ |
| **QC/artifact removal** | ✓ | Via CyLinter | ✗ | ✗ | ✗ | ✗ | ✗ | ✗ |
| **Spatial neighborhood analysis** | ✗ | Via SCIMAP | ✓ | ✗ | ✓ | ✗ | ✓ | ✗ |
| **Multi-platform data support** | Broad | Broad | Moderate | Broad | Broad | scRNA-seq | CODEX/IMC | CODEX (HPAP) |

Three capabilities are **entirely unique to Islet Explorer** across all seven tools: live in-browser ANOVA and regression testing, formal biological-structure-level (islet) analytical units, and size-corrected regression with covariate adjustment. The AI/LLM assistant is also unique. The combination of web-based deployment with coordinated multi-view and integrated statistics is shared partially with Vitessce (which has views but no statistics) and CellxGene (which has basic t-tests but minimal coordination).

## What each tool does best, and what none of them do

The spatial omics tooling landscape divides cleanly into **processing tools** (MCMICRO, Cecelia), **QC tools** (CyLinter), **visualization frameworks** (Vitessce, Minerva), **analytical libraries** (Squidpy, AnnoSpat), and **data platforms** (CellxGene). Islet Explorer sits in a category that none of these tools occupy: a **domain-specific analytical web application** that assumes preprocessing is complete and focuses on interpretive analysis with integrated statistical inference.

CyLinter's unique strength is artifact-aware QC with human-in-the-loop review — a capability no other tool replicates. MCMICRO's value lies in standardized, containerized, reproducible processing pipelines. Cecelia's differentiator is the hybrid R/Python GUI that unifies static and live imaging analysis. Vitessce excels at flexible, embeddable web visualization with cross-view coordination. Squidpy provides the richest programmatic spatial statistics (Moran's I, Ripley's functions, neighborhood enrichment). AnnoSpat offers automated cell-type annotation with spatial point-process analysis, applied specifically to HPAP pancreatic data. CellxGene provides the largest curated single-cell data catalog with basic exploratory tools.

But **none of these tools perform regression modeling, covariate adjustment, or structure-level aggregation**. None embed formal statistical hypothesis testing within an interactive browser session. None treat a tissue structure — an islet, a glomerulus, a tumor nest — as a first-class analytical object with its own covariates (size, composition, donor metadata). This gap is not merely a missing feature; it reflects a conceptual difference. The existing tools are built around the **cell as the fundamental unit of analysis**. Islet Explorer introduces the **tissue structure as the fundamental unit**, with cells as attributes of that structure rather than independent observations.

## Publication strategy patterns across the three tools

The three publications reveal distinct positioning strategies. CyLinter's **full Article with 6+ figures** establishes a new problem domain (multiplexed imaging QC) through exhaustive artifact cataloging and clinical validation — a strategy appropriate for claiming an underserved niche. MCMICRO's **Brief Communication with 2 figures** positions it as essential infrastructure, emphasizing modularity and community adoption over methodological novelty — leveraging the prestige of Nature Methods with minimal space. Cecelia's **full Article with 5 figures** in Nature Communications showcases breadth of capability across imaging modalities, targeting a generalist audience with a "replace your entire workflow" message. All three papers appeared in high-impact journals (Nature Methods impact factor ~48; Nature Communications ~17), but their scope and ambition differ markedly: CyLinter solves one problem deeply, MCMICRO orchestrates many tools modestly, and Cecelia attempts comprehensive coverage.

## Conclusion

The gap analysis reveals that Islet Explorer's contributions are genuinely novel rather than incremental. Its **five unique capabilities** — islet-level analytical units, in-browser ANOVA and regression, size-corrected statistical modeling, coordinated AVIVATOR image viewing with quantitative plots, and an AI/LLM assistant — are not individually present in any of the seven comparison tools. The closest architectural relative is Vitessce, which shares web-based coordinated multi-view design but lacks all analytical capabilities. The closest analytical relative is Squidpy, which provides spatial statistics but only programmatically and at the cell level. The conceptual shift from cell-as-unit to structure-as-unit represents Islet Explorer's deepest contribution, enabling questions that current tools simply cannot ask: how does islet composition vary with islet size, donor age, or disease status, after controlling for confounders? That question requires every capability Islet Explorer uniquely provides — and none of the seven tools examined here can answer it.