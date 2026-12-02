# Research report: spatial-omics web visualisation — platforms, architecture, integration (condensed, 2025-12-06)

> **Archived from the Panc_Floyd claude.ai project on 2026-11-24.** Condensed from the research report in chat [e0cd7c63](https://claude.ai/chat/e0cd7c63-969a-4881-8838-674031644cce) ("Find similar apps so I can analyze and compare"). Star counts, versions and product details are as of December 2025. Broader landscape: repo `docs/competitive_landscape.md` (Feb 2026, 25 tools) and [`2026-03_seven_tools_gap_analysis.md`](2026-03_seven_tools_gap_analysis.md).

## Findings

**Closest comparable platform: Vitessce** (HMS; Nature Methods). Coordinated multi-view visualisation (spatial image, UMAP/t-SNE, heatmaps, cell-set hierarchies) with linked selection through shared coordination scopes. React + deck.gl + WebGL, with Viv rendering OME-TIFF/OME-Zarr; fully client-side, reading chunked data from S3 or static hosts; embeddable via npm, Python/R wrappers and Jupyter. It powers the HuBMAP portal and HTAN visualisations. It renders precomputed results and does no statistical testing.

**Other comparables.** CZ CELLxGENE (Flask + React; very large curated single-cell corpus; CellWhisperer adds an LLM that answers natural-language questions about selected cells). Minerva Story (narrative "waypoint" viewer for multiplexed tissue, exported as a static site) within the MCMICRO ecosystem (ASHLAR stitching, UnMICST segmentation, MCQuant). TissUUmaps (GPU-accelerated, 10⁷+ points, plugins, static export). HistomicsUI/Digital Slide Archive, Neuroglancer, Giotto Suite.

**Image serving.** The field has converged on OME-Zarr as the cloud-native format and WebGL rendering via Viv. Tile servers (OMERO.web, OpenSlide + OpenSeadragon, IIIF) carry more infrastructure. Viv reads OME-TIFF through geotiff.js and benefits from an indexed OME-TIFF `offsets.json` sidecar; `bioformats2raw` converts vendor formats to OME-Zarr. Suggested chunking: 256×256 or 512×512 for 2D (≈128–512 KB per chunk) with Blosc/LZ4.

| Approach | Deployment complexity | Multichannel | Cloud-native | Best for |
|---|---|---|---|---|
| Viv + OME-Zarr on S3 | Low | Excellent | Yes | New projects, public portals |
| OMERO.web | High | Yes | No | Institutional data management |
| OpenSlide + OpenSeadragon | Medium | RGB only | No | Pathology WSI |
| IIIF tile servers | Medium | Limited | Partial | Interoperability |

**Deployment patterns.** Typical progression: Docker Compose locally → institutional network with SSO (Shibboleth/InCommon) → public static data on S3/CDN; public datasets often skip authentication (Allen Brain Cell Atlas as an AWS Public Dataset). CELLxGENE uses TileDB-SOMA for serverless queries.

**Integrating analysis with images.** Standard practice is to precompute UMAP, clusters and annotations offline (Scanpy/Seurat) and store them in AnnData-Zarr (`obsm/X_umap`, `obs/leiden`); on-demand computation needs a backend (e.g., FastAPI + WebSocket). SPATA2 adds user-drawn spatial trajectories.

**AI chat.** CellWhisperer (Geneformer embeddings + fine-tuned Mistral-based LLM), CompBioAgent (natural language → CellxGene VIP commands) and CellAgent (planner/executor/evaluator agents) were the 2025 examples. The common pattern: streaming responses, selection context from the spatial view, expression profiles in the prompt, answers shown beside the plots.

**Recommendation given at the time:** Viv + OME-Zarr for images; precomputed embeddings in AnnData-Zarr; serverless data access; Docker locally, S3 + CloudFront for public data; SpatialData (scverse) as the likely future data model.

## Sources cited by the report

- Viv: multiscale visualization of high-resolution multiplexed bioimaging data on the web — https://pmc.ncbi.nlm.nih.gov/articles/PMC9637380/
- vitessce/vitessce on GitHub — https://github.com/vitessce/vitessce ; plugin view types — https://github.com/vitessce/vitessce/blob/main/dev-docs/plugin-view-types.md
- CZ CELLxGENE Discover (Nucleic Acids Research) — https://academic.oup.com/nar/article/53/D1/D886/7912032 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC11701654/
- Viv documentation — http://viv.gehlenborglab.org/ ; hms-dbmi/viv on GitHub — https://github.com/hms-dbmi/viv
- Minerva: a light-weight, narrative image browser for multiplexed tissue images — https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7989801/
- OME-Zarr: a cloud-optimized bioimaging file format with international community support (Histochemistry and Cell Biology) — https://link.springer.com/article/10.1007/s00418-023-02209-1
