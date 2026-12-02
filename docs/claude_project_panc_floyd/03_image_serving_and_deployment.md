# Image serving and deployment (Panc_Floyd project record + current state)

The project's standing instruction was to always propose the most efficient way to serve large pyramidal images and multiplex data in a browser. This file records what was verified, what was recommended, what production actually does now, and the options that remain.

## 1. Verified March 2026 workstation architecture (chat d0df3528, 2026-03-17)

Confirmed from the uploaded `islet-explorer.conf` and `viewer_helpers.R`, after two incorrect drafts:

- **nginx on port 8080, two location blocks.** `location /islet-explorer/local_images/` served OME-TIFFs straight from disk via `alias /home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app/www/local_images/` with `add_header Accept-Ranges bytes`; those requests never reached Shiny Server. `location /islet-explorer/` reverse-proxied everything else to Shiny Server on 3838, with WebSocket upgrade headers and Range/If-Range passed through.
- **Shiny Server** served the app through the symlink `/srv/shiny-server/islet-explorer → app/shiny_app/`.
- **URL construction.** `build_app_absolute_url()` built image URLs relative to the session path (`/islet-explorer/`), so `local_images/ND_6228.ome.tiff` became `/islet-explorer/local_images/ND_6228.ome.tiff` and matched nginx's more specific block first.
- **Why the branch was required.** Avivator fetches pyramid tiles with HTTP Range requests against 1–10 GB files; Shiny Server's static serving was not suitable for that. The October 2026 container work confirmed the same behaviour: the general httpuv route returned full-file `200` responses, so explicit `site_dir` image routes are used in the container (see `deploy/README.md`, "Fixed production contract").
- **Was nginx otherwise necessary?** For app traffic alone on an internal port without TLS, no — Shiny Server could have been reached on :3838 directly. It was needed for the image branch, and a reverse proxy becomes mandatory for TLS on a public deployment.

Environment recorded in the 2026-03-25 deployment strategy: two R library paths were needed because Shiny Server's service account could not write to the user library (packages such as anndata, reticulate, sf, lmerTest, emmeans lived in the user library); `RETICULATE_PYTHON=/home/smith6jt/.local/share/islet-explorer-py/bin/python`; `.Renviron` held `KEY` (UF Navigator API key) and `BASE=https://api.ai.it.ufl.edu`, with optional `OPENAI_TOKEN_BUDGET`, `OPENAI_DEFAULT_MODEL=gpt-oss-120b`, `OPENAI_FAST_MODEL=gpt-oss-20b`.

The nginx template written into that document (placeholders for paths; the CORS lines were Claude's addition, not confirmed in the real file):

```nginx
server {
    listen 8080;
    client_max_body_size 0;
    location /islet-explorer/local_images/ {      # direct image serving
        alias /path/to/app/shiny_app/www/local_images/;
        add_header Accept-Ranges bytes;
        add_header Access-Control-Allow-Origin *;   # proposed, unconfirmed
        add_header Access-Control-Allow-Headers Range;
    }
    location /islet-explorer/ {                    # everything else
        proxy_pass http://127.0.0.1:3838/islet-explorer/;
        proxy_http_version 1.1;
        proxy_set_header Upgrade $http_upgrade;
        proxy_set_header Connection "upgrade";
        proxy_set_header Host $host;
        proxy_read_timeout 300s;
    }
}
```

The figure draft for this architecture is [`figures/fig1a_architecture_2026-03-17.svg`](figures/fig1a_architecture_2026-03-17.svg): offline pipeline on top, runtime below, nginx forking into a coral image path (`alias, Accept-Ranges: bytes`) and a blue app path (`proxy_pass, HTTP + WebSocket`), all arrows bidirectional.

## 2. Public-deployment plan written in March 2026 (chat 822008a3)

The 2026-03-25 deployment strategy proposed: convert OME-TIFF to OME-Zarr with `bioformats2raw` and host it on S3/GCS with public-read and a CDN; run the app under ShinyProxy + Docker (per-user container isolation, OAuth) on a VM such as an EC2 t3.xlarge; keep a single TLS reverse proxy with no image block; point `viewer_helpers.R` at Zarr URLs. It also compared hosting options (ShinyProxy, Posit Connect, shinyapps.io, UF HiPerGator/UFRC) and estimated 500 MB–1.5 GB peak memory per session. The latency, concurrency and cost figures in that document were estimates, not measurements, and should not be cited.

**What happened instead:** the app went to UFRC PubApps (rootless Podman + Quadlet, Apache front end with Basic Auth). See `deploy/README.md` and `PUBAPPS_UFRC_HANDOFF.md`.

## 3. The standing recommendation and its reasoning

Restated in April 2026 (chat ce96cc38), in order of preference for public browser delivery:

1. **OME-Zarr (NGFF) on object storage with CORS.** Each pyramid level is stored as independent chunks fetched by plain GET, so viewers request only visible tiles at the current zoom; chunks are CDN-cacheable; Viv and Vitessce read OME-Zarr natively. The December 2025 survey recommended 256×256 or 512×512 chunks for 2D data and Blosc/LZ4 compression for browser decoding.
2. **OME-TIFF with HTTP Range from a static server** — works, but each viewport change issues Range requests into a multi-GB file and is not CDN-friendly. Indexed OME-TIFF (an `offsets.json` sidecar) removes the IFD-walking cost of large multi-channel files.
3. **On-demand tile servers** (Bio-Formats, IIIF, custom) — flexible but spend server CPU on every view.

## 4. Current state (repo, 2026-11-24)

- Production `https://islet-explorer.rc.ufl.edu/islet-explorer/` and staging `https://devislet-explorer.rc.ufl.edu/islet-explorer/` sit behind UFRC's Apache proxy. Apache serves the three image aliases `local_images`, `images` and `img_data` from the release's `data/images` itself (`ProxyPass ... !`), so Range requests never enter the container; measured on 2026-10-23: an exact 16-byte `206` and about 60 MB/s for 8 MiB mid-file reads from campus. Everything else is proxied to the Shiny container (`pubmaigan1:3838` production, `:3839` staging).
- The selected reviewer image format is **OME-TIFF**; releases ship `*.offsets.json` sidecars beside each TIFF (`scripts/make_offsets_json.py`). `scripts/convert_to_omezarr.sh` exists but OME-Zarr is not in use (`docs/repository_file_guide.md`).
- In effect, production kept the project's verified branching pattern with Apache in place of nginx, and did not adopt OME-Zarr or object storage.
- The data layer moved from per-session H5AD loading to an embedded DuckDB reading read-only Parquet release artifacts (`R/01_runtime_data_backend.R`). Later performance work is in `docs/performance_baseline_20261024.md` and `docs/performance_plans_20261024.md`.

## 5. Options from here, most efficient first

Within PubApps, the change with the best effort-to-benefit ratio is **OME-Zarr served as static files by the same Apache aliases**: convert each TIFF once with `bioformats2raw` (`scripts/convert_to_omezarr.sh`), place the `.zarr` directories under the release's `data/images`, and point the Viewer's Avivator source at the `.zarr` URL. That replaces Range reads into monolithic files with small cacheable GETs, needs no object store or new service, and keeps the existing auth. Check two things first: PubApps file-count (inode) limits, since a pyramid becomes many chunk files, and the release builder and verifiers (`deploy/release-artifacts.py`, `verify-release.sh`, the `--range-path` check), which currently assume TIFF + offsets sidecars. Object storage with a CDN only becomes worthwhile if traffic outgrows a single PubApps VM or the app leaves UFRC. For datasets in the PhenoCycler/Xenium range, see [`plans/scaling_five_layer_2026-04-06.md`](plans/scaling_five_layer_2026-04-06.md).
