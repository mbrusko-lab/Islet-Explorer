# AVIVATOR Fix - Final Configuration - November 19, 2025

## Problem Identified

AVIVATOR viewer was showing Zod validation error and not loading images when accessed via `http://10.15.152.7:8080/islet-explorer/`

## Root Cause

**Incorrect URL path configuration**: Recent changes made both AVIVATOR base and image URLs use wrong path types:
- AVIVATOR base was made **absolute** (`/islet-explorer/avivator/index.html`) - **WRONG**
- Image URLs were made **relative** (`local_images/file.tiff`) - **WRONG**

This caused AVIVATOR to fail with Zod validation error expecting an `Image` object.

## Solution Applied

**Restored working configuration from commit 8e828fe**:

1. **AVIVATOR base**: Use **relative path** (`avivator/index.html`)
2. **Image URL**: Use **app-absolute path** (`/islet-explorer/local_images/...`)
3. **URL encoding**: Keep `reserved=FALSE` to preserve slashes

### Code Changes (Commit fb29a3d)

**File**: [app.R:3924-3954](app/shiny_app/app.R#L3924-L3954)

```r
# AVIVATOR base - keep relative (no modification)
base <- resolve_avivator_base()  # Returns "avivator/index.html"

# Image URL - build app-absolute path
if (!is.null(sel_basename) && nzchar(sel_basename)) {
  appPath <- session$clientData$url_pathname  # "/islet-explorer/"
  if (is.null(appPath) || !nzchar(appPath)) appPath <- "/"
  if (!grepl("/$", appPath)) appPath <- paste0(appPath, "/")
  sel_url <- paste0(appPath, "local_images/", sel_basename)
  # Result: "/islet-explorer/local_images/Aab_6521.ome.tiff"
}

# URL encode with reserved=FALSE to preserve slashes
params[["image_url"]] <- utils::URLencode(sel_url, reserved = FALSE)

# Build iframe src
info$iframe_src <- paste0(base, "?", query)
# Result: "avivator/index.html?image_url=/islet-explorer/local_images/Aab_6521.ome.tiff&channel_config=[base64]"
```

## How It Works

When accessed at `http://10.15.152.7:8080/islet-explorer/` and user selects `Aab_6521.ome.tiff`:

1. **Page context**: Browser is at `/islet-explorer/`
2. **AVIVATOR base**: `"avivator/index.html"` (relative)
   - Resolves to: `/islet-explorer/avivator/index.html` (browser does path resolution)
3. **Image URL**: `/islet-explorer/local_images/Aab_6521.ome.tiff` (app-absolute)
   - AVIVATOR fetches from this absolute path
4. **Offsets file**: AVIVATOR automatically looks for `/islet-explorer/local_images/Aab_6521.ome.tiff.offsets.json`

### Complete iframe src
```
avivator/index.html?image_url=/islet-explorer/local_images/Aab_6521.ome.tiff&channel_config=eyJjaGFubmVsc...
```

When this iframe loads on a page at `/islet-explorer/`, the browser resolves:
- `avivator/index.html` → `/islet-explorer/avivator/index.html`
- AVIVATOR reads `image_url` parameter as-is (app-absolute path)

## Infrastructure Verification

All components tested and working:

✅ **Nginx** (port 8080):
```bash
curl -I http://10.15.152.7:8080/islet-explorer/
# HTTP/1.1 200 OK, Content-Length: 43641
```

✅ **Images**:
```bash
curl -I http://10.15.152.7:8080/islet-explorer/local_images/Aab_6521.ome.tiff
# HTTP/1.1 200 OK, Content-Length: 7757417976 (7.4GB), Accept-Ranges: bytes
```

✅ **Offsets files** (all 15):
```bash
curl -I http://10.15.152.7:8080/islet-explorer/local_images/Aab_6521.ome.tiff.offsets.json
# HTTP/1.1 200 OK, Content-Type: application/json
```

✅ **AVIVATOR viewer**:
```bash
curl -I http://10.15.152.7:8080/islet-explorer/avivator/index.html
# HTTP/1.1 200 OK, Content-Length: 640
```

✅ **Shiny-server**: Active and running (restarted to pick up changes)

## What Was Wrong in Recent Attempts

### Attempt 1: Made AVIVATOR base absolute (commits 6ed071c, 4b716b3)
```r
# WRONG - made base absolute
base <- paste0(appPath, base)  # "/islet-explorer/avivator/index.html"
sel_url <- paste0("local_images/", sel_basename)  # "local_images/file.tiff"
```

**Problem**:
- iframe src: `/islet-explorer/avivator/index.html?image_url=local_images/file.tiff`
- AVIVATOR tries to fetch: `/islet-explorer/avivator/local_images/file.tiff` (WRONG PATH!)

### Attempt 2: Parameter name confusion (commits 691ad54, e7306e4)
```r
# First tried "source", then "image_url"
params[["source"]] <- ...  # WRONG
params[["image_url"]] <- ...  # CORRECT
```

**Note**: `image_url` was correct, but path construction was still broken.

### Attempt 3: URL encoding confusion (commits 1e25ee8, 0ff6b68)
```r
# Alternated between reserved=TRUE and reserved=FALSE
utils::URLencode(sel_url, reserved = TRUE)   # WRONG - encodes slashes as %2F
utils::URLencode(sel_url, reserved = FALSE)  # CORRECT - preserves slashes
```

**Note**: `reserved=FALSE` was correct, but didn't fix the path construction issue.

## Correct Configuration Summary

| Component | Value | Type |
|-----------|-------|------|
| AVIVATOR base | `"avivator/index.html"` | Relative |
| Image URL | `"/islet-explorer/local_images/file.tiff"` | App-absolute |
| URL encoding | `reserved = FALSE` | Preserve slashes |
| Parameter name | `"image_url"` | AVIVATOR standard |

## Files Modified

- [app.R:3924-3954](app/shiny_app/app.R#L3924-L3954) - Restored working URL construction

## Commit

```
fb29a3d - Fix AVIVATOR: restore working configuration from commit 8e828fe
```

## Testing Instructions

Access the app at `http://10.15.152.7:8080/islet-explorer/`:

1. Navigate to **Viewer** tab
2. Select an image from dropdown (e.g., "Aab_6521.ome.tiff")
3. AVIVATOR should load with default channels:
   - **INS** (Insulin) - Red
   - **GCG** (Glucagon) - Blue
   - **SST** (Somatostatin) - Yellow
   - **DAPI** (Nuclei) - Gray
4. Verify image loads without error banner
5. Test viewer controls:
   - Zoom in/out
   - Pan around image
   - Toggle channels on/off
   - Adjust brightness/contrast

## Status

✅ **Code fixed**: Restored to commit 8e828fe configuration
✅ **App loads**: No syntax errors
✅ **Infrastructure verified**: All HTTP endpoints return 200 OK
✅ **Shiny-server restarted**: Changes deployed
✅ **Ready for testing**: Access via `http://10.15.152.7:8080/islet-explorer/`

---

**Date**: November 19, 2025 15:56 EST
**Branch**: stable
**Commit**: fb29a3d
**Previous working commit**: 8e828fe
**Access URL**: `http://10.15.152.7:8080/islet-explorer/`
