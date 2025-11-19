# Current AVIVATOR Status - November 19, 2025 14:55

## Problem
AVIVATOR viewer shows error banner and does not load images when accessed via `http://10.15.152.7:8080/islet-explorer/`

## Changes Applied Today

### 1. URL Encoding: `reserved=FALSE` (Commit 0ff6b68)
**Current Setting**:
```r
params[["image_url"]] <- utils::URLencode(sel_url, reserved = FALSE)
```

**History**:
- Commit 4137af0: Changed TO `reserved=FALSE` to "preserve slashes" and fix loading
- Commit 1e25ee8: Mistakenly changed TO `reserved=TRUE`
- Commit 0ff6b68: Reverted back TO `reserved=FALSE`

### 2. Conditional Iframe Rendering (Commit c81513b)
Prevent iframe from loading until image is selected:
```r
if (!is.null(vi$image_url) && nzchar(vi$image_url)) {
  tags$iframe(...)
} else {
  tags$div("Select an image from the dropdown above to view it in AVIVATOR.")
}
```

This prevents AVIVATOR from loading without an image (which shows error banner).

### 3. Offsets.json Naming (Commit 18b7826)
Renamed all 15 offsets files to match AVIVATOR convention:
- From: `image.ome.offsets.json`
- To: `image.ome.tiff.offsets.json`

**Note**: User says offsets were NOT used before when it worked, so this may not be required.

## Current Configuration

### URL Construction
When accessed through nginx reverse proxy at `http://10.15.152.7:8080/islet-explorer/`:

```r
if (env_info$is_reverse_proxy) {
  appPath <- session$clientData$url_pathname  # "/islet-explorer/"
  sel_url <- paste0(appPath, "local_images/", sel_basename)
  # Result: "/islet-explorer/local_images/Aab_6521.ome.tiff"
}
```

### AVIVATOR iframe src
```r
base <- "avivator/index.html"  # Relative path
iframe_src <- paste0(base, "?", query)
# Result: "avivator/index.html?image_url=/islet-explorer/local_images/Aab_6521.ome.tiff&channel_config=[base64]"
```

The relative `avivator/index.html` resolves to `/islet-explorer/avivator/index.html` when page is at `/islet-explorer/`.

## Infrastructure Status

✅ **Nginx** (port 8080):
```bash
curl -I http://10.15.152.7:8080/islet-explorer/
# HTTP/1.1 200 OK
```

✅ **Shiny-Server** (port 3838):
```bash
ps aux | grep shiny-server
# Active (running)
```

✅ **Images accessible**:
```bash
curl -I http://10.15.152.7:8080/islet-explorer/local_images/Aab_6521.ome.tiff
# HTTP/1.1 200 OK, Content-Length: 7757417976, Accept-Ranges: bytes
```

✅ **AVIVATOR viewer**:
```bash
curl -I http://10.15.152.7:8080/islet-explorer/avivator/index.html
# HTTP/1.1 200 OK
```

## What's NOT Working

According to user:
1. ❌ Error banner shows when navigating to Viewer tab
2. ❌ Images do not load in AVIVATOR

## Possible Remaining Issues

### 1. CORS / Origin Issues
AVIVATOR iframe is loaded from `/islet-explorer/avivator/index.html` and tries to fetch images from `/islet-explorer/local_images/`. This is same-origin so should work, but might need verification.

### 2. AVIVATOR JavaScript Compatibility
The AVIVATOR build might:
- Expect different parameter format
- Have different path resolution logic
- Need images served with specific headers

### 3. Default Selection Timing
The sequence is:
1. Tab loads → `renderUI` runs → `viewer_info()` runs
2. `input$selected_image` is NULL (selectInput not created yet)
3. `vi$image_url` is NULL → iframe not rendered ✅ (this is now fixed)
4. selectInput renders with first image selected
5. `input$selected_image` updates → `viewer_info()` re-runs
6. `vi$image_url` is set → iframe renders with image

But if step 6 doesn't trigger properly, images won't load.

### 4. Encoded vs Unencoded Slashes
With `reserved=FALSE`:
- `/islet-explorer/local_images/file.tiff` stays as-is
- AVIVATOR receives: `image_url=/islet-explorer/local_images/file.tiff`

The question is: does AVIVATOR's JavaScript correctly interpret this path?

## Testing Needed

Unable to test interactively in browser. Need user to:
1. Access `http://10.15.152.7:8080/islet-explorer/`
2. Navigate to Viewer tab
3. Check browser console (F12) for:
   - JavaScript errors
   - Network requests (images, offsets.json)
   - What URL AVIVATOR is trying to fetch
4. Report exact error messages

## Files Modified

- `app/shiny_app/app.R` - URL encoding, conditional iframe rendering
- `app/shiny_app/www/local_images/*.offsets.json` - Renamed 15 files
- `scripts/Python/make_offsets_json.py` - Fixed for future use

## Commits (Chronological)

```
3e94645 - Remove dysfunctional vitessceR viewer
c1f95aa - Restore working AVIVATOR code: use relative paths
e7306e4 - Fix: revert to 'image_url' parameter
18b7826 - Fix offsets.json naming
1e25ee8 - Fix AVIVATOR: use reserved=TRUE (INCORRECT)
c81513b - Fix AVIVATOR error banner: conditional iframe
0ff6b68 - Revert to reserved=FALSE (CURRENT)
```

## Next Steps

Without browser testing access, cannot determine:
- What error AVIVATOR is showing
- What URL it's trying to fetch
- Whether images are 404 or load but don't render
- What the actual JavaScript error is

**Recommendation**: User needs to provide browser console output showing:
1. Exact error message from AVIVATOR
2. Network tab showing image requests and responses
3. Any JavaScript errors in console

---

**Date**: November 19, 2025 14:55 EST
**Branch**: stable
**Commit**: 0ff6b68
**Access URL**: `http://10.15.152.7:8080/islet-explorer/`
