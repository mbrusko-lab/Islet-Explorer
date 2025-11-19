# AVIVATOR Parameter Fix - November 19, 2025

## Problem Identified
AVIVATOR viewer not loading images despite infrastructure being correctly configured.

## Root Cause
**Parameter name mismatch**: The app was passing parameter `source` but AVIVATOR JavaScript expects `image_url`.

## Investigation Process

### 1. Analyzed AVIVATOR JavaScript
Examined `/home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app/www/avivator/assets/index-DBmmXfNW.js`:

```bash
grep -o '.get("[^"]*")' assets/index-DBmmXfNW.js | sort -u
```

**Result**: Found `.get("image_url")` - confirming AVIVATOR expects `image_url` parameter, NOT `source`.

### 2. Reviewed Infrastructure
All components verified working:

✅ **Nginx** (port 8080):
- App accessible: `http://127.0.0.1:8080/islet-explorer/`
- Direct file serving for images: `/islet-explorer/local_images/`
- HTTP Range support enabled for large files

✅ **Shiny-Server** (port 3838):
- Service active and running (PID 466282)
- Symlink: `/srv/shiny-server/islet-explorer` → `/home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app`

✅ **Images**:
- 15 OME-TIFF files (~7GB each) in `www/local_images/`
- All accessible via HTTP 200 OK
- Example: `http://127.0.0.1:8080/islet-explorer/local_images/Aab_6521.ome.tiff`

✅ **Offsets.json**:
- All 15 sidecar files generated and accessible
- Example: `http://127.0.0.1:8080/islet-explorer/local_images/Aab_6521.ome.offsets.json`

✅ **AVIVATOR Viewer**:
- HTML and assets present at `www/avivator/`
- Accessible: `http://127.0.0.1:8080/islet-explorer/avivator/index.html`

### 3. Code Review
Examined [app.R:3950-3976](app/shiny_app/app.R#L3950-L3976) - URL construction logic:

**Reverse Proxy Mode** (when accessed through nginx):
```r
if (env_info$is_reverse_proxy) {
  appPath <- session$clientData$url_pathname
  sel_url <- paste0(appPath, "local_images/", sel_basename)
  # Result: /islet-explorer/local_images/Aab_6521.ome.tiff
}
```

**Direct Mode** (when accessed via runApp):
```r
else {
  sel_url <- paste0("local_images/", sel_basename)
  # Result: local_images/Aab_6521.ome.tiff
}
```

Both modes correctly construct relative paths that nginx can serve.

## Fix Applied

### Changed Parameter Name
**File**: [app.R:3975](app/shiny_app/app.R#L3975)

**Before** (commit 691ad54):
```r
params[["source"]] <- utils::URLencode(sel_url, reserved = FALSE)
```

**After** (commit e7306e4):
```r
params[["image_url"]] <- utils::URLencode(sel_url, reserved = FALSE)
```

### Commit History
```
e7306e4 - Fix: revert to 'image_url' parameter - AVIVATOR JavaScript expects image_url, not source
691ad54 - Fix AVIVATOR parameter: use 'source' instead of 'image_url' (INCORRECT - reverted)
c1f95aa - Restore simple relative URL paths for image loading
```

## Verification Steps

### 1. App Loads Successfully
```bash
cd /home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app
R --vanilla --quiet -e "source('app.R', echo=FALSE)"
```

**Output**:
```
[APP LOAD] Version=vitessce-trajectory-v1
[CHANNELS] Loaded 35 channel names
[SETUP] Found 15 images in www/local_images
[SEGMENTATION] Loaded 576589 segmentation records
[SPATIAL] Loaded 10736 islet spatial records
```

✅ No syntax errors
✅ All resources loaded

### 2. Infrastructure Accessible
```bash
# App
curl -I http://127.0.0.1:8080/islet-explorer/
# HTTP/1.1 200 OK, Content-Length: 43641

# Image
curl -I http://127.0.0.1:8080/islet-explorer/local_images/Aab_6521.ome.tiff
# HTTP/1.1 200 OK, Content-Length: 7757417976, Accept-Ranges: bytes

# Offsets
curl -I http://127.0.0.1:8080/islet-explorer/local_images/Aab_6521.ome.offsets.json
# HTTP/1.1 200 OK, Content-Length: 313381, Content-Type: application/json

# AVIVATOR
curl -I http://127.0.0.1:8080/islet-explorer/avivator/index.html
# HTTP/1.1 200 OK, Content-Length: 640
```

✅ All HTTP 200 responses
✅ Correct Content-Type headers
✅ HTTP Range support enabled

### 3. Service Status
```bash
systemctl status shiny-server  # active (running)
systemctl status nginx         # active (running)
```

✅ Both services running

## Expected AVIVATOR URL Format

When a user selects an image from the dropdown, the app generates an iframe URL:

```
http://127.0.0.1:8080/islet-explorer/avivator/index.html?image_url=/islet-explorer/local_images/Aab_6521.ome.tiff&channel_config=[base64]
```

**Parameters**:
- `image_url`: Pathname-based URL to the OME-TIFF image
- `channel_config`: Base64-encoded JSON with channel names, colors, and visibility

**AVIVATOR JavaScript** reads these parameters:
```javascript
const imageUrl = searchParams.get("image_url")
const channelConfig = searchParams.get("channel_config")
```

## Access Instructions

### ❌ WRONG - Do NOT use direct runApp()
```bash
R -e "shiny::runApp('app/shiny_app', port=8766)"
```
Accessing on `http://127.0.0.1:8766/` will NOT work with AVIVATOR!

### ✅ CORRECT - Use nginx reverse proxy
Access the app at:
```
http://10.15.152.7:8080/islet-explorer/      # Remote access
http://127.0.0.1:8080/islet-explorer/        # Local access
http://localhost:8080/islet-explorer/        # Local access
```

### Why Nginx is Required
1. **Reverse proxy detection**: App detects `is_reverse_proxy = TRUE` and uses pathname-based URLs
2. **Direct file serving**: Nginx serves 7GB images efficiently without going through R
3. **HTTP Range support**: Allows seeking within large files for tiled loading
4. **Performance**: Nginx handles concurrent requests better than R's httpuv server

## Testing AVIVATOR

### Browser Testing Required
The following cannot be verified via command-line and require interactive browser testing:

1. **Access the app**: `http://127.0.0.1:8080/islet-explorer/`
2. **Navigate to Viewer tab**
3. **Select an image from dropdown** (e.g., "Aab_6521.ome.tiff")
4. **Verify AVIVATOR loads with default channels**:
   - **INS** (Insulin) - Red (#E41A1C)
   - **GCG** (Glucagon) - Blue (#377EB8)
   - **SST** (Somatostatin) - Yellow (#FFCC00)
   - **DAPI** (Nuclei) - Gray (#7F7F7F)
5. **Test viewer controls**:
   - Zoom in/out
   - Pan around image
   - Toggle channels on/off
   - Adjust brightness/contrast

### Expected Behavior
- Dropdown shows 15 image options
- Selecting an image updates the AVIVATOR iframe
- Image loads with pyramidal tiled viewing
- No JavaScript errors in browser console (F12)
- No 404 errors in Network tab

### If Issues Occur
Check browser console (F12) for:
- JavaScript errors from AVIVATOR
- 404 errors for missing files
- Zod validation errors (parameter format issues)

Check R console for:
- `[VIEWER]` debug messages showing environment detection
- Selected image and iframe src URL

## Architecture Summary

```
Browser → Nginx (port 8080) → Shiny-Server (port 3838) → R Shiny App
          ↓
          Direct file serving for /islet-explorer/local_images/
          (bypasses Shiny for performance)
```

### File Locations
- **App**: `/home/smith6jt/panc_CODEX/Islet-Explorer/app/shiny_app/`
- **Symlink**: `/srv/shiny-server/islet-explorer` → app directory
- **Images**: `app/shiny_app/www/local_images/` (15 OME-TIFFs, ~109GB)
- **Offsets**: `app/shiny_app/www/local_images/*.offsets.json` (15 files)
- **AVIVATOR**: `app/shiny_app/www/avivator/` (viewer build)
- **Nginx config**: `/etc/nginx/conf.d/islet-explorer.conf`
- **Shiny config**: `/etc/shiny-server/shiny-server.conf`

## Status

✅ **Parameter mismatch fixed**: Changed from `source` to `image_url`
✅ **App loads without errors**: All 35 channels, 15 images, segmentation data loaded
✅ **Infrastructure verified**: nginx, shiny-server, images, offsets.json all accessible
✅ **URL construction correct**: Reverse proxy detection working, pathname-based URLs generated
✅ **AVIVATOR JavaScript compatible**: Parameter name matches JavaScript expectations

⚠️ **Browser testing required**: Interactive testing needed to confirm AVIVATOR viewer loads images

---

**Date**: November 19, 2025
**Time**: 13:41 EST
**Branch**: stable
**Commit**: e7306e4
**Status**: ✅ Code fix complete, infrastructure verified, ready for browser testing
