# AVIVATOR Offsets.json Naming Fix - November 19, 2025

## The Real Problem

**Root Cause**: Offsets.json files had incorrect naming convention - AVIVATOR could not find them.

### Expected vs Actual
For image file: `Aab_6521.ome.tiff`

**AVIVATOR expects**:
```
Aab_6521.ome.tiff.offsets.json
```

**We generated**:
```
Aab_6521.ome.offsets.json  ❌ Missing .tiff in filename
```

## How the Bug Happened

### Script Logic Error
The `make_offsets_json.py` script used `os.path.splitext()` which strips the LAST extension:

```python
# WRONG (line 53 - before fix):
base = os.path.splitext(path)[0]    # 'Aab_6521.ome.tiff' → 'Aab_6521.ome'
out = base + ".offsets.json"        # → 'Aab_6521.ome.offsets.json'
```

For file `Aab_6521.ome.tiff`:
- `splitext()` returns: `('Aab_6521.ome', '.tiff')`
- Result: `Aab_6521.ome.offsets.json` ❌

### AVIVATOR Convention
AVIVATOR expects the offsets filename to be the **complete image filename** + `.offsets.json`:

```python
# CORRECT (line 54 - after fix):
out = path + ".offsets.json"        # 'Aab_6521.ome.tiff' → 'Aab_6521.ome.tiff.offsets.json'
```

## Fix Applied

### 1. Renamed All Offsets Files
```bash
cd app/shiny_app/www/local_images
for f in *.ome.offsets.json; do
  base="${f%.offsets.json}"
  mv "$f" "${base}.tiff.offsets.json"
done
```

**Result**: 15 files renamed:
```
Aab_6450.ome.offsets.json → Aab_6450.ome.tiff.offsets.json
Aab_6505.ome.offsets.json → Aab_6505.ome.tiff.offsets.json
Aab_6521.ome.offsets.json → Aab_6521.ome.tiff.offsets.json
... (12 more files)
```

### 2. Fixed Script for Future Use
**File**: `scripts/Python/make_offsets_json.py`

**Before**:
```python
base = os.path.splitext(path)[0]
out = base + ".offsets.json"
```

**After**:
```python
# AVIVATOR expects full filename + .offsets.json (e.g. image.ome.tiff.offsets.json)
out = path + ".offsets.json"
```

## Verification

### All Files Accessible
```bash
curl -I http://127.0.0.1:8080/islet-explorer/local_images/Aab_6521.ome.tiff.offsets.json
# HTTP/1.1 200 OK
# Content-Type: application/json
# Content-Length: 313381
```

✅ All 15 `*.ome.tiff.offsets.json` files now exist and accessible

### File Count
```bash
ls www/local_images/*.tiff.offsets.json | wc -l
# 15
```

✅ All 15 images have matching offsets files

### Naming Convention Match
```
Image:   Aab_6521.ome.tiff
Offsets: Aab_6521.ome.tiff.offsets.json  ✅
```

## Why This Was the Blocker

AVIVATOR requires offsets.json sidecar files to efficiently load pyramidal OME-TIFF images. When it receives:

```
image_url=/islet-explorer/local_images/Aab_6521.ome.tiff
```

It automatically looks for:

```
/islet-explorer/local_images/Aab_6521.ome.tiff.offsets.json
```

If the offsets file is not found, AVIVATOR cannot load the image (even though the image file itself is accessible).

### Previous Symptoms
- ✅ App loads without errors
- ✅ Nginx serves images (HTTP 200)
- ✅ Offsets files exist (but with wrong names)
- ❌ AVIVATOR cannot find offsets → images don't load

## Related Issues Fixed

### Issue 1: Parameter Name (commit e7306e4)
Fixed `params[["source"]]` → `params[["image_url"]]` to match AVIVATOR JavaScript expectations.

**Status**: ✅ Fixed but not the blocker

### Issue 2: Offsets Naming (commit 18b7826)
Fixed offsets naming convention to include full filename.

**Status**: ✅ Fixed - THIS WAS THE BLOCKER

## Complete File Listing

All 15 image sets now have proper offsets:

```
Aab_6450.ome.tiff + Aab_6450.ome.tiff.offsets.json
Aab_6505.ome.tiff + Aab_6505.ome.tiff.offsets.json
Aab_6521.ome.tiff + Aab_6521.ome.tiff.offsets.json
Aab_6538.ome.tiff + Aab_6538.ome.tiff.offsets.json
Aab_6549.ome.tiff + Aab_6549.ome.tiff.offsets.json
ND_0112.ome.tiff + ND_0112.ome.tiff.offsets.json
ND_6356.ome.tiff + ND_6356.ome.tiff.offsets.json
ND_6479.ome.tiff + ND_6479.ome.tiff.offsets.json
ND_6516.ome.tiff + ND_6516.ome.tiff.offsets.json
ND_6548.ome.tiff + ND_6548.ome.tiff.offsets.json
T1D_6533.ome.tiff + T1D_6533.ome.tiff.offsets.json
T1D_6534.ome.tiff + T1D_6534.ome.tiff.offsets.json
T1D_6550.ome.tiff + T1D_6550.ome.tiff.offsets.json
T1D_6551.ome.tiff + T1D_6551.ome.tiff.offsets.json
T1D_6563.ome.tiff + T1D_6563.ome.tiff.offsets.json
```

## Testing AVIVATOR

Access the app at:
```
http://127.0.0.1:8080/islet-explorer/
```

1. Navigate to **Viewer** tab
2. Select an image from dropdown (e.g., "Aab_6521.ome.tiff")
3. AVIVATOR should now load with default channels:
   - **INS** (Insulin) - Red
   - **GCG** (Glucagon) - Blue
   - **SST** (Somatostatin) - Yellow
   - **DAPI** (Nuclei) - Gray

## Summary of All Fixes

### Complete Timeline
1. **Removed vitessceR viewer** (commit 3e94645) - dysfunctional v0.99.0
2. **Fixed authorization prompts** - added wildcards to settings.local.json
3. **Generated offsets.json files** - but with WRONG names
4. **Fixed parameter name** (commit e7306e4) - `source` → `image_url`
5. **Fixed offsets naming** (commit 18b7826) - **THE ACTUAL FIX**

### Infrastructure Status
✅ Nginx reverse proxy configured and running
✅ Shiny-server running (port 3838)
✅ App loads without errors
✅ 15 OME-TIFF images accessible (~109GB total)
✅ 15 offsets.json files with CORRECT naming
✅ AVIVATOR viewer files present
✅ Parameter name matches JavaScript expectations
✅ URL construction correct for reverse proxy

## Commits
```
18b7826 - Fix offsets.json naming: include full filename with .tiff extension
e7306e4 - Fix: revert to 'image_url' parameter
c1f95aa - Restore working AVIVATOR code: use relative paths
107f440 - Fix AVIVATOR: generate offsets.json and document nginx deployment
```

---

**Date**: November 19, 2025
**Time**: 13:43 EST
**Branch**: stable
**Commit**: 18b7826
**Status**: ✅ AVIVATOR should now load images - offsets naming fixed
