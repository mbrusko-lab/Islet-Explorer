"""Locations used by the v33 generation code (see README.md).

The code reads sealed earlier generations and working-tree data by location and writes one generation directory.
run_generation.sh exports these variables; a module that imports this one fails at once when one is missing.

V33_RUN            the generation directory being written.
V33_DATA_CHECKOUT  the checkout whose output/ folder holds the sealed v33 generations the code reads
                   (output/v33_registered_ki67_20261203 and the December 1-3 generations it names), and whose tmp/
                   and data/development/ folders hold the core-eligibility checkout and the v19 QC cells.
V33_WORK_CHECKOUT  the checkout whose output/full_dataset_v33_consolidation_20261202/ and data/development/ folders
                   hold the v33 consolidation (image-edge masks, restored typing), the 2026-12-02 cell eligibility
                   and the frozen v29 bands.
"""
import importlib.util
import errno
import hashlib
import os
import shutil
import sys
import tempfile
from pathlib import Path

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[4]


def _root(name):
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f"{name} is not set; see {CODE / 'README.md'}")
    return Path(value).resolve()


def checkout_path(checkout, *relative_paths):
    """Resolve one path from an old or new repository layout."""
    root = Path(checkout)
    found = [root / relative for relative in relative_paths if (root / relative).exists()]
    if len(found) != 1:
        raise FileNotFoundError(
            f"{root}: expected exactly one of {list(relative_paths)}, found {found}"
        )
    return found[0]


RUN = _root("V33_RUN")
DATA_CHECKOUT = _root("V33_DATA_CHECKOUT")
WORK_CHECKOUT = _root("V33_WORK_CHECKOUT")
OUTPUT = DATA_CHECKOUT / "output"
KI67 = OUTPUT / "v33_registered_ki67_20261203"
# The 2026-12-02 image-edge audit, and this run's image edge (data/generation/uniform/v33/correct_image_edge.py): the audit's
# fields, cell flags and QuPath layers, with the edge of a corrected image where its data is valid (image_edges.py).
EDGE_AUDIT = WORK_CHECKOUT / "output/full_dataset_v33_consolidation_20261202/image-edge"
IMAGE_EDGE = RUN / "image_edge"


def stage_immutable_file(source, destination):
    """Share a sealed input by hard link or, on a separate filesystem, by a verified copy."""
    destination.parent.mkdir(parents=True, exist_ok=True)

    def fingerprint(path):
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").digest()

    if destination.exists():
        if destination.samefile(source):
            return
        if (destination.stat().st_dev != source.stat().st_dev and not destination.is_symlink()
                and fingerprint(destination) == fingerprint(source)):
            return
        raise FileExistsError(destination)
    try:
        os.link(source, destination)
    except OSError as error:
        if error.errno != errno.EXDEV:
            raise
        with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".copy-") as stage:
            copy = Path(stage) / destination.name
            shutil.copyfile(source, copy)
            if fingerprint(copy) != fingerprint(source):
                raise ValueError(f"{source}: sealed source changed during copy")
            os.link(copy, destination)


def checkout_module(name):
    """This checkout's data/generation/uniform/<name>.py, imported under its own name from that file.

    Some steps put the sealed app-src checkout (output/v33_registered_ki67_20261203/release/app-src) first on sys.path,
    where older copies of these modules live. A module this checkout changes for the run (verified_label_counts.py,
    which applies the run's image edge) must be this checkout's in every step: a copy imported from anywhere else
    is refused."""
    path = (REPO / "data" / "generation" / "uniform" / f"{name}.py").resolve()
    module = sys.modules.get(name)
    if module is None:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        try:
            spec.loader.exec_module(module)
        except BaseException:
            del sys.modules[name]
            raise
    if Path(getattr(module, "__file__", "") or "").resolve() != path:
        raise ImportError(f"{name} was imported from {getattr(module, '__file__', None)}, not from {path}")
    return module
