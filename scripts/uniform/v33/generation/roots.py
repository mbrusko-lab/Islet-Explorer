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
import os
from pathlib import Path

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[3]


def _root(name):
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f"{name} is not set; see {CODE / 'README.md'}")
    return Path(value).resolve()


RUN = _root("V33_RUN")
DATA_CHECKOUT = _root("V33_DATA_CHECKOUT")
WORK_CHECKOUT = _root("V33_WORK_CHECKOUT")
OUTPUT = DATA_CHECKOUT / "output"
KI67 = OUTPUT / "v33_registered_ki67_20261203"
# The 2026-12-02 image-edge audit, and this run's image edge (scripts/uniform/v33/correct_image_edge.py): the audit's
# fields, cell flags and QuPath layers, with the edge of a corrected image where its data is valid (image_edges.py).
EDGE_AUDIT = WORK_CHECKOUT / "output/full_dataset_v33_consolidation_20261202/image-edge"
IMAGE_EDGE = RUN / "image_edge"
