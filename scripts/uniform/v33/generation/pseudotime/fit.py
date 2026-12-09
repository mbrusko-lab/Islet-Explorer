"""Run the tracked producer in the pinned image: scores, pseudotime, guards, feature tests and display graph."""
from hashlib import sha256
from importlib.metadata import version
import os
from pathlib import Path
import sys

sys.path.insert(0, "/producer")
import balanced_pseudotime as producer

SRC = Path("/source/barlow_islet_features.csv")
OUT = Path("/results")
# The source table of this generation, as inputs.sha256 records it (run_pinned.sh passes it in).
SOURCE_SHA256 = os.environ["SOURCE_SHA256"]

if __name__ == "__main__":
    assert version("scanpy") == "1.12.3" and version("fa2-modified") == "0.4"
    assert sha256(SRC.read_bytes()).hexdigest() == SOURCE_SHA256
    raise SystemExit(producer.main(["--features", str(SRC), "--out", str(OUT), "--graph",
                                    "--workers", os.environ.get("BALANCED_WORKERS", "14")]))
