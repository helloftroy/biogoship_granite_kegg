"""SST variant switch for the coverage scripts (R111+): environment variable BGS_SST = "l4" (default) or "ostia".

l4     Bio-GO-SHIP / FAIRe / external embeddings from the SLSTR + OSTIA-filled tiles (embeddings_sst_l4; the paper default).
ostia  the all-OSTIA control embeddings (CLUSTER.md X9: every SST pixel = OSTIA - 0.142 K; embeddings_sst_ostia), so the
       sampled tiles have the same SST source as the ocean reference draw (X8, all-OSTIA). The tile selection is
       unchanged: the l4 rows are loaded as usual and swapped for the OSTIA embedding of the same tile (checked by tile_id).
Results of the ostia variant go to folders with the suffix "_ostia".
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd

SST = os.environ.get("BGS_SST", "l4")
assert SST in ("l4", "ostia"), f"BGS_SST must be l4 or ostia, not {SST}"
EMB_DIR = "embeddings_sst_ostia" if SST == "ostia" else "embeddings_sst_l4"
SUFFIX = "_ostia" if SST == "ostia" else ""


def paired(dir_l4: Path, dir_o: Path) -> np.ndarray:
    """All-OSTIA embedding matrix with the rows of the sst_l4 one (checked tile by tile)."""
    ta, tb = pd.read_csv(dir_l4 / "tile_embeddings.csv"), pd.read_csv(dir_o / "tile_embeddings.csv")
    assert len(ta) == len(tb) and (ta["tile_id"].to_numpy() == tb["tile_id"].to_numpy()).all(), dir_o
    assert (ta["embedding_row"].to_numpy() == tb["embedding_row"].to_numpy()).all(), dir_o
    return np.load(dir_o / "tile_embeddings.npy")


def swap_bgs(emb: np.ndarray, unit: pd.DataFrame, dirs_l4) -> np.ndarray:
    """Bio-GO-SHIP model matrix (rows = unit) in the selected variant."""
    if SST == "l4":
        return emb
    L4 = np.vstack([np.load(d / "tile_embeddings.npy") for d in dirs_l4])
    rows = unit["embedding_row"].to_numpy()
    assert np.allclose(L4[rows], emb), "embedding rows do not match"
    O = np.vstack([paired(d, d.parent / "embeddings_sst_ostia") for d in dirs_l4])
    return O[rows]


def ext_embeddings(ext_root: Path, st: str) -> np.ndarray:
    """External set tile embeddings (rows as embeddings_sst_l4/tile_embeddings.csv) in the selected variant."""
    d = ext_root / st / "embeddings_sst_l4"
    return np.load(d / "tile_embeddings.npy") if SST == "l4" else paired(d, ext_root / st / "embeddings_sst_ostia")
