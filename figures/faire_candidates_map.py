#!/usr/bin/env python3
"""Coverage project: map of the FAIRe samples we plan to add (larger case), metagenomes and 16S / 18S metabarcoding.

Larger case = every FAIRe candidate sample (scripts/faire_candidates.py, R122 criteria: coordinates, a full date in
2016 or later, surface or depth not given, sea water), both documentation buckets, no minimum study size, not already
used (Bio-GO-SHIP, Tara Pacific, EMO BON, JGI). Assay from the sample's ENA runs (a sample with both kinds counts under
each). Marker per study from scripts/faire_marker_classes.py; a study with both markers counts under 16S and 18S.
Metabarcoding with other markers (12S, COI, ITS ...) or none recorded is left off the map and counted in the log.
No title on the figure (titles go in the text).
Output: figures/output/faire_candidates_map.{png,pdf}; counts in figures/output/faire_candidates_map_counts.txt
Usage: ~/miniforge3/bin/python3 figures/faire_candidates_map.py
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "figures")]
from make_cruise_line import land_rings  # noqa: E402

CAND = REPO / "data" / "external" / "faire_candidates"
OUT = REPO / "figures" / "output" / "faire_candidates_map"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42})

# fixed categorical order (validated: scripts/validate_palette.js, light surface)
GROUPS = [  # key, label, colour, marker, z
    ("16S", "16S amplicons", "#eb6834", "o", 2),
    ("16S+18S", "16S + 18S amplicons", "#eda100", "D", 3),
    ("18S", "18S amplicons", "#1baf7a", "s", 4),
    ("metagenome", "Metagenomes", "#2a78d6", "^", 5),
]
INK, MUTED, LAND, OCEAN = "#1f1f1e", "#6b6a64", "#e4e2dc", "#fcfcfb"


def load():
    s = pd.read_csv(CAND / "samples.csv", low_memory=False)
    mk = pd.read_csv(CAND / "study_markers.csv").set_index("internal_study_id").marker
    s = s[s.assay.isin(["metabarcoding", "metagenome"]) & ~s.already_used].copy()
    s["marker"] = s.internal_study_id.map(mk).fillna("unknown")
    s["group"] = s.marker.where(s.assay == "metabarcoding", "metagenome")
    return s


def main():
    s = load()
    mb = s[s.assay == "metabarcoding"]
    n = {
        "metagenome": (s.group == "metagenome").sum(),
        "16S": mb.marker.isin(["16S", "16S+18S"]).sum(),
        "18S": mb.marker.isin(["18S", "16S+18S"]).sum(),
        "both": (mb.marker == "16S+18S").sum(),
        "other": (mb.marker == "other").sum(),
        "unknown": (mb.marker == "unknown").sum(),
    }
    studies = {
        "metagenome": s[s.group == "metagenome"].internal_study_id.nunique(),
        "16S": mb[mb.marker.isin(["16S", "16S+18S"])].internal_study_id.nunique(),
        "18S": mb[mb.marker.isin(["18S", "16S+18S"])].internal_study_id.nunique(),
    }
    sitedays = {
        "metagenome": s[s.group == "metagenome"].event.nunique(),
        "16S": mb[mb.marker.isin(["16S", "16S+18S"])].event.nunique(),
        "18S": mb[mb.marker.isin(["18S", "16S+18S"])].event.nunique(),
    }

    fig = plt.figure(figsize=(10, 6.1))
    ax = fig.add_axes([0, 0.17, 1, 0.83])
    ax.set_facecolor(OCEAN)
    ax.add_collection(PolyCollection(land_rings(), facecolor=LAND, edgecolor="none", zorder=1))
    for key, _, col, m, z in GROUPS:
        g = s[s.group == key]
        g = g.assign(la=g.lat.round(2), lo=g.lon.round(2)).drop_duplicates(["la", "lo"])
        ax.scatter(g.lon, g.lat, s=16 if key == "metagenome" else 10, c=col, marker=m, linewidths=0.4,
                   edgecolors=OCEAN, alpha=0.9, zorder=z)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-80, 85)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    # counts strip under the map, one block per assay; the marker doubles as the legend
    colour = {k: c for k, _, c, _, _ in GROUPS}
    shape = {k: m for k, _, _, m, _ in GROUPS}
    st = fig.add_axes([0, 0, 1, 0.16])
    st.axis("off")
    st.set_xlim(0, 1)
    st.set_ylim(0, 1)
    blocks = [("metagenome", "metagenome", "Metagenomes"), ("16S", "16S", "16S amplicons"),
              ("18S", "18S", "18S amplicons")]
    for i, (k, mkey, lab) in enumerate(blocks):
        x = 0.02 + i * 0.25
        st.scatter([x + 0.008], [0.70], s=70, c=colour[mkey], marker=shape[mkey], edgecolors=OCEAN, linewidths=0.4)
        st.text(x + 0.025, 0.70, f"{n[k]:,}", fontsize=22, fontweight="bold", color=INK, va="center")
        st.text(x + 0.025, 0.34, lab, fontsize=10, color=INK, va="center")
        st.text(x + 0.025, 0.10, f"samples · {studies[k]} studies · {sitedays[k]:,} site-days", fontsize=8,
                color=MUTED, va="center")
    x = 0.77
    st.scatter([x + 0.008], [0.70], s=60, c=colour["16S+18S"], marker=shape["16S+18S"], edgecolors=OCEAN,
               linewidths=0.4)
    st.text(x + 0.025, 0.70, f"{n['both']:,}", fontsize=15, fontweight="bold", color=INK, va="center")
    st.text(x + 0.025, 0.34, "amplicon samples from studies", fontsize=8.5, color=INK, va="center")
    st.text(x + 0.025, 0.12, "with both 16S and 18S (in both counts)", fontsize=8.5, color=INK, va="center")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{OUT}.png", dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{OUT}.pdf", bbox_inches="tight", facecolor="white")

    lines = [f"{k}\t{v}" for k, v in n.items()]
    lines += [f"studies_{k}\t{v}" for k, v in studies.items()] + [f"sitedays_{k}\t{v}" for k, v in sitedays.items()]
    lines += [f"map_sites_{k}\t{s[s.group == k].assign(la=s.lat.round(2), lo=s.lon.round(2)).drop_duplicates(['la', 'lo']).shape[0]}"
              for k, *_ in GROUPS]
    Path(f"{OUT}_counts.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"-> {OUT.relative_to(REPO)}.png/.pdf")


if __name__ == "__main__":
    main()
