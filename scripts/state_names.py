"""Community-state names, by physical / oceanographic setting (R95 addendum parts 1-4), shared by the figures.

Joint k = 8 states (scripts/joint_nmf.py, weights_k8.csv) in display order 1-8. The Bio-GO-SHIP-only k = 5 states
(Figures 2, 3; nmf_weights_hel_k5.csv, keys *_all) are the first five, matched by correlation of fractions across the
1,215 tiles (0.88, 0.82, 0.96, 0.75, 0.97); the k = 5 state 4 also absorbs part of k = 8 state 6 (r 0.55).
NAME is the full name; WRAP the same name on two lines for tight panels.
"""

K8 = ["c4", "c5", "c1", "c3", "c2", "c7", "c6", "c8"]
K5 = ["c4_all", "c1_all", "c3_all", "c2_all", "c5_all"]
NAME = ["Warm, nitrate-depleted low latitudes", "Prochlorococcus", "Subtropical open ocean, lowest chlorophyll",
        "Cool, deep-mixed subtropical", "Cold, phosphate-replete high latitudes", "Newly stratified temperate open ocean",
        "Nearshore, large size fraction", "Cool temperate coastal"]  # fmt: skip
WRAP = ["Warm, nitrate-depleted\nlow latitudes", "Prochlorococcus", "Subtropical open ocean,\nlowest chlorophyll",
        "Cool, deep-mixed\nsubtropical", "Cold, phosphate-replete\nhigh latitudes", "Newly stratified\ntemperate open ocean",
        "Nearshore, large\nsize fraction", "Cool temperate\ncoastal"]  # fmt: skip
NAME_K8 = dict(zip(K8, NAME))
WRAP_K8 = dict(zip(K8, WRAP))
NAME_K5 = dict(zip(K5, NAME[:5]))
WRAP_K5 = dict(zip(K5, WRAP[:5]))
