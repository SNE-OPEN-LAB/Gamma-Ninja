"""Curated decay schemes taken from the literature provided in Literatur/.

Ir-192 : gamma lines and intensities from R. L. Heath, "Compilation of Gamma-Ray
         Spectra and Related Nuclear Decay Data" (Literatur/naicat.pdf, plate
         77-192-1, nuclide 192Ir, 73.83 d). Level scheme (316.5, 612.5, 784.6,
         920.9 keV in Pt-192) from the Ir-192 transformation figure in ICRP-38
         (Literatur/ANIB_10_4.pdf). Line assignments by energy differences, all
         consistent within 0.1 keV: 308.46 + 612.46 = 920.92; 468.07 + 316.51 =
         784.58; 604.41 + 316.51 = 920.91; 295.96 + 316.51 = 612.47.
         Branch shares from ICRP-38: beta- to Pt-192 95.33 %, EC to Os-192 4.70 %.
         588.6 keV (4.5 %) and 484.6 keV (3.2 %) cannot be assigned to a level
         with these two sources alone - they stay in the line list but are not
         drawn.

Lu-176 : level scheme as supplied by hand in Literatur/Lu176.jpg
         (Q(beta-) = 1193 keV; levels 88.4, 290, 597, 998 keV in Hf-176).

K-40   : branch shares taken from BIPM-5 - beta minus emission to the
         Ca-40 fundamental level for 89.25 %, electron capture to the 1460 keV
         level of Ar-40 for 10.55 % - the 1460.8 keV level of Ar-40 is fed by
         electron capture, not the ground state.
"""

NO_SCHEME_TEXT = "No decay scheme available now"

NUCLIDE_SCHEMES_ICRP = {
    "ir192": {
        "parent": ["Ir192", 192, 77, "73.83 d", "4+", 1460.0],
        "daughters": [
            {
                "name": "Pt192", "a": 192, "z": 78, "q_keV": 1460.0,
                "levels": [
                    ["g", 0.0, "0", None, True],
                    ["1", 316.506, "2", None, False],
                    ["2", 612.462, "2", None, False],
                    ["3", 784.575, "(2)", None, False],
                    ["4", 920.913, "(2)", None, False],
                ],
                # Direct beta feeding from the gamma balance: level output minus
                # the down steps from higher levels (920.9: 30.0 + 8.23 = 38.2;
                # 784.6: 47.8; 612.5: 28.7 + 5.31 - 30.0 = 4.0; 316.5:
                # 82.8 - (28.7 + 47.8 + 8.23) ~ 0, i.e. fed by the cascade).
                "branches": [
                    ["4", "beta", 539.1, 38.2],
                    ["3", "beta", 675.4, 47.8],
                    ["2", "beta", 847.5, 4.0],
                ],
                "gammas": [
                    ["1", "g", 316.506, 82.8],
                    ["2", "1", 295.956, 28.7],
                    ["2", "g", 612.462, 5.31],
                    ["3", "1", 468.069, 47.8],
                    ["4", "2", 308.455, 30.0],
                    ["4", "1", 604.411, 8.23],
                ],
            },
            {
                "name": "Os192", "a": 192, "z": 76, "q_keV": 1100.0,
                "levels": [
                    ["g", 0.0, "0", None, True],
                    ["1", 205.794, "2", None, False],
                ],
                "branches": [("1", "ec", None, 4.7)],
                "gammas": [("1", "g", 205.794, 3.30)],
            },
        ],
        "note": ("Gamma lines from Heath (naicat.pdf), levels from the ICRP-38 "
                 "scheme figure."),
        "caveat": ("588.6 keV (4.5 %) and 484.6 keV (3.2 %) have no unambiguous "
                   "level assignment in Heath/ICRP-38 - not drawn. Beta branch "
                   "shares derived from the gamma balance (together about 90 % "
                   "of the 95.33 % beta- branch)."),
        "approx": False,
        "source": "Heath + ICRP-38",
    },

    "lu176": {
        "parent": ["Lu176", 176, 71, "3.765e+10 y", "8-", 1193.0],
        "daughters": [
            {
                "name": "Hf176", "a": 176, "z": 72, "q_keV": 1193.0,
                "levels": [
                    ["g", 0.0, "0+", None, True],
                    ["88", 88.35, "2+", None, False],
                    ["290", 290.17, "4+", None, False],
                    ["597", 597.05, "(6+)", None, False],
                ],
                "branches": [
                    ["597", "beta", 596.0, 99.6],
                ],
                "gammas": [
                    ["597", "290", 306.88, 94.0],
                    ["290", "88", 201.82, 86.0],
                    ["88", "g", 88.35, 13.3],
                ],
            },
        ],
        "note": ("Level scheme as supplied in Literatur/Lu176.jpg: Q(beta-) = "
                 "1193 keV, levels 88.4 / 290 / 597 / 998 keV in Hf-176."),
        "caveat": ("Weak branch 0.4 % beta- (E_max 195 keV) to the 998 keV level "
                   "and its 401 keV gamma are below 1 % and not drawn. The 88 keV "
                   "transition is strongly internally converted -> Lu/Hf K X rays "
                   "53-64 keV (no gamma line)."),
        "approx": False,
        "source": "Literatur/Lu176.jpg",
    },

    "k40": {
        "parent": ["K40", 40, 19, "1.248e+9 y", "4-", None],
        "daughters": [
            {
                "name": "Ca40", "a": 40, "z": 20, "q_keV": 1311.4,
                "levels": [["g", 0.0, "0+", None, True]],
                "branches": [("g", "beta", 1311.4, 89.28)],
                "gammas": [],
            },
            {
                "name": "Ar40", "a": 40, "z": 18, "q_keV": 1504.4,
                "levels": [
                    ["g", 0.0, "0+", None, True],
                    ["1460", 1460.82, "2+", None, False],
                ],
                "branches": [
                    ("1460", "ec", None, 10.55),
                    ("g", "ec", None, 0.20),
                ],
                "gammas": [("1460", "g", 1460.82, 10.66)],
            },
        ],
        "note": ("K40 decays in two branches: beta- 89.28 % to the Ca-40 ground "
                 "state, electron capture 10.55 % to the 1460.8 keV level of "
                 "Ar-40 (values as in BIPM-5)."),
        "caveat": ("Electron capture to the Ar-40 ground state (0.2 %) and the "
                   "beta+ branch (0.19 %) are below 1 % and not drawn."),
        "approx": False,
        "source": "BIPM-5 (branch shares)",
    },
    "mg28": {
        "parent": ("Mg28", 28, 12, "20.91 h", "0+", None),
        "daughters": [],
        "no_scheme": True,
        "note": NO_SCHEME_TEXT,
        "caveat": ("No consistent Al-28 level scheme in the sources provided "
                   "(Heath 1964 lists 1342.2 / 941.4 / 400.7 keV, the engine "
                   "line is 1338.25 keV). Line list unchanged."),
        "source": "no usable scheme in the literature provided",
    },

    "ba133m": {
        "parent": ("Ba133m", 133, 56, "39 h", "", None),
        "daughters": [],
        "no_scheme": True,
        "note": NO_SCHEME_TEXT,
        "caveat": ("The data we had were Ba-133 ground state data (10.51 y), not "
                   "the 39 h Ba-133m isomer; the sources provided give no level "
                   "scheme for Ba-133m. Line list unchanged (277.0, 356.0, 383.2, "
                   "535.0, 810.0 keV)."),
        "source": "no usable scheme in the literature provided",
    },
}

NUCLIDE_ORIGIN = {
    "ir192": ("Origin: neutron activation product (Ir-191(n,gamma)Ir-192), "
              "industrial radiography and brachytherapy source · Parent: Ir-191 "
              "via neutron capture · Diagram: beta- 95.33 % -> Pt-192 (levels "
              "316.5, 612.5, 784.6, 920.9 keV) and EC 4.70 % -> Os-192 (205.8 "
              "keV); strongest gamma lines 316.5 (82.8 %), 468.1 (47.8 %), 308.5 "
              "(30.0 %), 296.0 (28.7 %) · Sources: Heath plate 77-192-1, level "
              "scheme ICRP-38."),
    "lu176": ("Origin: primordial - natural lutetium contains 2.6 % Lu-176 · "
              "Parent: none (long-lived primordial nuclide) · Diagram: beta- "
              "99.6 % (E_max 596 keV) to the 597 keV level of Hf-176, cascade "
              "307 -> 202 -> 88 keV · Source: level scheme supplied in "
              "Literatur/Lu176.jpg."),
    "k40": ("Origin: primordial - 0.0117 % of natural potassium · Parent: none "
            "(long-lived primordial nuclide) · Diagram: beta- 89.28 % -> Ca-40 "
            "ground state, EC 10.55 % -> 1460.8 keV level of Ar-40; strongest "
            "gamma 1460.8 keV (10.66 %)."),
}
