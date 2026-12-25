#!/usr/bin/env python3
"""Reduced Decay-Scheme der Einzelnuklide als PDF-Seite fuer Gamma-Ninja (net.pdf).

Eine Seite pro gewaehltem Einzelnuklid, direkt nach den Spektrum-Seiten - so wie
das Ketten-Schema (chain_schemes.py) das fuer die Zerfallsreihen tut.

Zeichenstil orientiert sich an der Vorlage Schemes/Cs-137-decay_scheme.png:

  horizontale Linien  = Niveaus (Grundzustand unten rechts, angeregte Niveaus
                        darueber, Mutter oben links auf Hohe des Zerfalls-Q-Werts)
  blauer Pfeil        = beta--Zweig  (max-Energie des beta-Teilchens + Zweig in %)
  gruen / blau gestr. = beta+ / EC
  schwarzer Pfeil     = alpha-Zweig  (alpha-Energie + Zweig in %)
  roter Pfeil (senk.) = Gamma-Uebergang (Energie in keV + Intensitaet in %)
  Z gestrichelt       = Kernladungszahl vor dem Elementsymbol (55Cs137, 56Ba137m)
  J-Paar rechts       = Spin und Paritaet des Niveaus
  unter dem Namen     = Halbwertszeit oder 'stable'

Gold unterlegte Gamma-Angabe = Linie, die in der Auswertung wirklich benutzt wird
(dieselbe Linienliste wie im Spektrum: hard_subtract.NUCLIDES). Schwarze Angabe =
Uebergang, der im Schema steht, aber nicht in der Linienliste der Engine ist.

Daten: Feld 'NUCLIDE_SCHEMES' in diesem Modul. Werte aus ausgewerteten
NuDat/NNDC-Staenden (Niveaus, Spins, Halbwertszeiten, Zerfallsarten,
Zweigungs- und Gamma-Intensitaeten). Stand des Wissens: aeltere Bewertungen -
in diesem Bereich hat sich in den letzten Jahren wenig geaendert.
Eintraege mit review=True sind bewusst als "naeherungsweise" gekennzeichnet:
dort sind die Niveaus aus der Linienliste der Engine abgeleitet (jede beobachtete
Gamma-Linie als Niveau nahe ihrer eigenen Energie), die Kaskade ist nicht
aufgeloest. Footer und Konsole weisen darauf hin; die Eintraege lassen sich
direkt hier von Hand nachfuehren.
"""

from __future__ import annotations

import re

from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Datenschicht
#
# parent    : (Name, A, Z, Halbwertszeit, J^pi, Niveauenergie keV oder None)
#             Niveauenergie nur bei isomerer Mutter (Tc99m): Hoehe der
#             Mutterlinie ueber dem Grundzustand des Tochternuklids.
# daughters : eine oder zwei Tochternspalten (K40 zerfaellt in zwei Ziene)
#   name    : Name des Tochternuklids
#   q_keV   : Zerfallsenergie dieser Variante (Hoehe der Mutterlinie)
#   levels  : (id, Energie keV, J^pi, Halbwertszeit oder None, stabil)
#   branches: (level_id, art, E_max keV oder None, Intensitaet %)
#             art: beta | beta+ | ec | ec_beta | alpha | it
#   gammas  : (von_id, nach_id, Energie keV oder None, Intensitaet %)
#             Energie None -> Differenz der Niveauenergien
# ---------------------------------------------------------------------------

NUCLIDE_SCHEMES: Dict[str, Dict[str, object]] = {

    # --- Klassiker der Kalibrierung -------------------------------------
    "cs137": {
        "parent": ("Cs137", 137, 55, "30.17 a", "7/2+", None),
        "daughters": [{
            "name": "Ba137", "a": 137, "z": 56, "q_keV": 1173.6,
            "levels": [("g", 0.0, "3/2+", None, True),
                       ("m", 661.657, "11/2-", "2.55 m", False)],
            "branches": [("m", "beta", 512.0, 94.4),
                         ("g", "beta", 1173.6, 5.6)],
            "gammas": [("m", "g", 661.657, 85.1)],
        }],
        "note": '1173.6 keV = Q(beta-); 94.4 % feed the 661.7 keV level.',
        "review": False,
    },

    "co60": {
        "parent": ("Co60", 60, 27, "5.271 y", "4+", None),
        "daughters": [{
            "name": "Ni60", "a": 60, "z": 28, "q_keV": 2823.7,
            "levels": [("g", 0.0, "0+", None, True),
                       ("1173", 1173.23, "2+", None, False),
                       ("2505", 2505.7, "0+", None, False)],
            "branches": [("2505", "beta", 317.9, 99.3),
                         ("1173", "beta", 1650.5, 0.7)],
            "gammas": [("2505", "1173", 1332.47, 99.6),
                       ("1173", "g", 1173.23, 99.85)],
        }],
        "note": 'classic cascade 2505.7 -> 1332.5 -> 0.',
        "review": False,
    },

    "na22": {
        "parent": ("Na22", 22, 11, "2.602 y", "3+", None),
        "daughters": [{
            "name": "Ne22", "a": 22, "z": 10, "q_keV": 2842.1,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 1274.55, "2+", None, False)],
            "branches": [("2", "beta+", 1820.1, 99.5),
                         ("2", "ec", None, 0.45),
                         ("g", "beta+", 2842.1, 0.05)],
            "gammas": [("2", "g", 1274.55, 99.94)],
        }],
        "note": '511 keV line = annihilation radiation of the beta+ (no level).',
        "review": False,
    },

    "k40": {
        "parent": ("K40", 40, 19, "1.248e+9 y", "4-", None),
        "daughters": [
            {"name": "Ca40", "a": 40, "z": 20, "q_keV": 1311.4,
             "levels": [("g", 0.0, "0+", None, True)],
             "branches": [("g", "beta", 1311.4, 89.28)],
             "gammas": []},
            {"name": "Ar40", "a": 40, "z": 18, "q_keV": 1504.4,
             "levels": [("g", 0.0, "0+", None, True),
                        ("2", 1460.82, "2+", None, False)],
             "branches": [("g", "ec", None, 10.06),
                          ("2", "ec", None, 0.66)],
             "gammas": [("2", "g", 1460.82, 10.66)]},
        ],
        "note": 'K40 decays in two branches: beta- to Ca40, electron capture to Ar40.',
        "review": False,
    },

    "mn54": {
        "parent": ("Mn54", 54, 25, "312.1 d", "3+", None),
        "daughters": [{
            "name": "Cr54", "a": 54, "z": 24, "q_keV": 1377.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 834.76, "2+", None, False),
                       ("0p", 1365.2, "0+", None, False)],
            "branches": [("2", "ec", None, 99.9),
                         ("0p", "ec", None, 0.1)],
            "gammas": [("2", "g", 834.76, 99.97),
                       ("0p", "g", 1365.2, 0.1)],
        }],
        "note": 'EC-rich; beta+ only a small branch.',
        "review": False,
    },

    "co57": {
        "parent": ("Co57", 57, 27, "271.74 d", "7/2-", None),
        "daughters": [{
            "name": "Fe57", "a": 57, "z": 26, "q_keV": 836.0,
            "levels": [("g", 0.0, "1/2-", None, True),
                       ("2", 122.06, "5/2-", None, False),
                       ("4", 136.5, "3/2-", None, False)],
            "branches": [("2", "ec", None, 88.0),
                         ("4", "ec", None, 12.0)],
            "gammas": [("2", "g", 122.06, 85.6),
                       ("4", "2", 14.4, 9.0),
                       ("4", "g", 136.5, 2.4)],
        }],
        "note": '14.4 keV transition strongly converted (Fe X radiation).',
        "review": False,
    },

    "co56": {
        "parent": ("Co56", 56, 27, "77.27 d", "4+", None),
        "daughters": [{
            "name": "Fe56", "a": 56, "z": 26, "q_keV": 4566.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 846.8, "2+", None, False),
                       ("2b", 2006.1, "2+", None, False)],
            "branches": [("2", "beta+", 2845.0, 18.9),
                         ("2b", "beta+", 1900.0, 6.0),
                         ("2", "ec", None, 75.0)],
            "gammas": [("2", "g", 846.8, 99.9),
                       ("2b", "g", 2006.1, 1.1)],
        }],
        "note": 'beta+ and EC mixed; strong 846.8 keV line.',
        "review": False,
    },

    "co58": {
        "parent": ("Co58", 58, 27, "70.86 d", "3+", None),
        "daughters": [{
            "name": "Fe58", "a": 58, "z": 26, "q_keV": 2561.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 810.8, "2+", None, False),
                       ("2b", 1581.3, "2+", None, False)],
            "branches": [("2", "beta+", 1230.0, 15.0),
                         ("2", "ec", None, 85.0)],
            "gammas": [("2", "g", 810.8, 99.4),
                       ("2b", "g", 1581.3, 0.4)],
        }],
        "note": "",
        "review": False,
    },

    # --- Aktivierungsprodukte -------------------------------------------
    "na24": {
        "parent": ("Na24", 24, 11, "14.997 h", "4+", None),
        "daughters": [{
            "name": "Mg24", "a": 24, "z": 12, "q_keV": 5515.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 1368.6, "2+", None, False),
                       ("0p", 4122.6, "0+", None, False)],
            "branches": [("2", "beta", 2458.0, 99.6),
                         ("0p", "beta", 600.0, 0.4)],
            "gammas": [("2", "g", 1368.6, 100.0),
                       ("0p", "2", 2754.0, 0.4)],
        }],
        "note": '2754 keV = 4122.6 -> 1368.6 (no direct level at 2754).',
        "review": False,
    },


    "cr51": {
        "parent": ("Cr51", 51, 24, "27.65 d", "7/2-", None),
        "daughters": [{
            "name": "V51", "a": 51, "z": 23, "q_keV": 753.0,
            "levels": [("g", 0.0, "7/2-", None, True),
                       ("3", 320.08, "3/2-", None, False)],
            "branches": [("g", "ec", None, 80.0),
                         ("3", "ec", None, 20.0)],
            "gammas": [("3", "g", 320.08, 9.9)],
        }],
        "note": 'EC-rich, gamma weak (9.9 %).',
        "review": False,
    },

    "zn65": {
        "parent": ("Zn65", 65, 30, "243.9 d", "5/2-", None),
        "daughters": [{
            "name": "Cu65", "a": 65, "z": 29, "q_keV": 1352.0,
            "levels": [("g", 0.0, "3/2-", None, True),
                       ("5", 1115.5, "5/2-", None, False)],
            "branches": [("g", "ec", None, 49.0),
                         ("5", "ec", None, 51.0)],
            "gammas": [("5", "g", 1115.5, 50.6)],
        }],
        "note": "",
        "review": False,
    },

    "be7": {
        "parent": ("Be7", 7, 4, "53.22 d", "3/2-", None),
        "daughters": [{
            "name": "Li7", "a": 7, "z": 3, "q_keV": 861.9,
            "levels": [("g", 0.0, "3/2-", None, True),
                       ("1", 477.6, "1/2-", None, False)],
            "branches": [("g", "ec", None, 89.5),
                         ("1", "ec", None, 10.5)],
            "gammas": [("1", "g", 477.6, 10.44)],
        }],
        "note": 'cosmogenic; 477.6 keV line weak.',
        "review": False,
    },

    # --- Reine beta-Strahler (ohne eigene Gamma-Linien) -----------------
    "tritiuh3": {
        "parent": ("H3", 3, 1, "12.32 y", "1/2+", None),
        "daughters": [{
            "name": "He3", "a": 3, "z": 2, "q_keV": 18.6,
            "levels": [("g", 0.0, "1/2+", None, True)],
            "branches": [("g", "beta", 18.6, 100.0)],
            "gammas": [],
        }],
        "note": 'no gamma: the 18.6 keV entry in the engine is the beta endpoint, not a gamma line.',
        "review": False,
    },

    "c14": {
        "parent": ("C14", 14, 6, "5730 y", "0+", None),
        "daughters": [{
            "name": "N14", "a": 14, "z": 7, "q_keV": 156.5,
            "levels": [("g", 0.0, "1+", None, True)],
            "branches": [("g", "beta", 156.5, 100.0)],
            "gammas": [],
        }],
        "note": 'no gamma: 156 keV = beta endpoint.',
        "review": False,
    },

    "ca45": {
        "parent": ("Ca45", 45, 20, "162.7 d", "7/2-", None),
        "daughters": [{
            "name": "Sc45", "a": 45, "z": 21, "q_keV": 256.0,
            "levels": [("g", 0.0, "7/2-", None, True)],
            "branches": [("g", "beta", 256.0, 100.0)],
            "gammas": [],
        }],
        "note": 'Ca45 emits no gamma line; the 1013.3 keV engine entry does not fit this scheme - please check.',
        "review": True,
    },

    "c11": {
        "parent": ("C11", 11, 6, "20.36 min", "3/2-", None),
        "daughters": [{
            "name": "B11", "a": 11, "z": 5, "q_keV": 1982.3,
            "levels": [("g", 0.0, "3/2-", None, True)],
            "branches": [("g", "beta+", 960.4, 99.8),
                         ("g", "ec", None, 0.2)],
            "gammas": [],
        }],
        "note": '511 keV line = annihilation radiation, no level.',
        "review": False,
    },

    "fd18": {
        "parent": ("F18", 18, 9, "109.77 min", "1+", None),
        "daughters": [{
            "name": "O18", "a": 18, "z": 8, "q_keV": 1655.9,
            "levels": [("g", 0.0, "0+", None, True)],
            "branches": [("g", "beta+", 633.5, 96.7),
                         ("g", "ec", None, 3.3)],
            "gammas": [],
        }],
        "note": '511 keV line = annihilation radiation (classic PET emitter).',
        "review": False,
    },

    # --- Isomere --------------------------------------------------------
    "tc99m": {
        "parent": ("Tc99m", 99, 43, "6.006 h", "11/2-", 142.7),
        "daughters": [{
            "name": "Tc99", "a": 99, "z": 43, "q_keV": 142.7,
            "levels": [("g", 0.0, "9/2+", None, False),
                       ("140", 140.511, "11/2-", "6.006 h", False)],
            "branches": [],
            "gammas": [("140", "g", 140.511, 88.5)],
        }],
        "note": 'isomeric transition: gamma 140.5 keV, the rest by internal conversion - hence Tc K X radiation as well.',
        "review": False,
    },


    "ba133": {
        "parent": ("Ba133", 133, 56, "10.51 y", "3/2-", None),
        "daughters": [{
            "name": "Cs133", "a": 133, "z": 55, "q_keV": 442.4,
            "levels": [("g", 0.0, "7/2+", None, True),
                       ("11", 276.4, "11/2-", None, False),
                       ("12", 302.85, "1/2+", None, False),
                       ("320", 320.1, "3/2+", None, False),
                       ("3", 356.03, "3/2+", None, False),
                       ("12b", 383.21, "1/2+", None, False)],
            "branches": [("3", "ec", None, 59.0),
                         ("12", "ec", None, 15.0),
                         ("320", "ec", None, 12.0),
                         ("11", "ec", None, 7.0),
                         ("12b", "ec", None, 7.0)],
            "gammas": [("3", "g", 356.03, 62.1),
                       ("12", "g", 302.85, 16.3),
                       ("320", "g", 320.1, 13.1),
                       ("11", "g", 276.4, 7.2),
                       ("12b", "g", 383.21, 7.2)],
        }],
        "note": 'EC decay to Cs133. Q(EC) = 442.4 keV - levels above that (535.0 / 810.0 keV in the engine list) do not belong to this scheme.',
        "review": True,
    },

    # --- Fallout / aeltere Quellen --------------------------------------
    "cs134": {
        "parent": ("Cs134", 134, 55, "2.065 y", "4+", None),
        "daughters": [{
            "name": "Ba134", "a": 134, "z": 56, "q_keV": 1600.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 795.8, "2+", None, False),
                       ("2b", 1145.8, "2+", None, False)],
            "branches": [("2", "beta", 804.0, 99.0),
                         ("2b", "beta", 454.0, 1.0)],
            "gammas": [("2", "g", 795.8, 99.6),
                       ("2b", "g", 1145.8, 34.0)],
        }],
        "note": 'old fallout, together with Cs137.',
        "review": False,
    },

    "eu152": {
        "parent": ("Eu152", 152, 63, "13.522 a", "3-", None),
        "daughters": [
            {"name": "Sm152", "a": 152, "z": 62, "q_keV": 1874.3,
             "levels": [("g", 0.0, "0", None, True),
                        ("1", 121.78, "2", None, False),
                        ("2", 366.48, "4", None, False),
                        ("5", 810.45, "2", None, False),
                        ("9", 1085.86, "2", None, False),
                        ("10", 1233.86, "3", None, False),
                        ("11", 1292.8, "(2)", None, False),
                        ("13", 1529.8, "2", None, False),
                        ("14", 1579.43, "3", None, False)],
             "branches": [("13", "ec", 344.5, 24.72),
                          ("9", "ec", 788.5, 21.35),
                          ("10", "ec", 640.4, 17.16),
                          ("14", "ec", 294.9, 2.07),
                          ("1", "ec", 1752.5, 1.7),
                          ("5", "ec", 1063.9, 1.28)],
             "gammas": [("1", "g", 121.78, 61.5),
                        ("2", "1", 244.7, 8.37),
                        ("13", "9", 443.97, 2.82),
                        ("10", "2", 867.38, 4.24),
                        ("9", "1", 964.08, 14.5),
                        ("9", "g", 1085.84, 10.13),
                        ("10", "1", 1112.08, 13.41),
                        ("14", "2", 1212.95, 1.42),
                        ("13", "1", 1408.01, 20.85)]},
            {"name": "Gd152", "a": 152, "z": 64, "q_keV": 1818.8,
             "levels": [("g", 0.0, "0", None, True),
                        ("1", 344.28, "2", None, False),
                        ("3", 755.4, "4", None, False),
                        ("7", 1123.18, "3", None, False),
                        ("11", 1434.02, "3", None, False),
                        ("14", 1643.42, "2", None, False)],
             "branches": [("7", "beta", 695.6, 13.8),
                          ("1", "beta", 1474.5, 8.17),
                          ("11", "beta", 384.8, 2.44),
                          ("14", "beta", 175.4, 1.83)],
             "gammas": [("1", "g", 344.28, 27.65),
                        ("3", "1", 411.12, 2.29),
                        ("7", "1", 778.9, 12.97),
                        ("11", "1", 1089.74, 1.73),
                        ("14", "1", 1299.14, 1.63)]},
        ],
        "note": 'Two daughter nuclides: electron capture (71.97 %) to Sm152, beta- '
                '(27.93 %) to Gd152 - no Nd152 branch. Levels, branching ratios and '
                'gamma intensities from the BIPM-5 scheme (schemes_bipm.json). '
                '411.1 keV (2.29 %) and 1085.8 keV (10.1 %) are now also in the '
                'engine line list; the 1212.9 keV line is weak at 1.4 %.',
        "review": False,
    },

    "am241": {
        "parent": ("Am241", 241, 95, "432.2 y", "5/2-", None),
        "daughters": [{
            "name": "Np237", "a": 237, "z": 93, "q_keV": 5638.0,
            "levels": [("g", 0.0, "5/2+", None, False),
                       ("1", 59.54, "5/2+", None, False)],
            "branches": [("1", "alpha", 5485.8, 84.5),
                         ("g", "alpha", 5442.6, 13.1),
                         ("1", "alpha", 5442.6, 1.0)],
            "gammas": [("1", "g", 59.54, 35.9)],
        }],
        "note": '59.5 keV line comes from excited Np237 after the alpha decay, plus Np L X radiation 13-20 keV. The 26.3 keV engine entry cannot be assigned to a level (check).',
        "review": False,
    },

    "am243": {
        "parent": ("Am243", 243, 95, "7370 y", "5/2-", None),
        "daughters": [{
            "name": "Np239", "a": 239, "z": 93, "q_keV": 5500.0,
            "levels": [("g", 0.0, "5/2+", None, False),
                       ("1", 58.6, "?", None, False)],
            "branches": [("g", "alpha", 5271.0, 60.0),
                         ("1", "alpha", 5212.0, 35.0)],
            "gammas": [("1", "g", 58.6, 30.0)],
        }],
        "note": 'Level structure of Np239 approximate here; the engine lists 58.6 keV twice - please refine.',
        "review": True,
    },

    "pu239": {
        "parent": ("Pu239", 239, 94, "2.4119e+4 y", "1/2+", None),
        "daughters": [{
            "name": "U235", "a": 235, "z": 92, "q_keV": 5332.0,
            "levels": [("g", 0.0, "7/2+", None, False),
                       ("143", 143.77, "1/2+", None, False),
                       ("163", 163.38, "3/2+", None, False),
                       ("185", 185.71, "5/2+", None, False),
                       ("205", 205.31, "?", None, False),
                       ("300", 300.2, "?", None, False)],
            "branches": [("143", "alpha", 5156.0, 73.0),
                         ("163", "alpha", 5123.0, 15.0),
                         ("g", "alpha", 5156.0, 11.0),
                         ("185", "alpha", 5044.0, 1.0)],
            "gammas": [("143", "g", 143.77, 4.2),
                       ("185", "g", 185.71, 57.0),
                       ("163", "g", 163.38, 14.0),
                       ("205", "g", 205.31, 5.0),
                       ("300", "g", 300.2, 1.1)],
        }],
        "note": 'alpha daughter U235; the 413.3 / 416.2 keV engine lines belong to higher U235 levels (not shown).',
        "review": True,
    },

    "i131": {
        "parent": ("I131", 131, 53, "8.025 d", "7/2+", None),
        "daughters": [{
            "name": "Xe131", "a": 131, "z": 54, "q_keV": 971.0,
            "levels": [("g", 0.0, "3/2+", None, True),
                       ("80", 80.19, "5/2+", None, False),
                       ("283", 283.9, "3/2+", None, False),
                       ("364", 364.49, "5/2+", None, False),
                       ("636", 636.88, "3/2+", None, False),
                       ("802", 802.0, "5/2+", None, False),
                       ("900", 899.5, "3/2+", None, False)],
            "branches": [("364", "beta", 606.0, 35.0),
                         ("80", "beta", 890.0, 33.0),
                         ("283", "beta", 687.0, 16.0),
                         ("636", "beta", 334.0, 6.0),
                         ("802", "beta", 169.0, 3.0),
                         ("900", "beta", 71.5, 2.0)],
            "gammas": [("364", "g", 364.49, 81.2),
                       ("80", "g", 80.19, 6.3),
                       ("283", "80", 203.7, 13.0),
                       ("636", "g", 636.88, 6.8),
                       ("802", "g", 802.0, 3.9),
                       ("900", "g", 899.5, 1.3)],
        }],
        "note": 'I131 has a dense level system (722.8, 732.4, 799.3, 841.9, 879.7, 934.0, 1021.9, 1156.1 keV in the engine list are transitions from higher levels) - scheme reduced to the strongest branches.',
        "review": True,
    },

    "i123": {
        "parent": ("I123", 123, 53, "13.22 h", "5/2+", None),
        "daughters": [{
            "name": "Te123", "a": 123, "z": 52, "q_keV": 1224.0,
            "levels": [("g", 0.0, "1/2+", None, True),
                       ("271", 271.5, "5/2+", None, False),
                       ("325", 325.0, "5/2+", None, False),
                       ("439", 439.0, "5/2+", None, False),
                       ("741", 741.0, "5/2+", None, False)],
            "branches": [("271", "ec", None, 40.0),
                         ("439", "ec", None, 25.0),
                         ("325", "ec", None, 15.0),
                         ("741", "ec", None, 5.0)],
            "gammas": [("271", "g", 271.5, 71.5),
                       ("439", "g", 439.0, 36.0),
                       ("325", "g", 325.0, 25.0),
                       ("741", "g", 741.0, 7.0)],
        }],
        "note": 'EC decay to Te123; 295.0, 300.0, 364.0 and 619.0 keV in the engine list belong to higher levels.',
        "review": True,
    },

    "in111": {
        "parent": ("In111", 111, 49, "2.8047 d", "9/2+", None),
        "daughters": [{
            "name": "Cd111", "a": 111, "z": 48, "q_keV": 1290.0,
            "levels": [("g", 0.0, "1/2+", None, True),
                       ("171", 171.26, "3/2-", None, False),
                       ("245", 245.36, "5/2-", None, False)],
            "branches": [("245", "ec", None, 50.0),
                         ("171", "ec", None, 40.0)],
            "gammas": [("245", "171", 74.1, 20.0),
                       ("245", "g", 245.36, 94.0),
                       ("171", "g", 171.26, 89.0)],
        }],
        "note": 'EC decay to Cd111; cascade 245 -> 171 -> 0.',
        "review": False,
    },

    "ga68": {
        "parent": ("Ga68", 68, 31, "67.71 min", "1+", None),
        "daughters": [{
            "name": "Zn68", "a": 68, "z": 30, "q_keV": 2923.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 1077.0, "2+", None, False)],
            "branches": [("g", "beta+", 1898.0, 88.0),
                         ("2", "beta+", 790.0, 1.8),
                         ("g", "ec", None, 10.0)],
            "gammas": [("2", "g", 1077.0, 1.78)],
        }],
        "note": 'beta+ emitter (PET); 511 keV = annihilation radiation.',
        "review": False,
    },

    "kr85": {
        "parent": ("Kr85", 85, 36, "10.756 y", "9/2+", None),
        "daughters": [{
            "name": "Rb85", "a": 85, "z": 37, "q_keV": 687.0,
            "levels": [("g", 0.0, "5/2-", None, True),
                       ("2", 514.0, "9/2+", None, False)],
            "branches": [("g", "beta", 687.0, 71.0),
                         ("2", "beta", 173.0, 29.0)],
            "gammas": [("2", "g", 514.01, 95.8)],
        }],
        "note": 'beta- with a small gamma branch (reactor effluent).',
        "review": False,
    },

    "la138": {
        "parent": ("La138", 138, 57, "328.0 min", "2-", None),
        "daughters": [{
            "name": "Ce138", "a": 138, "z": 58, "q_keV": 2700.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("788", 788.74, "?", None, False),
                       ("1435", 1435.8, "?", None, False)],
            "branches": [("788", "beta", 1900.0, 30.0),
                         ("1435", "beta", 1200.0, 15.0)],
            "gammas": [("788", "g", 788.74, 29.0),
                       ("1435", "g", 1435.8, 48.0)],
        }],
        "note": 'La138 decays beta- to Ce138 and EC to Ba138; level energies here derived from the line list.',
        "review": True,
    },

    "la140": {
        "parent": ("La140", 140, 57, "1.754 d", "3-", None),
        "daughters": [{
            "name": "Ce140", "a": 140, "z": 58, "q_keV": 3760.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("487", 487.7, "?", None, False),
                       ("795", 795.9, "?", None, False),
                       ("911", 911.2, "?", None, False),
                       ("1332", 1332.4, "?", None, False)],
            "branches": [("911", "beta", 2400.0, 25.0),
                         ("795", "beta", 2500.0, 20.0),
                         ("487", "beta", 2900.0, 15.0),
                         ("1332", "beta", 2000.0, 5.0)],
            "gammas": [("487", "g", 487.7, 23.0),
                       ("795", "g", 795.9, 38.0),
                       ("911", "g", 911.2, 47.0),
                       ("1332", "g", 1332.4, 13.0)],
        }],
        "note": 'Ce140 is a rotational band (2+, 4+, ...); cascades not resolved here - each level placed approximately at the energy of its gamma line.',
        "review": True,
    },

    "lu176": {
        "parent": ("Lu176", 176, 71, "3.765e+10 y", "8-", None),
        "daughters": [{
            "name": "Hf176", "a": 176, "z": 72, "q_keV": 598.2,
            "levels": [("g", 0.0, "0+", None, True),
                       ("88", 88.25, "2+", None, False),
                       ("201", 201.82, "2+? 4+", None, False),
                       ("306", 306.88, "4+", None, False)],
            "branches": [("306", "beta", 200.0, 45.0),
                         ("201", "beta", 300.0, 40.0),
                         ("88", "beta", 450.0, 5.0)],
            "gammas": [("306", "201", 105.06, 20.0),
                       ("306", "g", 306.88, 86.4),
                       ("201", "g", 201.82, 87.6),
                       ("88", "g", 88.25, 0.9)],
        }],
        "note": '88.25 keV strongly internally converted -> Lu/Hf K X radiation 53-63 keV (no gamma line).',
        "review": True,
    },

    "bi207": {
        "parent": ("Bi207", 207, 83, "31.55 y", "9/2-", None),
        "daughters": [{
            "name": "Pb207", "a": 207, "z": 82, "q_keV": 1417.0,
            "levels": [("g", 0.0, "1/2-", None, True),
                       ("569", 569.7, "2+", None, False),
                       ("1063", 1063.66, "?", None, False)],
            "branches": [("569", "ec", None, 45.0),
                         ("1063", "ec", None, 35.0),
                         ("g", "ec", None, 20.0)],
            "gammas": [("569", "g", 569.7, 23.7),
                       ("1063", "g", 1063.66, 71.4),
                       ("1063", "569", 493.96, 4.0)],
        }],
        "note": 'calibration classic; EC to Pb207.',
        "review": False,
    },

    "pb212": {
        "parent": ("Pb212", 212, 82, "10.64 h", "0+", None),
        "daughters": [{
            "name": "Bi212", "a": 212, "z": 83, "q_keV": 2253.0,
            "levels": [("g", 0.0, "4-", None, False),
                       ("77", 77.11, "2+", None, False),
                       ("238", 238.63, "2+", None, False),
                       ("351", 351.9, "2+", None, False)],
            "branches": [("238", "beta", 1500.0, 60.0),
                         ("77", "beta", 1900.0, 20.0),
                         ("g", "beta", 2253.0, 15.0),
                         ("351", "beta", 1300.0, 3.0)],
            "gammas": [("238", "g", 238.63, 43.6),
                       ("77", "g", 77.11, 16.7),
                       ("351", "g", 351.9, 1.6)],
        }],
        "note": "daughter of Th228 (ThC'); the levels are in the daughter nuclide Bi212, which itself decays twice (see the Bi212 scheme).",
        "review": True,
    },

    "ir192": {
        "parent": ("Ir192", 192, 77, "73.83 d", "4+", None),
        "daughters": [
            {"name": "Pt192", "a": 192, "z": 78, "q_keV": 1459.0,
             "levels": [("g", 0.0, "0+", None, True),
                        ("2", 296.0, "2+", None, False),
                        ("317", 317.1, "2+", None, False),
                        ("468", 468.1, "2+", None, False),
                        ("588", 588.2, "2+", None, False),
                        ("785", 784.9, "2+", None, False)],
             "branches": [("2", "beta", 670.0, 20.0),
                          ("317", "beta", 640.0, 20.0),
                          ("468", "beta", 560.0, 15.0),
                          ("588", "beta", 470.0, 15.0),
                          ("785", "beta", 300.0, 10.0)],
             "gammas": [("2", "g", 296.0, 28.5),
                        ("317", "g", 317.1, 24.5),
                        ("468", "g", 468.1, 47.0),
                        ("588", "g", 588.2, 29.5),
                        ("785", "g", 784.9, 6.0)]},
            {"name": "Os192", "a": 192, "z": 76, "q_keV": 877.0,
             "levels": [("g", 0.0, "0+", None, False),
                        ("o2", 201.8, "2+", None, False),
                        ("o4", 316.5, "4+", None, False)],
             "branches": [("o2", "ec", None, 5.0),
                          ("o4", "ec", None, 3.0)],
             "gammas": [("o2", "g", 201.8, 3.5),
                        ("o4", "o2", 114.7, 2.4)]},
        ],
        "note": 'Ir192 decays in two branches: beta- to Pt192 and EC to Os192 (gamma-active levels in both branches).',
        "review": True,
    },

    # --- Kettenglieder (auch als Einzelnuklid waehlbar) -----------------
    "th234": {
        "parent": ("Th234", 234, 90, "24.10 d", "0+", None),
        "daughters": [{
            "name": "Pa234m", "a": 234, "z": 91, "q_keV": 2292.0,
            "levels": [("g", 0.0, "0+? Pa234", None, False),
                       ("63", 63.29, "2+", None, False),
                       ("92", 92.38, "2+", None, False),
                       ("112", 112.8, "2+", None, False),
                       ("m", 2292.0, "2-? 1.17 min", "1.17 min", False)],
            "branches": [("m", "beta", 160.0, 99.9),
                         ("92", "beta", 2000.0, 0.1),
                         ("63", "beta", 2100.0, 0.05)],
            "gammas": [("92", "g", 92.38, 5.9),
                       ("63", "g", 63.29, 6.9),
                       ("112", "g", 112.8, 14.0)],
        }],
        "note": 'daughter of U238: almost everything feeds the isomer Pa234m. The weak 63/92/112 keV lines belong to Pa234 levels.',
        "review": True,
    },

    "pa234m": {
        "parent": ("Pa234m", 234, 91, "1.17 min", "2-", None),
        "daughters": [{
            "name": "U234", "a": 234, "z": 92, "q_keV": 2292.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("43", 43.5, "2+", None, False),
                       ("766", 766.37, "2+", None, False),
                       ("1001", 1000.99, "2+", None, False)],
            "branches": [("g", "beta", 2292.0, 99.8),
                         ("43", "beta", 2248.0, 0.15),
                         ("1001", "beta", 1290.0, 0.05),
                         ("766", "beta", 1525.0, 0.02)],
            "gammas": [("43", "g", 43.5, 0.15),
                       ("1001", "g", 1000.99, 0.84),
                       ("766", "g", 766.37, 0.11)],
        }],
        "note": 'beta- decay to U234; the isomeric transition Pa234m -> Pa234 (0.16 %) leads back into the chain.',
        "review": True,
    },

    "pa234": {
        "parent": ("Pa234", 234, 91, "6.70 h", "0+", None),
        "daughters": [{
            "name": "U234", "a": 234, "z": 92, "q_keV": 2292.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("43", 43.5, "2+", None, False)],
            "branches": [("g", "beta", 2292.0, 99.9),
                         ("43", "beta", 2248.0, 0.1)],
            "gammas": [("43", "g", 43.5, 0.05)],
        }],
        "note": 'short intermediate of the U238 series (almost pure beta-).',
        "review": True,
    },

    "ra226": {
        "parent": ("Ra226", 226, 88, "1600 y", "0+", None),
        "daughters": [{
            "name": "Rn222", "a": 222, "z": 86, "q_keV": 4871.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("186", 186.21, "2+", None, False),
                       ("157", 157.7, "2+", None, False)],
            "branches": [("186", "alpha", 4784.0, 46.0),
                         ("g", "alpha", 4871.0, 26.0),
                         ("157", "alpha", 4813.0, 4.0)],
            "gammas": [("186", "g", 186.21, 3.59),
                       ("157", "g", 157.7, 0.04)],
        }],
        "note": 'alpha decay; Rn222 itself emits no gamma line.',
        "review": False,
    },

    "rn222": {
        "parent": ("Rn222", 222, 86, "3.823 d", "0+", None),
        "daughters": [{
            "name": "Po218", "a": 218, "z": 84, "q_keV": 5590.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("270", 270.97, "2+", None, False)],
            "branches": [("g", "alpha", 5590.0, 99.1),
                         ("270", "alpha", 5319.0, 0.9)],
            "gammas": [("270", "g", 270.97, 0.5)],
        }],
        "note": 'alpha decay, gamma practically absent.',
        "review": False,
    },

    "pb210": {
        "parent": ("Pb210", 210, 82, "22.20 y", "0+", None),
        "daughters": [{
            "name": "Bi210", "a": 210, "z": 83, "q_keV": 1163.0,
            "levels": [("g", 0.0, "1-", None, False)],
            "branches": [("g", "beta", 1163.0, 100.0)],
            "gammas": [],
        }],
        "note": 'almost pure beta-; the 46.5 keV engine line comes from Pb K X radiation of internal conversion, not from a gamma transition.',
        "review": True,
    },

    "bi210": {
        "parent": ("Bi210", 210, 83, "5.01 d", "1-", None),
        "daughters": [{
            "name": "Po210", "a": 210, "z": 84, "q_keV": 1163.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("803", 803.0, "2+", None, False)],
            "branches": [("g", "beta", 1163.0, 99.9999),
                         ("803", "beta", 360.0, 1e-4)],
            "gammas": [("803", "g", 803.0, 1e-4)],
        }],
        "note": 'practically pure beta- decay (Po210 then alpha).',
        "review": False,
    },

    "po210": {
        "parent": ("Po210", 210, 84, "138.4 d", "0+", None),
        "daughters": [{
            "name": "Pb206", "a": 206, "z": 82, "q_keV": 5407.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("2", 1181.9, "2+", None, False)],
            "branches": [("g", "alpha", 5407.4, 99.9994),
                         ("2", "alpha", 5289.0, 6e-4)],
            "gammas": [("2", "g", 1181.9, 1.2e-3)],
        }],
        "note": 'pure alpha emitter (5.3 MeV), gamma negligible.',
        "review": False,
    },

    "pb214": {
        "parent": ("Pb214", 214, 82, "26.8 min", "0+", None),
        "daughters": [{
            "name": "Bi214", "a": 214, "z": 83, "q_keV": 3272.0,
            "levels": [("g", 0.0, "5-", None, False),
                       ("77", 77.11, "2+", None, False),
                       ("242", 242.0, "2+", None, False),
                       ("295", 295.24, "2+", None, False),
                       ("351", 351.93, "2+", None, False)],
            "branches": [("g", "beta", 3272.0, 95.0),
                         ("351", "beta", 2800.0, 2.5),
                         ("295", "beta", 2900.0, 1.5),
                         ("242", "beta", 3000.0, 0.8),
                         ("77", "beta", 3100.0, 0.2)],
            "gammas": [("77", "g", 77.11, 1.4),
                       ("242", "g", 242.0, 3.5),
                       ("295", "g", 295.24, 18.6),
                       ("351", "g", 351.93, 17.9)],
        }],
        "note": 'beta- to Bi214; the strong Bi214 lines follow in the Bi214 scheme.',
        "review": True,
    },

    "bi214": {
        "parent": ("Bi214", 214, 83, "19.9 min", "5-", None),
        "daughters": [{
            "name": "Po214", "a": 214, "z": 84, "q_keV": 3272.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("609", 609.31, "2+", None, False),
                       ("1407", 1407.98, "2+", None, False),
                       ("1764", 1764.49, "2+", None, False),
                       ("2204", 2204.21, "2+", None, False),
                       ("2506", 2506.0, "2+", None, False)],
            "branches": [("609", "beta", 2660.0, 21.0),
                         ("2506", "beta", 766.0, 17.0),
                         ("1407", "beta", 1864.0, 15.0),
                         ("1764", "beta", 1508.0, 10.0),
                         ("g", "beta", 3272.0, 8.0),
                         ("2204", "beta", 1068.0, 8.0)],
            "gammas": [("609", "g", 609.31, 45.5),
                       ("1764", "609", 1155.19, 14.9),
                       ("2204", "609", 1594.9, 5.5),
                       ("1407", "g", 1407.98, 4.6),
                       ("2506", "609", 1896.7, 10.0),
                       ("2204", "g", 2204.21, 5.2),
                       ],
        }],
        "note": 'cascades through the 609.31 keV level explain 1155.19, 1238.11, 1280.96, 1377.67, 1509.23, 1729.59, 1847.42 keV in the engine list; Po214 itself is alpha (164 us).',
        "review": True,
    },

    "tl210": {
        "parent": ("Tl210", 210, 81, "1.30 min", "0-", None),
        "daughters": [{
            "name": "Pb210", "a": 210, "z": 82, "q_keV": 3400.0,
            "levels": [("g", 0.0, "0+", None, False)],
            "branches": [("g", "beta", 3400.0, 100.0)],
            "gammas": [],
        }],
        "note": 'rare alpha side branch of the U238 series (here beta- to Pb210).',
        "review": True,
    },

    "bi212": {
        "parent": ("Bi212", 212, 83, "60.55 min", "4-", None),
        "daughters": [
            {"name": "Po212", "a": 212, "z": 84, "q_keV": 2253.0,
             "levels": [("g", 0.0, "0+", None, False),
                        ("727", 727.33, "2+", None, False)],
             "branches": [("g", "beta", 2253.0, 64.0),
                          ("727", "beta", 1526.0, 0.2)],
             "gammas": [("727", "g", 727.33, 0.15)]},
            {"name": "Tl208", "a": 208, "z": 81, "q_keV": 5244.0,
             "levels": [("g", 0.0, "5+", "3.053 m", False)],
             "branches": [("g", "alpha", 5244.0, 35.9)],
             "gammas": []},
        ],
        "note": 'Bi212 decays twice: beta- to Po212 (64 %, then alpha) and alpha to Tl208 (36 %, then beta- - see the Tl208 scheme).',
        "review": False,
    },

    "po212": {
        "parent": ("Po212", 212, 84, "299 ns", "0+", None),
        "daughters": [{
            "name": "Pb208", "a": 208, "z": 82, "q_keV": 8879.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("583", 583.19, "2+", None, False)],
            "branches": [("g", "alpha", 8879.0, 100.0),
                         ("583", "alpha", 8296.0, 1e-4)],
            "gammas": [("583", "g", 583.19, 1e-4)],
        }],
        "note": 'very short alpha intermediate (299 ns).',
        "review": False,
    },

    "tl208": {
        "parent": ("Tl208", 208, 81, "3.053 min", "5+", None),
        "daughters": [{
            "name": "Pb208", "a": 208, "z": 82, "q_keV": 5166.0,
            "levels": [("g", 0.0, "0+", None, True),
                       ("583", 583.19, "2+", None, False),
                       ("860", 860.56, "?", None, False),
                       ("2614", 2614.53, "2+? 0+", None, False)],
            "branches": [("2614", "beta", 2552.0, 47.0),
                         ("583", "beta", 4583.0, 46.0),
                         ("g", "beta", 5166.0, 5.0)],
            "gammas": [("2614", "g", 2614.53, 45.9),
                       ("583", "g", 583.19, 46.2),
                       ("860", "g", 860.56, 11.4),
                       ("2614", "583", 2031.34, 4.0)],
        }],
        "note": '510.77 keV in the engine list = annihilation radiation from pair production of the 2614 keV gamma (no level). The position of the 860.56 keV line in the Pb208 level scheme is not certain.',
        "review": True,
    },

    "bi211": {
        "parent": ("Bi211", 211, 83, "2.14 min", "9/2-", None),
        "daughters": [{
            "name": "Tl207", "a": 207, "z": 81, "q_keV": 6749.0,
            "levels": [("g", 0.0, "1/2+", None, True),
                       ("351", 351.06, "3/2-", None, False),
                       ("571", 571.0, "5/2-", None, False)],
            "branches": [("g", "alpha", 6749.0, 99.7),
                         ("351", "alpha", 6398.0, 0.25)],
            "gammas": [("351", "g", 351.06, 0.25),
                       ("571", "g", 571.0, 0.02)],
        }],
        "note": 'alpha branch (99.7 %); the small beta+/EC branch (0.3 %) is not shown here.',
        "review": True,
    },

    "pb211": {
        "parent": ("Pb211", 211, 82, "36.1 min", "9/2+", None),
        "daughters": [{
            "name": "Bi211", "a": 211, "z": 83, "q_keV": 1860.0,
            "levels": [("g", 0.0, "9/2-", None, False),
                       ("408", 408.0, "?", None, False),
                       ("832", 832.01, "?", None, False)],
            "branches": [("g", "beta", 1860.0, 80.0),
                         ("832", "beta", 1028.0, 5.0),
                         ("408", "beta", 1450.0, 3.0)],
            "gammas": [("832", "g", 832.01, 5.0),
                       ("408", "g", 408.0, 2.5)],
        }],
        "note": 'beta- to Bi211; level structure approximate.',
        "review": True,
    },

    "ra223": {
        "parent": ("Ra223", 223, 88, "11.43 d", "3/2+", None),
        "daughters": [{
            "name": "Rn219", "a": 219, "z": 86, "q_keV": 5871.0,
            "levels": [("g", 0.0, "5/2+", None, False),
                       ("83", 83.79, "5/2+", None, False),
                       ("154", 154.21, "5/2+", None, False),
                       ("269", 269.46, "7/2+", None, False)],
            "branches": [("g", "alpha", 5871.0, 50.0),
                         ("83", "alpha", 5787.0, 25.0),
                         ("269", "alpha", 5602.0, 10.0),
                         ("154", "alpha", 5717.0, 8.0)],
            "gammas": [("83", "g", 83.79, 24.8),
                       ("154", "g", 154.21, 3.7),
                       ("269", "g", 269.46, 12.1)],
        }],
        "note": 'alpha decay; the gamma lines belong to Rn219 levels.',
        "review": True,
    },

    "rn219": {
        "parent": ("Rn219", 219, 86, "3.96 s", "5/2+", None),
        "daughters": [{
            "name": "Po215", "a": 215, "z": 84, "q_keV": 6946.0,
            "levels": [("g", 0.0, "1/2+", None, False),
                       ("270", 270.97, "5/2+", None, False)],
            "branches": [("g", "alpha", 6946.0, 90.0),
                         ("270", "alpha", 6675.0, 10.0)],
            "gammas": [("270", "g", 270.97, 1.0)],
        }],
        "note": 'alpha intermediate; the 401.8 keV engine line belongs to Po215 (check).',
        "review": True,
    },

    "th227": {
        "parent": ("Th227", 227, 90, "18.68 d", "1/2+", None),
        "daughters": [{
            "name": "Ra223", "a": 223, "z": 88, "q_keV": 6771.0,
            "levels": [("g", 0.0, "3/2+", None, False),
                       ("50", 50.13, "5/2+", None, False),
                       ("235", 235.96, "5/2+", None, False),
                       ("256", 256.23, "7/2+", None, False)],
            "branches": [("g", "alpha", 6771.0, 23.0),
                         ("235", "alpha", 6535.0, 22.0),
                         ("50", "alpha", 6721.0, 11.0),
                         ("256", "alpha", 6515.0, 8.0)],
            "gammas": [("50", "g", 50.13, 30.8),
                       ("235", "g", 235.96, 12.9),
                       ("256", "g", 256.23, 6.4)],
        }],
        "note": 'alpha decay of the actinium series; the small beta+/EC branch is not shown.',
        "review": True,
    },

    "th231": {
        "parent": ("Th231", 231, 90, "25.52 h", "5/2+", None),
        "daughters": [{
            "name": "Pa231", "a": 231, "z": 91, "q_keV": 465.0,
            "levels": [("g", 0.0, "3/2-", None, False),
                       ("84", 84.22, "5/2+", None, False),
                       ("142", 142.0, "5/2+", None, False)],
            "branches": [("g", "beta", 465.0, 70.0),
                         ("84", "beta", 381.0, 25.0),
                         ("142", "beta", 323.0, 3.0)],
            "gammas": [("84", "g", 84.22, 25.0),
                       ("142", "g", 142.0, 1.0)],
        }],
        "note": 'beta- decay (daughter of U235); levels approximate.',
        "review": True,
    },

    "pa231": {
        "parent": ("Pa231", 231, 91, "3.276e+4 y", "3/2-", None),
        "daughters": [{
            "name": "Ac227", "a": 227, "z": 89, "q_keV": 5992.0,
            "levels": [("g", 0.0, "3/2-", None, False),
                       ("27", 27.4, "5/2-", None, False)],
            "branches": [("g", "alpha", 5992.0, 99.0),
                         ("27", "alpha", 5965.0, 1.0)],
            "gammas": [("27", "g", 27.4, 0.4)],
        }],
        "note": 'alpha decay; gamma weak.',
        "review": True,
    },

    "ac227": {
        "parent": ("Ac227", 227, 89, "21.77 y", "3/2-", None),
        "daughters": [
            {"name": "Th227", "a": 227, "z": 90, "q_keV": 44.8,
             "levels": [("g", 0.0, "1/2+", None, False)],
             "branches": [("g", "beta", 44.8, 98.62)],
             "gammas": []},
            {"name": "Fr223", "a": 223, "z": 87, "q_keV": 6328.0,
             "levels": [("g", 0.0, "1/2-", None, False)],
             "branches": [("g", "alpha", 6328.0, 1.38)],
             "gammas": []},
        ],
        "note": 'Ac227 almost pure beta- emitter (very few gamma lines).',
        "review": False,
    },

    "ac228": {
        "parent": ("Ac228", 228, 89, "6.15 h", "1-", None),
        "daughters": [{
            "name": "Th228", "a": 228, "z": 90, "q_keV": 2116.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("129", 129.06, "2+", None, False),
                       ("209", 209.25, "2+", None, False),
                       ("338", 338.32, "2+", None, False),
                       ("409", 409.46, "2+", None, False),
                       ("463", 463.02, "2+", None, False),
                       ("794", 794.95, "2+", None, False),
                       ("911", 911.2, "2+", None, False),
                       ("969", 968.97, "2+", None, False),
                       ("1588", 1588.2, "2+", None, False)],
            "branches": [("338", "beta", 1200.0, 25.0),
                         ("209", "beta", 1500.0, 22.0),
                         ("129", "beta", 1700.0, 15.0),
                         ("409", "beta", 1300.0, 12.0),
                         ("911", "beta", 800.0, 8.0),
                         ("463", "beta", 1100.0, 6.0)],
            "gammas": [("129", "g", 129.06, 5.9),
                       ("209", "g", 209.25, 9.5),
                       ("338", "g", 338.32, 26.6),
                       ("409", "g", 409.46, 4.6),
                       ("463", "g", 463.02, 10.7),
                       ("911", "g", 911.2, 62.7),
                       ("969", "g", 968.97, 38.4),
                       ("794", "g", 794.95, 10.3),
                       ("1588", "g", 1588.2, 4.0)],
        }],
        "note": 'daughter of Th232 (ThC); the levels are in the daughter nuclide Th228. The 1588 keV engine line = transition from a higher level, not shown.',
        "review": True,
    },

    "th228": {
        "parent": ("Th228", 228, 90, "1.9116 y", "0+", None),
        "daughters": [{
            "name": "Ra224", "a": 224, "z": 88, "q_keV": 5521.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("241", 241.0, "2+", None, False)],
            "branches": [("g", "alpha", 5521.0, 100.0),
                         ("241", "alpha", 5280.0, 0.02)],
            "gammas": [("241", "g", 241.0, 0.02)],
        }],
        "note": 'pure alpha emitter.',
        "review": False,
    },

    "u235": {
        "parent": ("U235", 235, 92, "7.038e+8 y", "7/2+", None),
        "daughters": [{
            "name": "Th231", "a": 231, "z": 90, "q_keV": 4776.0,
            "levels": [("g", 0.0, "5/2+", None, False),
                       ("84", 84.22, "5/2+", None, False),
                       ("143", 143.77, "?", None, False),
                       ("185", 185.71, "?", None, False),
                       ("163", 163.38, "?", None, False),
                       ("205", 205.31, "?", None, False)],
            "branches": [("g", "alpha", 4776.0, 88.0),
                         ("84", "alpha", 4692.0, 10.0),
                         ("185", "alpha", 4591.0, 1.0)],
            "gammas": [("84", "g", 84.22, 0.05),
                       ("185", "g", 185.71, 57.0),
                       ("143", "g", 143.77, 4.2),
                       ("163", "g", 163.38, 14.0),
                       ("205", "g", 205.31, 5.0),
                       ],
        }],
        "note": 'U235 lines 143.76 / 163.38 / 185.71 / 205.31 keV come from the alpha-daughter Th231 level system - hence weak intensities (1e-4 to 6e-3 per decay). Below ~130 keV a U235 spectrum is dominated by X radiation (Th K 84-95, U K 98-111 keV): the 19.6 / 31.6 / 42.0 / 51.2 keV Th231 transitions are almost fully internally converted.',
        "review": True,
    },

    "th232": {
        "parent": ("Th232", 232, 90, "1.405e+10 y", "0+", None),
        "daughters": [{
            "name": "Ra228", "a": 228, "z": 88, "q_keV": 4213.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("84", 84.16, "2+", None, False),
                       ("131", 131.0, "2+", None, False)],
            "branches": [("g", "alpha", 4213.0, 100.0),
                         ("84", "alpha", 4129.0, 0.005),
                         ("131", "alpha", 4082.0, 0.002)],
            "gammas": [("84", "g", 84.16, 0.005),
                       ("131", "g", 131.0, 0.002)],
        }],
        "note": 'Th232 itself emits practically no gamma lines - the lines of the thorium series come from Ra228 / Ac228 / Pb212 / Tl208 (that is what the chain scheme page is for).',
        "review": False,
    },

    "u238": {
        "parent": ("U238", 238, 92, "4.468e+9 y", "0+", None),
        "daughters": [{
            "name": "Th234", "a": 234, "z": 90, "q_keV": 4270.0,
            "levels": [("g", 0.0, "0+", None, False),
                       ("63", 63.29, "2+", None, False)],
            "branches": [("g", "alpha", 4270.0, 100.0),
                         ("63", "alpha", 4207.0, 0.002)],
            "gammas": [("63", "g", 63.29, 0.002)],
        }],
        "note": 'alpha decay; the 46.5 / 63.3 / 100 / 133.8 / 185.7 keV engine lines belong to Th234, Pa234m and Pb210 - see the chain scheme page.',
        "review": True,
    },

    "lux": {
        "parent": ("LuX", 0, 71, "not a nuclide", "-", None),
        "daughters": [{
            "name": "Lu-K", "a": 71, "z": 71, "q_keV": 64.8,
            "levels": [("g", 0.0, "-", None, True)],
            "branches": [], "gammas": [],
        }],
        "note": 'Not a nuclide: K X rays of lutetium, produced by internal conversion in the Lu176 decay. Evaluated as ONE X-ray line at 63.0 keV (user instruction 12.12.2026, matches the reference software Interspec and the unresolved K-complex at ~63-65 keV; the old Kalpha 54.8-56.0 / Kbeta 62.7-64.8 decomposition is kept as comment only). No decay scheme possible for this.',
        "review": False,
        "no_scheme": True,
    },
}


# ---------------------------------------------------------------------------
# aus BIPM-5 erzeugte Eintraege (nuclide_schemes_bipm.py): nur Ergaenzung,
# ein von Hand gepflegter Eintrag oben hat immer Vorrang.
# ---------------------------------------------------------------------------
try:
    from nuclide_schemes_bipm import (NO_SCHEME_TEXT as NO_SCHEME_TEXT,
                                      NUCLIDE_SCHEMES_BIPM as _BX_SCHEMES,
                                      NUCLIDE_ORIGIN as NUCLIDE_ORIGIN)
except Exception:
    NO_SCHEME_TEXT = "No decay scheme available now"
    _BX_SCHEMES, NUCLIDE_ORIGIN = {}, {}

REPLACED_APPROX: List[str] = []
for _bx_key, _bx_ent in _BX_SCHEMES.items():
    _bx_old = NUCLIDE_SCHEMES.get(_bx_key)
    if _bx_old is None:
        NUCLIDE_SCHEMES[_bx_key] = _bx_ent
        continue
    if _bx_old.get("review") and _bx_ent.get("daughters"):
        # "naeherungsweise" Eintrag (Niveaus aus der Linienliste abgeleitet) wird
        # durch die aus BIPM-5 aufgelste Fassung ersetzt; Erklaerungen zur
        # Linienliste bleiben als Fussnote erhalten.
        _bx_keep = str(_bx_old.get("note") or "")
        if _bx_keep:
            _bx_ent["caveat"] = _bx_keep
        REPLACED_APPROX.append(_bx_key)
        NUCLIDE_SCHEMES[_bx_key] = _bx_ent

# Handgepruefte Schemata aus Heath-Zeilen + ICRP-38-Niveaus: ueberschreiben
# Platzhalter und Naeherungen (Ir-192).
try:
    from nuclide_schemes_icrp import (NUCLIDE_SCHEMES_ICRP as _IC_SCHEMES,
                                      NUCLIDE_ORIGIN as _IC_ORIGIN)
except Exception:                                             # pragma: no cover
    _IC_SCHEMES, _IC_ORIGIN = {}, {}
for _ic_key, _ic_ent in _IC_SCHEMES.items():
    if _ic_key in NUCLIDE_SCHEMES and _ic_key not in REPLACED_APPROX:
        REPLACED_APPROX.append(_ic_key)
    NUCLIDE_SCHEMES[_ic_key] = _ic_ent
    if _IC_ORIGIN.get(_ic_key):
        NUCLIDE_ORIGIN[_ic_key] = _IC_ORIGIN[_ic_key]



# ---------------------------------------------------------------------------
# Farben (hell / dunkel, passend zu hard_subtract.py --dark)
# ---------------------------------------------------------------------------

PALETTE_LIGHT: Dict[str, str] = {
    "title": "#111111",
    "sub": "#444444",
    "axis": "#333333",
    "level": "#111111",
    "level_approx": "#6a6a6a",
    "text": "#111111",
    "sub_text": "#4a4a4a",
    "beta_arrow": "#1a4a8a",
    "beta_plus_arrow": "#1f7a3d",
    "ec_arrow": "#2f6f9e",
    "alpha_arrow": "#1f1f1f",
    "it_arrow": "#8a1c1c",
    "gamma_arrow": "#c02020",
    "gamma_text": "#8a1c1c",
    "energy_text": "#111111",
    "spin_text": "#333333",
    "fit_fill": "#ffe9b8",
    "fit_edge": "#c07f10",
    "fit_text": "#5c3a00",
    "note": "#8a4b00",
    "legend": "#555555",
}

PALETTE_DARK: Dict[str, str] = {
    "title": "#ffffff",
    "sub": "#cfcfcf",
    "axis": "#d0d0d0",
    "level": "#f2f2f2",
    "level_approx": "#9a9a9a",
    "text": "#ffffff",
    "sub_text": "#c6c6c6",
    "beta_arrow": "#8ab4ff",
    "beta_plus_arrow": "#7fe0a0",
    "ec_arrow": "#9ecdf0",
    "alpha_arrow": "#e8e8e8",
    "it_arrow": "#ff8a8a",
    "gamma_arrow": "#ff7a7a",
    "gamma_text": "#ffb066",
    "energy_text": "#ffffff",
    "spin_text": "#c8c8c8",
    "fit_fill": "#2b2008",
    "fit_edge": "#ffcf7a",
    "fit_text": "#ffe2a8",
    "note": "#ffb066",
    "legend": "#c8c8c8",
}

KIND_LABEL = {"beta": "beta-", "beta+": "beta+", "ec": "EC",
              "ec_beta": "EC / beta+", "alpha": "alpha", "it": "IT"}
SUB_DIGITS = {"0": "\u2080", "1": "\u2081", "2": "\u2082", "3": "\u2083",
              "4": "\u2084", "5": "\u2085", "6": "\u2086", "7": "\u2087",
              "8": "\u2088", "9": "\u2089"}

LEVEL_LINE_W = 44.0          # Breite einer Niveau-Linie in pt
_DEBUG_PLACE = False         # True fuer Layout-Kontrolle
MIN_INTENSITY_PCT = 1.0    # Zweige und Gamma-Uebergange unter 1 % nicht gezeichnet
MAX_GAMMA_ARROWS = 5       # mehr Gamma-Pfeile pro Nuklid werden nicht gezeichnet
MAX_GAMMA_ARROWS_USED = 11  # ... Linien, die die Auswertung nutzt, haben Vorrang
MAX_BRANCH_ARROWS = 3      # mehr Beta-/Alpha-Zweige werden nicht gezeichnet (Uebersicht)
SLOT_COLS_PER_ROW = 5        # Beschriftungen pro Zeile in der Astliste

# --- Horizontale Kompaktheit der Schemata ---------------------------------
# Eine Bahn pro Tochternuklid, immer von der Mutter weg nach aussen:
#   Schiene | Energie-/Spin-Angaben | Gamma-Pfeile | Label-Spalte
# Ein Tochternuklid: Mutter links (SCHEME_SINGLE_MOTHER_FRAC), Tochterschiene
# rechts, deren Uebergangs-Pfeile rechts davon, deren Beschriftungen ganz
# aussen. Zwei Tochternuklide: Mutter in der Seitenmitte, die Bahnen links und
# rechts gespiegelt. Die Abstandswerte unten gelten fuer beide Faelle.

# --- Schemata mit mehreren Tochternukliden: Mutter in der Mitte ------------
# Eu152 -> Sm152 / Gd152 (und 21 weitere Nuklide mit zwei Tochternukliden):
# standen alle Schienen links nebeneinander, die Pfeile der zweiten Tochter
# zogen quer durch das ganze Schema und ihre Beschriftungen landeten in der
# linken Randspalte - Zahlen ueberdeckten sich. Neu: die Mutterschiene sitzt
# mittig, die Tochternuklide links und rechts davon. Pro Tochter gibt es eine
# eigene Bahn aus "Energie-/Spin-Angaben - Gamma-Pfeile - Beschriftungen",
# und zwar nach aussen, damit zwischen Mutter und Tochter nur die
# Zerfallszweige stehen.
SCHEME_CENTER_RESERVE: float = 26.0    # pt: Energieachse links
SCHEME_CENTER_GAP_MIN: float = 30.0    # pt: Abstand Mutterbahn <-> Tochterbahn
SCHEME_CENTER_GAP_MAX: float = 84.0    # pt
SCHEME_CENTER_BAND_MIN: float = 48.0   # pt: Breite einer Label-Spalte
SCHEME_CENTER_BAND_MAX: float = 150.0  # pt
SCHEME_SINGLE_GAP_MIN: float = 76.0     # pt: Mutterbahn -> Tochterschiene
SCHEME_SINGLE_GAP_MAX: float = 190.0    # pt
SCHEME_SINGLE_MOTHER_FRAC: float = 0.30  # Mutterposition bei einem Tochternuklid
SCHEME_ARROW_STEP: float = 13.0        # pt: Abstand zweier Gamma-Pfeile

# --- Schriftgroessen der Erklaerung unter den Schemata -------------------
SCHEME_NOTE_FS: float = 8.6            # Erklaerungstext unter der Seite
SCHEME_NOTE_FS_MIN: float = 7.6
SCHEME_LEGEND_FS: float = 7.4          # Legende am Seitenfuss
SCHEME_PANEL_NOTE_FS: float = 7.4      # Hinweiszeilen im Panel
PANEL_NOTE_LINE_PT: float = 9.0        # Zeilenhoehe der Panel-Hinweise (pt)


# ---------------------------------------------------------------------------
# Hilfsfunktionen
# ---------------------------------------------------------------------------

def has_nuclide_scheme(nuclide_key: str) -> bool:
    """True, wenn fuer dieses Einzelnuklid ein Schema gezeichnet werden kann."""
    ent = NUCLIDE_SCHEMES.get(str(nuclide_key or "").strip().lower())
    return bool(ent) and not ent.get("no_scheme")


def nuclide_scheme_note(nuclide_key: str) -> str:
    ent = NUCLIDE_SCHEMES.get(str(nuclide_key or "").strip().lower()) or {}
    return str(ent.get("note") or "")


def nuclide_is_reviewed(nuclide_key: str) -> bool:
    ent = NUCLIDE_SCHEMES.get(str(nuclide_key or "").strip().lower()) or {}
    return bool(ent.get("review"))


_ORIGIN_JUNK = re.compile(
    r"(?:Table de Radionucl\S*|LNE[ -]|LNHB|BNM|INEEL|KRI|PTB|IFIN-HH|CNDC|"
    r"SurreyUniv|Univ&|B´ e|Sch¨ onfeld|Chist´ e|Chechev|Nichols|Helmer|Luca)"
    r"[^·]{0,120}"
)


def _clean_origin(text: str) -> str:
    """Aus den Tabellen übernommene Reste und zusammengeklebte Woerter
    lesbar machen ('Ra-226decaychain', 'Possible impurities :', Fusszeilen
    wie 'LNE – LNHB/CEA – Table de Radionucl´eides 218 84 Po 134')."""
    s = str(text or "")
    s = _ORIGIN_JUNK.sub(" ", s)
    s = re.sub(r"decaychain", "decay chain", s)
    s = re.sub(r"([A-Za-z]{1,3}-\d{2,4})([a-z][a-z]{3,})", r"\1 \2", s)
    s = re.sub(r"\bFissionproduct\b", "Fission product", s)
    s = re.sub(r"\b(Fissionproducts|Fission product)\b", "Fission product", s)
    s = re.sub(r"\b(Daughter|Descendant)of\b", r"\1 of", s)
    s = re.sub(r"\s+:", ":", s)
    s = re.sub(r"\s+", " ", s)
    s = re.sub(r"\s*(·)\s*", r" \1 ", s)
    return s.strip()


def _curated_origin(key: str) -> str:
    """User-friendly English origin text from nuclide_origins.ORIGIN_EN ('' if none).

    Replaces the raw BNM-LNHB 'production' text (reaction lists +
    'Possible impurities' fragments + source footers) under the decay schemes.
    """
    try:
        import nuclide_origins
    except Exception:
        return ""
    try:
        txt = getattr(nuclide_origins, "ORIGIN_EN", {}).get(key, "")
    except Exception:
        return ""
    return str(txt or "").strip()


def scheme_page_text(nuclide_key: str) -> str:
    """Kurztext unter einem Schema: Herkunft, Vorlaeufer, was das Bild zeigt.

    A curated English description (nuclide_origins.ORIGIN_EN) takes precedence
    over the raw BNM-LNHB production text; the 'Parent:'/'Diagram:' tail of the
    legacy string is kept. Falls back to the cleaned legacy origin / note.
    """
    key = str(nuclide_key or "").strip().lower()
    ent = NUCLIDE_SCHEMES.get(key) or {}
    caveat = str(ent.get("caveat") or "")
    legacy = _clean_origin(NUCLIDE_ORIGIN.get(key) or "")
    curated = _curated_origin(key)
    if curated:
        tail = ""
        idx = legacy.find("· Parent:")
        if idx != -1:
            tail = " " + legacy[idx:]
        else:
            idx = legacy.find("Parent:")
            if idx != -1:
                tail = " · " + legacy[idx:]
        out = "Formation: " + curated + tail
        if caveat and caveat not in out:
            out = out + "  ·  " + caveat
        return out
    origin = legacy
    if origin and caveat and caveat not in origin:
        origin = origin + "  ·  " + caveat
    if origin:
        return origin
    note = nuclide_scheme_note(key)
    return note or str(ent.get("note") or "")


def _wrap_note(text: str, max_w: float, fontsize: float = 6.0) -> List[str]:
    """Text in Zeilen brechen, die in die Panelbreite passen."""
    out: List[str] = []
    for part in str(text or "").split("\n"):
        cur = ""
        for word in part.split(" "):
            trial = (cur + " " + word).strip()
            if cur and _est_width(trial, fontsize) > max_w:
                out.append(cur)
                cur = word
            else:
                cur = trial
        if cur:
            out.append(cur)
    return out


def _sub_z(z: object) -> str:
    """Kernladungszahl als tiefgestellte Ziffern (55Cs137 wie in der Vorlage)."""
    try:
        num = int(z)
    except (TypeError, ValueError):
        return ""
    return "".join(SUB_DIGITS.get(c, c) for c in str(num))


def _keV(value: float) -> str:
    """Energie lesbar, eine Nachkommastelle oberhalb 1000 keV:
    661.66 -> '661.66', 1173.23 -> '1173.2', 2505.7 -> '2505.7'."""
    v = float(value)
    if abs(v) >= 1000.0:
        return f"{v:.1f}".rstrip("0").rstrip(".")
    if abs(v - round(v)) < 0.005:
        return f"{v:.0f}"
    return f"{v:.2f}".rstrip("0").rstrip(".")


def _pct(value: object) -> str:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ""
    if v >= 100.0:
        return "100 %"
    if v >= 10.0:
        return f"{v:.1f} %".replace(".0 ", " ")
    if v >= 1.0:
        txt = f"{v:.2f}".rstrip("0").rstrip(".")
        return f"{txt} %"
    return f"{v:.1g} %"


def _est_width(text: str, fontsize: float, bold: bool = False) -> float:
    factor = 0.66 if bold else 0.58
    return len(str(text)) * fontsize * factor


def _fit_text(text: str, max_w: float, base_fs: float,
              min_fs: float = 4.8, bold: bool = False) -> Tuple[str, float]:
    fs = base_fs
    while fs > min_fs and _est_width(text, fs, bold) > max_w:
        fs -= 0.2
    if _est_width(text, fs, bold) <= max_w:
        return str(text), fs
    keep = max(4, int(max_w / (fs * (0.66 if bold else 0.58))) - 1)
    return str(text)[:keep] + "...", fs


def _entry_lines(entry: Dict[str, object]) -> List[float]:
    """Alle Gamma-Energien, die dieses Schema zeigt ( fuer den Abgleich mit
    der Linienliste der Engine)."""
    out: List[float] = []
    for d in entry.get("daughters", []):  # type: ignore[union-attr]
        for g in d.get("gammas", []):     # type: ignore[union-attr]
            e = g[2]
            if e is None:
                lv = {l[0]: float(l[1]) for l in d.get("levels", [])}
                e = lv.get(g[0], 0.0) - lv.get(g[1], 0.0)
            out.append(float(e))
    return out


# ---------------------------------------------------------------------------
# Ein Schema-Panel zeichnen (eine Nuklid-Achse, eigene Energie-Skala)
# ---------------------------------------------------------------------------

def _draw_panel(
    fig: object,
    key: str,
    rect: Tuple[float, float, float, float],
    pal: Dict[str, str],
    dark: bool,
    engine_lines: Optional[Dict[str, Sequence[float]]] = None,
) -> Dict[str, object]:
    """Zeichnet das Schema eines Nuklids in das Figure-Achsenfeld rect.

    rect = (x0, y0, breite, hoehe) als Anteil der Figure-Breite/-Hoehe.
    Gibt Statistiken zurueck (levels, transitions, used_lines, approx).
    """
    from matplotlib.lines import Line2D

    entry = NUCLIDE_SCHEMES[str(key).strip().lower()]
    parent = tuple(entry["parent"])
    p_name, p_a, p_z, p_half, p_spin, p_level = (
        parent + (None,) * 6)[:6]
    daughters: List[Dict[str, object]] = list(entry.get("daughters", [])) or []
    approx = entry.get("approx") if entry.get("approx") is not None \
        else bool(entry.get("review"))
    lines_used = [float(e) for e in ((engine_lines or {}).get(str(key), []))]

    def is_used(e: float) -> bool:
        return any(abs(float(e) - float(x)) <= 1.2 for x in lines_used)

    x0, y0, rw, rh = rect
    # Achsen-Koordinaten in PUNKTEN (nicht Pixeln): Fontgroessen sind Punkte,
    # nur dann passen Abstaende und Textbreite zusammen.
    ppp = max(1.0, float(fig.get_dpi()) / 72.0)          # points per inch / 72
    pw = max(180.0, rw * fig.bbox.width / ppp)           # type: ignore[attr-defined]
    ph = max(150.0, rh * fig.bbox.height / ppp)          # type: ignore[attr-defined]
    ax = fig.add_axes([x0, y0, rw, rh])       # type: ignore[attr-defined]
    ax.set_xlim(0.0, pw)
    ax.set_ylim(0.0, ph)
    ax.axis("off")
    ax.set_facecolor("none")

    # --- Kopf und Fuss des Panels ---------------------------------------
    title_txt, title_fs = _fit_text(
        f"{_sub_z(p_z)}{p_name}   ({p_half})", pw - 8.0, 10.0, bold=True)
    ax.text(pw / 2.0, ph - 6.0, title_txt, ha="center", va="top",
            fontsize=title_fs, fontweight="bold", color=pal["title"], zorder=8)
    modes: List[str] = []
    for d in daughters:
        for b in d.get("branches", []):        # type: ignore[union-attr]
            if KIND_LABEL.get(str(b[1]), str(b[1])) not in modes:
                modes.append(KIND_LABEL.get(str(b[1]), str(b[1])))
    modes_txt, modes_fs = _fit_text(
        "reduced scheme  |  " + ("  ".join(modes) or "no branch"),
        pw - 8.0, 6.6)
    ax.text(pw / 2.0, ph - 6.0 - (title_fs + 2.0), modes_txt, ha="center",
            va="top", fontsize=modes_fs, color=pal["sub"], zorder=8)

    note = str(entry.get("note") or "")
    if NUCLIDE_ORIGIN.get(key):
        # Herkunft/Vorlaeufer/Diagramm stehen als Textblock unter der Seite;
        # im Panel bleibt nur eine ausdrueckliche Warnung zur Linienliste.
        note = str(entry.get("caveat") or "")
    if approx:
        note = (note + "  " if note else "") + \
            "Level scheme approximate (levels taken from the line list)."
    note_lines: List[str] = []
    if note:
        words, cur = note.split(), ""
        for w_ in words:
            if _est_width(cur + " " + w_, SCHEME_PANEL_NOTE_FS) > pw - 12.0:
                note_lines.append(cur)
                cur = w_
            else:
                cur = (cur + " " + w_).strip()
        if cur:
            note_lines.append(cur)
        note_lines = note_lines[:3]
    note_h = PANEL_NOTE_LINE_PT * len(note_lines) + 4.0

    # --- Energie-Skala ---------------------------------------------------
    sub_fs = 6.6
    top_pad = 22.0 + title_fs + sub_fs
    bottom_pad = 22.0 + note_h
    usable = max(60.0, ph - top_pad - bottom_pad)
    # Das Schema belegt nur einen Teil der freien Hoehe: oberhalb bleibt Raum
    # fuer die Beschriftungen der Aeste, das Bild wirkt nicht ueberdehnt.
    n_branch = sum(min(len([b for b in d.get("branches", [])            # type: ignore[union-attr]
                           if float(b[3] or 0.0) >= MIN_INTENSITY_PCT]),
                       int(MAX_BRANCH_ARROWS)) for d in daughters)
    n_levels = sum(len(d.get("levels", [])) for d in daughters)          # type: ignore[union-attr]
    n_col_max = max([len(d.get("levels", [])) for d in daughters] or [1])
    # Viele Aeste: darueber wird eine Liste mit Beschriftungen gesetzt
    # (fuenf Eintraege pro Zeile) - dafur muss oberhalb Platz bleiben.
    table_rows = 0
    if n_branch > 4:
        table_rows = min(3, -(-n_branch // max(1, int(SLOT_COLS_PER_ROW))))
    head_room = (26.0 * table_rows + 14.0) if table_rows else 0.0
    fill = 0.78
    if n_branch > 4 or n_levels > 7:
        fill = 0.64
    if n_branch > 5 or n_levels > 9:
        fill = 0.56
    scheme_h = usable * fill - head_room
    scheme_h = max(scheme_h, min(usable * 0.45, 16.0 * (n_col_max - 1) + 24.0))
    scheme_h = min(scheme_h, usable - head_room)
    scheme_h = max(60.0, scheme_h)
    y_base = bottom_pad + 12.0 + (usable - scheme_h) * 0.30
    scale_of: Dict[int, float] = {}
    for i, d in enumerate(daughters):
        q = float(d.get("q_keV") or 0.0)
        max_e = max([float(l[1]) for l in d.get("levels", [])] or [0.0])
        height_e = max(q, max_e, float(p_level or 0.0), 1.0)
        scale_of[i] = scheme_h / max(1.0, height_e)

    def level_y(di: int, energy: float) -> float:
        return y_base + float(energy) * scale_of[di]

    LW = max(30.0, min(46.0, pw * 0.11))
    n_col = max(1, len(daughters))

    # nicht dargestellte Engine-Linien (schwache Uebergange, Roentgenstrahlung)
    shown = _selected_gammas(entry, is_used)
    # duennes Schema: wenn mehr als vier Uebergange auf engem Raum stehen,
    # bleiben nur die, die viel bringen oder in der Auswertung eine Rolle
    # spielen - sonst kippt das Bild in ein Bundel roter Pfeile
    if len(shown) > 4:
        keep: List[Tuple[float, int, Tuple[object, ...]]] = []
        for di, ix, g in shown:
            e_val = float(g[2] or 0.0)
            inten = float(g[3] or 0.0)
            if inten >= 2.0 or any(abs(e_val - float(u)) <= 1.2 for u in lines_used):
                keep.append((di, ix, g))
        if len(keep) >= 3:
            shown = keep
    covered = [e for e in _entry_lines(entry)
               if any(abs(e - float(g[2] if g[2] is not None else 0.0)) < 1e-9
                      for _di, _ix, g in shown)]
    missing = sorted(e for e in lines_used
                     if not any(abs(e - c) <= 1.5 for c in covered))
    if missing:
        note_lines.append("not shown in this scheme: "
                          + ", ".join(f"{e:g}" for e in missing) + " keV")
        note_h = PANEL_NOTE_LINE_PT * len(note_lines) + 4.0

    hidden: List[str] = []
    for _d in daughters:
        _bs = sorted([b for b in _d.get("branches", [])                     # type: ignore[union-attr]
                      if float(b[3] or 0.0) >= MIN_INTENSITY_PCT],
                     key=lambda b: -float(b[3] or 0.0))
        for _b in _bs[int(MAX_BRANCH_ARROWS):]:
            hidden.append(f"{KIND_LABEL.get(str(_b[1]), str(_b[1]))} "
                          f"{float(_b[3] or 0.0):g} %"
                          + (f" (max {_keV(float(_b[2] or 0.0))} keV)" if _b[2] else ""))
    if hidden:
        note_lines.append("branches not drawn: " + "; ".join(hidden[:6]))
        note_h = PANEL_NOTE_LINE_PT * len(note_lines) + 4.0

    # --- Schienen setzen ---------------------------------------------------
    # Jede Tochterschiene steht in einer eigenen Bahn, und diese Bahn liegt von
    # der Mutter weg nach aussen:
    #   Schiene | Energie- und Spin-Angaben | Gamma-Pfeile | Label-Spalte
    # Ein Tochternuklid: Mutter links, Tochterschiene rechts davon, dann deren
    # Gamma-Pfeile, ganz aussen die Namen dieser Uebergange. Zwei oder mehr
    # Tochternuklide: Mutter in der Mitte, die Töchter links und rechts, jeweils
    # gespiegelt. Jedes Schema liest sich damit von links nach rechts:
    # Mutter-Niveau - Tochter-Niveau - Uebergang - Beschriftung des Uebergangs.
    def _gammas_of(di: int) -> int:
        return sum(1 for _d, _i, _g in shown if _d == di)

    def _text_room(di: int) -> float:
        """Breite, die Energie- und Spin-Angaben dieser Tochterschiene brauchen."""
        room = 24.0
        for lev in daughters[di].get("levels", []):                 # type: ignore[union-attr]
            _lid, energy, spin = (list(lev) + [None] * 5)[:3]
            if not energy:
                continue
            e_val = float(energy)
            need = _est_width(_keV(e_val), 7.4) + (16.0 if is_used(e_val) else 6.0)
            if spin:
                need += _est_width(str(spin), 6.8) + 12.0
            room = max(room, need)
        return room

    parent_y = max(level_y(i, float(d.get("q_keV") or 0.0))
                   for i, d in enumerate(daughters))
    if p_level:
        parent_y = max(parent_y, level_y(0, float(p_level)))
    parent_y = min(parent_y, ph - top_pad)

    centered = n_col >= 2          # Mutter mittig: Name ueber der Mutterschiene
    col_side: Dict[int, int] = {}
    col_room: Dict[int, float] = {}
    col_arrows: Dict[int, Dict[int, float]] = {}
    col_band: Dict[int, Tuple[float, float]] = {}
    x_cols: List[float] = []

    n_left = (n_col // 2) if centered else 0
    left_cols = list(range(n_left))                # aeusserste Tochter links
    right_cols = list(range(n_left, n_col))        # innen, von der Mutter nach rechts
    for di in range(n_col):
        col_side[di] = -1 if di < n_left else 1
        col_room[di] = _text_room(di)
    arrow_room = {di: (12.0 + SCHEME_ARROW_STEP * max(0, _gammas_of(di) - 1))
                  for di in range(n_col)}

    def _band_room(di: int) -> float:
        """Breite, die die Gamma-Beschriftungen dieser Schiene brauchen."""
        texts = [f"{_keV(float(g[2] or 0.0))} keV \u03b3  {_pct(g[3])}"
                 for _d, _i, g in shown if _d == di]
        if not texts:
            return 0.0
        return max(float(SCHEME_CENTER_BAND_MIN),
                   min(float(SCHEME_CENTER_BAND_MAX),
                       max(_est_width(t, 7.0, True) + 14.0 for t in texts)))

    def _arrow_order(di: int) -> List[int]:
        """Reihenfolge der Gamma-Pfeile: der oberste Uebergang ganz innen.
        So stehen die Pfeile in derselben Folge wie ihre Beschriftungen und die
        Fuhrungsstriche kreuzen nicht (Ag110, Bi214)."""
        energy_of = {str(l[0]): float(l[1]) for l in (daughters[di].get("levels") or [])}
        items: List[Tuple[float, int]] = []
        for _dd, gi, g in shown:
            if _dd != di:
                continue
            src_id = str(g[0])
            top = float(p_level or 0.0) if src_id == "P" else energy_of.get(src_id, 0.0)
            items.append((-top, int(gi)))
        items.sort()
        return [gi for _top, gi in items]

    band_room = {di: _band_room(di) for di in range(n_col)}
    fixed = (SCHEME_CENTER_RESERVE + LW * (n_col + 1)
             + sum(col_room[d] + arrow_room[d] + band_room[d] + 14.0
                   for d in range(n_col)))
    n_gaps = n_col
    gap_min = SCHEME_CENTER_GAP_MIN if centered else SCHEME_SINGLE_GAP_MIN
    gap_max = SCHEME_CENTER_GAP_MAX if centered else SCHEME_SINGLE_GAP_MAX

    def _rails(gap: float, start: float) -> Tuple[Dict[int, float], float, float]:
        """Schienenmitten, rechte Kante des Blocks und Mitte der Mutter."""
        xs: Dict[int, float] = {}
        x = start
        for di in left_cols:                 # von aussen nach innen
            x += (band_room[di] + 8.0 + arrow_room[di] + 6.0
                  + col_room[di] + 6.0)
            xs[di] = x + LW / 2.0
            x += LW / 2.0 + gap
        x_par = x + LW / 2.0                 # die Mutterschiene
        x = x_par + LW / 2.0 + gap
        for di in right_cols:                # von innen nach aussen
            xs[di] = x + LW / 2.0
            x += (LW / 2.0 + 6.0 + col_room[di] + 6.0
                  + arrow_room[di] + 8.0 + band_room[di])
        return xs, float(x), float(x_par)

    gap = max(gap_min, min(gap_max, (pw - fixed) / max(1, n_gaps + 1)))
    for _ in range(40):
        if fixed + gap * n_gaps <= pw - 8.0:
            break
        wide = max(band_room, key=lambda d: band_room[d])
        if band_room[wide] > SCHEME_CENTER_BAND_MIN + 8.0:
            band_room[wide] -= 8.0
        elif gap > gap_min:
            gap -= 4.0
        else:
            break
    # Der Block wird so weit nach rechts geschoben, dass die Mutter ihre
    # Zielposition bekommt (zwei Toechter: Seitenmitte, einer: linke Drittel).
    _xs, _x_end0, _x_par0 = _rails(gap, SCHEME_CENTER_RESERVE)
    free_space = max(0.0, pw - 4.0 - _x_end0)
    target_par = pw * (0.5 if centered else SCHEME_SINGLE_MOTHER_FRAC)
    start = SCHEME_CENTER_RESERVE + max(0.0, min(free_space, target_par - _x_par0))
    x_cols_map, _x_end, x_parent = _rails(gap, start)
    x_cols = [x_cols_map[di] for di in range(n_col)]
    for di in range(n_col):
        order = _arrow_order(di)
        if col_side[di] > 0:
            base = x_cols[di] + LW / 2.0 + 14.0 + col_room[di]
            col_arrows[di] = {gi: base + SCHEME_ARROW_STEP * rank
                              for rank, gi in enumerate(order)}
            edge = (max(col_arrows[di].values()) + 8.0) if order else x_cols[di]
            col_band[di] = (edge, pw - 2.0)
        else:
            base = x_cols[di] - LW / 2.0 - 14.0 - col_room[di]
            col_arrows[di] = {gi: base - SCHEME_ARROW_STEP * rank
                              for rank, gi in enumerate(order)}
            edge = (min(col_arrows[di].values()) - 8.0) if order else x_cols[di]
            col_band[di] = (SCHEME_CENTER_RESERVE, edge)

    stats: Dict[str, object] = {"levels": 0, "gammas": 0, "used": 0,
                                "approx": approx}
    label_rects: List[Tuple[float, float, float, float]] = []

    # --- Niveau-Linien ---------------------------------------------------
    pos: Dict[Tuple[int, str], Tuple[float, float]] = {}
    for di, d in enumerate(daughters):
        levels = sorted(d.get("levels", []), key=lambda l: float(l[1]))  # type: ignore[arg-type]
        ys: List[float] = []
        for lev in levels:
            ys.append(level_y(di, float(lev[1])))
        # Namensschilder nur dort, wo sie ein echtes Nuclid benennen:
        # Grundzustand, stabiler Level, Level mit Isomer-Kennung "m" - oder ein
        # Level mit Halbwertszeit, wenn dieser Niveausatz gar keinen
        # Grundzustand zeigt. Die Levelnummern der Datenquellen (4, 5, 140 ...)
        # sind BIPM-Levelnummern, keine Isomer-Kennungen: angehaengt entstehen
        # Nuclidnamen, die es nicht gibt (92Th2314, 92Th2315, 43Tc99140).
        name_lbl = str(d.get("name") or "")
        has_ground = any(str(lv[0]) == "g" for lv in levels)
        will_label: List[bool] = []
        info_of: List[str] = []
        seen_half: set = set()
        for lev in levels:
            lid, _e, _s, half, stable = (list(lev) + [None] * 5)[:5]
            lid = str(lid)
            info = "stable" if stable else str(half or "")
            if info and info in seen_half:
                info = ""          # Halbwertszeit pro Panel nur einmal
            elif info:
                seen_half.add(info)
            info_of.append(info)
            will_label.append(bool(stable) or lid in ("g", "m")
                              or (bool(info) and not has_ground))
        # Mindestabstand, damit sich Beschriftungen nicht beruehren. Schilder
        # (Name oberhalb, Halbwertszeit unterhalb der Niveaulinie) brauchen
        # deutlich mehr Platz als zwei nackte Niveaulinien.
        for i in range(1, len(ys)):
            gap = 22.0 if (will_label[i] or will_label[i - 1]) else 16.0
            ys[i] = max(ys[i], ys[i - 1] + gap)
        cap = ph - top_pad - 2.0
        overflow = ys[-1] - cap if ys else 0.0
        if overflow > 0:
            ys = [y - overflow for y in ys]
        for li, (lev, y) in enumerate(zip(levels, ys)):
            lid, energy, spin, half, stable = (
                list(lev) + [None] * 5)[:5]
            x = x_cols[di]
            ax.add_line(Line2D([x - LW / 2.0, x + LW / 2.0], [y, y],
                               color=pal["level"] if not approx else pal["level_approx"],
                               linewidth=1.8, solid_capstyle="butt", zorder=5))
            pos[(di, str(lid))] = (x, float(y))
            label_rects.append((x - LW / 2.0, y - 2.5, x + LW / 2.0 + 2.0, y + 2.5))
            stats["levels"] = int(stats["levels"]) + 1
            name_lbl = str(d.get("name") or "")
            side_out = col_side.get(di, 1)      # +1: alles nach rechts, -1: nach links
            if will_label[li]:
                nm, nm_fs = _fit_text(f"{_sub_z(d.get('z'))}{name_lbl}"
                                      + ("m" if str(lid) == "m" else ""),
                                      LW + 26.0, 8.4, min_fs=6.0, bold=True)
                ax.text(x - LW / 2.0 if side_out > 0 else x + LW / 2.0, y + 4.2, nm,
                        ha="left" if side_out > 0 else "right", va="bottom",
                        fontsize=nm_fs, fontweight="bold", color=pal["text"],
                        zorder=7)
            info = info_of[li]
            if info:
                it_, if_ = _fit_text(info, LW + 20.0, 6.6, min_fs=5.0)
                ax.text(x - LW / 2.0 if side_out > 0 else x + LW / 2.0, y - 3.4, it_,
                        ha="left" if side_out > 0 else "right", va="top",
                        fontsize=if_, color=pal["sub_text"], zorder=7)
            if energy:
                e_txt = _keV(float(energy))
                used = is_used(float(energy))
                kw: Dict[str, object] = {}
                if used:
                    stats["used"] = int(stats["used"]) + 1
                    kw["bbox"] = dict(boxstyle="round,pad=0.32",
                                      facecolor=pal["fit_fill"],
                                      edgecolor=pal["fit_edge"], linewidth=0.9)
                w_box = _est_width(e_txt, 7.4) + (16.0 if used else 6.0)
                if side_out > 0:
                    ax.text(x + LW / 2.0 + 4.0, y, e_txt, ha="left", va="center",
                            fontsize=7.4,
                            color=pal["fit_text"] if used else pal["energy_text"],
                            zorder=7, **kw)
                    label_rects.append((x + LW / 2.0 + 2.0, y - 6.0,
                                        x + LW / 2.0 + 4.0 + w_box, y + 6.0))
                else:
                    ax.text(x - LW / 2.0 - 4.0, y, e_txt, ha="right", va="center",
                            fontsize=7.4,
                            color=pal["fit_text"] if used else pal["energy_text"],
                            zorder=7, **kw)
                    label_rects.append((x - LW / 2.0 - 4.0 - w_box, y - 6.0,
                                        x - LW / 2.0 - 2.0, y + 6.0))
            if spin:
                spare = 4.0
                if energy:
                    spare += _est_width(_keV(float(energy)), 7.4) + 10.0
                    if is_used(float(energy)):
                        spare += 14.0
                if side_out > 0:
                    ax.text(x + LW / 2.0 + spare + 4.0, y, str(spin), ha="left",
                            va="center", fontsize=6.8, color=pal["spin_text"],
                            zorder=7)
                else:
                    ax.text(x - LW / 2.0 - spare - 4.0, y, str(spin), ha="right",
                            va="center", fontsize=6.8, color=pal["spin_text"],
                            zorder=7)

    # --- Mutter-Linie ----------------------------------------------------
    ax.add_line(Line2D([x_parent - LW / 2.0, x_parent + LW / 2.0],
                       [parent_y, parent_y], color=pal["level"],
                       linewidth=2.2, solid_capstyle="butt", zorder=6))
    nm, nm_fs = _fit_text(f"{_sub_z(p_z)}{p_name}", LW + 34.0, 9.4,
                          min_fs=6.4, bold=True)
    # mittige Mutter: Name und Halbwertszeit ueber/unter der Mutterschiene
    par_ha = "left" if not centered else "center"
    par_dx = -LW / 2.0 if not centered else 0.0
    ax.text(x_parent + par_dx, parent_y + 4.6, nm, ha=par_ha, va="bottom",
            fontsize=nm_fs, fontweight="bold", color=pal["text"], zorder=8)
    hp, hf = _fit_text(str(p_half), LW + 30.0, 7.0, min_fs=5.2)
    ax.text(x_parent + par_dx, parent_y - 3.8, hp, ha=par_ha, va="top",
            fontsize=hf, color=pal["sub_text"], zorder=8)
    if p_spin:
        ax.text(x_parent + LW / 2.0 + 3.0, parent_y + 6.0, str(p_spin), ha="left",
                va="bottom", fontsize=7.0, color=pal["spin_text"], zorder=8)

    return {"ax": ax, "pos": pos, "parent": (x_parent, parent_y, LW),
            "label_rects": label_rects, "engine_line_list": lines_used,
            "shown_gammas": shown,
            "page_bg": "#000000" if dark else "#ffffff",
            "pal": pal, "entry": entry, "stats": stats, "is_used": is_used,
            "pw": pw, "ph": ph, "note_lines": note_lines,
            "bottom_pad": bottom_pad, "LW": LW, "n_col": n_col,
            "centered": centered, "col_side": col_side, "col_x": x_cols,
            "col_arrows": col_arrows, "col_band": col_band,
            "col_room": col_room}


# ---------------------------------------------------------------------------
# Pfeile (Zerfallszweige und Gamma-Uebergange)
# ---------------------------------------------------------------------------

def _arrow(ax: object, x1: float, y1: float, x2: float, y2: float,
           color: str, lw: float, style: object, head_len: float,
           head_wid: float, zorder: int = 6) -> None:
    """Pfeil = Schaft + gefuellter Dreieckkopf (wie chain_schemes.py)."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Polygon

    dx, dy = x2 - x1, y2 - y1
    run = max(1e-6, (dx * dx + dy * dy) ** 0.5)
    hl = max(3.2, min(float(head_len), run * 0.7))
    hw = max(3.0, min(float(head_wid), hl * 1.25))
    ux, uy = dx / run, dy / run
    keep = max(0.6, run - hl + 0.9)
    ax.add_line(Line2D([x1, x1 + ux * keep], [y1, y1 + uy * keep],
                       color=color, linewidth=float(lw), linestyle=style,
                       solid_capstyle="round", zorder=int(zorder)))
    bx, by = x2 - ux * hl, y2 - uy * hl
    nx_, ny_ = -uy, ux
    ax.add_patch(Polygon([(x2, y2),
                          (bx + nx_ * hw / 2.0, by + ny_ * hw / 2.0),
                          (bx - nx_ * hw / 2.0, by - ny_ * hw / 2.0)],
                         closed=True, facecolor=color, edgecolor=color,
                         linewidth=0.8, joinstyle="round", zorder=int(zorder) + 1))


def _selected_gammas(entry: Dict[str, object],
                     is_used: Optional[object] = None
                     ) -> List[Tuple[int, int, Tuple[object, ...]]]:
    """Staerksten Gamma-Uebergalle eines Nuklids (Kappe MAX_GAMMA_ARROWS).

    Uebergaelle, deren Linie von der Auswertung genutzt wird (goldene Marke im
    Spektrum), stehen vorn: sonst faellt zum Beispiel die 411,1-keV-Linie von
    Eu152 / Gd152 (2,29 %) unter den Kappe, obwohl sie im Spektrum markiert
    wird und im Schema zu sehen sein soll.

    Gibt (Tochterspalte, Nummer innerhalb der Spalte, Uebergang) zurueck - die
    Nummer steuert, wie weit links der senkrechte Pfeil steht."""
    pool: List[Tuple[int, float, int, Tuple[object, ...]]] = []
    for di, d in enumerate(entry.get("daughters", [])):   # type: ignore[union-attr]
        for g in d.get("gammas", []):                     # type: ignore[union-attr]
            try:
                inten = float(g[3] or 0.0)
            except (TypeError, ValueError):
                inten = 0.0
            if inten >= MIN_INTENSITY_PCT:
                used = 0
                try:
                    used = 1 if (is_used is not None and is_used(float(g[2]))) else 0
                except (TypeError, ValueError):
                    used = 0
                pool.append((used, inten, di, tuple(g)))
    pool.sort(key=lambda t: (-t[0], -t[1]))
    n_used = sum(1 for t in pool if t[0])
    cap = int(MAX_GAMMA_ARROWS)
    if n_used > cap:
        cap = min(int(MAX_GAMMA_ARROWS_USED), n_used)
    chosen = pool[:cap]
    per_col: Dict[int, int] = {}
    out: List[Tuple[int, int, Tuple[object, ...]]] = []
    for _used, _inten, di, g in chosen:
        idx = per_col.get(di, 0)
        per_col[di] = idx + 1
        out.append((di, idx, g))
    return out


def n_branches(panel: Dict[str, object]) -> int:
    """Zahl der tatsächlich gezeichneten Zerfallszweige dieses Panels."""
    entry = panel["entry"]
    total = 0
    for d in entry.get("daughters", []):                      # type: ignore[union-attr]
        n = sum(1 for b in d.get("branches", [])              # type: ignore[union-attr]
                if float(b[3] or 0.0) >= MIN_INTENSITY_PCT)
        total += min(n, int(MAX_BRANCH_ARROWS))
    return int(total)


def _draw_transitions(panel: Dict[str, object]) -> None:
    from matplotlib.lines import Line2D

    ax = panel["ax"]
    pal: Dict[str, str] = panel["pal"]            # type: ignore[assignment]
    entry: Dict[str, object] = panel["entry"]      # type: ignore[assignment]
    pos = panel["pos"]                             # type: ignore[dict-item]
    px, py, LWp = panel["parent"]                  # type: ignore[misc]
    LW = float(panel["LW"])
    pw = float(panel["pw"])
    ph = float(panel["ph"])
    is_used = panel["is_used"]                     # type: ignore[assignment]
    stats = panel["stats"]
    page_bg = str(panel.get("page_bg") or "#ffffff")

    # Hindernisse fuer Beschriftungen: hart = Niveau-Linien und deren
    # Beschriftungen (nie ueberdecken), weich = Pfeilschaefte (ueberdecken
    # erlaubt, weil die Beschriftung einen Hintergrundkasten bekommt).
    hard: List[Tuple[float, float, float, float]] = list(panel.get("label_rects", []))
    soft: List[Tuple[float, float, float, float]] = []

    def obstacle(x1: float, y1: float, x2: float, y2: float,
                 pad: float = 5.0, step: float = 9.0) -> None:
        run = max(1e-6, ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5)
        n = max(1, int(run / step))
        for i in range(n + 1):
            t = i / n
            x = x1 + (x2 - x1) * t
            y = y1 + (y2 - y1) * t
            soft.append((x - pad, y - pad * 0.6, x + pad, y + pad * 0.6))

    def hits_against(l1: float, b1: float, l2: float, b2: float,
                     boxes: Sequence[Tuple[float, float, float, float]]) -> int:
        """Kaelche (l1,b1,l2,b2) gegen hindernisse (x1,y1,x2,y2) pruefen."""
        n = 0
        for (ax1, ay1, ax2, ay2) in boxes:
            if l1 <= ax2 and l2 >= ax1 and b1 <= ay2 and b2 >= ay1:
                n += 1
        return n

    # Der Schriftzug des Mutternuklids an der Mutterschiene bleibt frei.
    centered = bool(panel.get("centered"))
    col_side: Dict[int, int] = dict(panel.get("col_side") or {})   # type: ignore[assignment]
    col_arrows: Dict[int, Dict[int, float]] = dict(panel.get("col_arrows") or {})
    col_band: Dict[int, Tuple[float, float]] = dict(panel.get("col_band") or {})
    if centered:
        hard.append((px - 96.0, py - 12.0, px + 96.0, py + 12.0))
    else:
        hard.append((px - LWp / 2.0 - 58.0, py - 11.0, px + 88.0, py + 11.0))

    kind_color = {"beta": pal["beta_arrow"], "beta+": pal["beta_plus_arrow"],
                  "ec": pal["ec_arrow"], "ec_beta": pal["ec_arrow"],
                  "alpha": pal["alpha_arrow"], "it": pal["it_arrow"]}

    # (Prioritaet, Anker auf dem Pfeil, Text, Farbe, Gold?, Seitenvorzug)
    # Prioritaet >= 60 = Zerfallszweig, darunter = Gamma-Uebergang.
    branch_todo: List[Tuple[float, float, float, str, str, bool, int]] = []
    gamma_todo: List[Tuple[float, float, float, str, str, bool, int]] = []

    # --- 1) Zerfallszweige (Mutter -> Niveau der Tochter) ---------------
    for di, d in enumerate(entry.get("daughters", [])):   # type: ignore[union-attr]
        branches = [b for b in d.get("branches", [])      # type: ignore[union-attr]
                    if float(b[3] or 0.0) >= MIN_INTENSITY_PCT]
        branches.sort(key=lambda b: -float(b[3] or 0.0))
        if len(branches) > int(MAX_BRANCH_ARROWS):        # schwachste Aeste raus
            branches = branches[:int(MAX_BRANCH_ARROWS)]
            branches.sort(key=lambda b: -float(b[2] or 0.0))   # wieder nach Energie
        n = max(1, len(branches))
        side = int(col_side.get(di, 1))     # +1: Tochter rechts, -1: Tochter links
        ends: List[float] = []
        pending: List[tuple] = []
        for bi, (lid, kind, e_max, inten) in enumerate(branches):
            where = pos.get((di, str(lid)))
            if where is None:
                continue
            lx, ly = where
            sy = py
            ex = lx - LW / 2.0 - 2.0 if side > 0 else lx + LW / 2.0 + 2.0
            ey = ly
            ends.append(ex)
            pending.append((di, bi, lid, kind, e_max, inten, ex, ey))
        # Gemeinsamer Startpunkt aller Zweige: das der Tochter zugewandte Ende
        # der Mutterlinie. Von dort fallen die Pfeile ab und ueberdecken nicht
        # mehr die Energie-/Spinangaben und die Halbwertszeit unter der Schiene.
        sx = px + (LWp / 2.0 + 1.5) if side > 0 else px - (LWp / 2.0 + 1.5)
        if ends:
            sx = min(sx, min(ends) - 6.0) if side > 0 else max(sx, max(ends) + 6.0)
        for (di, bi, lid, kind, e_max, inten, ex, ey) in pending:
            glyph = KIND_LABEL.get(str(kind), str(kind))
            color = kind_color.get(str(kind), pal["beta_arrow"])
            style = (0, (4.5, 3.0)) if str(kind) == "ec" else "solid"
            _arrow(ax, sx, sy, ex, ey, color, 1.7, style, 8.4, 7.2)
            obstacle(sx, sy, ex, ey)
            # kurz halten: Art + Intensitaet + Max-Energie (keV); der Pfeil
            # selbst zeigt schon die Richtung, die Farbe die Zerfallsart.
            if e_max and inten:
                label = f"{glyph} {_pct(inten)} \u00b7 max {_keV(float(e_max))}"
            elif e_max:
                label = f"{glyph} \u00b7 max {_keV(float(e_max))}"
            else:
                label = f"{glyph} {_pct(inten)}"
            t_anchor = 0.66 + 0.06 * bi          # weiter aussen: dort, wo die
            t_anchor = min(t_anchor, 0.84)       # Niveaus getrennt liegen
            branch_todo.append((60.0 + float(inten or 0.0),
                                sx + (ex - sx) * t_anchor,
                                sy + (ey - sy) * t_anchor, label, color, False, -1))

    # --- 2) Gamma-Uebergange (senkrechte rote Pfeile) -------------------
    # Geometrie jedes Pfeils (x -> oberes und unteres Ende): die Beschriftungen
    # brauchen sie, um ihren Kasten in derselben Reihenfolge wie die Uebergange
    # zu stapeln und den Strich auf den Schaft enden zu lassen.
    arrow_geom: Dict[float, Tuple[float, float]] = {}
    arrow_of_x: Dict[float, int] = {}
    for di, gi, (src, dst, e_val, inten) in panel["shown_gammas"]:
        d = entry.get("daughters", [])[di]                          # type: ignore[index]
        lvl_energy = {str(l[0]): float(l[1]) for l in d.get("levels", [])}
        if str(src) == "P":
            x_src, y_from = px, py
        else:
            fr = pos.get((di, str(src)))
            if fr is None:
                continue
            x_src, y_from = fr
        to = pos.get((di, str(dst)))
        if to is None:
            continue
        x_to, y_to = to
        energy = float(e_val) if e_val is not None else (
            lvl_energy.get(str(src), 0.0) - lvl_energy.get(str(dst), 0.0))
        if energy <= 0.5 or y_from - y_to < 12.0:
            continue
        xs_col = col_arrows.get(int(di)) or {}
        if xs_col:
            outer = max(xs_col.values()) if int(col_side.get(di, 1)) > 0 else min(xs_col.values())
            ax_x = float(xs_col.get(int(gi), outer))
        else:
            ax_x = x_src + LW / 2.0 + 8.0 + 13.0 * di + SCHEME_ARROW_STEP * int(gi)
        arrow_of_x[float(ax_x)] = int(di)
        _arrow(ax, ax_x, y_from, ax_x, y_to + 1.2, pal["gamma_arrow"],
               1.7, "solid", 8.6, 7.0)
        obstacle(ax_x, y_from, ax_x, y_to)
        stats["gammas"] = int(stats["gammas"]) + 1
        used = bool(is_used(energy))
        if used:
            stats["used"] = int(stats["used"]) + 1
        arrow_geom[float(ax_x)] = (float(y_from), float(y_to))
        gamma_todo.append((float(inten or 0.0), ax_x, (y_from + y_to) / 2.0,
                           f"{_keV(energy)} keV \u03b3  {_pct(inten)}",
                           pal["gamma_arrow"], used, -1))

    # --- 3) Beschriftungen: wagerecht, mit kurzem Strich zum Pfeil ------
    def draw_at(xa: float, ya: float, txt: str, fs: float, color: str,
                used: bool, cx: float, cy: float, leader: bool = True) -> None:
        """Label wagerecht bei (cx, cy), Fuhrungsstrich zum Anker (xa, ya)."""
        w = _est_width(txt, fs, True) + 12.0
        h = fs + 9.0
        l1, l2 = cx - w / 2.0, cx + w / 2.0
        b1, b2 = cy - h / 2.0, cy + h / 2.0
        hard.append((l1, b1, l2, b2))
        if l2 <= xa:
            ex_, ey_ = l2, min(max(ya, b1 + 2.0), b2 - 2.0)
        elif l1 >= xa:
            ex_, ey_ = l1, min(max(ya, b1 + 2.0), b2 - 2.0)
        else:
            ex_, ey_ = cx, (b2 if cy > ya else b1)
        if leader and abs(ex_ - xa) + abs(ey_ - ya) > 6.0:
            ax.add_line(Line2D([xa, ex_], [ya, ey_], color=color,
                               linewidth=0.8, alpha=0.85, zorder=8))
        kw: Dict[str, object] = dict(boxstyle="round,pad=0.30",
                                     facecolor=pal["fit_fill"] if used else page_bg,
                                     edgecolor=pal["fit_edge"] if used else "none",
                                     linewidth=1.0)
        ax.text(cx, cy, txt, ha="center", va="center", fontsize=fs,
                fontweight="bold" if used else "normal",
                color=pal["fit_text"] if used else color, zorder=9, bbox=kw)

    def near_arrow(xa: float, ya: float, text: str, color: str, used: bool,
                   prefer: int, max_w: float = 0.32) -> None:
        """Label direkt neben dem Pfeil - seitlich und/oder hoeher versetzt."""
        txt, fs = _fit_text(text, max_w * pw, 7.4, min_fs=5.2, bold=used)
        w = _est_width(txt, fs, True) + 12.0
        h = fs + 9.0
        best: Optional[Tuple[float, float, float]] = None
        sides = [(-1.0, 0.0), (1.0, 60.0)] if prefer < 0 else [(1.0, 0.0), (-1.0, 60.0)]
        for sgn, side_pen in sides:
            for o in (10.0, 26.0, 44.0, 64.0, 86.0, 110.0, 136.0, 164.0,
                      192.0, 220.0):
                for dy in (0.0, 11.0, -11.0, 22.0, -22.0, 33.0, -33.0, 44.0,
                           -44.0, 56.0, -56.0, 70.0, -70.0, 84.0, -84.0,
                           98.0, -98.0, 112.0, -112.0):
                    cx, cy = xa + sgn * (o + w / 2.0), ya + dy
                    l1, b1 = cx - w / 2.0 - 3.0, cy - h / 2.0 - 2.0
                    l2, b2 = cx + w / 2.0 + 3.0, cy + h / 2.0 + 2.0
                    if l1 < 26.0 or l2 > pw - 4.0 or b1 < 24.0 or b2 > ph - 34.0:
                        continue
                    score = (hits_against(l1, b1, l2, b2, hard) * 1200.0
                             + hits_against(l1, b1, l2, b2, soft) * 1.0
                             + o * 0.22 + abs(dy) * 0.9 + side_pen)
                    if best is None or score < best[0]:
                        best = (score, cx, cy)
        if best is None:
            return
        draw_at(xa, ya, txt, fs, color, used, best[1], best[2])

    def slot_columns(w_max: float, first: float, last: float) -> List[float]:
        """Spaltenmitten mit genug Abstand, dass keine Kaelche stossen."""
        step = w_max + 22.0
        cols: List[float] = []
        x = first
        while x + w_max / 2.0 <= last and len(cols) < 6:
            cols.append(x)
            x += step
        return cols


    def slot_rows(y_top: float, y_bottom: float, need: int) -> List[float]:
        """Zeilenmitten von oben nach unten, 22 pt = ein Label pro Zeile."""
        rows: List[float] = []
        y = y_top
        while y >= y_bottom and len(rows) < int(need):
            rows.append(y)
            y -= 22.0
        return rows


    def in_slots(items: List[Tuple[float, float, float, str, str, bool, int]],
                 cols: List[float], rows: List[float], max_w: float) -> None:
        """Beschriftungen in einer Liste (Spalten/Zeilen) - nie ueberlappend,
        jeder Eintrag mit kurzem Strich zu seinem Pfeil."""
        row_used = [0] * len(rows)
        for _p, xa, ya, text, color, used, _pr in sorted(items, key=lambda t: -t[0]):
            txt, fs = _fit_text(text, max_w * pw, 7.0, min_fs=5.0, bold=used)
            w = _est_width(txt, fs, True) + 12.0
            h = fs + 9.0
            best: Optional[Tuple[float, float, float, int]] = None
            for ri, ry in enumerate(rows):
                for cx in cols:
                    l1, b1 = cx - w / 2.0 - 3.0, ry - h / 2.0 - 2.0
                    l2, b2 = cx + w / 2.0 + 3.0, ry + h / 2.0 + 2.0
                    if l1 < 26.0 or l2 > pw - 4.0 or b1 < 24.0 or b2 > ph - 34.0:
                        continue
                    block = hits_against(l1, b1, l2, b2, hard)
                    score = (block * 4000.0
                             + hits_against(l1, b1, l2, b2, soft) * 1.0
                             + (cx - xa) ** 2 / 900.0 + abs(ry - ya) * 0.6
                             + row_used[ri] * 30.0)      # Zeilen gleich fuellen
                    if best is None or score < best[0]:
                        best = (score, cx, ry, ri)
            if best is None:
                near_arrow(xa, ya, text, color, used, -1, max_w)
            else:
                row_used[best[3]] += 1
                draw_at(xa, ya, txt, fs, color, used, best[1], best[2])

    def gamma_column(items: List[Tuple[float, float, float, str, str, bool, int]],
                     band_lo: float, band_hi: float, side: int) -> None:
        """Gamma-Labels einer Tochterschiene, in dessen eigener Label-Spalte.

        Die Kasten stehen in derselben Reihenfolge wie die Uebergange (oberste
        Herkunftslinie zuerst), mit garantiertem Zeilenabstand - keiner steht
        auf einem anderen (Pb214: 53.23 auf 295.22). Der Fuehrungsstrich ends
        auf dem Schaft seines eigenen Pfeils, er fehlt nie (Bi214: 1238.1).
        side = +1: Spalte aussen rechts, side = -1: Spalte aussen links.
        """
        band_w = band_hi - band_lo
        if not items or band_w < 34.0:
            for it in items:
                near_arrow(float(it[1]), float(it[2]), it[3], it[4], it[5], side)
            return

        def geo(it: Tuple) -> Tuple[float, float]:
            return arrow_geom.get(float(it[1])) or (float(it[2]), float(it[2]))

        ordered = sorted(items, key=lambda t: -geo(t)[0])
        y_floor_c = max(26.0, float(panel.get("bottom_pad") or 26.0) + 10.0)
        y_top_c = ph - 38.0

        # Schriftgroesse so gross wie moeglich, aber die Stapelhoehe muss
        # zwischen den Pfeilen (bzw. ueber ihnen) unterkommen.
        packed: List[Tuple[str, float]] = []
        w_max = h_max = step = 0.0
        fs = 7.2
        while True:
            packed = [(tx, max(4.8, f2)) for tx, f2 in
                      (_fit_text(it[3], band_w - 14.0, fs, min_fs=4.8, bold=it[5])
                       for it in ordered)]
            w_max = max(_est_width(tx, f2, True) + 13.0 for tx, f2 in packed)
            h_max = max(f2 for _tx, f2 in packed) + 10.0
            step = h_max + 3.0
            if fs <= 4.8 or step * (len(ordered) - 1) <= (y_top_c - y_floor_c - h_max):
                break
            fs -= 0.2

        n = len(ordered)
        top_y = max(geo(it)[0] for it in ordered)
        y_hi = min(top_y + 2.0, y_top_c - h_max / 2.0)
        rows = [y_hi - step * k for k in range(n)]
        if rows[-1] - h_max / 2.0 < y_floor_c:
            shift = (y_floor_c + h_max / 2.0) - rows[-1]
            rows = [r + shift for r in rows]
        if rows[0] + h_max / 2.0 > y_top_c:      # zu wenig Platz: enger stapeln
            tight = (y_top_c - y_floor_c - h_max) / max(1, n - 1)
            rows = [(y_top_c - h_max / 2.0) - max(h_max, tight) * k for k in range(n)]

        # Spaltenmitte: aussenbuendig an der Label-Spalte dieser Schiene.
        col_x = (band_lo + w_max / 2.0) if side > 0 else (band_hi - w_max / 2.0)
        drift = (0.0, 14.0, 30.0, -14.0, -30.0, 48.0, 68.0) if side > 0 else \
                (0.0, -14.0, -30.0, 14.0, 30.0, -48.0, -68.0)

        for k, it in enumerate(ordered):
            txt, fs_k = packed[k]
            w = _est_width(txt, fs_k, True) + 13.0
            h = fs_k + 10.0
            ax_x = float(it[1])
            a_top, a_bot = geo(it)
            best: Optional[Tuple[float, float, float]] = None
            for dx in drift:
                cx = col_x + dx
                if cx - w / 2.0 < band_lo - 2.0 or cx + w / 2.0 > band_hi + 2.0:
                    continue
                for dy in (0.0, 8.0, -8.0, 17.0, -17.0, 28.0, -28.0):
                    cy = rows[k] + dy
                    if cy - h / 2.0 < y_floor_c or cy + h / 2.0 > y_top_c:
                        continue
                    l1, b1 = cx - w / 2.0 - 3.0, cy - h / 2.0 - 2.0
                    l2, b2 = cx + w / 2.0 + 3.0, cy + h / 2.0 + 2.0
                    score = (hits_against(l1, b1, l2, b2, hard) * 4000.0
                             + hits_against(l1, b1, l2, b2, soft) * 1.0
                             + abs(dx) * 1.4 + abs(dy) * 1.6)
                    if best is None or score < best[0]:
                        best = (score, cx, cy)
            if best is None:
                near_arrow(ax_x, it[2], it[3], it[4], it[5], side, (band_w + 14.0) / pw)
                continue
            _score, cx, cy = best
            # Zielpunkt auf dem Schaft: der Strich laeuft fast wagerecht von
            # seinem Kasten zu genau diesem Pfeil.
            ty = min(max(cy, a_bot + 1.5), a_top - 1.5)
            draw_at(ax_x, ty, txt, fs_k, it[4], it[5], cx, cy)

    branch_items = list(branch_todo)
    gamma_items = list(gamma_todo)

    # Gamma-Labels zuerst: sie hoeren fest zu einem Pfeil und brauchen dafuer
    # ihre eigene Spalte. Die Ast-Labels kommen danach - die haben Freiheit und
    # weichen den Kasten aus, die schon gesetzt sind.
    if len(gamma_items) > 1:
        by_col: Dict[int, List[Tuple[float, float, float, str, str, bool, int]]] = {}
        for it in gamma_items:
            by_col.setdefault(int(arrow_of_x.get(float(it[1]), -1)), []).append(it)
        # jede Tochterschiene beschriftet ihre eigenen Pfeile, aussen
        for di, items in sorted(by_col.items()):
            lo, hi = col_band.get(int(di), (26.0, pw - 4.0))
            gamma_column(items, float(lo), float(hi), int(col_side.get(di, 1)))
    else:
        for _p, xa, ya, text, color, used, prefer in sorted(gamma_items,
                                                             key=lambda t: -t[0]):
            near_arrow(xa, ya, text, color, used, prefer)

    # Viele Aeste -> Liste oberhalb des Diagramms; sonst direkt am Pfeil.
    if len(branch_items) > 4:
        w_hi = max(_est_width(_fit_text(t[3], 0.13 * pw, 7.0, min_fs=5.0,
                                        bold=t[5])[0], 7.0, True) + 12.0
                   for t in branch_items)
        cols = slot_columns(w_hi, 30.0 + w_hi / 2.0, pw - 40.0)
        rows = slot_rows(ph - 46.0, py + 18.0,
                         max(1, -(-len(branch_items) // max(1, len(cols)))))
        in_slots(branch_items, cols, rows, 0.13)
    else:
        for _p, xa, ya, text, color, used, prefer in sorted(branch_items,
                                                             key=lambda t: -t[0]):
            near_arrow(xa, ya, text, color, used, prefer)

    # --- Fusszeile des Panels -------------------------------------------
    for i, line in enumerate(panel["note_lines"]):        # type: ignore[call-overload]
        ax.text(pw / 2.0, float(panel["bottom_pad"]) - 2.0 - PANEL_NOTE_LINE_PT * i, line,
                ha="center", va="top", fontsize=SCHEME_PANEL_NOTE_FS, style="italic",
                color=pal["note"], zorder=8)

    # --- Energie-Achse ---------------------------------------------------
    ax_x = 14.0
    _arrow(ax, ax_x, 26.0, ax_x, py + 6.0, pal["axis"], 1.2, "solid", 8.0, 6.6,
           zorder=3)
    ax.text(ax_x - 8.0, (py + 26.0) / 2.0, "excitation energy (keV)",
            rotation=90, ha="center", va="center", fontsize=7.0,
            color=pal["axis"], zorder=4)


# ---------------------------------------------------------------------------
# Schema-Seite(n)
# ---------------------------------------------------------------------------

LEGEND_LINES: Tuple[str, ...] = (
    "gold label = gamma line used in the evaluation (same line list as the spectrum)",
    "red vertical arrow = gamma transition (energy in keV, intensity in %)"
    "   |   grey levels = approximate scheme, see footnote",
    "blue arrow = beta-   |   green arrow = beta+   |   blue dashed = electron capture"
    "   |   black arrow = alpha",
    "branch label: decay mode, branch intensity, maximum particle energy in keV"
    "   |   subscript = atomic number Z, J value at the right end of a level",
)


def _draw_placeholder(fig: object, rect: Tuple[float, float, float, float],
                      pal: Dict[str, str], text: str) -> None:
    """Seite fuer ein Nuklid ohne Schema: gerahmter Hinweistext statt Diagramm."""
    from matplotlib.patches import Rectangle
    ax = fig.add_axes([rect[0], rect[1], rect[2], rect[3]])    # type: ignore[attr-defined]
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")
    ax.set_facecolor("none")
    ax.add_patch(Rectangle((0.05, 0.36), 0.90, 0.30, fill=False,
                           edgecolor=pal["sub"], linewidth=1.0,
                           linestyle=(0, (4.0, 3.0)), zorder=5))
    ax.text(0.5, 0.51, text, ha="center", va="center", fontsize=10.0,
            style="italic", color=pal["note"], zorder=9)


def _chunks(nuclide_keys: Sequence[str]) -> List[List[str]]:
    """Immer genau ein Schema pro Seite.

    Zwei Schemata nebeneinander waren zu eng: die Beschriftungen der Niveaus
    und der Gamma-Uebergange schoben sich ineinander (Pb214, Bi214) und die
    Fuehrungsstriche endeten im Nichts. Deshalb jetzt ein Panel ueber die
    ganze Seitenbreite - ein Nuklid, eine Seite.
    """
    out: List[List[str]] = []
    for raw in nuclide_keys:
        key = str(raw or "").strip().lower()
        _ent = NUCLIDE_SCHEMES.get(key) or {}
        if not has_nuclide_scheme(key) and not _ent.get("no_scheme"):
            continue                      # "No decay scheme available now" Seite
        out.append([key])
    return out




def save_nuclide_scheme_pages(
    nuclide_keys: Sequence[str],
    *,
    pdf_pages: Optional[object] = None,
    out_path: Optional[str] = None,
    width: int = 1200,
    height: int = 650,
    dpi: int = 160,
    dark: bool = False,
    engine_lines: Optional[Dict[str, Sequence[float]]] = None,
) -> int:
    """Zezeichnet die Reduced Decay-Schemata; gibt die Zahl der Seiten zurueck.

    pdf_pages   matplotlib-PdfPages -> Seiten haengen sich ans PDF (dann wird
                out_path ignoriert und jede Gruppe eine eigene Seite).
    out_path    sonst: PNG-/SVG-Datei (mehrere Gruppen -> ..._1, ..._2).
    """
    groups = _chunks(nuclide_keys)
    if not groups:
        return 0
    if pdf_pages is None and not out_path:
        return 0
    try:
        from matplotlib.figure import Figure
    except Exception:
        return 0

    pal: Dict[str, str] = dict(PALETTE_DARK if dark else PALETTE_LIGHT)
    fig_w = max(6.0, float(width) / 100.0)
    fig_h = max(4.0, float(height) / 100.0)
    written = 0
    page_no = 0
    for group in groups:
        page_no += 1
        fig = Figure(figsize=(fig_w, fig_h), dpi=int(dpi))
        ppp = max(1.0, float(dpi) / 72.0)
        W = fig.bbox.width / ppp       # Seitenmasz in Punkten
        H = fig.bbox.height / ppp
        fig.patch.set_facecolor("#000000" if dark else "#ffffff")
        page_ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
        page_ax.set_xlim(0.0, W)
        page_ax.set_ylim(0.0, H)
        page_ax.axis("off")
        page_ax.set_facecolor("none")

        names = []
        for key in group:
            ent = NUCLIDE_SCHEMES[key]
            parent = tuple(ent["parent"])
            daughters = list(ent.get("daughters", [])) or []   # type: ignore[union-attr]
            label = str(parent[0])
            if daughters:
                label += "  \u2192  " + " / ".join(str(d.get("name")) for d in daughters)
            names.append(label)
        title = "Decay scheme: " + "     ".join(names)
        title, title_fs = _fit_text(title, W - 40.0, 12.0, min_fs=8.5, bold=True)
        page_ax.text(W / 2.0, H - 10.0, title, ha="center", va="top",
                     fontsize=title_fs, fontweight="bold", color=pal["title"],
                     zorder=9)
        sub = ("levels of the daughter nuclide, energies in keV  |  beta branches "
               "with their maximum particle energy  |  reduced scheme: strongest "
               "branches only")
        sub, sub_fs = _fit_text(sub, W - 44.0, 7.2, min_fs=5.6)
        page_ax.text(W / 2.0, H - 10.0 - (title_fs + 3.0), sub, ha="center",
                     va="top", fontsize=sub_fs, color=pal["sub"], zorder=9)

        top_frac = (H - 10.0 - (title_fs + 3.0) - sub_fs - 12.0) / H
        def _page_note(k: str) -> str:
            ent = NUCLIDE_SCHEMES.get(k) or {}
            if not ent.get("daughters"):
                return str(ent.get("caveat") or "")   # Text steht schon in der Mitte
            return scheme_page_text(k)

        notes = [_page_note(k) for k in group]
        gap0 = 0.012
        note_w = (1.0 - gap0 * (len(group) + 1)) / float(max(1, len(group)))
        # Legende am Fuss: feste, lesbare Groesse (nur bei sehr schmalen Seiten
        # wird sie verkleinert, damit sie in die Breite passt).
        fs_leg = float(SCHEME_LEGEND_FS)
        widest = max(_est_width(line, fs_leg) for line in LEGEND_LINES)
        if widest > W - 24.0:
            fs_leg = max(5.4, fs_leg * (W - 24.0) / widest)
        leg_line_pt = fs_leg * 1.55
        legend_h = leg_line_pt * len(LEGEND_LINES) + 14.0
        # Erklaerung unter dem Schema: deutlich groessere Schrift als frueher
        # (6.0 pt). Der Text wird in dieser Groesse gebrochen; reicht der Platz
        # nicht, geht die Groesse stufenweise zurueck - nie unter
        # SCHEME_NOTE_FS_MIN, die Erklaerung bleibt also lesbar. Reicht auch
        # in der kleinsten Groesse der Platz nicht, wird die Erklaerung
        # sichtbar mit "..." beendet: nichts verschwindet mehr ausserhalb der
        # Seite (der Text selbst ist seit V0.20 kurz - woertliche Zitate aus
        # den BIPM-Baenden stehen nicht mehr darauf).
        fs_note = float(SCHEME_NOTE_FS)
        wrapped: List[List[str]] = []
        note_line_pt = fs_note * 1.24
        note_h = 0.0
        note_rows = 0
        while True:
            wrapped = [_wrap_note(n, note_w * W - 16.0, fs_note) for n in notes]
            note_rows = max([len(w) for w in wrapped] + [0])
            note_line_pt = fs_note * 1.24
            note_h = (note_line_pt * note_rows + 9.0) if note_rows else 0.0
            if (legend_h + note_h) <= 0.32 * H or fs_note <= SCHEME_NOTE_FS_MIN:
                break
            fs_note -= 0.2
        note_line_pt = fs_note * 1.24
        budget_h = max(0.32 * H - legend_h, 3.0 * note_line_pt + 9.0)
        max_rows = max(1, int((budget_h - 9.0) // note_line_pt))
        note_h = note_line_pt * min(note_rows, max_rows) + 9.0
        bottom_frac = (legend_h + note_h) / H
        inner_h = max(0.30, top_frac - bottom_frac)
        n = len(group)
        gap = 0.012
        panel_w = (1.0 - gap * (n + 1)) / float(n)
        stats: Dict[str, int] = {"levels": 0, "gammas": 0, "used": 0}
        approx_any = False
        for i, key in enumerate(group):
            x0 = gap + i * (panel_w + gap)
            if not (NUCLIDE_SCHEMES.get(key) or {}).get("daughters"):
                _draw_placeholder(fig, (x0, bottom_frac, panel_w, inner_h),
                                  pal, str((NUCLIDE_SCHEMES.get(key) or {}).get("note")
                                           or "No decay scheme available now"))
                continue
            panel = _draw_panel(fig, key, (x0, bottom_frac, panel_w, inner_h),
                                pal, dark, engine_lines)
            _draw_transitions(panel)
            st = panel["stats"]
            for k2 in stats:
                stats[k2] += int(st.get(k2, 0))
            approx_any = approx_any or bool(st.get("approx"))
            if i < len(wrapped) and len(wrapped[i]) > max_rows:
                # Die Erklaerung passt nicht vollstaendig in den Platz unter
                # dem Schema: die letzte gezeichnete Zeile endet sichtbar mit
                # "..." statt unten von der Seite abgeschnitten zu werden.
                keep = wrapped[i][:max_rows]
                last = keep[-1].rstrip()
                keep[-1] = (last[:-1].rstrip() if last.endswith("...") else last) + " …"
                wrapped[i] = keep
        for i, lines in enumerate(wrapped):
            if not lines:
                continue
            x_note = gap0 + i * (note_w + gap0)
            y_note = legend_h + note_h - 10.0
            for line in lines:
                page_ax.text(x_note * W + 6.0, y_note, line, ha="left", va="top",
                             fontsize=fs_note, color=pal["note"], zorder=9)
                y_note -= note_line_pt

        for i, line in enumerate(LEGEND_LINES):
            page_ax.text(W / 2.0, 10.0 + i * leg_line_pt, line, ha="center",
                         va="center", fontsize=fs_leg, color=pal["legend"], zorder=9)
        if approx_any:
            page_ax.text(W - 12.0, 10.0 + len(LEGEND_LINES) * leg_line_pt + 5.0,
                         "some level data marked approximate",
                         ha="right", va="center", fontsize=fs_leg, style="italic",
                         color=pal["note"], zorder=9)

        if pdf_pages is not None:
            try:
                pdf_pages.savefig(fig)      # type: ignore[attr-defined]
                written += 1
            except Exception:
                written += 0
        elif out_path:
            stem = str(out_path)
            for suffix in (".png", ".svg", ".pdf"):
                if stem.lower().endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            tag = "" if len(groups) == 1 else f"_{page_no}"
            fmt = "svg" if str(out_path).lower().endswith(".svg") else "png"
            try:
                fig.savefig(stem + tag + "." + fmt, format=fmt, dpi=int(dpi))
                written += 1
            except Exception:
                written += 0
        try:
            import matplotlib.pyplot as _plt
            _plt.close(fig)
        except Exception:
            pass
    return written


def save_nuclide_scheme_page(
    nuclide_key: str,
    *,
    pdf_pages: Optional[object] = None,
    out_path: Optional[str] = None,
    width: int = 1200,
    height: int = 650,
    dpi: int = 160,
    dark: bool = False,
    engine_lines: Optional[Dict[str, Sequence[float]]] = None,
) -> int:
    """Bequemer Ein-Nuklid-Aufruf (siehe save_nuclide_scheme_pages)."""
    return save_nuclide_scheme_pages(
        [nuclide_key], pdf_pages=pdf_pages, out_path=out_path, width=width,
        height=height, dpi=dpi, dark=dark, engine_lines=engine_lines)
