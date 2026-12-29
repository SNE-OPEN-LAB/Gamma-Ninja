from __future__ import annotations

import argparse
import bisect
import csv
import datetime
import itertools
import json
import math
import os
import builtins
import re
import shutil
import subprocess
import sys
import textwrap
from typing import Dict, List, Optional, Sequence, Tuple

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.transforms import blended_transform_factory
    from matplotlib.backends.backend_pdf import PdfPages
    HAS_MATPLOTLIB = True
except Exception:
    plt = Line2D = Patch = Rectangle = blended_transform_factory = None
    PdfPages = None
    HAS_MATPLOTLIB = False

# Schema-Modul der Zerfallsreihen (chain_schemes.py) liegt neben dieser Datei -
# das soll auch dann klappen, wenn hard_subtract.py per importlib aus einem
# anderen Ordner geladen wird (so macht es die Gamma-Ninja-Oberflaeche).
_ENGINE_DIR = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else ""
if _ENGINE_DIR and _ENGINE_DIR not in sys.path:
    sys.path.insert(0, _ENGINE_DIR)
try:
    import chain_schemes as CHAIN_SCHEMES_MODULE
except Exception:
    CHAIN_SCHEMES_MODULE = None
# Schema-Modul der Einzelnuklide (nuclide_schemes.py) - gleiche Einbauweise.
try:
    import nuclide_schemes as NUCLIDE_SCHEMES_MODULE
except Exception:
    NUCLIDE_SCHEMES_MODULE = None


# Anzahl eigener Overlay-Label-Höhen pro Block (danach Reset).
OVERLAY_CHUNK_ROWS = 7

# Schrift der horizontalen Overlay-Annotationen direkt im Spektrum
# (Nuklid + Energie + rel. Amplitude, im weissen Kasten über dem Spektrum).
# Beide Plot-Varianten nutzen dieselbe relative Grösse: die Achsenbreite des
# matplotlib-Plots entspricht der Breite des SVG-Plots (1200 px).
OVERLAY_LABEL_FONT_PT = 5.4      # matplotlib, in pt   (vorher 4.5)
OVERLAY_LABEL_FONT_SVG = 7.8     # SVG, in px          (vorher 6.5)
OVERLAY_LABEL_ROW_PX = 14        # Zeilenabstand der Label-Bänder im SVG (vorher 12)
# Reservierte Breite eines Zeichens, als Anteil der Achsenbreite. Wächst mit der
# Schrift, damit die Labels auch in der grösseren Variante nicht kollidieren.
OVERLAY_LABEL_CHAR_FRAC = 0.0048  # vorher 0.004
COMPTON_LABEL_FONT_EXTRA_FRAC = 1.3   # Compton-Label: breiter und groesser
COMPTON_LABEL_FONT_PT = 6.8           # im Band, ueber der Overlay-Schrift

# Eigene Farben pro Zerfallsreihe (Overlay-Markierungen).
CHAIN_COLORS: Dict[str, str] = {
    "th232": "#2ca02c",  # Grün
    "u238": "#ff7f0e",   # Orange
    "u235": "#17becf",   # Cyan-Blau (nicht #1f77b4, das ist die Spektrallinie)
}
# Fallback-Zyklus für Reihen ohne feste Farbe.
OVERLAY_COLOR_CYCLE: List[str] = ["#9467bd", "#d62728", "#8c564b", "#e377c2"]

# Amplituden-Balken am Peak-Fuss.
RELAMP_BAR_FRAC = 0.06          # Höhe bei rel. Amplitude 1.0 (Anteil der Achsenhöhe)
RELAMP_BAR_WIDTH_FRAC = 0.006   # Breite als Anteil der x-Achsenspanne (Matplotlib)
RELAMP_BAR_PX = 8.0             # Breite in SVG-Pixeln

# Standard-Detektormodell (CsI(Tl)): 46.3 keV FWHM bei 661.7 keV = 7 %.
DEFAULT_E_REF = 661.7
DEFAULT_FWHM_AT_REF = 46.3
DEFAULT_FWHM_EXPONENT = 0.5

# Suchfenster in Vielfachen der erwarteten FWHM (vollen Breite), schmal zuerst.
PEAK_WINDOW_FWHM_FACTORS: Tuple[float, ...] = (1.5, 2.5, 4.0)
# Wie weit ein Peak bei einer Solllinie von dieser Linie abweichen darf, in
# Einheiten der erwarteten Peakbreite (FWHM). 0 = unbegrenzt (altes Verhalten).
PEAK_MAX_DRIFT_FWHM: float = 0.75
# Mindestbreite der Baseline-Sidebands in Bins.
SIDEBAND_MIN_BINS = 8
# Zweite Nachweis-Schiene (Integral-Signifikanz): ein CsI-Peak ist breit - bei
# 1300 keV und 3 % Aufloesung sind das ~115 Bins. Ueber diese Breite sammelt
# sich ein Ueberschuss, der deutlich ueber dem Einzelbin-Rauschen liegt, auch
# wenn die geglaettete Spitze die Huerde von --peak-threshold knapp verfehlt
# (schwache Probe, lange Messzeit: Co60 1332.5 keV nach 30 h). Wert in sigma
# ueber der Fensterbreite; 0 = zweite Schiene aus (altes Verhalten).
PEAK_INTEGRAL_MIN_SNR: float = 5.0
PEAK_INTEGRAL_MAX_DRIFT_FRACTION: float = 0.50   # Integral nur nahe der Linie selbst
# Ein einzelner Kanal darf den Ueberschuss nicht allein tragen: Rauschspitzen
# (ein Bin mit dem ganzen Signal) werden ueber diese Anteilgrenze abgewehrt.
# Ein Gauss-Peak mit nur 3 Bins FWHM liegt bei ~0.75, echte CsI-Peaks deutlich
# darunter.
PEAK_INTEGRAL_MAX_SPIKE_FRACTION: float = 0.80

# Peak-SNR, ab der eine gemessene Peakbreite das Aufloesungsmodell verankern
# darf. Darunter ist die gemessene Breite eher ein Suchfenster als die
# Detektorschaerfe: ein zu enges Fenster schneidet die Halbwertsbreite ab, und
# eine zu schmale Modellkurve verkleinert Suchfenster, Fuss-Region und ROI -
# die Integrale werden systematisch zu klein und die FWHM zu eng.
MODEL_ANCHOR_MIN_SNR: float = 8.0
# Ein Anker-Peak muss frei stehen: andere gesuchte Linien innerhalb dieses
# Vielfachen der erwarteten Breite machen ihn zum Mischpeak (Multiplett), dessen
# Breite nichts ueber die Schaerfe aussagt.
MODEL_ANCHOR_ISOLATION_FWHM: float = 1.5
# Flachgipfel-Test: Flaeche ueber der lokalen Baseline im Halbwertsbereich,
# geteilt durch die eines Gauss-Peaks gleicher Ueberhoehen und Breite. Eine
# einzelne Linie liegt bei etwa 1, zwei kaum getrennte Linien (Multiplett einer
# Zerfallsreihe) deutlich darueber - so ein Gipfel darf das Modell nicht verankern.
MODEL_ANCHOR_MAX_FLATNESS: float = 1.35


def annotation_peak_flatness(
    energies: List[float], ys: List[float], ann: Dict[str, object]
) -> float:
    """Flaeche im Halbwertsbereich, ersetzt durch Spitze mal Breite (Gauss: ~1.06).

    Wert nahe 1 = einzelne Linie, deutlich darueber = Flachgipfel aus zwei oder
    mehreren kaum getrennten Linien. Dessen Breite ist nicht die Aufloesung.
    """
    try:
        peak_i = int(ann["peak_index"])
        fwhm = float(ann["fwhm"])
        height = float(ann["peak_height"])
        baseline = float(ann["baseline"])
    except (KeyError, TypeError, ValueError):
        return 0.0
    if not (math.isfinite(fwhm) and math.isfinite(height) and math.isfinite(baseline)):
        return 0.0
    if fwhm <= 0.0 or height <= 0.0 or peak_i < 0:
        return 0.0
    n = min(len(energies), len(ys))
    if peak_i >= n:
        return 0.0
    spacing = median_bin_spacing(energies)
    if not math.isfinite(spacing) or spacing <= 0.0:
        return 0.0
    centre = float(energies[peak_i])
    area = 0.0
    for k in range(n):
        if abs(float(energies[k]) - centre) > 0.5 * fwhm:
            continue
        area += max(0.0, float(ys[k]) - baseline)
    expected = height * fwhm * 1.064 / spacing
    if expected <= 0.0:
        return 0.0
    return area / expected


def annotation_peak_snr(ann: Dict[str, object]) -> float:
    """Peak-Starke einer Annotation: Peakueberhoehe durch Rauschen, als Ersatz
    die Integral-SNR.

    Ein reiner Integral-Fund liefert 0: seine Halbwertsbreite ist ein Mess-Artefact
    (siehe find_local_peak_scaled) und darf das Aufloesungsmodell nicht verankern.
    """
    if ann.get("via_integral") and not ann.get("peak_elevated"):
        return 0.0
    try:
        height = float(ann.get("peak_height") or 0.0)
        sigma = float(ann.get("sigma") or 0.0)
    except (TypeError, ValueError):
        return 0.0
    if sigma > 0.0 and height > 0.0:
        snr = height / sigma
        if math.isfinite(snr) and snr > 0.0:
            return snr
    try:
        snr = float(ann.get("integral_snr") or 0.0)
    except (TypeError, ValueError):
        return 0.0
    return snr if math.isfinite(snr) and snr > 0.0 else 0.0


def chain_color(chain_key: str, index: int) -> str:
    """Farbe für eine Zerfallsreihe (feste Farbe, sonst Zyklus-Fallback)."""
    return CHAIN_COLORS.get(chain_key) or OVERLAY_COLOR_CYCLE[index % len(OVERLAY_COLOR_CYCLE)]


class ResolutionModel:
    """Erwartete Peakbreite über der Energie; lernt aus gemessenen Peaks."""

    def __init__(self, fwhm_ref: float, e_ref: float, exponent: float = 0.5):
        self.fwhm_ref = float(fwhm_ref)
        self.e_ref = float(e_ref)
        self.exponent = float(exponent)
        self.measured: List[Tuple[float, float]] = []
        # Ausgesonderte Messungen (fur die Konsolenzeile), siehe update_from_measurements:
        self.complex_pts: List[Tuple[float, float]] = []   # breiter als die Schaerfe
        self.narrow_pts: List[Tuple[float, float]] = []    # schmaler als die Schaerfe

    def fwhm(self, energy: float) -> Optional[float]:
        try:
            e = float(energy)
        except (TypeError, ValueError):
            return None
        if e <= 0 or self.e_ref <= 0 or self.fwhm_ref <= 0:
            return None
        return self.fwhm_ref * (e / self.e_ref) ** self.exponent

    def _fit_pts(self, pts: List[Tuple[float, float]]):
        p = self.exponent
        if len(pts) >= 2:
            lx = [math.log(e / self.e_ref) for e, _ in pts]
            ly = [math.log(f) for _, f in pts]
            mx, my = median(lx), median(ly)
            num = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
            den = sum((x - mx) ** 2 for x in lx)
            if den > 1e-12:
                p = num / den
            p = min(max(p, 0.2), 1.2)
        ratios = [f / ((e / self.e_ref) ** p) for e, f in pts]
        return p, median(ratios)

    def _anchor_split(
        self,
        pts: List[Tuple[float, float]],
        snrs: List[float],
        width_factor: float,
        flatnesses: Optional[List[float]] = None,
    ) -> Optional[Tuple[List[Tuple[float, float]], List[Tuple[float, float]],
                        List[Tuple[float, float]], float, float, Tuple[float, float]]]:
        """Modell-Lage aus dem vertrauenswuerdigsten Peak bestimmen.

        Ein einsamer Peak mit grossem Abstand zum Rauschen wird mit einem Fenster
        gesucht, das seine Breite bequem fasst - seine gemessene Breite ist die
        beste Messung der Aufloesung, die wir haben. Als Anker untauglich sind
        Flachgipfel (mehrere kaum getrennte Linien) und Gipfel, auf die mehrere
        gesuchte Linien treffen. An dem Anker werden alle uebrigen Messungen
        gemessen:
          - deutlich breiter  -> nicht aufloesbarer Linien-Komplex (Multiplett),
          - deutlich schmaler -> abgeschnittener Halbwertschnitt (zu enges
            Suchfenster bei tiefen Energien, Rippe im Kontinuum, Fund auf der
            Flanke eines Nachbargipfels). Das ist keine bessere Schaerfe und darf
            das Modell nie nach unten ziehen: eine zu schmale Kurve verkleinert
            Suchfenster, Fuss-Region und ROI, die Integrale werden zu klein und
            die FWHM zu eng.
        Die Energieabhaengigkeit (Exponent) kommt aus den uebrigen Breiten, nicht
        aus dem alten Modell - sonst wird ein bei tiefen Energien richtig
        gemessener schmaler Peak als 'zu schmal' verworfen.
        Gibt (gehalten, zu breit, zu schmal, Exponent, Referenzbreite, Anker)
        zurueck, oder None wenn kein Anker da ist - dann entscheidet wie bisher
        die Median-Anpassung.
        """
        best_i, best_snr = -1, 0.0
        for i, (e, _f) in enumerate(pts):
            snr = float(snrs[i]) if i < len(snrs) else 0.0
            if snr < MODEL_ANCHOR_MIN_SNR or snr <= best_snr:
                continue
            flat = 0.0
            if flatnesses is not None and i < len(flatnesses):
                try:
                    flat = float(flatnesses[i])
                except (TypeError, ValueError):
                    flat = 0.0
            if flat > MODEL_ANCHOR_MAX_FLATNESS:
                continue     # Flachgipfel: mehrere Linien, keine Aufloesungsmessung
            gap = MODEL_ANCHOR_ISOLATION_FWHM * max(self.fwhm(e) or 0.0, 0.02 * e, 1.0)
            if any(abs(e - other[0]) <= gap for j, other in enumerate(pts) if j != i):
                continue     # Mischpeak: mehrere gesuchte Linien in einem Gipfel
            best_i, best_snr = i, snr
        if best_i < 0:
            return None
        anchor = pts[best_i]
        e_anchor, f_anchor = anchor
        p0 = self.exponent
        ref0 = f_anchor / max(1e-9, (e_anchor / self.e_ref) ** p0)
        keep: List[Tuple[float, float]] = [anchor]
        wide: List[Tuple[float, float]] = []
        narrow: List[Tuple[float, float]] = []
        for i, (e, f) in enumerate(pts):
            if i == best_i:
                continue
            expected = ref0 * (e / self.e_ref) ** p0
            if f > width_factor * expected:
                wide.append((e, f))
                continue
            if f < expected / width_factor:
                # Schmaler als die Ankerkurve ist erst dann ein Mess-Artefact, wenn
                # die Messung zugleich eine unphysikalische Energieabhaengigkeit
                # verlangen wuerde: Peakbreiten wachsen mit der Energie (0.2..1.2).
                # Eine legitime schmale Linie bleibt im Spiel.
                slope = None
                log_e = math.log(e / e_anchor)
                if abs(log_e) > 0.25:
                    slope = math.log(f / f_anchor) / log_e
                if slope is None or not (0.2 <= slope <= 1.2):
                    narrow.append((e, f))
                    continue
            keep.append((e, f))
        if len(keep) < 2 and len(pts) >= 2:
            # Der Anker steht allein uebrig: die anderen Messungen waren entweder
            # breiter (nicht aufloesbar) oder schmaler (schlecht gemessen). Die
            # Ankerkurve ist dann besser als eine Median-Anpassung an Messungen,
            # von denen eine nur eine Kontinuum-Rippe war.
            return keep, wide, narrow, p0, ref0, anchor
        if len(keep) < 2:
            return None          # nur eine Messung: Anpassung wie bisher
        return keep, wide, narrow, p0, ref0, anchor

    def update_from_measurements(
        self,
        points: List[Tuple[float, float]],
        width_factor: float = 1.35,
        snrs: Optional[List[float]] = None,
        flatnesses: Optional[List[float]] = None,
    ) -> bool:
        """Modell aus gemessenen (Energie, FWHM)-Paaren nachschärfen.

        Wichtig: Peaks, die deutlich breiter sind als das Modell, sind fast nie
        die Detektorauflösung, sondern nicht aufloesbare Linien-Komplexe
        (Multiplette einer Zerfallsreihe). Sie werden bei der Modellbildung
        entfernt, sonst lernt das Modell eine viel zu grosse 'Auflösung' - und
        damit viel zu grosse Match-Toleranzen und falsche Linien-Zuordnungen.

        Ebenso wichtig ist die andere Seite: Peaks, die deutlich SCHMALER sind
        als das Modell, sind nicht aufloesbarer, sondern schlechter gemessen.
        Mit snrs (Peak-SNR je Messung) und flatnesses (Flachgipfel-Test, siehe
        annotation_peak_flatness) verankert der staerkste einsame, einzelne Peak
        die Lage des Modells, und solche Schmalmessungen scheiden aus - sonst
        zieht schon eine einzige Messung auf einer Kontinuum-Rippe das Modell so
        weit nach unten, dass Fenster, Fuss-Region und Integral fuer alle Peaks
        zu klein werden (bei mehreren gewaehlten Nukliden leicht passiert).
        """
        pts: List[Tuple[float, float]] = []
        snr_list: List[float] = []
        flat_list: List[float] = []
        for idx, (e, f) in enumerate(points):
            try:
                ef, ff = float(e), float(f)
            except (TypeError, ValueError):
                continue
            if not (math.isfinite(ef) and math.isfinite(ff)):
                continue
            if ef <= 0 or ff <= 0:
                continue
            ratio = ff / ef
            # Plausibilität 0.2 % .. 60 % FWHM; Fehlmessungen fliegen raus.
            if not (0.002 <= ratio <= 0.60):
                continue
            try:
                snr = float(snrs[idx]) if snrs is not None and idx < len(snrs) else 0.0
            except (TypeError, ValueError, IndexError):
                snr = 0.0
            try:
                flat = float(flatnesses[idx]) if flatnesses is not None and idx < len(flatnesses) else 0.0
            except (TypeError, ValueError, IndexError):
                flat = 0.0
            pts.append((ef, ff))
            snr_list.append(snr if math.isfinite(snr) else 0.0)
            flat_list.append(flat if math.isfinite(flat) else 0.0)
        if not pts:
            return False
        self.complex_pts: List[Tuple[float, float]] = []
        self.narrow_pts: List[Tuple[float, float]] = []
        split = self._anchor_split(pts, snr_list, width_factor, flat_list)
        if split is not None:
            pts, wide, narrow, p0, ref0, anchor = split
            self.complex_pts.extend(wide)
            self.narrow_pts.extend(narrow)
            p, ref = self._fit_pts(pts)
        else:
            p0, ref0, anchor = self.exponent, self.fwhm_ref, None
            p, ref = self._fit_pts(pts)
        for _ in range(3):
            if len(pts) <= 2:
                break
            keep, wide = [], []
            for e, f in pts:
                expected = ref * (e / self.e_ref) ** p
                (wide if f > width_factor * expected else keep).append((e, f))
            if len(keep) < 2 or not wide:
                break
            p, ref = self._fit_pts(keep)
            self.complex_pts.extend(wide)
            pts = keep
        self.exponent = p
        self.fwhm_ref = ref
        if anchor is not None:
            e_anchor, f_anchor = anchor
            # Obergrenze: die gemessene Breite des staerksten einsamen Peaks ist
            # das beste, was wir ueber die Schaerfe wissen. Eine steile
            # Extrapolation aus zwei weit entfernten Breiten darf das Modell
            # nicht darueber heben - zu grosse Fenster lassen schwache Linien
            # unter die Detektionsschwelle fallen.
            if self.fwhm_ref > ref0:
                self.fwhm_ref = ref0
            # Untergrenze: das Modell darf den Anker-Peak nicht schmaler machen
            # als er gemessen wurde - sonst schrumpft bei IHM zuerst das Fenster.
            model_f = self.fwhm(e_anchor)
            if model_f is None or model_f < f_anchor / width_factor:
                self.exponent, self.fwhm_ref = p0, ref0
        self.measured = pts
        return True


def poisson_sigma(counts: float) -> float:
    """Rauschen als sqrt(Counts) (Poisson); Obergrenze für die Peakschwelle."""
    try:
        c = float(counts)
    except (TypeError, ValueError):
        return 0.0
    return math.sqrt(c) if c > 0 else 0.0


# Bekannte Energien in keV.
NUCLIDES: Dict[str, List[float]] = {
    "tritiuh3": [18.6], "c11": [511.0], "c14": [156.0],
    "na22": [511.0, 1274.5], "mg28": [1338.25], "k40": [1460.8],
    "ca45": [1013.3], "mn54": [834.8, 1365.2], "co60": [1173.2, 1332.5],
    # Cs137 -> Ba137m (661,657 keV, 2,55 min), und der 661-keV-Uebergang geht zu
    # einem merklichen Anteil durch innere Umwandlung: die Barium-K-Luecke wird
    # gefuellt und Barium strahlt seine charakteristische K-Roentgenstrahlung
    # (Kalpha ~32,1, Kbeta ~36,9 keV). Im CsI(Tl)/NaI(Tl)-Spektrum erscheint davon
    # der Kbeta-Anteil als scharfes Signal bei ~37 keV (Kalpha liegt unter dem
    # Anstieg, den solche Detektoren unterhalb ~32 keV zeigen). In Cs137-Proben,
    # Bodenproben und stark bestrahlten Proben steigt das Nettspektrum
    # genau dort steil an. Diese Linie heisst in der Datenbank 'BaX' und ist die
    # zweite Linie des Cs137: sie wird in der manuellen Auswertung gesucht und
    # markiert und in Auto Detect als Linie des Cs137 geprueft (relative Amplitude:
    # NUCLIDE_RELAMP - dort steht, warum sie Beleg-Linie ist und keine starke Linie).
    "cs137": [37.3, 661.7],      # BaX (Barium-K-Roentgenlinie) + Gamma 661,7 keV
    "ba133m": [277.0, 356.0, 383.2, 535.0, 810.0],
    "ba133": [276.4, 356.0, 383.2, 535.0, 810.0],
    "la138": [788.74, 1435.8],
    "la140": [160.0, 487.0, 795.0, 911.0, 1332.0],
    # Lu176: keine 55.8-keV-Linie (55-56 keV sind Lutetium-K-Roentgenstrahlung, keine
    # Gamma-Linie des Nuklids). Starke Linien: 201.8 und 306.9 keV.
    "lu176": [88.35, 201.82, 306.88],
    # Lutetium-K-Roentgenstrahlung: keine Gamma-Linien, sondern Roentgenstrahlung
    # aus innerer Umwandlung beim Lu176-Zerfall. Nutzer-Befehl 12.12.2026 (direkt):
    # DER eine X-R-Wert ist 63.0 keV - so nennt es die Referenzsoftware Interspec,
    # und der unaufloesbare K-Komplex in Lu-Spektren sitzt bei ~63-65 keV, nicht auf
    # der einzelnen Kalpha-Linie 55-56 keV. Die alte Aufloesung (Kalpha 54.86/55.96,
    # Kbeta 62.68/64.77) steht hier nur als Kommentar zum Verstaendnis.
    "lux": [63.0],
    # Am241: ausgewertet wird nur die 59,5-keV-Linie (35,9 %). Die BIPM-Tabelle
    # nennt zuschaetzlich 26,3 / 33,2 / 43,4 keV - das ist Begleitstrahlung der
    # inneren Umwandlung (Np-L-Roentgenlinien bzw. Konversion), keine Gamma-Linie
    # des Am241 und in Abfall- und Bestrahlungsproben nicht von anderen Niederenergie-
    # Roentgenlinien zu trennen. Das Schema zeigt deshalb nur 59,54 keV.
    "am241": [59.5], "pu239": [129.3, 300.2, 413.3, 416.2],
    "am243": [58.6, 58.6],
    "th232": [238.6, 261.5, 338.3, 352.0, 368.1, 402.0, 451.5, 462.6,
              562.5, 583.2, 668.9, 727.3, 867.5, 1090.1],
    "u238": [46.5, 63.3, 100.1, 133.8, 185.7, 220.0, 340.0],
    # U235-Eigenemissionen: nur die Gamma-Linien des Nuklids selbst
    # (keine Linien von Zerfallsprodukten): 143.8 / 163.4 / 185.7 / 205.3 keV.
    "u235": [143.76, 163.38, 185.71, 205.31],
    "tl208": [510.8, 583.2, 860.6, 2614.5],
    "kr85": [514.01],
    "i131": [80.2, 364.5, 637.0, 722.8, 732.4, 799.3, 841.9, 879.7,
             934.0, 1021.9, 1156.1],
    "i123": [271.5, 295.0, 300.0, 325.0, 364.0, 439.0, 619.0, 741.0],
    "tc99m": [140.5], "in111": [171.3, 245.4], "ga68": [1077.0],
    "fd18": [511.0],
    # --- Ergaenzung 03.11.: nur Linien, die ein normaler CsI(Tl)-Detektor
    # (Aufloesung ~7-9 % bei 662 keV, kein HPGe) zuverlaessig zeigen kann:
    # Intensitaeten grob >= 2 %, schwache Satelliten- und Rontgen-Linien
    # weggelassen, reine Beta-Nuklide (Sr90, P32, C14 ...) fehlen bewusst.
    "eu152": [121.8, 244.3, 344.3, 443.9, 778.9, 964.1, 1212.9, 1408.0],
    "co57": [122.1],                # 122.1 (86 %); Summenpeak 136.8 unter CsI-Aufloesung
    "bi207": [569.7, 1063.7],       # Kalibrierklassiker (76 % / 74 %)
    "cs134": [795.8, 1145.8],       # Alt-Fallout gemeinsam mit Cs137 (100 % / 34 %)
    "na24": [1368.6, 2754.0],       # Aktivationsprodukt (z. B. Streusalz, 84 % / 40 %)
    "co56": [846.8],                # Aktivation (100 %)
    "co58": [810.8],                # Aktivation Stahl/Cobalt (99 %)
    "cr51": [320.1],                # Aktivation (99 %), Halbwertszeit 27 d
    "zn65": [1115.5],               # Aktivation (51 %)
    "be7": [477.6],                 # kosmogenisch (10.5 %)
    "ir192": [296.0, 317.1, 468.1, 588.4],  # Durchstrahlungs-/Brachytherapiequelle
}


# --- Ergaenzung aus BIPM-5 "Table of Radionuclides" (automatisch erzeugt) ------------
# Nur die staerksten Gamma-Linien (>= 5 %, max. 6 je Nuklid) — die Linien, die ein
# normaler CsI-/NaI-Detektor zuverlaessig zeigt. Schemata und Herkunftstexte liegen in
# schemes_bipm.json, die Bilder in Vorschau_Schemata/.
try:
    from bipm_extra import NUCLIDES_EXTRA as _BX_LINES, NUCLIDE_INFO as _BX_INFO
except Exception:      # bipm_extra.py fehlt oder unlesbar -> Analyse laeuft wie bisher
    _BX_LINES, _BX_INFO = {}, {}

for _bx_k, _bx_v in _BX_LINES.items():
    if _bx_k not in NUCLIDES:
        NUCLIDES[_bx_k] = list(_bx_v)
    else:
        for _bx_e in _bx_v:                      # keine Doppelgaenger nahe bestehender Linien
            if not any(abs(_bx_e - _bx_o) <= 1.2 for _bx_o in NUCLIDES[_bx_k]):
                NUCLIDES[_bx_k].append(_bx_e)
    NUCLIDES[_bx_k].sort()

SCHEME_INFO = {_bx_k.lower().replace("-", ""): _bx_v for _bx_k, _bx_v in _BX_INFO.items()}
NO_SCHEME_TEXT = "No decay scheme available now"


# --- Linien, die ein NaI(Tl)/CsI(Tl)-Spektrum nicht als Peak dieser Energie zeigt --
# Die BIPM-Tabellen fuehren stellenweise Strahlung, die zwar zu einem Zerfall
# gehoert, im Szintillationsspektrum aber nicht als Peak dieses Nuklids sichtbar
# wird: Roentgenstrahlung der Tochter, Konversions-Begleitung oder Niveaus der
# Tochter, die beim betreffenden Zerfall kaum besetzt werden. Solche Linien
# werden aus den Linienlisten (Handliste, bipm_extra, Schemadaten) entfernt;
# sonst meldet die App Signale weit unterhalb der praktischen Nachweisschwelle.
NUCLIDE_LINES_NOT_VISIBLE: Dict[str, Tuple[float, ...]] = {
    # Am241: die Np237-Niveaus 26,3 / 33,2 / 43,4 keV werden beim Alpha-Zerfall
    # nur sehr schwach besetzt; im Szintillationsspektrum erscheinen sie nicht
    # als eigene Peaks (dort liegen die Am-/Np-Roentgenlinien). Das Schema zeigt
    # deshalb nur 59,54 keV. Beim U237 (Beta-Zerfall in dieselben Niveaus) sind
    # dieselben Linien uebrigens wohl begruendet und bleiben stehen.
    "am241": (26.3, 33.2, 43.4),
    # U235 (Alpha -> Niveaus in Th231): 19,56 / 31,61 / 42,01 / 51,21 keV sind
    # Uebergaenge der Th231-Abstiegskaskade. Sie werden ueber Alpha-Zweige von
    # 3,8-5,9 % gefuettert und sind bei Z = 90 und 20-55 keV praktisch
    # vollstaendig intern konvertiert - als Photon bleiben Bruchteile eines
    # Prozents. Sichtbar ist stattdessen die Thorium-U-Roentgenstrahlung
    # (Th Kalpha ~84,2, Th Kbeta ~93-95, U Kalpha ~98-100, U Kbeta ~111 keV),
    # die den Komplex zwischen 40 und 130 keV aufbaut. 19,6 und 31,6 liegen
    # ausserdem unterhalb der typischen Messschwelle (~32 keV). Ohne diese
    # Vier meldete die App 42,0 keV als "erkannt" - die Flanke genau dieses
    # Komplexes. 54,2 / 143,8 / 163,4 / 185,7 / 202,1 / 205,3 bleiben stehen.
    "u235": (19.6, 31.6, 42.0, 51.2),
}
NUCLIDE_LINES_NOT_VISIBLE_TOL = 2.0


def _drop_invisible_nuclide_lines() -> List[str]:
    """Röntgen- und Konversionslinien aus NUCLIDES und NUCLIDE_RELAMP streichen."""
    touched: List[str] = []
    _tol = NUCLIDE_LINES_NOT_VISIBLE_TOL
    for _key, _banned in NUCLIDE_LINES_NOT_VISIBLE.items():
        _lst = NUCLIDES.get(_key)
        if _lst:
            _keep = [e for e in _lst
                     if not any(abs(float(e) - float(b)) <= _tol for b in _banned)]
            if len(_keep) != len(_lst):
                NUCLIDES[_key] = sorted(_keep)
                touched.append(_key)
        _amps = NUCLIDE_RELAMP.get(_key)
        if _amps:
            _keep_a = [t for t in _amps
                       if not any(abs(float(t[0]) - float(b)) <= _tol for b in _banned)]
            if len(_keep_a) != len(_amps):
                NUCLIDE_RELAMP[_key] = _keep_a
    return sorted(set(touched))


def decay_scheme_info(key: str) -> dict:
    """Herkunft, Vorlaeufer und Kurzbeschreibung zu einem Nuklid (BIPM-Angaben).

    Liefert {"text": NO_SCHEME_TEXT}, wenn die Literaturquellen fuer dieses Nuklid
    kein Zerfallsschema hergeben (dann bleibt die Linienliste, aber kein Schema).
    """
    k = re.sub(r"[^a-z0-9]", "", str(key).lower())
    info = SCHEME_INFO.get(k)
    if not info or not info.get("scheme"):
        return {"text": NO_SCHEME_TEXT, "parents": [], "production": ""}
    lines = []
    if info.get("production"):
        lines.append("Daughters: " + info["production"])
    lines.append("Parents: " + (", ".join(info.get("parents") or []) or "none in the BIPM volumes"))
    if info.get("branches"):
        lines.append("Decay: " + ", ".join(
            f"{b['mode']} -> {b['daughter']} ({round(b['pct'], 2)} %)" for b in info["branches"]))
    if info.get("narrative"):
        lines.append(info["narrative"])
    return {"text": "\n".join(lines), "parents": info.get("parents", []),
            "production": info.get("production", ""), "half_life": info.get("half_life")}



# Relative Amplituden aus Literaturdaten: (Energie keV, rel. Amplitude).
# Pro Nuklid auf die stärkste Linie normiert (1.0). Nur diese Nuklide
# bekommen im Plot einen Amplituden-Balken am Peak-Fuss.
NUCLIDE_RELAMP: Dict[str, List[Tuple[float, float]]] = {
    # Eu-152: Intensitaeten normiert auf 344.3 keV (27.6 %).
    "eu152": [(121.8, 0.07), (244.3, 0.28), (344.3, 1.0), (443.9, 0.55),
              (778.9, 0.47), (964.1, 0.53), (1212.9, 0.37), (1408.0, 0.24)],
    "la138": [(788.74, 0.524), (1435.8, 1.0)],
    "lu176": [(88.35, 0.151), (201.82, 0.972), (306.88, 1.0)],
    # Nutzer-Befehl 12.12.2026: ein X-R-Signal bei 63.0 keV (Interspec-Referenz);
    # alte Kalpha/Kbeta-Verteilung entfaellt (Kommentar steht bei NUCLIDES["lux"]).
    "lux": [(63.0, 1.0)],
    # Cs137: BaX (Barium-K-Roentgenlinie ~37 keV) auf die 661,7-keV-Linie normiert.
    # Die Zahl ist die Groesse, die dieses Signal im Spektrum hat - nicht die
    # Zerfallsintensitaet: im CsI(Tl)/NaI(Tl)-Spektrum misst die 37-keV-Strahlung
    # wegen Photoelektrik und voelliger Energiedeposition weit staerker, als die
    # Bruchteile einer Prozent pro 100 Cs137-Zerfaele an Rontgenquanten vermuten
    # lassen. gemessen an einer Cs137-Probe: Flaeche des 37-47-keV-Bereichs /
    # Flaeche des 661,7-keV-Peaks ~0,11, Peakgewicht (Hoehe
    # ueber Grundlinie x Breite) ~0,18 gegen den staerksten Peak (GITHUB/INPUT).
    # 0,12 ist unter AUTO_STRONG_REL_AMP (0,15) und ueber AUTO_MIN_REL_AMP (0,03):
    # ein Signal auf BaX zaehlt als Treffer und als Beleg fuer Cs137, aber BaX ist
    # keine starke Linie des Musters - die fehlende BaX-Linie darf die 661,7-keV-
    # Erkenntnis nicht unter die Score-Linie druecken (gemessen: als starke Linie
    # eingestellt verliert eine Cs137-Probe ihren 650,6-keV-Peak,
    # 85,7 - 18 Musterpunkte = 67,7 < 70, und Cs137 fehlt in Auto Detect 4).
    "cs137": [(37.3, 0.25), (661.7, 1.0)],
}


# Natürliche Zerfallsreihen als Overlay: (Nuklid, Energie keV, rel. Amplitude).
# Varianten: "chemsptd" = chemisch getrennte Uranprobe (nur die
# unmittelbaren Zerfallsprodukte); "sec" = säkulares Gleichgewicht.
DECAY_CHAINS: Dict[str, Dict[str, List[Tuple[str, float, float]]]] = {
    # Thorium-Reihe (Th232, 4n)
    "th232": {
        "default": [
            ("Pb212", 77.11, 0.404), ("Ac228", 129.06, 0.0588),
            ("Ac228", 209.25, 0.0945), ("Pb212", 238.63, 1.0),
            ("Ac228", 338.32, 0.274), ("Ac228", 409.46, 0.0466),
            ("Ac228", 463.0, 0.107), ("Tl208", 510.77, 0.188),
            ("Tl208", 583.19, 0.701), ("Bi212", 727.33, 0.154),
            ("Ac228", 794.95, 0.103), ("Tl208", 860.56, 0.103),
            ("Ac228", 911.2, 0.627), ("Ac228", 968.97, 0.384),
            ("Ac228", 1588.2, 0.0782), ("Tl208", 2614.53, 0.823),
        ],
    },
    # Uran-Radium-Reihe (U238, 4n+2)
    "u238": {
        "chemsptd": [
            ("Pa234m", 43.5, 0.202), ("Th234", 63.29, 1.0),
            ("Th234", 92.38, 0.58), ("Th234", 112.8, 0.0572),
            ("Pa234m", 766.37, 0.0606), ("Pa234m", 1000.99, 0.173),
        ],
        "sec": [
            ("Pb210", 46.54, 0.0922), ("Th234", 63.29, 0.105),
            ("Pb214", 77.11, 0.174), ("Th234", 92.38, 0.061),
            ("Ra226", 186.21, 0.0779), ("Pb214", 242.0, 0.161),
            ("Pb214", 295.24, 0.419), ("Pb214", 351.93, 0.815),
            ("Bi214", 609.31, 1.0), ("Bi214", 768.36, 0.1),
            ("Bi214", 934.06, 0.0657), ("Bi214", 1120.29, 0.328),
            ("Bi214", 1155.19, 0.0354), ("Bi214", 1238.11, 0.126),
            ("Bi214", 1280.96, 0.031), ("Bi214", 1377.67, 0.0868),
            ("Bi214", 1407.98, 0.0466), ("Bi214", 1509.23, 0.0458),
            ("Bi214", 1729.59, 0.0633), ("Bi214", 1764.49, 0.334),
            ("Bi214", 1847.42, 0.0458), ("Bi214", 2204.21, 0.11),
        ],
    },
    # Actinium-Reihe (U235, 4n+3)
    "u235": {
        "chemsptd": [
            ("Th231", 84.22, 0.108), ("U235", 143.76, 0.18),
            ("U235", 163.38, 0.0833), ("U235", 185.71, 0.938),
            ("U235", 205.31, 0.0821),
        ],
        "sec": [
            ("Th227", 50.13, 0.136), ("Ra223", 83.79, 0.413),
            ("U235", 143.76, 0.18), ("Ra223", 154.21, 0.0934),
            ("U235", 163.38, 0.0833), ("U235", 185.71, 0.938),
            ("U235", 205.31, 0.0821), ("Th227", 235.96, 0.209),
            ("Th227", 256.23, 0.113), ("Ra223", 269.46, 0.228),
            ("Bi211", 351.06, 0.212), ("Rn219", 401.81, 0.108),
            ("Pb211", 832.01, 0.0578),
        ],
    },
}

# Reihenfolge der Varianten; die erste ist der Standardfall.
CHAIN_VARIANT_ORDER: Dict[str, List[str]] = {
    "th232": ["default"],
    "u238": ["chemsptd", "sec"],
    "u235": ["chemsptd", "sec"],
}

# Varianten, die DIESSELBE Probe beschreiben: chemisch getrenntes Uran ist nicht
# ein Isotop, sondern immer die Mischung U-238 + U-235, und nach der Trennung
# wachsen in beiden Reihen die direkten Töchter nach (Th-234/Pa-234m in der
# U-238-Reihe, Th-231 in der U-235-Reihe). Ein Proben-System, kein Zufall:
# wer die 1001-keV-Blob-Linien von Pa-234m hat, muss den 185,7-keV-peak von
# U-235 haben - und umgekehrt. Auto Detect verschränkt beide Varianten (siehe
# auto_detect_apply_sample_rules), statt sie als zwei unabhängige Kandidaten
# gegeneinander antreten zu lassen.
CHAIN_VARIANT_PARTNERS: Dict[Tuple[str, str], List[Tuple[str, str]]] = {
    ("u238", "chemsptd"): [("u235", "chemsptd")],
    ("u235", "chemsptd"): [("u238", "chemsptd")],
    ("u238u235", "chemsptd"): [("u238", "chemsptd"), ("u235", "chemsptd")],
}

CHAIN_VARIANT_LABELS: Dict[str, str] = {
    "default": "standard",
    "chemsptd": "chemically separated",
    "sec": "secular equilibrium",
}

# Englische Labels fuer Plot-Titel/Tabellen (Konsole bleibt Deutsch).
CHAIN_VARIANT_LABELS_EN: Dict[str, str] = {
    "default": "standard",
    "chemsptd": "chemically separated",
    "sec": "secular equilibrium",
}

# Kurzform fuer enge Stellen (Legende, CSV-Spalte, PDF-Dateiname, Auto-Detect-
# Anzeige): der Schlussel heisst "chemsptd", gezeigt wird "chem-sptd".
CHAIN_VARIANT_SHORT_LABELS: Dict[str, str] = {
    "default": "standard",
    "chemsptd": "chem-sptd",
    "sec": "sec",
}


def chain_variant_short(value: Optional[str]) -> str:
    """Compact readable name of a chain variant (legend, tables, file names).

    Also takes an older spelling ('20y', 'glas'): it is resolved through the same
    aliases the engine accepts, so an old saved setting never shows '20y' again."""
    v = str(value or "").strip()
    if not v:
        return ""
    canonical = CHAIN_VARIANT_ALIASES.get(v.lower()) or CHAIN_VARIANT_ALIASES.get(
        re.sub(r"[^a-z0-9]+", "", v.lower()), v)
    return CHAIN_VARIANT_SHORT_LABELS.get(canonical, v)


def chain_label_compact(value: Optional[str]) -> str:
    """Chain name without its parenthetical explanation, for narrow places such as
    the summary box on the plot page. The report pages keep the full label."""
    return re.sub(r"\s*\([^)]*\)\s*$", "", str(value or "")).strip()


CHAIN_DISPLAY_NAMES_EN: Dict[str, str] = {
    "th232": "thorium series", "u238": "uranium-radium series",
    "u235": "actinium series",
}


def _calib_label_en(label: object) -> str:
    """Calibration label for plot titles and tables (the labels are English)."""
    return str(label)

CHAIN_VARIANT_ALIASES: Dict[str, str] = {
    "chemsptd": "chemsptd", "chem-sptd": "chemsptd", "chemspt": "chemsptd",
    "chem": "chemsptd", "chemisch": "chemsptd", "separated": "chemsptd",
    "chemically": "chemsptd",
    # aeltere Schreibweisen, damit alte Aufrufe und gespeicherte Einstellungen
    # weiter funktionieren (gezeigt wird nur noch chem-sptd / chemically separated)
    "20": "chemsptd", "20j": "chemsptd", "20jahre": "chemsptd", "20y": "chemsptd",
    "j20": "chemsptd", "alt": "chemsptd", "glas": "chemsptd",
    "uranglas": "chemsptd", "getrennt": "chemsptd",
    "sec": "sec", "sek": "sec", "saek": "sec", "sakular": "sec",
    "saekular": "sec", "ggw": "sec", "gleichgewicht": "sec",
    "voll": "sec", "full": "sec", "complete": "sec",
}

CHAIN_ALIASES: Dict[str, str] = {
    "u238": "u238", "uran238": "u238", "uranium238": "u238",
    "uranradium": "u238",
    "th232": "th232", "thorium232": "th232", "thorium": "th232",
    "u235": "u235", "uran235": "u235", "uranium235": "u235",
    "actinium": "u235", "uranactinium": "u235",
}

# Nuklid-Aliase (Elementname + Massenzahl) werden aus NUCLIDES generiert.
ELEMENT_NAMES: Dict[str, str] = {
    "c": "carbon", "na": "sodium", "mg": "magnesium", "k": "potassium",
    "ca": "calcium", "mn": "manganese", "co": "cobalt", "cs": "cesium",
    "ba": "barium", "la": "lanthanum", "lu": "lutetium", "am": "americium",
    "pu": "plutonium", "th": "thorium", "u": "uranium", "tl": "thallium",
    "kr": "krypton", "i": "iodine", "tc": "technetium", "in": "indium",
    "ga": "gallium", "pb": "lead", "ac": "actinium", "bi": "bismuth",
    "ra": "radium", "pa": "protactinium", "rn": "radon",
}

# --- Alle Radionuklide der Zerfallsreihen in die Einzelnuklid-Abfrage ---
# Jedes Ketten-Tochernuklid (Pb212, Ac228, Bi214, Ra226, Tl208, ...) kann
# damit auch einzeln gesucht werden (--nuclide Bi212 oder interaktiv),
# z. B. wenn in einem Th232-Spektrum ein Signal uebrig bleibt, das nicht
# zum Ketten-Overlay passt.
CHAIN_DISPLAY_NAMES: Dict[str, str] = {
    "th232": "Thorium series", "u238": "Uranium-Radium series", "u235": "Actinium series",
}
CHAIN_MEMBER_KEYS: set = set()
_chain_amp: Dict[str, Dict[float, float]] = {}
for _ck, _variants in DECAY_CHAINS.items():
    for _vv in _variants.values():
        for _n, _e, _a in _vv:
            _key = str(_n).lower()
            _e = float(_e)
            _lst = NUCLIDES.setdefault(_key, [])
            _hit = next((x for x in _lst if abs(x - _e) <= 0.5), None)
            if _hit is None:
                _lst.append(_e)
            else:
                _e = _hit
            _amps = _chain_amp.setdefault(_key, {})
            _amps[_e] = max(_amps.get(_e, 0.0), float(_a))
            CHAIN_MEMBER_KEYS.add(_key)
for _key, _amps in _chain_amp.items():
    _mx = max(_amps.values()) or 1.0
    _rel = sorted(((e, a / _mx) for e, a in _amps.items()), key=lambda t: t[0])
    if _key in NUCLIDE_RELAMP:
        _have = {e for e, _a in NUCLIDE_RELAMP[_key]}
        NUCLIDE_RELAMP[_key] = sorted(
            list(NUCLIDE_RELAMP[_key])
            + [(e, a) for e, a in _rel if not any(abs(e - x) <= 0.5 for x in _have)],
            key=lambda t: t[0],
        )
    else:
        NUCLIDE_RELAMP[_key] = _rel
for _lst in NUCLIDES.values():
    _lst.sort()

# --- V0.16e: chemically separated uranium is ONE sample pattern --------------
# User instruction, explicit: U238 [chem-sptd] and U235 [chem-sptd] are evaluated
# as ONE chain.
# Chemically separated uranium is always a mixture of U-238 and U-235 (the ratio
# depends on whether it was enriched or depleted, but both isotopes are there), and
# some time after the separation the pattern that has grown back is always the same:
#   U-238 side : Pa-234m 43,5 / 766,4 / 1001 keV, Th-234 63,3 / 92,4 keV
#   U-235 side : Th-231 84,2 keV, U-235 143,8 / 163,4 / 185,7 / 205,3 keV
# That is a fingerprint, so it is one candidate with one score and one conclusion -
# not two chain labels competing against each other. Each side keeps its own
# relative intensities (the isotope ratio of the sample is not known).
CHAIN_JOINT_KEY = "u238u235"
CHAIN_JOINT_VARIANT = "chemsptd"
CHAIN_JOINT_LABEL = "Chemically separated uranium (U-238 and U-235 pattern)"
CHAIN_KEY_LABELS: Dict[str, str] = {CHAIN_JOINT_KEY: "Uranium"}
CHAIN_DISPLAY_NAMES[CHAIN_JOINT_KEY] = "Chemically separated uranium"
CHAIN_DISPLAY_NAMES_EN[CHAIN_JOINT_KEY] = "Chemically separated uranium"


def _joint_uranium_lines() -> List[Tuple[str, float, float]]:
    merged: List[Tuple[str, float, float]] = []
    for _ck in ("u238", "u235"):
        for _n, _e, _a in DECAY_CHAINS.get(_ck, {}).get(CHAIN_JOINT_VARIANT, []):
            if not any(abs(float(_e) - float(_me)) <= 0.5 for _mn, _me, _ma in merged):
                merged.append((str(_n), float(_e), float(_a)))
    return merged


DECAY_CHAINS[CHAIN_JOINT_KEY] = {CHAIN_JOINT_VARIANT: _joint_uranium_lines()}

# The merged uranium pattern is a construct of Auto Detect: it exists to judge the
# chem-sptd pattern as one sample. It is NOT offered as a chain in a manual evaluation
# and it is not accepted in --chain - manual_chain_keys() leaves it out everywhere
# the manual mode lists, asks or applies chains.
AUTO_ONLY_CHAIN_KEYS: Tuple[str, ...] = (str(CHAIN_JOINT_KEY),)


def manual_chain_keys() -> List[str]:
    """Chain keys that a manual evaluation may use (Auto Detect may use all of them)."""
    return [str(k) for k in DECAY_CHAINS.keys() if str(k) not in AUTO_ONLY_CHAIN_KEYS]
_drop_invisible_nuclide_lines()      # Roentgen-/Konversionslinien raus (Am241 u. a.)

# ---------------------------------------------------------------------------
# Fehlende Gamma-Linien aus den lokal hinterlegten Zerfallsschemata nachziehen.
# Die gepflegten Linienlisten (NUCLIDES, bipm_extra.NUCLIDES_EXTRA) nennen je
# Nuklid die gaengigen Linien - begrenzt auf wenige pro Nuklid. Die Schema-
# daten selbst (schemes_bipm.json, ausgewertet aus den BIPM-Baenden im
# Workspace) enthalten alle Gamma-Uebergange mit Intensitaet. Was dort mit
# ausreichender Intensitaet steht und in der Linienliste fehlt, wird
# nachgetragen. Beispiel Eu152: 411,1 keV (2,29 %) ist kaum schwaecher als die
# vorhandenen 443,9 keV (2,82 %) und 1085,8 keV (10,1 %) fehlt gaenzlich - ein Peak bei
# 411,5 keV fand deshalb bisher keinen Besitzer.
NUCLIDE_LINE_MIN_INTENSITY = 2.0   # Prozent je 100 Zerfaelle
NUCLIDE_LINE_MIN_ENERGY = 30.0     # keV, darunter liegt Roentgenstrahlung
#                                    (K-/L-Roentgenlinien, keine Gamma-Linien)
NUCLIDE_LINE_MAX_NEW = 6           # je Nuklid hochstens sechs neue Linien
NUCLIDE_LINE_MATCH_TOL = 2.0       # vorhanden, wenn eine Linie naeher liegt
NUCLIDE_LINE_INTENSITY: Dict[str, Dict[float, float]] = {}


def _bipm_gamma_totals(entry: Dict[str, object]) -> Dict[float, float]:
    """Summierte Gamma-Intensitaet je Uebergang (Prozent je 100 Zerfaelle)."""
    totals: Dict[float, float] = {}
    for br in (entry.get("branches") or []):
        for g in (br.get("gammas") or []):
            try:
                e = round(float(g.get("E_keV")), 1)
                p = float(g.get("P_pct"))
            except (TypeError, ValueError):
                continue
            if not math.isfinite(e) or not math.isfinite(p) or p <= 0.0:
                continue
            totals[e] = totals.get(e, 0.0) + p
    return totals


def augment_nuclide_lines_from_schemes() -> Dict[str, List[Tuple[float, float]]]:
    """Ergaenzt NUCLIDES um Linien aus schemes_bipm.json. Gibt zurueck, was
    fuer welche Nuclide nachgetragen wurde (Energie, Intensitaet in Prozent)."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "schemes_bipm.json")
    try:
        with open(path, "r", encoding="utf-8") as fh:
            schemes = json.load(fh)
    except (OSError, ValueError):
        return {}      # Schemadaten fehlen -> Listen bleiben, wie sie sind
    added: Dict[str, List[Tuple[float, float]]] = {}
    for scheme_key, entry in (schemes or {}).items():
        m = re.match(r"^([A-Za-z]+)-([0-9]+[a-z]?)$", str(scheme_key))
        if not m:
            continue
        key = m.group(1).lower() + m.group(2)
        lines = NUCLIDES.get(key)
        if lines is None:
            continue     # Nur Nuklide, die der App schon dem Namen nach bekannt sind
        totals = _bipm_gamma_totals(entry)
        if not totals:
            continue
        NUCLIDE_LINE_INTENSITY[key] = dict(totals)
        cands = sorted(
            ((e, p) for e, p in totals.items()
             if p >= NUCLIDE_LINE_MIN_INTENSITY and e >= NUCLIDE_LINE_MIN_ENERGY
             and not any(abs(e - o) <= NUCLIDE_LINE_MATCH_TOL for o in lines)),
            key=lambda t: (-t[1], t[0]))
        if not cands:
            continue
        new_lines = cands[:NUCLIDE_LINE_MAX_NEW]
        lines.extend(e for e, _p in new_lines)
        lines.sort()
        added[key] = new_lines
        # Amplituden-Balken: neue Linien bekommen ihre relative Staerke,
        # normiert auf dieselbe Referenz wie die bestehende Tabelle.
        amps = NUCLIDE_RELAMP.get(key)
        if amps:
            ref_amp = max((a for _e, a in amps), default=1.0) or 1.0
            ref_energy = max(amps, key=lambda t: t[1])[0]
            ref_int = 0.0
            for e_tot, p in totals.items():
                if abs(e_tot - ref_energy) <= NUCLIDE_LINE_MATCH_TOL:
                    ref_int = p
                    break
            if ref_int > 0.0:
                NUCLIDE_RELAMP[key] = sorted(
                    list(amps) + [(e, (p / ref_int) * ref_amp) for e, p in new_lines],
                    key=lambda t: t[0])
    return added


NUCLIDE_LINES_ADDED = augment_nuclide_lines_from_schemes()
_drop_invisible_nuclide_lines()      # auch nachgezogene Linien auf Sichtbarkeit pruefen

NUCLIDE_ALIASES: Dict[str, str] = {
    "h3": "tritiuh3", "tc99": "tc99m", "tcm": "tc99m",
}
for _key in NUCLIDES:
    _m = re.match(r"^([a-z]+?)(\d+[a-z]?)$", _key)
    if _m and _m.group(1) in ELEMENT_NAMES:
        NUCLIDE_ALIASES[ELEMENT_NAMES[_m.group(1)] + _m.group(2)] = _key


NONE_TERMS = {
    "", "none", "null", "n", "no",
    "keine", "kein", "nicht", "aus", "off",
}


def fail(message: str) -> None:
    print(f"Error: {message}", file=sys.stderr)
    sys.exit(1)


def _is_under(path: str, root: str) -> bool:
    root_abs = os.path.realpath(root)
    path_abs = os.path.realpath(path)
    return path_abs == root_abs or path_abs.startswith(root_abs + os.sep)


def parse_float(value: str) -> Optional[float]:
    s = str(value).strip()
    if not s or s.lower() in NONE_TERMS:
        return None
    if "," in s and "." not in s:
        s = s.replace(",", ".")
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def normalize_nuclide(value: Optional[str]) -> str:
    s = str(value or "").strip().lower()
    s = re.sub(r"[\s\-_]+", "", s)
    s = s.replace("caesium", "cesium")
    if s.startswith("technetium99") and not s.startswith("technetium99m"):
        s = "tc99m"
    if s in {"tc99", "tcm"}:
        s = "tc99m"
    return s


# Anzeigename eines Nuklids oder einer Zerfallsreihe: das Element-Symbol immer
# korrekt geschrieben - erster Buchstabe gross, zweiter klein ('bi214' -> 'Bi214',
# 'cs137' -> 'Cs137', 'th232' -> 'Th232', 'tc99m' -> 'Tc99m', 'u238' -> 'U238').
# Intern bleiben alle Keys klein, nur die Ausgabe (Konsole, Plot, PDF, GUI) nutzt
# diese Schreibweise. Ausnahmen: Keys, die kein Element+Masszahl-Paar sind.
NUCLIDE_DISPLAY_NAMES: Dict[str, str] = {
    "tritiuh3": "H3",      # Tritium
    "fd18": "F18",         # Fluor-18
    "lux": "LuX",          # Lutetium-K-Roentgenlinien (keine Gamma-Linien)
}


def nuclide_label(value: object) -> str:
    """'bi214' -> 'Bi214', 'TH232' -> 'Th232', 'tc99m' -> 'Tc99m'.

    Only single nuclide keys (letters + mass number) are rewritten. Anything else
    stays as it was - free text such as a full chain description is simply upper
    case, exactly as before."""
    text = str(value or "").strip()
    if not text:
        return ""
    if "+" in text:                       # merged chains, e.g. 'u238+th232'
        return "+".join(nuclide_label(part) for part in text.split("+"))
    lowered = text.lower()
    if lowered in NUCLIDE_DISPLAY_NAMES:
        return NUCLIDE_DISPLAY_NAMES[lowered]
    match = re.match(r"^([a-zA-Z]+)(\d+[a-zA-Z]*)$", text)
    if not match:
        return text.upper()
    return match.group(1).capitalize() + match.group(2).lower()


def known_nuclide_key(value: Optional[str]) -> Optional[str]:
    s = normalize_nuclide(value)
    if s in NONE_TERMS:
        return None
    s = NUCLIDE_ALIASES.get(s, s)
    return s if s in NUCLIDES else None


# --- Rollen der Einzelnuklide (--nuclide "K40:full, Cs137:roi, Bi214:overlay") ---
# full    : Peak-Suche, ROI/FWHM-Integration und Kalibrier-Anker. Standard ohne
#           gewaehlte Zerfallsreihe - genau das bisherige Verhalten.
# roi     : Peak-Suche und ROI/FWHM auf der Achse, aber KEIN Kalibrier-Anker
#           (Nuklid wird angezeigt und ausgewertet, verbiegt aber die Achse nicht).
# anchor  : nur Kalibrier-Anker - die Peak-Suche findet die Linien fuer den
#           Achsen-Fit, aber es erfolgt KEINE ROI/FWHM-Auswertung (keine Zeile
#           in roi.csv, ROI-Tabelle oder Peak-Protokoll). Entkoppelt 'calibrate'
#           von 'ROI/FWHM' (Nutzer-Wunsch 11.12.2026).
# overlay : reine Linien-Markierung ohne Peak-Suche, ohne ROI, ohne Anker.
#           Standard, wenn eine Zerfallsreihe die Achse kalibriert.
NUCLIDE_ROLE_FULL = "full"
NUCLIDE_ROLE_ROI = "roi"
NUCLIDE_ROLE_ANCHOR = "anchor"
NUCLIDE_ROLE_OVERLAY = "overlay"
NUCLIDE_ROLES = (NUCLIDE_ROLE_FULL, NUCLIDE_ROLE_ROI, NUCLIDE_ROLE_ANCHOR,
                 NUCLIDE_ROLE_OVERLAY)
NUCLIDE_ROLE_RANK = {NUCLIDE_ROLE_OVERLAY: 1, NUCLIDE_ROLE_ROI: 2,
                     NUCLIDE_ROLE_ANCHOR: 3, NUCLIDE_ROLE_FULL: 4}
NUCLIDE_ROLE_TERMS: Dict[str, str] = {
    "full": NUCLIDE_ROLE_FULL, "eval": NUCLIDE_ROLE_FULL, "evaluate": NUCLIDE_ROLE_FULL,
    "auswerten": NUCLIDE_ROLE_FULL, "voll": NUCLIDE_ROLE_FULL,
    "calib": NUCLIDE_ROLE_FULL, "kalibrieren": NUCLIDE_ROLE_FULL, "fit": NUCLIDE_ROLE_FULL,
    "anker": NUCLIDE_ROLE_FULL,
    "anchor": NUCLIDE_ROLE_ANCHOR, "calibonly": NUCLIDE_ROLE_ANCHOR,
    "kalibriernur": NUCLIDE_ROLE_ANCHOR,
    "roi": NUCLIDE_ROLE_ROI, "peak": NUCLIDE_ROLE_ROI, "messen": NUCLIDE_ROLE_ROI,
    "overlay": NUCLIDE_ROLE_OVERLAY, "mark": NUCLIDE_ROLE_OVERLAY,
    "markierung": NUCLIDE_ROLE_OVERLAY, "nur": NUCLIDE_ROLE_OVERLAY,
    "show": NUCLIDE_ROLE_OVERLAY, "display": NUCLIDE_ROLE_OVERLAY,
}
NUCLIDE_ROLE_LABELS: Dict[str, str] = {
    NUCLIDE_ROLE_FULL: "peak search + ROI + calibration anchor",
    NUCLIDE_ROLE_ROI: "peak search + ROI, no calibration anchor",
    NUCLIDE_ROLE_ANCHOR: "calibration anchor only (peak search for the axis fit, "
                         "no ROI/FWHM evaluation)",
    NUCLIDE_ROLE_OVERLAY: "overlay only (no peak search, ROI or anchor)",
}


def split_nuclide_role(term: str) -> Tuple[str, Optional[str]]:
    """'Cs137:roi' -> ('Cs137', 'roi'), 'Cs137=overlay' -> ('Cs137', 'overlay'),
    'Cs137' -> ('Cs137', None). Ein unbekannter Suffix (z. B. eine Kettenvariante
    wie 'U238:chem-sptd') haengt am Term und wird als None beantwortet."""
    text = str(term or "").strip()
    if not text:
        return "", None
    base, sep, tail = text.partition(":")
    if not sep:
        base, sep, tail = text.partition("=")
    if not sep:
        return text, None
    role = NUCLIDE_ROLE_TERMS.get(normalize_nuclide(tail))
    if role is None:
        return text, None
    return base.strip(), role


def nuclide_role(key: Optional[str], roles: Dict[str, Optional[str]],
                 has_chain: bool) -> str:
    """Wirksame Rolle eines gewaehlten Einzelnuklids: die angesagte Rolle
    (full / roi / anchor / overlay), sonst Standard (Overlay bei gewaehlter
    Zerfallsreihe, sonst volle Auswertung)."""
    role = roles.get(str(key or ""))
    if role in NUCLIDE_ROLES:
        return str(role)
    return NUCLIDE_ROLE_OVERLAY if has_chain else NUCLIDE_ROLE_FULL


def normalize_chain(value: Optional[str]) -> str:
    s = str(value or "").strip().lower()
    s = s.replace("ä", "ae").replace("ö", "oe").replace("ü", "ue")
    s = re.sub(r"[\s\-_]+", "", s)
    s = re.sub(r"(zerfallsreihe|reihe|series)$", "", s)
    return s


def known_chain_key(value: Optional[str]) -> Optional[str]:
    s = normalize_chain(value)
    if s in NONE_TERMS:
        return None
    s = CHAIN_ALIASES.get(s, s)
    if s in AUTO_ONLY_CHAIN_KEYS:      # auto-detect pattern, not a manual chain
        return None
    return s if s in DECAY_CHAINS else None


def chain_variants(chain_key: str) -> List[str]:
    order = CHAIN_VARIANT_ORDER.get(chain_key)
    if order:
        return [v for v in order if v in DECAY_CHAINS.get(chain_key, {})]
    return list(DECAY_CHAINS.get(chain_key, {}).keys())


def chain_variant_absent_keys(chain_key: str, variant: str) -> List[str]:
    """Nuclides a chain variant rules OUT of the sample (normalized keys).

    The variants of a series describe different samples, not different pictures
    of the same one: 'chemically separated uranium' has no Ra-226,
    no Pb-214 and no Bi-214 - those members were removed with the separation and
    have not grown back. Auto Detect uses this list to keep a single nuclide from
    winning against the chain variant that says it is not there
    (auto_detect_apply_sample_rules). The names come from chain_schemes.py
    ('variant_absent'), the same table the decay-chain PDF page draws."""
    ck = str(chain_key or "").strip().lower()
    cv = str(variant or "")
    if not ck or not cv or CHAIN_SCHEMES_MODULE is None:
        return []
    scheme = getattr(CHAIN_SCHEMES_MODULE, "CHAIN_SCHEMES", None) or {}
    if ck == CHAIN_JOINT_KEY:
        # the merged uranium pattern excludes what both of its halves exclude
        names: List[str] = []
        for pt_key, pt_variant in CHAIN_VARIANT_PARTNERS.get(
                (CHAIN_JOINT_KEY, CHAIN_JOINT_VARIANT), []):
            entry = scheme.get(str(pt_key)) or {}
            names = names + list(dict(entry.get("variant_absent") or {}).get(pt_variant) or [])
    else:
        entry = scheme.get(ck) or {}
        names = dict(entry.get("variant_absent") or {}).get(cv) or []
    out: List[str] = []
    for name in names:
        nk = normalize_nuclide(str(name))
        if nk and nk not in out:
            out.append(nk)
    return out


def known_chain_variant(chain_key: str, value: Optional[str]) -> Optional[str]:
    variants = chain_variants(chain_key)
    if not variants:
        return None
    s = normalize_chain(value)
    if not s or s in NONE_TERMS:
        return None
    s = CHAIN_VARIANT_ALIASES.get(s, s)
    return s if s in variants else None


# Kuratierte Standard-Grids (Auto-Fallback): bewaehrte, gut trennbare
# Anker-Linien je Kette/Variante. Wird automatisch versucht, wenn der
# generelle Ketten-Fit (alle Linien) nur warn/reject liefert.
# (u238, sec): nur die staerksten, gut trennbaren Linien fuer schwache
# U238-saekulare Spektren. Achtung: 351.9/609.3 liegen 13.6/26.1 keV neben
# den Th232-Blobs 338.3/583.2 - in Th232-dominanten Proben (Granit) matcht
# das U238-Grid sonst auf Th232-Blobs (Gespenster, kein U238-Nachweis).
# Deshalb wird das U238-sec-Grid vor Uebernahme still gegen das Th232-Grid
# kreuzgeprueft (GHOST_CHECK_AGAINST): erklaert das Th232-Grid dieselben
# Peaks besser, wird das U238-Grid verworfen. Manuell via --calib-grid ist
# das Verhalten unveraendert (kein Kreuzcheck).
CHAIN_GRIDS: Dict[Tuple[str, str], List[float]] = {
    ("th232", "default"): [77.1, 238.6, 338.3, 583.2, 2614.5],
    # U238-sec: kuratiert fuer schwache U238-Spektren inkl. Pb214 77.11 -
    # das erste dicke Signal schwacher U238-Proben ist der 77-keV-Komplex,
    # dominiert von Pb214 77.11 (relAmp 0.174, SNR > 100). Pb214 242.0 ist
    # hier bewusst NICHT im kuratierten Grid: schwache Spektren haben bei
    # Glaettung 30 keinen aufloesbaren 242-er Peak (bei --smooth <= 8
    # taucht er auf; dann matcht ihn der generelle Fit zusaetzlich).
    ("u238", "sec"): [77.1, 186.2, 295.2, 351.9, 609.3, 1120.3, 1764.5],
}

# Ketten/Varianten, deren Auto-Grid vor Uebernahme gegen konkurrierende
# kuratierte Grids geprueft wird (Ghost-Kreuzcheck, s. o.).
GHOST_CHECK_AGAINST: Dict[Tuple[str, str], List[Tuple[str, str]]] = {
    ("u238", "sec"): [("th232", "default")],
}

# Kalibrier-Teilmengen fuer linienarme Mini-Ketten (chem-sptd-Varianten): die
# Kettenkalibrierung nutzt nur diese tragfaehigen Anker; schwache Linien
# (Th234 112.8, Pa234m 766.4, Th231 84.2, U235 163.4/205.3) stoeren den
# Polynom-Fit mehr, als sie nutzen. Overlay/Annotation und NA-Kandidaten
# zeigen weiterhin ALLE Kettenlinien.
CHAIN_CALIB_LINES: Dict[Tuple[str, str], List[float]] = {
    ("u238", "chemsptd"): [43.5, 63.3, 92.4, 1001.0],
    ("u235", "chemsptd"): [143.8, 185.7],
}


def chain_lines(chain_key: str, variant: str) -> List[Tuple[str, float, float]]:
    return DECAY_CHAINS.get(chain_key, {}).get(variant, [])


def parse_chain_spec(raw: str) -> Tuple[Optional[str], Optional[str], bool]:
    """'U238:chem-sptd', 'U238=sec', 'U238 chem-sptd' -> (chain_key, variant_key, variant_ok)."""
    s = str(raw or "").strip()
    if not s:
        return None, None, False
    parts = re.split(r"[:=@]", s, maxsplit=1)
    chain_part = parts[0]
    var_part = parts[1] if len(parts) > 1 else None
    ck = known_chain_key(chain_part)
    if ck is None:
        toks = [t for t in re.split(r"[\s,;]+", chain_part) if t]
        if len(toks) >= 2:
            ck = known_chain_key(toks[0])
            if ck is not None:
                var_part = toks[1]
    if ck is None:
        return None, None, False
    variants = chain_variants(ck)
    if not variants:
        return ck, None, False
    if var_part:
        cv = known_chain_variant(ck, var_part)
        return ck, cv, cv is not None
    return ck, variants[0], True


def rel_amp_for(nuclide_key: Optional[str], energy: float) -> Optional[float]:
    """Relative Amplitude zu einer Nuklid-Linie finden (energetisch tolerant)."""
    if nuclide_key is None:
        return None
    try:
        e = float(energy)
    except (TypeError, ValueError):
        return None
    for e_ref, amp in NUCLIDE_RELAMP.get(nuclide_key, []):
        if abs(e_ref - e) <= max(0.5, 0.002 * abs(e)):
            try:
                return float(amp)
            except (TypeError, ValueError):
                return None
    return None


def median(values: List[float]) -> float:
    if not values:
        return 0.0
    vals = sorted(values)
    n = len(vals)
    mid = n // 2
    if n % 2 == 1:
        return float(vals[mid])
    return float((vals[mid - 1] + vals[mid]) / 2.0)


def std(values: List[float]) -> float:
    if len(values) < 2:
        return 0.0
    m = sum(values) / len(values)
    return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1))


def robust_std(values: List[float], center: float = 0.0) -> float:
    if not values:
        return 0.0
    return 1.4826 * median([abs(v - center) for v in values])


def smooth_counts(values: List[float], window: int = 3) -> List[float]:
    if len(values) <= 1 or window <= 1:
        return list(values)
    w = max(1, int(window))
    if w % 2 == 0:
        w += 1
    r = w // 2
    out: List[float] = []
    for i in range(len(values)):
        lo = max(0, i - r)
        hi = min(len(values), i + r + 1)
        seg = values[lo:hi]
        out.append(sum(seg) / len(seg))
    return out


def median_bin_spacing(xs: List[float]) -> float:
    if len(xs) < 2:
        return 1.0
    diffs = [b - a for a, b in zip(xs[:-1], xs[1:]) if b > a]
    return median(diffs) if diffs else 1.0


def load_two_columns(path: str, max_rows: int = 0) -> List[Tuple[float, float]]:
    if not os.path.exists(path):
        fail(f"File not found: {path}")
    limit = max(0, int(max_rows))
    values: List[Tuple[float, float]] = []
    try:
        f = open(path, "r", encoding="utf-8-sig", errors="ignore")
    except Exception as exc:
        fail(f"Could not read the file: {path} ({exc})")
    with f:
        for line in f:
            if limit > 0 and len(values) >= limit:
                break
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [p for p in re.split(r"[;\t ]+", line) if p != ""]
            if len(parts) < 2:
                parts = [p for p in re.split(r",", line) if p != ""]
            if len(parts) < 2:
                continue
            x = parse_float(parts[0])
            y = parse_float(parts[1])
            if x is None or y is None:
                continue
            values.append((x, y))
    return values


def write_csv(path: str, rows: List[Tuple[float, float]]) -> None:
    try:
        with open(path, "w", newline="", encoding="utf-8") as f:
            f.write("energy,net_counts\n")
            for x, y in rows:
                f.write(f"{x:.10g},{y:.10g}\n")
    except Exception as exc:
        fail(f"Could not write {path}: {exc}")


def _interp_y(xs: List[float], ys: List[float], target: float) -> float:
    if not xs or not ys:
        return 0.0
    if target <= xs[0]:
        return ys[0]
    if target >= xs[-1]:
        return ys[-1]
    for i in range(1, len(xs)):
        if xs[i] >= target:
            x0, x1 = xs[i - 1], xs[i]
            if x1 == x0:
                return ys[i]
            t = (target - x0) / (x1 - x0)
            return ys[i - 1] + t * (ys[i] - ys[i - 1])
    return ys[-1]


def _segment_points(
    xs: List[float], ys: List[float], lo: float, hi: float,
) -> List[Tuple[float, float]]:
    if not xs or not ys:
        return []
    n = min(len(xs), len(ys))
    xs, ys = xs[:n], ys[:n]
    lo = max(lo, xs[0])
    hi = min(hi, xs[-1])
    if hi < lo:
        lo, hi = hi, lo
    if hi - lo < 1e-12:
        return [(lo, _interp_y(xs, ys, lo))]
    pts: List[Tuple[float, float]] = [(lo, _interp_y(xs, ys, lo))]
    pts.extend((xi, yi) for xi, yi in zip(xs, ys) if lo < xi < hi)
    pts.append((hi, _interp_y(xs, ys, hi)))
    cleaned: List[Tuple[float, float]] = []
    for p in pts:
        if (
            not cleaned
            or abs(p[0] - cleaned[-1][0]) > 1e-12
            or abs(p[1] - cleaned[-1][1]) > 1e-12
        ):
            cleaned.append(p)
    return cleaned


def integrate_roi(
    xs: List[float], ys: List[float], lo: float, hi: float, method: str = "sum",
) -> float:
    if method == "sum":
        return float(sum(y for x, y in zip(xs, ys) if lo <= x <= hi))
    seg = _segment_points(xs, ys, lo, hi)
    if len(seg) < 2:
        return 0.0
    return float(sum(
        0.5 * (y0 + y1) * (x1 - x0)
        for (x0, y0), (x1, y1) in zip(seg, seg[1:]) if x1 > x0
    ))
def estimate_fwhm(
    xs: List[float],
    ys: List[float],
    peak_i: int,
    baseline: float,
    lo: Optional[float] = None,
    hi: Optional[float] = None,
    min_height: float = 0.0,
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    n = min(len(xs), len(ys))
    if peak_i is None or peak_i < 0 or peak_i >= n:
        return None, None, None
    xs, ys = xs[:n], ys[:n]
    if not math.isfinite(baseline):
        baseline = median(ys) if ys else 0.0
    peak_y = ys[peak_i]
    peak_x = xs[peak_i]
    height = peak_y - baseline
    if not math.isfinite(height) or height <= max(0.0, min_height):
        return None, None, None
    half = baseline + 0.5 * height
    if lo is None or hi is None:
        spacing = median_bin_spacing(xs)
        center_abs = abs(peak_x) if math.isfinite(peak_x) else 0.0
        span = max(5.0 * spacing, 0.1 * center_abs if center_abs > 0 else 0.0)
        lo, hi = peak_x - span, peak_x + span
    idx = [i for i in range(n) if lo <= xs[i] <= hi]
    if peak_i not in idx:
        idx = list(range(n))
    min_i = max(0, min(idx))
    max_i = min(n - 1, max(idx))
    left_x: Optional[float] = None
    for i in range(peak_i - 1, min_i - 1, -1):
        if ys[i] < half:
            if i + 1 <= peak_i and ys[i + 1] >= half and ys[i + 1] != ys[i]:
                t = min(max((half - ys[i]) / (ys[i + 1] - ys[i]), 0.0), 1.0)
                left_x = xs[i] + t * (xs[i + 1] - xs[i])
            else:
                left_x = xs[i]
            break
    right_x: Optional[float] = None
    for i in range(peak_i + 1, max_i + 1):
        if ys[i] < half:
            if i - 1 >= peak_i and ys[i - 1] >= half and ys[i] != ys[i - 1]:
                t = min(max((half - ys[i - 1]) / (ys[i] - ys[i - 1]), 0.0), 1.0)
                right_x = xs[i - 1] + t * (xs[i] - xs[i - 1])
            else:
                right_x = xs[i]
            break
    if left_x is not None and not math.isfinite(left_x):
        left_x = None
    if right_x is not None and not math.isfinite(right_x):
        right_x = None
    if left_x is None and right_x is None:
        return None, None, None
    if left_x is None and right_x is not None:
        left_x = 2.0 * peak_x - right_x
        if left_x < xs[0]:
            left_x = xs[0]
    if right_x is None and left_x is not None:
        right_x = 2.0 * peak_x - left_x
        if right_x > xs[-1]:
            right_x = xs[-1]
    if left_x is None or right_x is None:
        return None, None, None
    if right_x < left_x:
        left_x, right_x = right_x, left_x
    fwhm = right_x - left_x
    if not math.isfinite(fwhm) or fwhm <= 0:
        return None, None, None
    return float(fwhm), float(left_x), float(right_x)


def fwhm_percent_value(fwhm: Optional[float], center: Optional[float]) -> Optional[float]:
    if fwhm is None or center is None:
        return None
    try:
        f, c = float(fwhm), float(center)
    except Exception:
        return None
    if not math.isfinite(f) or not math.isfinite(c) or c <= 0 or f < 0:
        return None
    return f / c * 100.0


def format_counts(value: Optional[float]) -> Optional[str]:
    if value is None:
        return None
    try:
        v = float(value)
    except Exception:
        return None
    if not math.isfinite(v):
        return None
    return str(int(round(v)))


def estimate_peak_foot(
    xs: List[float],
    ys: List[float],
    peak_i: int,
    baseline: float = 0.0,
    sigma: float = 0.0,
    peak_y: Optional[float] = None,
    fwhm: Optional[float] = None,
    foot_fraction: float = 0.02,
    foot_sigma: float = 1.0,
    max_fwhm: float = 5.0,
    confirm: int = 3,
    smoothing: int = 5,
    min_height: float = 0.0,
) -> Tuple[Optional[float], Optional[float]]:
    n = min(len(xs), len(ys))
    if peak_i is None or peak_i < 0 or peak_i >= n:
        return None, None
    xs, ys = xs[:n], ys[:n]
    if peak_y is None:
        peak_y = ys[peak_i]
    if not math.isfinite(peak_y):
        return None, None
    if baseline is None or not math.isfinite(baseline):
        baseline = median(ys) if ys else 0.0
    height = peak_y - baseline
    if not math.isfinite(height) or height <= max(0.0, min_height):
        return None, None
    half = baseline + 0.5 * height
    if foot_fraction is None:
        foot_fraction = 0.02
    if foot_sigma is None:
        foot_sigma = 1.0
    if foot_fraction >= 0.5:
        return None, None
    noise = (
        float(foot_sigma) * sigma
        if sigma is not None and math.isfinite(sigma) and sigma > 0
        else 0.0
    )
    thresh = baseline + max(float(foot_fraction) * height, noise)
    if not math.isfinite(thresh) or thresh >= half:
        return None, None
    ys_f = smooth_counts(ys, max(1, int(smoothing))) if smoothing is not None and len(ys) > 1 else ys[:]
    peak_x = xs[peak_i]
    if not math.isfinite(peak_x):
        return None, None
    spacing = median_bin_spacing(xs)
    if (
        fwhm is not None and math.isfinite(fwhm) and fwhm > 0
        and max_fwhm is not None and float(max_fwhm) > 0
    ):
        span = float(max_fwhm) * float(fwhm)
    else:
        span = max(10.0 * spacing, abs(peak_x) * 0.2 if peak_x > 0 else 10.0 * spacing)
    lo, hi = peak_x - span, peak_x + span
    min_i = max(0, min(bisect.bisect_left(xs, lo), n - 1))
    max_i = max(0, min(bisect.bisect_right(xs, hi) - 1, n - 1))
    if max_i < min_i:
        min_i, max_i = 0, n - 1
    confirm = max(1, int(confirm))

    def _search_left(cfm: int) -> Optional[float]:
        if peak_i - 1 < min_i:
            return None
        count = 0
        start_i: Optional[int] = None
        for i in range(peak_i - 1, min_i - 1, -1):
            if ys_f[i] <= thresh:
                if count == 0:
                    start_i = i
                count += 1
                if count >= cfm and start_i is not None:
                    if start_i + 1 <= len(ys_f) - 1 and ys_f[start_i + 1] > thresh:
                        y0, y1 = ys_f[start_i], ys_f[start_i + 1]
                        if y1 != y0:
                            t = min(max((thresh - y0) / (y1 - y0), 0.0), 1.0)
                            x = xs[start_i] + t * (xs[start_i + 1] - xs[start_i])
                        else:
                            x = xs[start_i]
                    else:
                        x = xs[start_i]
                    if x < xs[0] or x >= peak_x:
                        return None
                    return float(x)
            else:
                count = 0
        return None

    def _search_right(cfm: int) -> Optional[float]:
        if peak_i + 1 > max_i:
            return None
        count = 0
        start_i: Optional[int] = None
        for i in range(peak_i + 1, max_i + 1):
            if ys_f[i] <= thresh:
                if count == 0:
                    start_i = i
                count += 1
                if count >= cfm and start_i is not None:
                    if start_i - 1 >= 0 and ys_f[start_i - 1] > thresh:
                        y0, y1 = ys_f[start_i - 1], ys_f[start_i]
                        if y1 != y0:
                            t = min(max((thresh - y0) / (y1 - y0), 0.0), 1.0)
                            x = xs[start_i - 1] + t * (xs[i] - xs[start_i - 1])
                        else:
                            x = xs[start_i]
                    else:
                        x = xs[start_i]
                    if x > xs[-1] or x <= peak_x:
                        return None
                    return float(x)
            else:
                count = 0
        return None

    left_x = _search_left(confirm)
    right_x = _search_right(confirm)

    if (left_x is None or right_x is None) and confirm > 1:
        if left_x is None:
            left_x = _search_left(1)
        if right_x is None:
            right_x = _search_right(1)

    if left_x is None and right_x is not None:
        left_x = 2.0 * peak_x - right_x
        if left_x is not None and (left_x < xs[0] or left_x >= peak_x):
            left_x = None

    if right_x is None and left_x is not None:
        right_x = 2.0 * peak_x - left_x
        if right_x is not None and (right_x > xs[-1] or right_x <= peak_x):
            right_x = None

    if left_x is None or right_x is None:
        return None, None
    if right_x < left_x:
        left_x, right_x = right_x, left_x
    if right_x - left_x <= 1e-12:
        return None, None
    return float(left_x), float(right_x)


def looks_like_local_max(
    arr: List[float], i: int, neighbor_bins: int = 3, sigma: float = 0.0
) -> bool:
    if i <= 0 or i >= len(arr) - 1:
        return False
    left = arr[max(0, i - neighbor_bins):i]
    right = arr[i + 1:min(len(arr), i + neighbor_bins + 1)]
    if not left or not right:
        return False
    tol = 0.1 * sigma if sigma > 0 else 1e-12
    return arr[i] > max(left) - tol and arr[i] > max(right) - tol


def peak_integral_significance(
    xs: List[float],
    ys: List[float],
    center: float,
    fwhm_model: Optional[float] = None,
    sideband_min_bins: int = SIDEBAND_MIN_BINS,
    min_bins: int = 6,
    max_spike_fraction: float = PEAK_INTEGRAL_MAX_SPIKE_FRACTION,
) -> Optional[Dict[str, float]]:
    """Integral-Signifikanz einer Solllinie: Ueberschuss-Counts im Peakfenster
    (Breite = erwartete FWHM) geteilt durch das Rauschen derselben Breite.

    Basis sind die UNGEGLAETTeten Netto-Counts. Der Untergrund kommt aus den
    Sidebands direkt ausserhalb des Fensters, das Rauschen aus deren Streuung -
    Poisson ueber die Fensterbreite. Ein einzelner Kanal, der den ganzen
    Ueberschuss traegt (Rauschspitze), faellt durch die Spike-Pruefung."""
    n0 = min(len(xs), len(ys))
    if n0 < 12 or center is None or not math.isfinite(float(center)):
        return None
    pts = [(float(x), float(y)) for x, y in zip(xs[:n0], ys[:n0])
           if math.isfinite(x) and math.isfinite(y)]
    if len(pts) < 12:
        return None
    pts.sort(key=lambda p: p[0])
    xs2 = [p[0] for p in pts]
    ys2 = [p[1] for p in pts]
    spacing = median_bin_spacing(xs2)
    if not spacing or spacing <= 0:
        return None
    width = float(fwhm_model) if fwhm_model is not None and float(fwhm_model) > 0 else 0.0
    if width <= 0:
        width = max(20.0 * spacing, 1.0)
    lo = float(center) - 0.5 * width
    hi = float(center) + 0.5 * width
    win = [i for i, x in enumerate(xs2) if lo <= x <= hi]
    band = max(hi - lo, float(sideband_min_bins) * spacing)
    side = [i for i, x in enumerate(xs2) if lo - band <= x < lo or hi < x <= hi + band]
    if len(win) < max(int(min_bins), 4) or len(side) < 8:
        return None
    base = median(ys2[i] for i in side)
    # Untergrund ueber dem Fenster: der Uebergang von der linken zur rechten
    # Sideband-Stufe, nicht ein Mittelwert. Ein Photopeak ragt aus beiden
    # Sidebands heraus und bleibt; eine ansteigende Kontinuum-Flanke (K40-
    # Anstieg bei 1430-1477 keV unter der Eu152-Linie 1408,0 keV) wird
    # nachgesenkt und erzeugt kein Schein-Integral.
    left_side = [ys2[i] for i in side if xs2[i] < lo]
    right_side = [ys2[i] for i in side if xs2[i] > hi]
    excess = sum(ys2[i] for i in win) - base * len(win)
    if len(left_side) >= 3 and len(right_side) >= 3 and hi > lo:
        b_lo = median(left_side)
        b_hi = median(right_side)
        ramp = (b_hi - b_lo) / (hi - lo)
        expected = sum(b_lo + ramp * (xs2[i] - lo) for i in win)
        excess = sum(ys2[i] for i in win) - expected
    if excess <= 0:
        return None
    noise = robust_std([ys2[i] for i in side], base) * math.sqrt(float(len(win)))
    if noise <= 0:
        noise = math.sqrt(max(sum(max(ys2[i], 0.0) for i in win), 1.0))
    if noise <= 0:
        return None
    spike = (max(ys2[i] for i in win) - base) / excess
    if spike > float(max_spike_fraction):
        return None
    return {
        "excess": excess, "noise": noise, "snr": excess / noise,
        "bins": float(len(win)), "baseline": base, "spike_fraction": spike,
        "window": [lo, hi],
    }


def find_local_peak_relative(
    xs: List[float],
    ys: List[float],
    center: float,
    relative_window: float = 0.1,
    threshold: float = 5.0,
    min_height: float = 0.0,
    smooth_window: int = 3,
    neighbor_bins: int = 3,
    model: Optional[ResolutionModel] = None,
    window_factors: Tuple[float, ...] = PEAK_WINDOW_FWHM_FACTORS,
    sideband_min_bins: int = SIDEBAND_MIN_BINS,
    max_drift_fwhm: float = PEAK_MAX_DRIFT_FWHM,
    raw_ys: Optional[List[float]] = None,
    integrated_min_snr: float = PEAK_INTEGRAL_MIN_SNR,
) -> Optional[Dict[str, object]]:
    """Peak-Suche mit automatischer Anpassung an die erwartete Peakbreite.

    Mehrere Kandidatenfenster (schmal zuerst) werden geprüft; das schmalste
    Fenster, das den Peak sicher erkennt, gewinnt. Baseline und Sigma werden
    aus schmalen Sidebands direkt außerhalb des Fensters geschätzt und durch
    Poisson-Rauschen nach oben begrenzt -- dadurch verfälscht das
    Compton-Kontinuum großer Peaks die Nachweisschwelle nicht mehr.
    """
    if xs is None or ys is None or len(xs) == 0 or len(ys) == 0 or center is None:
        return None
    n0 = min(len(xs), len(ys))
    raw_in = list(raw_ys)[:n0] if raw_ys is not None else None
    data = [
        (float(x), float(y),
         (float(raw_in[i]) if raw_in is not None and i < len(raw_in)
          and math.isfinite(raw_in[i]) else float("nan")))
        for i, (x, y) in enumerate(zip(xs[:n0], ys[:n0]))
        if math.isfinite(x) and math.isfinite(y)
    ]
    if not data:
        return None
    data.sort(key=lambda p: p[0])
    xs = [p[0] for p in data]
    ys = [p[1] for p in data]
    ys_raw = [p[2] for p in data]
    if raw_in is None or all(not math.isfinite(v) for v in ys_raw):
        ys_raw = []
    n = len(xs)
    ys_s = smooth_counts(ys, int(smooth_window)) if smooth_window is not None and int(smooth_window) > 1 and n > 1 else ys[:]
    spacing = median_bin_spacing(xs)
    if relative_window is None:
        relative_window = 0.1
    relative_window = abs(float(relative_window))
    fwhm_model = model.fwhm(center) if model is not None else None

    # Drift-Huerde: ein Peak darf nicht aus dem Suchfenster herauslaufen. Ohne
    # sie gewinnt bei den breiten Fenstern der starke Nachbarpeak - eine Linie
    # ohne eigenes Signal gilt dann als 'erkannt' (Lu176 88.3 keV -> Peak bei
    # 65 keV).
    # Die Grenze ist die erwartete Peakbreite, nicht ein Zehntel der Energie:
    # 10 % von 1408 keV sind 141 keV - das ist langst ein anderer Photopeak,
    # naemlich der K40-Peak bei 1460,8 keV, 78 keV neben der Eu152-Linie
    # 1408,0 keV. Eine Linie bekommt nur einen Peak, der in ihrer eigenen
    # Detektorbreite liegt; weiter entfernte Gipfel werden benannt (drift_best),
    # aber nicht der Linie zugeschlagen - kein Marker und kein ROI dort.
    drift_cap = 0.0
    if max_drift_fwhm is not None and float(max_drift_fwhm) > 0.0:
        if fwhm_model is not None and fwhm_model > 0.0:
            drift_cap = max(float(max_drift_fwhm) * float(fwhm_model), 3.0 * spacing)
        else:
            drift_cap = max(relative_window * max(abs(float(center)), 1.0),
                            10.0 * spacing)

    # --- Kandidatenfenster, schmal zuerst ---
    windows: List[Tuple[float, float]] = []
    if center > 0 and relative_window > 0:
        windows.append((center * (1.0 - relative_window), center * (1.0 + relative_window)))
    if fwhm_model is not None and fwhm_model > 0:
        for fac in window_factors:
            hw = max(0.5 * fwhm_model * float(fac), 3.0 * spacing)
            windows.append((center - hw, center + hw))
    if not windows:
        span = max(abs(center) * relative_window, 10.0 * spacing)
        windows.append((center - span, center + span))
    uniq: List[Tuple[float, float]] = []
    for lo, hi in windows:
        if hi <= lo:
            continue
        if not any(abs(lo - a) < 1e-9 and abs(hi - b) < 1e-9 for a, b in uniq):
            uniq.append((lo, hi))
    uniq.sort(key=lambda p: p[1] - p[0])

    def _evaluate(lo: float, hi: float) -> Optional[Dict[str, object]]:
        local_idx = [i for i, x in enumerate(xs) if lo <= x <= hi]
        if not local_idx:
            return None
        w = max(hi - lo, 1.0)
        band = max(w, float(sideband_min_bins) * spacing)
        left_band = [ys_s[i] for i in range(n) if lo - band <= xs[i] < lo]
        right_band = [ys_s[i] for i in range(n) if hi < xs[i] <= hi + band]
        side_vals = left_band + right_band
        if len(side_vals) < 4:
            side_vals = [ys_s[i] for i in range(n) if not (lo <= xs[i] <= hi)]
        if len(side_vals) < 4:
            side_vals = ys_s
        baseline = median(side_vals)
        sigma = robust_std(side_vals, baseline)
        if sigma <= 0:
            sigma = std(side_vals)
        sigma_p = poisson_sigma(max(baseline, 0.0))
        if sigma_p > 0:
            sigma = min(sigma, sigma_p) if sigma > 0 else sigma_p
        if sigma <= 0:
            sigma = max(1e-6, 0.01 * max((abs(v) for v in side_vals), default=1.0))
        # Gipfelwahl: der hoechste Gipfel im Fenster. Unterscheiden sich mehrere
        # *echte* Gipfel (Nachbarschaftsvergleich bestanden) nicht innerhalb des
        # Rauschabstands, gewinnt der der Solllinie naechste. Eu152 411,1 keV in
        # einer gemischten Probe: bei 391,4 keV sitzen 61,3 Counts, bei 411,5 keV 60,5 Counts -
        # derselbe Untergrund, keine Entscheidung; die Linie bekommt ihre Stelle.
        # Ein deutlich schwacherer Buckel wird nie einem staerkeren vorgezogen.
        peak_i = max(local_idx, key=lambda i: ys_s[i])
        peak_x = xs[peak_i]
        peak_y = ys_s[peak_i]
        if left_band and right_band:
            side_level = max(median(left_band), median(right_band))
        else:
            side_level = baseline
        if fwhm_model is not None and fwhm_model > 0 and spacing > 0:
            nb_eff = max(1, int(neighbor_bins), int(0.25 * fwhm_model / spacing))
        else:
            nb_eff = max(1, int(neighbor_bins))
        cands = [i for i in local_idx
                 if looks_like_local_max(ys_s, i, neighbor_bins=nb_eff, sigma=sigma)]
        if cands:
            best_h = max(ys_s[i] for i in cands)
            tie_band = max(1.0, 0.5 * float(threshold) * sigma)
            near = [i for i in cands
                    if ys_s[i] >= max(best_h - tie_band, 0.6 * best_h)]
            chosen = min(near, key=lambda i: (abs(xs[i] - float(center)), -ys_s[i]))
            if chosen != peak_i and ys_s[chosen] >= ys_s[peak_i] - tie_band:
                peak_i = chosen
                peak_x = xs[peak_i]
                peak_y = ys_s[peak_i]
        local_max = looks_like_local_max(ys_s, peak_i, neighbor_bins=nb_eff, sigma=sigma)
        prominence = peak_y - side_level
        needed = threshold * sigma
        elevated = (
            peak_y > max(0.0, min_height)
            and peak_y > baseline + needed
            and prominence > needed
        )
        fwhm, fwhm_left, fwhm_right = estimate_fwhm(
            xs, ys_s, peak_i, baseline=baseline, lo=lo, hi=hi, min_height=min_height,
        )
        # Zweite Schiene (Integral-Schiene): ein CsI-Peak ist breit - ueber
        # seine Breite sammelt sich ein Ueberschuss, der deutlich ueber dem
        # Einzelbin-Rauschen liegt, auch wenn die geglaettete Spitze die
        # Hoehe-Huerde verfehlt (schwache Probe: Co60 1332.5 keV nach 30 h).
        # Fensterbreite = gemessene FWHM, Modell-FWHM oder 3 % der Energie -
        # die groesste davon, denn ein zu schmales Fenster verwischt ein echtes
        # breites Signal (und ein zu breites verwischt Rauschen zu Pseudo-Sigma).
        integ: Optional[Dict[str, float]] = None
        integ_ok = False
        if ys_raw and len(ys_raw) == n and float(integrated_min_snr) > 0.0:
            e_abs = max(abs(float(center)), 1.0)
            width = max(float(fwhm or 0.0), float(fwhm_model or 0.0), 0.03 * e_abs)
            width = min(width, max(0.20 * e_abs, float(fwhm_model or 0.0)))
            # Der Peak muss an der Linie sitzen, nicht nur in ihrer 10-Prozent-
            # Naehe: sonst meldet das Integral die Flanke eines Nachbargipfels
            # (K40 1460.8 keV am Anstieg des 1483-keV-Buckels, die 1408,0-keV-
            # Linie am K40-Peak bei 1480 keV). Ueber die Drift-Huerde hinaus darf
            # das Integral nie gehen - sonst verlagert es die Achse.
            line_tol = 0.5 * max(0.03 * e_abs, float(fwhm_model or 0.0))
            if drift_cap > 0.0:
                line_tol = min(line_tol, drift_cap)
            # Die Integral-Schiene ist fuer breite Peaks da, deren Spitze die
            # Hoehe-Huerde verfehlt - nicht fuer einen Buckel, Dutzende keV
            # neben der Linie. Sie verlangt deshalb knapp ein Drittel der
            # erwarteten Peakbreite (und, s. unten, Ueberschuss in der Fenster-
            # mitte): die Eu152-Linie 1408,0 keV liegt auf der ansteigenden
            # Flanke des K40-Peaks, bei 1408 keV selbst sind es 1,5 Counts je
            # Kanal - das ist kein Signal, auch nicht ueber 215 Kanale integriert.
            if float(fwhm_model or 0.0) > 0.0:
                line_tol = min(
                    line_tol,
                    PEAK_INTEGRAL_MAX_DRIFT_FRACTION * float(fwhm_model))
            # Ein Photopeak hat die Breite des Detektors. Ein breiter Sockel
            # ( Kontinuum-Stufe ) bringt viel Integral, bleibt aber schmal
            # gemessen - der Formcheck haelt solche Stufen draussen.
            width_ok = (fwhm is None) or (
                float(fwhm) >= 0.5 * max(float(fwhm_model or 0.0), 0.02 * e_abs))
            # Auch die Integral-Schiene verlangt an der Linie selbst einen
            # Hoehe-Ueberschuss, wenn auch nur die Haelfte der eigentlichen
            # Huerde: ein Peak muss als Buckel zu sehen sein. Die Kontinuum-
            # Stufe bei 1408 keV (1,5 Counts je Kanal, ansteigende K40-Flanke)
            # erfuellt das nicht - Integration ueber hundert Kanaele macht aus
            # einem Anstieg keinen Photopeak.
            # Vergleichs-Untergrund der Hohenpruefung: die *guenstigere*
            # Sideband-Stufe. Der Nachbarpeak 1173,2 keV hebt die linke Sideband
            # der Co60-Linie 1332,5 keV - sein Compton-Sockel darf nicht als
            # Untergrund dieses Peaks gelten.
            side_low = side_level
            if left_band and right_band:
                side_low = min(median(left_band), median(right_band))
            half_needed = 0.5 * needed
            height_hint = bool(
                peak_y > float(baseline) + half_needed
                and (peak_y - side_low) > half_needed)
            if width_ok and height_hint and abs(peak_x - float(center)) <= line_tol:
                cand = peak_integral_significance(
                    xs, ys_raw, peak_x, width,
                    sideband_min_bins=sideband_min_bins)
                if cand is not None and float(cand["snr"]) >= float(integrated_min_snr):
                    # Der Ueberschuss muss in der Mitte der Linie sitzen, nicht
                    # nur in ihrem Fenster: die Haelfte der Breite muss denselben
                    # Ueberschuss tragen. Sonst sammelt das Fenster die Flanke
                    # eines Nachbargipfels ein - die K40-Flanke bei 1430-1477 keV
                    # hob die Eu152-Linie 1408,0 keV auf 5,6 sigma, obwohl dort
                    # 1,5 Counts pro Kanal liegen (Rechenwert, kein Peak).
                    core = peak_integral_significance(
                        xs, ys_raw, peak_x, 0.5 * width,
                        sideband_min_bins=sideband_min_bins)
                    core_ok = bool(
                        core is not None
                        and float(core["snr"]) >= 0.5 * float(cand["snr"]))
                    if core_ok:
                        integ = cand
                        integ_ok = True
        via_integral = bool(integ_ok and not elevated)
        detected = bool(local_max and (elevated or integ_ok))
        significance = (prominence / needed) if needed > 0 else 0.0
        half_y = baseline + 0.5 * (peak_y - baseline) if fwhm is not None else None
        return {
            "peak_i": peak_i, "peak_x": peak_x, "peak_y": peak_y,
            "lo": lo, "hi": hi, "baseline": baseline, "sigma": sigma,
            "needed_height": needed, "peak_height": prominence,
            "local_max": local_max, "detected": detected,
            "significance": significance, "fwhm": fwhm,
            "fwhm_left": fwhm_left, "fwhm_right": fwhm_right,
            "fwhm_half_y": half_y, "fwhm_model": fwhm_model,
            "neighbor_bins_used": nb_eff,
            "peak_elevated": elevated, "via_integral": via_integral,
            "integral_snr": (float(integ["snr"]) if integ is not None else None),
            "integral_excess": (float(integ["excess"]) if integ is not None else None),
            "integral_sigma": (float(integ["noise"]) if integ is not None else None),
            "integral_bins": (int(integ["bins"]) if integ is not None else None),
        }

    best: Optional[Dict[str, object]] = None
    drift_best: Optional[Dict[str, object]] = None
    for lo, hi in uniq:
        att = _evaluate(lo, hi)
        if att is None:
            continue
        if drift_cap > 0.0 and abs(float(att["peak_x"]) - float(center)) > drift_cap:
            if drift_best is None or float(att["significance"]) > float(drift_best["significance"]):
                drift_best = att
            continue
        if best is None or att["significance"] > best["significance"]:
            best = att
        if att["detected"]:
            best = att   # schmalstes Fenster, das sicher erkennt, gewinnt
            break

    drift_only = False
    if best is None and drift_best is not None:
        # Ausschliesslich ein Peak ausserhalb der Drift-Grenze gefunden: nicht
        # als Treffer an der Linie werten, aber im Log nennen.
        best = dict(drift_best)
        best["detected"] = False
        best["local_max"] = False
        drift_only = True

    if best is None:
        span = max(abs(center) * relative_window, 10.0 * spacing)
        return make_annotation(
            x=center, label=f"expected {center:.1f}",
            window=[center - span, center + span],
        )

    peak_i = int(best["peak_i"])
    peak_x = float(best["peak_x"])
    peak_y = float(best["peak_y"])
    detected = bool(best["detected"])
    local_max = bool(best["local_max"])
    if detected or local_max:
        x_out = peak_x
        y_out = peak_y
    else:
        x_out = center
        y_out = None
    position_method = "bin"
    if detected or local_max:
        x_refined, method = refine_peak_position(
            xs, ys_s, peak_i, baseline=float(best["baseline"]), fwhm=best["fwhm"],
        )
        if x_refined is not None and method != "none":
            x_out = x_refined
            position_method = method
    return {
        "x": x_out, "y": y_out, "detected": detected,
        "label": f"expected {center:.1f}",
        "baseline": best["baseline"], "sigma": best["sigma"],
        "local_max": local_max, "has_window": True,
        "window": [best["lo"], best["hi"]],
        "x_bin": peak_x, "position_method": position_method,
        "fwhm": best["fwhm"], "fwhm_left": best["fwhm_left"],
        "fwhm_right": best["fwhm_right"], "fwhm_half_y": best["fwhm_half_y"],
        "peak_index": peak_i, "needed_height": best["needed_height"],
        "peak_height": best["peak_height"], "fwhm_model": best["fwhm_model"],
        "peak_elevated": bool(best.get("peak_elevated")),
        "via_integral": bool(best.get("via_integral")) and not drift_only,
        "integral_snr": best.get("integral_snr"),
        "integral_excess": best.get("integral_excess"),
        "integral_sigma": best.get("integral_sigma"),
        "integral_bins": best.get("integral_bins"),
        # Auch dann, wenn ein schwacher Buckel innerhalb der Driftgrenze lag:
        # der weit entfernte Gipfel wird genannt, damit klar ist, wo das
        # Signal wirklich sitzt (Eu152 1408,0 keV -> K40-Peak bei 1486,3 keV).
        "drift_peak_x": (float(drift_best["peak_x"])
                         if drift_best is not None and not (detected or local_max)
                         else None),
        "drift_keV": (abs(float(drift_best["peak_x"]) - float(center))
                      if drift_best is not None and not (detected or local_max)
                      else None),
    }


def refine_peak_position(
    xs: List[float],
    ys: List[float],
    peak_i: Optional[int],
    baseline: Optional[float] = None,
    fwhm: Optional[float] = None,
    max_shift_bins: float = 2.0,
) -> Tuple[Optional[float], str]:
    """Peakort unterhalb der Bin-Aufloesung bestimmen.

    Standard: gewichteter Schwerpunkt (Centroid) ueber das Intervall +/- FWHM/2,
    gewichtet mit den Counts ueber der Baseline. Fallback: parabolische
    Dreipunkt-Interpolation, dann das Bin-Maximum.
    """
    n = min(len(xs), len(ys))
    if n == 0 or peak_i is None:
        return None, "none"
    i = int(max(0, min(int(peak_i), n - 1)))
    peak_x = float(xs[i])
    spacing = median_bin_spacing(xs)
    if not math.isfinite(spacing) or spacing <= 0:
        spacing = 1.0
    if fwhm is not None and math.isfinite(fwhm) and fwhm > 0:
        half = 0.5 * float(fwhm)
    else:
        half = 2.0 * spacing
    half = max(half, spacing)
    base = float(baseline) if (baseline is not None and math.isfinite(baseline)) else 0.0

    # 1) Centroid ueber die Peakbreite (robust gegen Rauschen, nutzt alle Bins)
    idxs = [k for k in range(n) if abs(float(xs[k]) - peak_x) <= half]
    if len(idxs) >= 3:
        wsum = xw = 0.0
        for k in idxs:
            w = float(ys[k]) - base
            if w > 0.0:
                wsum += w
                xw += w * float(xs[k])
        if wsum > 0.0:
            centroid = xw / wsum
            if math.isfinite(centroid) and abs(centroid - peak_x) <= max_shift_bins * spacing:
                return centroid, "centroid"

    # 2) Parabolische Interpolation durch die drei Peak-Bins
    if 0 < i < n - 1:
        y0, y1, y2 = float(ys[i - 1]), float(ys[i]), float(ys[i + 1])
        denom = y0 - 2.0 * y1 + y2
        if denom < 0.0:
            shift = 0.5 * (y0 - y2) / denom
            if math.isfinite(shift) and abs(shift) <= 1.0:
                return peak_x + shift * spacing, "parabolic"

    return peak_x, "bin"


def _sorted_series(energies: List[float], nets: List[float]) -> Tuple[List[float], List[float]]:
    pairs = sorted(
        ((float(x), float(y)) for x, y in zip(energies, nets)
         if math.isfinite(x) and math.isfinite(y)),
        key=lambda p: p[0],
    )
    return [p[0] for p in pairs], [p[1] for p in pairs]


# Standard-Felder einer Peak-Annotation; alle Auswerter lesen diese Dicts.
_ANN_DEFAULTS: Dict[str, object] = dict(
    x=None, y=None, detected=False, local_max=False, overlay=False,
    mark_only=False, chain=None, variant=None, color=None, rel_amp=None,
    has_window=False, window=None, label="", expected_energy=None,
    compton_band=None, compton_band_owner=False, compton_marker=False,
    compton_band_label=None,
    peak_text="", peak_index=None, baseline=None, sigma=None, nuclide_key=None,
    fwhm=None, fwhm_left=None, fwhm_right=None, fwhm_half_y=None,
    no_calib=False,
)


def make_annotation(**kw: object) -> Dict[str, object]:
    a = dict(_ANN_DEFAULTS)
    a.update(kw)
    return a


def determine_calibration_offset(
    annotations: List[Dict[str, object]],
    max_offset_keV: float = 50.0,
    max_offset_fraction: float = 0.10,
    min_sigma: float = 1e-9,
) -> Tuple[float, Optional[str]]:
    """Kalibrierten Offset (keV) aus allen sicher erkannten Referenzpeaks bestimmen.

    Nur Annotationen mit detected=True und bekannter Soll-Energie; Overlay-
    Markierungen werden übersprungen. Median der Offsets (expected - found)
    als robuster Schätzwert; Ausreißer und unplausible Offsets verworfen.
    """
    candidates: List[Tuple[float, float, str]] = []  # (offset, expected, label)
    for a in annotations:
        if not a.get("detected") or a.get("mark_only") or a.get("overlay"):
            continue
        if a.get("no_calib"):
            continue
        exp, found = a.get("expected_energy"), a.get("x")
        if exp is None or found is None:
            continue
        try:
            exp_f, found_f = float(exp), float(found)
        except (TypeError, ValueError):
            continue
        if not (math.isfinite(exp_f) and math.isfinite(found_f)) or exp_f <= 0:
            continue
        candidates.append((exp_f - found_f, exp_f, str(a.get("label", "Peak"))))

    if not candidates:
        return 0.0, None

    offsets = [c[0] for c in candidates]
    med = median(offsets)

    # Ausreißer verwerfen: Abweichung vom Median über Toleranz.
    spread = max(
        2.0 * robust_std(offsets, med),
        0.05 * max(abs(o) for o in offsets),
        min_sigma,
    )
    good = [c for c in candidates if abs(c[0] - med) <= spread] or candidates

    offset = median([c[0] for c in good])

    # Absolute Plausibilitätsgrenze.
    if abs(offset) > max_offset_keV:
        return 0.0, None

    # Relative Grenze bezogen auf die Referenzenergie.
    ref_expected = median([c[1] for c in good])
    if ref_expected > 0 and abs(offset) > max_offset_fraction * ref_expected:
        return 0.0, None

    # Label des Peaks, der am nächsten am Median liegt.
    label = min(good, key=lambda c: abs(c[0] - offset))[2]
    return float(offset), label


# ---------------------------------------------------------------------------
# Kalibrier-Anker bei Einzelnukliden: Plausibilitaet jedes Vorschlags, ein
# Anker pro Peak, Mehrheits-Cluster und (ab drei Ankern) eine Achsenkurve.
# Die Kettenkalibrierung unten bleibt davon unberuehrt.
# ---------------------------------------------------------------------------
CALIB_ANCHOR_TOL_MIN_KEV = 3.0      # Streuung, die ein Peak noch zulaesst
CALIB_ANCHOR_TOL_FWHM = 0.40        # ... oder 40 % der gemessenen Peakbreite
CALIB_ANCHOR_TOL_FRACTION = 0.008   # ... oder 0,8 % der Linienenergie
CALIB_CURVE_MIN_ANCHORS = 3         # ab drei Ankern darf eine Kurve versucht werden
CALIB_CURVE_MIN_SPREAD_KEV = 250.0  # die Anker muessen weit auseinander liegen
CALIB_GAIN_TOLERANCE = 0.03         # Achsensteigung 1.00 +- 3 %: eine Stauchung der Achse
                                    # um mehrere Prozent ist eine Aussage ueber den ganzen
                                    # Bereich und darf nicht von ein paar schwachen Linien kommen
CALIB_CURVE_IMPROVEMENT = 0.60      # Kurven-RMS muss unter 60 % des Offset-RMS sinken
CALIB_VOTE_RADIUS_FWHM = 2.5        # Peaksuche um eine Linie: 2,5 Peakbreiten ...
CALIB_VOTE_RADIUS_FRACTION = 0.05   # ... oder 5 % der Linienenergie
CALIB_VOTE_MAX_PER_LINE = 3         # drei naechste Peaks: jede Linie darf dreimal stimmen
CALIB_VOTE_MAX_SNR = 30.0           # Signalstaerke als Gewicht, nach oben begrenzt
CALIB_MATCH_TOL_KEV = 15.0          # eine Linie gilt als getroffen, wenn ...
CALIB_MATCH_TOL_FWHM = 0.50         # ... sie innerhalb einer halben Peakbreite liegt
CALIB_VOTE_COMBO_CAP = 3000         # hochstens so viele Kombinationen werden probiert


def calibration_anchor_tolerance(fwhm: float, expected: float) -> float:
    """Wie weit ein Peak von der Soll-Linie abliegen darf, damit er als
    Kalibrier-Anker taugt: Groessenordnung der Peakbreite, nicht ein starrer
    Wert - eine 40 keV breite Linie kann nur grob kalibrieren."""
    return max(
        CALIB_ANCHOR_TOL_MIN_KEV,
        CALIB_ANCHOR_TOL_FWHM * max(float(fwhm or 0.0), 0.0),
        CALIB_ANCHOR_TOL_FRACTION * abs(float(expected)),
    )


def calibration_anchor_weight(ann: Dict[str, object]) -> float:
    """Vertrauenswert eines Ankers: Peak-SNR mal Linienstaerke (nach oben
    begrenzt, damit ein einziger Riesengipfel nicht alles allein bestimmt)."""
    snr = annotation_peak_snr(ann)
    if snr <= 0.0:
        snr = float(ann.get("integral_snr") or 0.0)
    amp = float(ann.get("rel_amp") or 0.0)
    return max(0.3, min(snr, 60.0)) * (0.3 + min(max(amp, 0.0), 1.0))


def collect_calibration_anchors(
    annotations: List[Dict[str, object]],
    max_offset_keV: float = 50.0,
    max_offset_fraction: float = 0.10,
) -> Tuple[List[Dict[str, object]], List[Tuple[str, float, float]]]:
    """Paare (Peakort -> Literatur-Linie) als Kalibrier-Anker einsammeln.

    Zwei Regeln, die zusammen den Fehler bei mehreren Nukliden vermeiden:

    1. Plausibilitaet pro Vorschlag. Eine Linie, die erst Dutzende keV neben
       dem Peak liegt, ist keine Achsenkorrektur, sondern eine Fehlzuordnung:
       die K40-Linie bei 1460.8 keV liegt 17 keV neben ihrem Peak, die
       Eu152-Linie 1408.0 keV 70 keV daneben. Bisher wurde nur der *gemittelte*
       Offset an der Plausibilitaetsgrenze gemessen - ein einzelner
       unmoeglicher Vorschlag konnte deshalb im Median landen und die ganze
       Achse verschieben.
    2. Ein Anker pro Peak. Sitzen zwei Linien auf demselben Gipfel (der
       Am241-Roentgenkomplex bei 33.2 und 43.4 keV), zaehlt derselbe Peak
       sonst doppelt - es gewinnt die Linie, die den Peak am besten erklaert.

    Rueckgabe: (Anker, verworfene Vorschlaege). Anker = Dict mit x, expected,
    offset, fwhm, weight, label, nuclide. Verworfen = (label, Peakort, Abstand).
    """
    raw: List[Dict[str, object]] = []
    rejected: List[Tuple[str, float, float]] = []
    for a in annotations:
        if not a.get("detected") or a.get("mark_only") or a.get("overlay"):
            continue
        if a.get("no_calib"):
            continue  # Nuklid ohne Kalibrier-Rolle: kein Anker, kein Vorschlag
        exp, found = a.get("expected_energy"), a.get("x")
        if exp is None or found is None:
            continue
        try:
            exp_f, found_f = float(exp), float(found)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(exp_f) or not math.isfinite(found_f) or exp_f <= 0:
            continue
        offset = exp_f - found_f
        label = str(a.get("label") or "Peak")
        # Vorschlag nur annehmbar, wenn er selbst innerhalb der Achsentoleranz
        # bleibt - relativ zur Linienenergie und absolut.
        if abs(offset) > max_offset_keV or abs(offset) > max_offset_fraction * exp_f:
            rejected.append((label, found_f, offset))
            continue
        fwhm = 0.0
        try:
            fwhm = float(a.get("fwhm") or 0.0)
        except (TypeError, ValueError):
            fwhm = 0.0
        raw.append({
            "x": found_f, "expected": exp_f, "offset": offset, "fwhm": fwhm,
            "weight": calibration_anchor_weight(a), "label": label,
            "nuclide": str(a.get("nuclide_key") or label.split()[0]),
        })

    raw.sort(key=lambda c: float(c["x"]))
    anchors: List[Dict[str, object]] = []
    for c in raw:
        if anchors:
            prev = anchors[-1]
            reach = max(2.0, 0.6 * max(float(c["fwhm"]), float(prev["fwhm"])))
            if abs(float(c["x"]) - float(prev["x"])) <= reach:
                # Derselbe Peak: die Linie mit dem kleineren Abstand gewinnt.
                if abs(float(c["offset"])) < abs(float(prev["offset"])):
                    anchors[-1] = c
                continue
        anchors.append(c)
    return anchors, rejected


def build_calibration_votes(
    annotations: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel] = None,
    max_offset_keV: float = 50.0,
) -> List[Dict[str, object]]:
    """Stimmzettel fuer den Achsenfit: jede gewaehlte Linie und ihre naechsten Peaks.

    Anders als die Anker (die aus der Peak-Suche der Linie selbst stammen) kommt
    diese Peakliste unabhaengig von den Linien zustande. Eine Linie kann deshalb
    auch einen Peak vorschlagen, der weiter als ihr Suchfenster entfernt ist -
    der Fit entscheidet, ob das zu den anderen Linien passt.
    """
    votes: List[Dict[str, object]] = []
    for a in annotations:
        if a.get("no_calib"):
            continue  # Nuklid ohne Kalibrier-Rolle stimmt nicht ueber die Achse ab
        exp = a.get("expected_energy")
        if exp is None:
            continue
        e = float(exp)
        if e <= 0.0:
            continue
        label = str(a.get("label") or f"{e:.1f} keV")
        fwhm = float(model.fwhm(e)) if model is not None else 0.06 * max(e, 1.0)
        reach = max(
            3.0,
            CALIB_VOTE_RADIUS_FWHM * max(fwhm, 0.0),
            CALIB_VOTE_RADIUS_FRACTION * e,
        )
        # Dasselbe Mass wie bei den Ankern: ein Vorschlag, der weiter als
        # --calib-max-offset daneben liegt, gilt als unsinnige Zuordnung.
        reach = min(reach, max(3.0, float(max_offset_keV)))
        amp = max(0.0, min(float(a.get("rel_amp") or 0.0), 1.0))
        cands = [
            p for p in peaks
            if float(p.get("snr", 0.0)) >= 5.0
            and abs(float(p.get("x_centroid") or p.get("x") or 0.0) - e) <= reach
        ]
        cands.sort(key=lambda p: abs(float(p.get("x_centroid") or p.get("x") or 0.0) - e))
        for p in cands[:CALIB_VOTE_MAX_PER_LINE]:
            x = float(p.get("x_centroid") or p.get("x") or 0.0)
            votes.append({
                "x": x,
                "expected": e,
                "label": label,
                "nuclide": str(a.get("nuclide_key") or label.split()[0]),
                "weight": max(0.5, min(float(p.get("snr", 5.0)), CALIB_VOTE_MAX_SNR))
                * (0.25 + amp),
            })
    return votes


def calibration_curve_from_votes(
    votes: List[Dict[str, object]],
    offset0: float,
    model: Optional[ResolutionModel] = None,
    max_degree: int = 2,
    axis_lo: float = 0.0,
    axis_hi: float = 0.0,
    max_offset_keV: float = 50.0,
    max_offset_fraction: float = 0.10,
) -> Optional[Dict[str, object]]:
    """Polynom-RANSAC ueber die Stimmzettel - gleiches Prinzip wie bei den Ketten.

    k = Grad+1 Linien werden kombiniert, das Polynom gefittet und gezaehlt, wie
    viele andere Linien innerhalb ihrer halben Peakbreite dazupassen. Ein Peak
    kann nur eine Linie bestaetigen, mehrere Stimmen am selben Peak zaehlen also
    einmal. Eine Kurve gewinnt nur, wenn sie mehr Linien erklaert als der
    konstante Offset und dieselben Linien besser trifft als der Offset.
    """
    if not votes or int(max_degree) < 1:
        return None

    def tol_for(x: float) -> float:
        f = (float(model.fwhm(x)) if model is not None else 0.0) or 0.06 * max(float(x), 1.0)
        return max(2.0, min(CALIB_MATCH_TOL_FWHM * f, max(2.0, CALIB_MATCH_TOL_KEV)))

    def shift_ok(x: float) -> float:
        # Achsenkorrektur grossenzuordentlich: unten ein Sockel (Versatz), oben
        # ein Anteil (Gain-Fehler). Ein 13 keV-Fehler bei 40 keV waere Unsinn.
        return max(
            min(12.0, float(max_offset_keV)),
            float(max_offset_fraction) * abs(float(x)) * 0.8,
        )

    def support(coef: List[float]) -> Tuple[List[Dict[str, object]], float, List[float]]:
        """Getroffene Stimmen, nach Peaks gebuendelt: (Gruppen, Gewicht, Peaklagen)."""
        hit = [
            v for v in votes
            if abs(float(v["expected"]) - _poly_eval(coef, float(v["x"]))) <= tol_for(float(v["x"]))
        ]
        groups: List[List[Dict[str, object]]] = []
        for v in sorted(hit, key=lambda v: float(v["x"])):
            if groups and float(v["x"]) - float(groups[-1][-1]["x"]) <= max(
                2.0, tol_for(float(v["x"]))
            ):
                groups[-1].append(v)
            else:
                groups.append([v])
        reps = [max(g, key=lambda v: float(v["weight"])) for g in groups]
        wsum = sum(float(r["weight"]) for r in reps)
        return reps, wsum, [float(r["x"]) for r in reps]

    off_reps, weight_offset, off_xs = support([float(offset0), 1.0])

    def same_peak(x: float, others: List[float]) -> bool:
        return any(abs(float(x) - float(o)) <= max(2.0, tol_for(float(x))) for o in others)
    best: Optional[Dict[str, object]] = None
    for deg in range(1, max(1, min(int(max_degree), 2)) + 1):
        k = deg + 1
        combos = list(itertools.combinations(range(len(votes)), k))
        if len(combos) > CALIB_VOTE_COMBO_CAP:
            combos = combos[:: len(combos) // CALIB_VOTE_COMBO_CAP + 1]
        for combo in combos:
            sel = [votes[i] for i in combo]
            if len({str(v["nuclide"]) for v in sel}) < k:
                continue
            coef, _kept, _rms = _robust_polyfit(
                [(float(v["x"]), float(v["expected"]), float(v["weight"])) for v in sel], deg
            )
            if coef is None:
                continue
            # Einlaufrunde: das Polynom erneut ueber alle getroffenen Stimmen
            # fitten (Standard beim RANSAC) - das glaettet einzelneAusreisser
            # und macht aus zwei Samples eine Ausgleichskurve.
            for _ in range(2):
                reps, _w_iter, _x_iter = support(coef)
                if not reps:
                    break
                refined, _rkept, _rrms = _robust_polyfit(
                    [(float(v["x"]), float(v["expected"]), float(v["weight"])) for v in reps], deg
                )
                if refined is None or all(
                    abs(float(a) - float(b)) <= 1e-7 for a, b in zip(refined, coef)
                ):
                    coef = refined if refined is not None else coef
                    break
                coef = refined
            reps, wsum, xs = support(coef)
            # Mehr getroffene Peaks als die Kurve Freiheitsgrade hat: eine
            # Gerade durch zwei Punkte geht immer durch beide.
            if len(reps) < max(k + 1, CALIB_CURVE_MIN_ANCHORS):
                continue
            if len({str(v["nuclide"]) for v in reps}) < 2:
                continue
            if max(xs) - min(xs) < CALIB_CURVE_MIN_SPREAD_KEV:
                continue
            lo, hi = min(xs), max(xs)
            if not _poly_monotone(coef, min(float(axis_lo), lo), max(float(axis_hi), hi)):
                continue
            s_lo, s_hi = _poly_slope_range(coef, lo, hi)
            if s_lo < 1.0 - CALIB_GAIN_TOLERANCE or s_hi > 1.0 + CALIB_GAIN_TOLERANCE:
                continue
            if any(abs(_poly_eval(coef, x) - x) > shift_ok(x) for x in xs):
                continue
            corrections = [abs(_poly_eval(coef, x) - x) for x in xs]
            if max(corrections) - min(corrections) < 3.0:
                continue  # die Kurve ist praktisch ein Offset - dann bleibt es dabei
            if best is not None and wsum <= float(best["weight"]) + 1e-9:
                continue
            if wsum + 1e-9 < weight_offset:
                continue  # der Offset trifft bereits mehr Peaks
            # Vergleich auf denselben Peaks: die Kurve muss die Linien, die der
            # Offset schon trifft, mindestens so gut treffen. Sonst ist sie ein
            # Kompromiss, der gut belegte Linien opfert, um ein paar mehr
            # Kandidaten abzusahnen.
            curve_xs = [float(r["x"]) for r in reps]
            if any(not same_peak(float(o["x"]), curve_xs) for o in off_reps):
                continue
            inter = [r for r in reps if same_peak(float(r["x"]), off_xs)]
            wsum = wsum or 1.0
            if inter:
                w_int = sum(float(r["weight"]) for r in inter) or 1.0
                rms_curve = math.sqrt(
                    sum(float(r["weight"])
                        * (float(r["expected"]) - _poly_eval(coef, float(r["x"]))) ** 2
                        for r in inter) / w_int
                )
                rms_offset = math.sqrt(
                    sum(float(r["weight"])
                        * (float(r["expected"]) - (float(r["x"]) + float(offset0))) ** 2
                        for r in inter) / w_int
                )
                if rms_curve > CALIB_CURVE_IMPROVEMENT * max(rms_offset, 0.5):
                    continue
            else:
                rms_curve = math.sqrt(
                    sum(float(v["weight"])
                        * (float(v["expected"]) - _poly_eval(coef, float(v["x"]))) ** 2
                        for v in reps) / wsum
                )
            best = {
                "degree": int(deg),
                "coef": coef,
                "matched": reps,
                "rms": float(rms_curve),
                "weight": float(wsum),
            }
    return best


def _calib_take_vote(
    result: Dict[str, object], vote_best: Optional[Dict[str, object]]
) -> Dict[str, object]:
    """Achsenkurve aus der unabhaengigen Peakliste uebernehmen, falls vorhanden."""
    if not vote_best:
        return result
    coef = [float(c) for c in vote_best["coef"]]
    deg = int(vote_best["degree"])
    got = list(vote_best["matched"])
    anchors = list(result.get("anchors") or [])

    def fits(a: Dict[str, object]) -> bool:
        tol = max(
            calibration_anchor_tolerance(float(a.get("fwhm") or 0.0), float(a["expected"])),
            CALIB_MATCH_TOL_KEV,
        )
        return abs(float(a["expected"]) - _poly_eval(coef, float(a["x"]))) <= tol

    nuclides = {str(v["nuclide"]) for v in got}
    ref = next(
        (a for a in sorted(anchors, key=lambda a: -float(a["weight"])) if fits(a)), None
    )
    if ref is None:
        ref = max(got, key=lambda v: float(v["weight"]))
    result["degree"] = int(deg)
    result["coef"] = coef
    result["offset"] = _poly_eval(coef, float(ref["x"])) - float(ref["x"])
    result["label"] = str(ref["label"])
    result["rms"] = float(vote_best["rms"])
    result["model"] = (
        f"polynomial degree {deg} over {len(got)} lines from {len(nuclides)} nuclides"
    )
    result["conflict"] = True
    result["dropped"] = [
        (str(a["label"]), float(a["x"]), float(a["offset"]))
        for a in anchors if not fits(a)
    ]
    return result


def calibration_offset_from_votes(
    votes: List[Dict[object, object]],
    model: Optional[ResolutionModel] = None,
    max_offset_keV: float = 50.0,
    max_offset_fraction: float = 0.10,
) -> Optional[Dict[str, object]]:
    """Konstanter Achsenversatz aus den Stimmen der unabhaengigen Peakliste.

    Fuer den Fall, dass keine Linie einen Peak in ihrer eigenen Detektorbreite
    hat - etwa eine Probe mit grobem Achsenfehler (Co60: die Peaks sitzen 37 keV
    unter ihren Solllinien). Dann bleibt der Blick von aussen: jede Linie stimmt
    ueber die unabhaengige Peakliste ab, welchen Peak sie sich als ihren
    vorstellt (hochstens --calib-max-offset weit weg). Ein Versatz wird
    angenommen, wenn mindestens zwei verschiedene Peaks ihm zustimmen.
    """
    cand: List[Dict[str, object]] = []
    for v in votes or []:
        try:
            x = float(v["x"])
            e = float(v["expected"])
        except (TypeError, ValueError, KeyError):
            continue
        if not math.isfinite(x) or not math.isfinite(e) or e <= 0.0:
            continue
        off = e - x
        if abs(off) > max_offset_keV or abs(off) > max_offset_fraction * max(abs(e), 1.0):
            continue
        cand.append({
            "x": x, "expected": e, "offset": off,
            "weight": max(0.5, float(v.get("weight") or 1.0)),
            "label": str(v.get("label") or f"{e:.1f} keV"),
            "nuclide": str(v.get("nuclide") or ""),
        })
    if len(cand) < 2:
        return None

    def tol_of(x: float) -> float:
        f = float(model.fwhm(x)) if model is not None else 0.0
        return max(2.0, min(0.5 * f if f > 0 else 15.0, 15.0))

    best: Optional[Tuple[Tuple[float, int, int, float], List[Dict[str, object]]]] = None
    for c in cand:
        tol_c = tol_of(float(c["x"]))
        group = [d for d in cand
                 if abs(float(d["offset"]) - float(c["offset"])) <= max(tol_c, tol_of(float(d["x"])))]
        peaks = {round(float(d["x"]), 1) for d in group}
        lines = {str(d["label"]) for d in group}
        if len(peaks) < 2 or len(lines) < 2:
            continue      # ein Peak oder eine Linie darf die Achse nicht verbiegen
        offs = [float(d["offset"]) for d in group]
        mean_x = sum(float(d["x"]) for d in group) / len(group)
        f_mean = float(model.fwhm(mean_x)) if model is not None else 0.0
        # Die Linien muessen sich einig sein: ein Achsenversatz ist eine
        # Achsenaussage, keine Anpassung von Peak zu Peak. Co60: +35,9 und
        # +36,1 keV - einig auf 0,2 keV. Eu152 allein in einer gemischten Probe: -23,2 und
        # -34,1 keV - uneinig, also kein Beleg.
        if max(offs) - min(offs) > max(3.0, 0.10 * (f_mean if f_mean > 0 else 30.0)):
            continue
        score = (
            sum(float(d["weight"]) for d in group),
            len(peaks),
            len(lines),
            -abs(float(c["offset"])),
        )
        if best is None or score > best[0]:
            best = (score, group)
    if best is None:
        return None
    group = best[1]
    wsum = sum(float(d["weight"]) for d in group) or 1.0
    off = sum(float(d["weight"]) * float(d["offset"]) for d in group) / wsum
    rms = math.sqrt(
        sum(float(d["weight"]) * (float(d["offset"]) - off) ** 2 for d in group) / wsum)
    mean_x = sum(float(d["x"]) for d in group) / len(group)
    f_mean = float(model.fwhm(mean_x)) if model is not None else 0.0
    if rms > max(1.5, 0.05 * (f_mean if f_mean > 0 else 30.0)):
        return None      # zu uneinheitlich fuer eine Achsenkorrektur
    ref = max(group, key=lambda d: float(d["weight"]))
    return {
        "offset": float(off), "rms": float(rms), "label": str(ref["label"]),
        "count": len(group),
        "support": [(str(d["label"]), float(d["x"]), float(d["offset"])) for d in group],
    }


def determine_calibration_curve(
    annotations: List[Dict[str, object]],
    max_offset_keV: float = 50.0,
    max_offset_fraction: float = 0.10,
    max_degree: int = 2,
    axis_lo: float = 0.0,
    axis_hi: float = 0.0,
    votes: Optional[List[Dict[str, object]]] = None,
    resolution: Optional[ResolutionModel] = None,
) -> Dict[str, object]:
    """Achsenkorrektur aus den Kalibrier-Ankern der Einzelnuklid-Abfrage.

    Ein einziger konstanter Offset passt, wenn alle Linien denselben Abstand
    melden. Bei mehreren Nukliden ueber einen weiten Energiebereich ist die
    Achse aber selten gerade verschoben (Gain-Fehler): dann wird wie bei den
    Zerfallsreihen ein Polynom gefittet - vorsichtig, mit Mehrheits-Cluster als
    Ausgangspunkt und mit denselben Plausibilitaetsgrenzen wie die Kette
    (monotone Achse, Steigung nahe 1, Korrektur innerhalb der Achsentoleranz).
    Ein Modell mit mehr Freiheit, als die bestaetigten Anker zulassen, wird
    nicht versucht: zu wenige Anker ergeben sonst einen Zufallsfit.
    """
    anchors, rejected = collect_calibration_anchors(
        annotations, max_offset_keV=max_offset_keV, max_offset_fraction=max_offset_fraction
    )
    result: Dict[str, object] = {
        "degree": 0, "coef": None, "offset": 0.0, "label": None,
        "anchors": anchors, "rejected": rejected, "rms": 0.0,
        "model": "Offset", "note": "", "conflict": False, "dropped": [],
    }
    if not anchors:
        # Keine Linie hat einen Peak in ihrer eigenen Detektorbreite. Dann kann
        # nur die unabhaengige Peakliste die Achse belegen - ihr Blick reicht
        # bis --calib-max-offset, und sie braucht mindestens zwei Peaks.
        vote_off = calibration_offset_from_votes(
            votes or [], model=resolution,
            max_offset_keV=float(max_offset_keV),
            max_offset_fraction=float(max_offset_fraction),
        )
        if vote_off is not None:
            result["offset"] = float(vote_off["offset"])
            result["label"] = str(vote_off["label"])
            result["rms"] = float(vote_off["rms"])
            result["model"] = f"offset supported by {int(vote_off['count'])} lines"
            result["support"] = vote_off["support"]
        return result

    def tol_of(a: Dict[str, object]) -> float:
        return calibration_anchor_tolerance(float(a["fwhm"]), float(a["expected"]))

    def shift_ok(x: float) -> float:
        return min(max_offset_keV, max_offset_fraction * max(abs(float(x)), 1.0))

    # --- Mehrheits-Cluster: der Offset, der das meiste Gewicht vereint -------
    # Der Median aller Vorschlaege kann von einem einzelnen falschen Paar
    # gezogen werden. Ein Cluster wird nach Gewicht (Peak-SNR mal Linienstaerke)
    # gewaehlt, bei Gleichstand entscheiden Anzahl der Nuklide und der kleinere
    # Abstand.
    best: Optional[Tuple[Tuple[float, int, int, float], float, List[Dict[str, object]]]] = None
    for a in anchors:
        off = float(a["offset"])
        group = [
            b for b in anchors
            if abs(float(b["offset"]) - off) <= max(tol_of(a), tol_of(b))
        ]
        score = (
            sum(float(b["weight"]) for b in group),
            len({str(b["nuclide"]) for b in group}),
            len(group),
            -abs(off),
        )
        if best is None or score > best[0]:
            best = (score, off, group)
    _score, _off, group = best or ((0.0, 0, 0, 0.0), 0.0, anchors)
    group_ids = {id(b) for b in group}
    offset0 = median([float(b["offset"]) for b in group])
    wsum = sum(float(b["weight"]) for b in group) or 1.0
    rms0 = math.sqrt(
        sum(float(b["weight"]) * (float(b["offset"]) - offset0) ** 2 for b in group) / wsum
    )
    dropped = [
        (str(b["label"]), float(b["x"]), float(b["offset"]))
        for b in anchors if id(b) not in group_ids
    ]
    conflict = bool(dropped) or bool(rejected)

    def offset_model() -> None:
        ref = min(group, key=lambda b: abs(float(b["offset"]) - offset0))
        result["offset"] = float(offset0)
        result["label"] = str(ref["label"])
        result["rms"] = float(rms0)
        result["conflict"] = conflict
        result["dropped"] = dropped

    offset_model()

    # --- Achsenkurve ----------------------------------------------------------
    # Zwei unabhaengige Blicke auf dieselbe Frage: (a) die Anker, die die
    # Linien-Peaksuche gemeldet hat, (b) die Stimmen aller gewaehlten Linien zu
    # den Peaks der unabhaengigen Peakliste. Beides darf die Achse nur verbiegen,
    # wenn es mehr Linien erklaert als ein konstanter Offset.
    vote_best: Optional[Dict[str, object]] = None
    if votes and int(max_degree) >= 1:
        vote_best = calibration_curve_from_votes(
            list(votes), float(offset0), model=resolution, max_degree=int(max_degree),
            axis_lo=float(axis_lo), axis_hi=float(axis_hi),
            max_offset_keV=float(max_offset_keV),
            max_offset_fraction=float(max_offset_fraction),
        )
    if vote_best is not None and anchors:
        # Die Kurve darf den besten Messungen nicht widersprechen: die drei
        # schwersten Anker muessen von ihr innerhalb ihrer eigenen Toleranz
        # getroffen werden. Sonst erkauft sie ihre Treffer im Mittelenergie-
        # bereich damit, dass sie gut belegte Linien daneben legt.
        coef_v = [float(c) for c in vote_best["coef"]]
        strongest = sorted(anchors, key=lambda a: -float(a["weight"]))[:3]
        if any(
            abs(float(a["expected"]) - _poly_eval(coef_v, float(a["x"]))) > tol_of(a)
            for a in strongest
        ):
            vote_best = None
    if int(max_degree) < 1 or len(anchors) < CALIB_CURVE_MIN_ANCHORS:
        return _calib_take_vote(result, vote_best)
    xs_all = [float(a["x"]) for a in anchors]
    if max(xs_all) - min(xs_all) < CALIB_CURVE_MIN_SPREAD_KEV:
        return _calib_take_vote(result, vote_best)
    if len({str(a["nuclide"]) for a in anchors}) < 2:
        return _calib_take_vote(result, vote_best)
    pts = [(float(a["x"]), float(a["expected"]), float(a["weight"])) for a in anchors]
    # Eine Kurve darf nur versuchen, wer einen konstanten Offset wirklich nicht
    # erklaert: streuen die Anker um den Offset weniger als eine halbe
    # Peakbreite, ist der Offset die bessere (weil einfachere) Antwort.
    weight_offset = sum(float(b["weight"]) for b in group)
    wsum_all = sum(float(a["weight"]) for a in anchors) or 1.0
    rms_all0 = math.sqrt(
        sum(float(a["weight"]) * (float(a["offset"]) - offset0) ** 2 for a in anchors) / wsum_all
    )
    if rms_all0 < max(3.0, 0.5 * min(tol_of(a) for a in anchors)):
        return _calib_take_vote(result, vote_best)
    for deg in range(1, max(1, min(int(max_degree), 2)) + 1):
        coef, _kept_pts, _rms_fit = _robust_polyfit(pts, deg)
        if coef is None:
            continue
        kept = [
            a for a in anchors
            if abs(float(a["expected"]) - _poly_eval(coef, float(a["x"]))) <= tol_of(a)
        ]
        # Mehr bestaetigte Anker als die Kurve Freiheitsgrade hat: eine Gerade
        # durch genau zwei Punkte geht immer durch beide - erst ein vierter
        # Anker, der ebenfalls passt, bestaetigt die Korrektur.
        if len(kept) < max(deg + 3, CALIB_CURVE_MIN_ANCHORS):
            continue
        if len({str(a["nuclide"]) for a in kept}) < 2:
            continue
        xs = [float(a["x"]) for a in kept]
        lo, hi = min(xs), max(xs)
        if hi - lo < CALIB_CURVE_MIN_SPREAD_KEV:
            continue
        if not _poly_monotone(coef, min(float(axis_lo), lo), max(float(axis_hi), hi)):
            continue
        s_lo, s_hi = _poly_slope_range(coef, lo, hi)
        if s_lo < 1.0 - CALIB_GAIN_TOLERANCE or s_hi > 1.0 + CALIB_GAIN_TOLERANCE:
            continue
        if any(abs(_poly_eval(coef, x) - x) > shift_ok(x) for x in xs):
            continue
        wsum_k = sum(float(a["weight"]) for a in kept) or 1.0
        rms_k = math.sqrt(
            sum(
                float(a["weight"])
                * (float(a["expected"]) - _poly_eval(coef, float(a["x"]))) ** 2
                for a in kept
            ) / wsum_k
        )
        if rms_k > CALIB_CURVE_IMPROVEMENT * max(rms_all0, 0.5):
            continue  # die Kurve erklaert nicht deutlich mehr als der Offset
        # Die Kurve muss mindestens ebenso vielen Ankern Recht geben wie der
        # Offset - sonst ist sie eine Korrektur fuer eine Minderheit.
        if wsum_k + 1e-9 < weight_offset:
            continue
        corrections = [abs(_poly_eval(coef, x) - x) for x in xs]
        if max(corrections) - min(corrections) < 3.0:
            continue  # die Kurve ist praktisch ein Offset - dann bleibt es dabei
        kept_ids = {id(a) for a in kept}
        ref = max(kept, key=lambda a: float(a["weight"]))
        result["degree"] = int(deg)
        result["coef"] = coef
        result["offset"] = _poly_eval(coef, float(ref["x"])) - float(ref["x"])
        result["label"] = str(ref["label"])
        result["rms"] = float(rms_k)
        result["model"] = f"polynomial degree {deg} over {len(kept)} anchors"
        result["conflict"] = True
        result["dropped"] = [
            (str(a["label"]), float(a["x"]), float(a["offset"]))
            for a in anchors if id(a) not in kept_ids
        ]
        return result
    # Kein Anker-Fit: die Stimmen der unabhaengigen Peakliste koennen eine
    # Kurve trotzdem belegen (sie sehen auch Peaks jenseits der Suchfenster).
    return _calib_take_vote(result, vote_best)


# ---------------------------------------------------------------------------
# V0.19b (SNE-OPEN LAB, 28.11.2026): der manuelle Modus fragt ein benanntes
# Nuklid ab. Zwei seiner Linien, die eigene Peaks haben, duerfen deshalb die
# Achse geradebiegen - auch zu zweit. Ein konstanter Offset Scheitert genau
# dann, wenn die zwei Linien sich nicht einig sind: Cs137 in GITHUB/INPUT sitzt
# die 661,7-keV-Linie 11,2 keV ueber ihrem Peak, die BaX-Linie 37,3 keV 5,7 keV
# unter ihrem Peak. Verschiedenes Vorzeichen an zwei Enden ist kein Versatz,
# sondern ein Gain-Fehler, und zwei weit auseinanderliegende Linien lesen ihn ab.
# Die Grenzen sind enger als beim Nuklid-uebergreifenden Fit, weil hier nur zwei
# Punkte sprechen: beide Peaks muessen fest sein, ihr Abstand zur Solllinie
# innerhalb anderthalb Detektorbreiten bleiben (BaX: 5,7 keV bei 7,9 keV Modell-
# FWHM), die Steigung innerhalb CALIB_GAIN_TOLERANCE, und kein weiterer Anker der
# Auswahl darf durch die Gerade daneben liegen (Cs137 + K40: die Cs137-Gerade
# wuerde K40 1460,8 keV 32 keV weit verschieben - sie wird verworfen).
# Auto Detect bleibt unbetroffen: es kalibriert nicht und diese Zeilen laufen
# nur in der manuellen Einzelnuklid-Abfrage.
# ---------------------------------------------------------------------------
CALIB_MANUAL_MIN_ANCHORS = 2          # zwei Linien desselben Nuklids duerfen reichen
CALIB_MANUAL_MIN_SPREAD_KEV = 150.0   # ... wenn sie weit genug auseinander liegen
CALIB_MANUAL_MAX_OFFSET_KEV = 12.0    # ... und eine Linie Hoechstens so weit von ihrem Peak
CALIB_MANUAL_MAX_FWHM = 1.5           # ... aber nie weiter als 1,5 Detektorbreiten
CALIB_MANUAL_MIN_SNR = 5.0            # ... ebenso fest wie ein Treffer der Peaksuche (--peak-integrated-snr)
# Die Achsenfehler manueller Proben sind groesser als die 3 %, die der nukliduebergreifende
# Fit zulaesst: die Cs137-Probe in GITHUB/INPUT verlangt 2,8 %, eine lange Cs137-Messung 3,5 % (37,3 keV auf
# 38,4 keV, 661,7 keV auf 642,0 keV), die Bodenprobe 4,1 % (37,3 keV auf 40,2 keV, 661,7 keV
# auf 640,1 keV). Der manuelle Fit geht deshalb bis 5 %: er ist an eine ausdrueckliche
# Nuklidwahl gebunden und muss sich messen lassen (Gate B im Aufruf).
CALIB_MANUAL_GAIN_TOLERANCE = 0.05
CALIB_MANUAL_IMPROVEMENT = 0.60       # ... und nur, wenn der Offset klar schlechter passt
# V0.21: die Gerade zweier Linien desselben Nuklids reicht, solange die Auswahl
# keine weitere Linie hat. Kommt eine dritte Linie dazu (Cs137 + K40: 37,3 /
# 661,7 / 1460,8 keV), ist eine Gerade durch zwei Enden kein Modell mehr - sie
# wuerde K40 27 keV weit verschieben, und ein konstanter Offset verliert die
# BaX-Linie. Dann darf die Achse ueber die ganze Auswahl gefittet werden: ein
# Polynom bis CALIB_MANUAL_MULTI_MAX_DEGREE, das jede gewaehlte Linie innerhalb
# ihrer eigenen Toleranz trifft, dessen Steigung ueber die ganze gemessene Achse
# innerhalb CALIB_MANUAL_GAIN_TOLERANCE bleibt und der im Spektrum wirklich mehr
# Linien findet als der Offset (main vergleicht das nach, Zeile 14230 ff.).
CALIB_MANUAL_MULTI_MIN_ANCHORS = 3    # mindestens drei gewaehlte Linien sprechen
CALIB_MANUAL_MULTI_MIN_NUCLIDES = 2   # ... und sie hoeren sich mindestens zwei Nuklide
CALIB_MANUAL_MULTI_MIN_SPREAD_KEV = 250.0   # ... ueber mindestens so viel Achsenlaenge
CALIB_MANUAL_MULTI_MAX_DEGREE = 2     # Grad 2 ist das Ende; --calib-max-degree waelt mit


def manual_line_calibration(
    annotations: List[Dict[str, object]],
    model: Optional[ResolutionModel],
    max_offset_keV: float = 50.0,
    axis_lo: float = 0.0,
    axis_hi: float = 0.0,
    max_degree: int = CALIB_MANUAL_MULTI_MAX_DEGREE,
    allow_multi: bool = True,
) -> Optional[Dict[str, object]]:
    """Achsenkorrektur ueber die manuell gewaehlten Linien.

    Zwei Modelle: (a) die Gerade durch die Linien *eines* Nuklids (V0.19b) und
    (b) seit V0.21 die Kurve durch die *ganze* Auswahl, wenn mindestens
    CALIB_MANUAL_MULTI_MIN_ANCHORS Linien aus mindestens
    CALIB_MANUAL_MULTI_MIN_NUCLIDES Nukliden ueber CALIB_MANUAL_MULTI_MIN_SPREAD_KEV
    keV sprechen. Es gewinnt das Modell, das die meisten gewaehlten Linien
    innerhalb ihrer eigenen Toleranz trifft; bei Gleichstand das einfachere.
    Kein Ersatz fuer den Mehrnuklid-Fit: er kommt erst, wenn die allgemeine
    Achsenbestimmung nur einen konstanten Offset zustande bringt."""
    def reach_of(expected: float, fwhm_meas: float) -> float:
        fwhm_ref = float(model.fwhm(expected)) if model is not None else 0.0
        reach = max(CALIB_MANUAL_MAX_OFFSET_KEV,
                    CALIB_MANUAL_MAX_FWHM * max(fwhm_ref, fwhm_meas))
        return min(reach, float(max_offset_keV))

    cands: List[Dict[str, object]] = []
    for a in annotations:
        if a.get("mark_only") or a.get("overlay") or a.get("no_calib"):
            continue
        exp = a.get("expected_energy")
        if exp is None:
            continue
        # V0.19c: im manuellen Modus darf auch ein Maximum stuetzen, das die Peaksuche
        # wegen ihrer Driftgrenze verworfen hat - es ist gemessen und wird im Protokoll
        # genannt ('peak only at 642.0 keV, 19.7 keV away from the line'). Die Peaksuche
        # selbst bleibt unveraendert; nur der Achsenfit sieht diesen Gipfel.
        found = a.get("x") if a.get("detected") else a.get("drift_peak_x")
        if found is None:
            continue
        try:
            exp_f, found_f = float(exp), float(found)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(exp_f) or not math.isfinite(found_f) or exp_f <= 0.0:
            continue
        offset = exp_f - found_f
        try:
            fwhm_meas = float(a.get("fwhm") or 0.0)
        except (TypeError, ValueError):
            fwhm_meas = 0.0
        if abs(offset) > reach_of(exp_f, fwhm_meas):
            continue
        # Nur ein Maximum, das fuer sich selbst steht, darf die Achse verbiegen:
        # Ueberschuss ueber der Nachbarschaft oder ein sicherer Integral-Fund.
        height = float(a.get("peak_height") or 0.0)
        needed = float(a.get("needed_height") or 0.0)
        integ = float(a.get("integral_snr") or 0.0)
        # Dasselbe Mass wie die Peaksuche selbst: entweder steht der Gipfel ueber ihrer
        # Hoehe-Schwelle, oder seine Integration erreicht, was --peak-integrated-snr
        # verlangt. Die Bodenprobe trifft Cs137 37,3 keV so: 10,4 Counts Ueberschuss
        # gegen 22,1 noetige, aber 7,5 sigma ueber die Peakbreite - ein Integral-Fund,
        # kein Rauschen.
        solid = (needed > 0.0 and height >= needed) or integ >= CALIB_MANUAL_MIN_SNR
        if not solid or max(annotation_peak_snr(a), integ) < CALIB_MANUAL_MIN_SNR:
            continue
        label = str(a.get("label") or f"{exp_f:.1f} keV")
        cands.append({
            "x": found_f, "expected": exp_f, "offset": offset, "fwhm": fwhm_meas,
            "weight": calibration_anchor_weight(a), "label": label,
            "nuclide": str(a.get("nuclide_key") or label.split()[0]),
            "reach": reach_of(exp_f, fwhm_meas),
        })
    if len(cands) < CALIB_MANUAL_MIN_ANCHORS:
        return None

    cands.sort(key=lambda c: float(c["x"]))
    anchors: List[Dict[str, object]] = []
    for c in cands:
        if anchors:
            prev = anchors[-1]
            if abs(float(c["x"]) - float(prev["x"])) <= max(
                    2.0, 0.6 * max(float(c["fwhm"]), float(prev["fwhm"]))):
                if abs(float(c["offset"])) < abs(float(prev["offset"])):
                    anchors[-1] = c
                continue
        anchors.append(c)

    # Erste Rueckfrage: kann ein konstanter Offset die gewaehlten Linien schon?
    # Dann ist er die bessere (weil einfachere) Antwort und der Fit bleibt weg -
    # La138 788,7 + 1435,8 keV melden -3,0 und -11,9 keV, beide innerhalb ihrer
    # eigenen Ankertoleranz (16,0 und 23,3 keV): eine Gerade waere hier eine
    # 2%-Stauchung der Achse ohne Not. Cs137 in GITHUB/INPUT meldet +5,7 und
    # -11,2 keV; die BaX-Linie hat nur 3,5 keT Toleranz - der Offset scheitert.
    off0 = median([float(a["offset"]) for a in anchors])
    if all(abs(float(a["offset"]) - off0)
           <= max(2.0, calibration_anchor_tolerance(float(a["fwhm"]), float(a["expected"])))
           for a in anchors):
        return None

    by_nuclide: Dict[str, List[Dict[str, object]]] = {}
    for a in anchors:
        by_nuclide.setdefault(str(a["nuclide"]), []).append(a)

    def tol_of(a: Dict[str, object]) -> float:
        return calibration_anchor_tolerance(float(a["fwhm"]), float(a["expected"]))

    def hit_of(a: Dict[str, object], coef: List[float]) -> bool:
        return abs(float(a["expected"]) - _poly_eval(coef, float(a["x"]))) <= tol_of(a)

    candidates: List[Dict[str, object]] = []

    # --- (a) die Gerade durch die Linien desselben Nuklids (V0.19b) ----------
    for name, pts in by_nuclide.items():
        if len(pts) < CALIB_MANUAL_MIN_ANCHORS:
            continue
        xs = [float(p["x"]) for p in pts]
        if max(xs) - min(xs) < CALIB_MANUAL_MIN_SPREAD_KEV:
            continue
        coef, _kept, _rms = _robust_polyfit(
            [(float(p["x"]), float(p["expected"]), float(p["weight"])) for p in pts], 1)
        if coef is None:
            continue
        lo, hi = min(xs), max(xs)
        if not _poly_monotone(coef, min(float(axis_lo), lo), max(float(axis_hi), hi)):
            continue
        s_lo, s_hi = _poly_slope_range(coef, lo, hi)
        if s_lo < 1.0 - CALIB_MANUAL_GAIN_TOLERANCE or s_hi > 1.0 + CALIB_MANUAL_GAIN_TOLERANCE:
            continue
        corrections = [abs(_poly_eval(coef, float(p["x"])) - float(p["x"])) for p in pts]
        if any(c > float(p["reach"]) for c, p in zip(corrections, pts)):
            continue
        if max(corrections) - min(corrections) < 3.0:
            continue      # die Gerade ist praktisch ein Offset - dafuer braucht es sie nicht
        # Der Einfachheit halber: die Gerade muss es deutlich besser treffen als ein
        # konstanter Offset auf denselben Punkten.
        wsum = sum(float(p["weight"]) for p in pts) or 1.0
        off0 = median([float(p["offset"]) for p in pts])
        rms_off = math.sqrt(
            sum(float(p["weight"]) * (float(p["offset"]) - off0) ** 2 for p in pts) / wsum)
        rms_fit = math.sqrt(
            sum(float(p["weight"])
                * (float(p["expected"]) - _poly_eval(coef, float(p["x"]))) ** 2 for p in pts) / wsum)
        if rms_fit > CALIB_MANUAL_IMPROVEMENT * max(rms_off, 0.5):
            continue
        # Kein anderer Anker dieser Auswahl darf durch die Gerade ihre Linie verfehlen.
        others = [a for a in anchors if a not in pts]
        if any(not hit_of(a, [float(c) for c in coef]) for a in others):
            continue
        candidates.append({
            "kind": "nuclide", "degree": 1, "coef": [float(c) for c in coef], "pts": pts,
            "name": name, "rms": float(rms_fit),
            "hits": sum(1 for a in anchors if hit_of(a, [float(c) for c in coef])),
            "model": (f"manual line fit over {len(pts)} lines of {name} "
                      f"(gain {float(coef[1]):.4f})"),
        })

    # --- (b) die Kurve durch die ganze Auswahl (V0.21) ----------------------
    # Die Gerade zweier Linien darf eine dritte Linie nicht 27 keV weit
    # verschieben und ein Offset darf keine gewaehlte Linie verlieren: diese
    # Kurve muss jede gewaehlte Linie innerhalb ihrer eigenen Toleranz treffen.
    xs_all = [float(a["x"]) for a in anchors]
    n_nuclides = len({str(a["nuclide"]) for a in anchors})
    wsum_all = sum(float(a["weight"]) for a in anchors) or 1.0
    off_all = median([float(a["offset"]) for a in anchors])
    rms_off_all = math.sqrt(
        sum(float(a["weight"]) * (float(a["offset"]) - off_all) ** 2
            for a in anchors) / wsum_all)
    if (allow_multi and int(max_degree) >= 1
            and len(anchors) >= CALIB_MANUAL_MULTI_MIN_ANCHORS
            and n_nuclides >= CALIB_MANUAL_MULTI_MIN_NUCLIDES
            and max(xs_all) - min(xs_all) >= CALIB_MANUAL_MULTI_MIN_SPREAD_KEV):
        for deg in range(1, min(int(max_degree), CALIB_MANUAL_MULTI_MAX_DEGREE,
                                len(anchors) - 1) + 1):
            coef_k, _kept_k, _rms_k = _robust_polyfit(
                [(float(a["x"]), float(a["expected"]), float(a["weight"]))
                 for a in anchors], deg)
            if coef_k is None:
                continue
            coef_k = [float(c) for c in coef_k]
            if not all(hit_of(a, coef_k) for a in anchors):
                continue   # kein einziger gewaehlter Peak darf dabei verloren gehen
            lo_k, hi_k = min(xs_all), max(xs_all)
            span_lo = min(float(axis_lo), lo_k)
            span_hi = max(float(axis_hi), hi_k)
            # Ueber die ganze gemessene Achse darf die Kurve die Reihenfolge
            # nicht drehen; die Steigung wird an den Ankern gemessen, denn
            # oberhalb des letzten Ankers ist sie eine Hochrechnung.
            if not _poly_monotone(coef_k, span_lo, span_hi):
                continue
            s_lo, s_hi = _poly_slope_range(coef_k, lo_k, hi_k)
            if s_lo < 1.0 - CALIB_MANUAL_GAIN_TOLERANCE or s_hi > 1.0 + CALIB_MANUAL_GAIN_TOLERANCE:
                continue   # keine Achsenstauchung im gemessenen Bereich
            corrections = [abs(_poly_eval(coef_k, float(a["x"])) - float(a["x"]))
                           for a in anchors]
            if any(c > float(a["reach"]) for c, a in zip(corrections, anchors)):
                continue
            if max(corrections) - min(corrections) < 3.0:
                continue   # die Kurve ist praktisch ein Offset
            rms_k = math.sqrt(
                sum(float(a["weight"])
                    * (float(a["expected"]) - _poly_eval(coef_k, float(a["x"]))) ** 2
                    for a in anchors) / wsum_all)
            if rms_k > CALIB_MANUAL_IMPROVEMENT * max(rms_off_all, 0.5):
                continue   # gegen den konstanten Offset muss sie klar besser sein
            candidates.append({
                "kind": "multi", "degree": int(deg), "coef": coef_k,
                "pts": list(anchors), "name": "selection", "rms": float(rms_k),
                "hits": len(anchors),
                "model": (f"manual axis curve over {len(anchors)} lines of "
                          f"{n_nuclides} nuclides (degree {deg}, "
                          f"gain {s_lo:.4f}..{s_hi:.4f})"),
            })

    if os.environ.get("GN_DEBUG_CALIB"):
        print("[debug] manual calibration candidates:",
              [(str(c["kind"]), int(c["degree"]), int(c["hits"]), round(float(c["rms"]), 2),
                [round(float(v), 4) for v in c["coef"]]) for c in candidates])
        print("[debug] anchors:", [(str(a["label"]), round(float(a["x"]), 2),
                                    round(float(a["offset"]), 2)) for a in anchors])
    if not candidates:
        return None

    # Erst die Zahl getroffener Linien, dann das einfachere Modell, dann der Rest.
    candidates.sort(key=lambda c: (-int(c["hits"]), int(c["degree"]),
                                   0 if c["kind"] == "nuclide" else 1, float(c["rms"])))
    best = candidates[0]
    coef = [float(c) for c in best["coef"]]
    pts = best["pts"]
    ref = max(pts, key=lambda p: float(p["weight"]))
    return {
        "degree": int(best["degree"]), "coef": coef,
        "offset": _poly_eval(coef, float(ref["x"])) - float(ref["x"]),
        "label": str(ref["label"]), "rms": float(best["rms"]), "conflict": False,
        "dropped": [(str(a["label"]), float(a["x"]), float(a["offset"]))
                    for a in anchors if not hit_of(a, coef)],
        "rejected": [], "anchors": anchors,
        "model": str(best["model"]),
    }


def _calib_curve_text(coef: List[float]) -> str:
    """Achsenkorrektur als lesbare Formel: g(E) = a0 + a1 E (+ a2 E^2)."""
    parts: List[str] = []
    for k, c in enumerate(coef):
        if k == 0:
            parts.append(f"{float(c):.2f}")
        elif k == 1:
            parts.append(f"{float(c):+.4f} E")
        else:
            parts.append(f"{float(c):+.3e} E^{k}")
    return "g(E) = " + " ".join(parts)


def calibration_fit_type(result: Optional[Dict[str, object]]) -> str:
    """Kurzer Name des Kalibrier-Typs (Tabellenspalt, Fusszeile):
    'offset' = konstante Verschiebung, 'linear' = Geradenfit (Gain),
    'curve n' = Polynom hoeheren Grades, 'piecewise' = Anker-Interpolation."""
    if not result:
        return ""
    if result.get("pw"):
        return "piecewise"
    if result.get("offset_only") or result.get("coef") is None:
        return "offset"
    deg = int(result.get("degree") or 0)
    if deg <= 0:
        return "offset"
    if deg == 1:
        return "linear"
    return f"curve {deg}"


def calibration_note_text(
    result: Optional[Dict[str, object]],
    calibration_offset: Optional[float],
    calibration_source: Optional[str],
) -> str:
    """Fusszeile unter dem Spektrum: welcher Kalibrier-Typ gerade gemacht wurde."""
    fit = calibration_fit_type(result)
    if not fit or result is None:
        return ""
    coef = result.get("coef")
    off_val = result.get("offset")
    if off_val is None:
        off_val = result.get("offset_keV")
    if off_val is None:
        off_val = calibration_offset or 0.0
    if fit == "offset" or coef is None:
        body = f"{fit} {float(off_val):+.2f} keV"
    else:
        body = f"{fit} {_calib_curve_text([float(c) for c in coef])}"
        if result.get("rms"):
            body += f", residual {float(result['rms']):.1f} keV"
    anchors = result.get("anchors") or []
    if anchors:
        body += f", {len(anchors)} anchors"
    if calibration_source:
        body += f", ref {calibration_source}"
    return "Calibration: " + body


# ---------------------------------------------------------------------------
# Ketten-Kalibrierung: Peakliste, Linien-Gruppenfusion, Polynom-RANSAC,
# Qualitaets-Score.
# ---------------------------------------------------------------------------

def _mad_sigma(values: List[float]) -> float:
    if not values:
        return 0.0
    m = median(values)
    return 1.4826 * median([abs(v - m) for v in values])


def _rolling_median(values: List[float], window: int) -> List[float]:
    w = max(3, int(window))
    h = w // 2
    out: List[float] = []
    for i in range(len(values)):
        lo, hi = max(0, i - h), min(len(values), i + h + 1)
        out.append(median(values[lo:hi]))
    return out


def _prominence(ys: List[float], peak_idx: int) -> float:
    """Topographic prominence of a local maximum in a 1-D array.

    Prominence = height of the peak minus the key col (the highest saddle
    one must pass to reach any higher peak).  A ripple on a declining slope
    has near-zero prominence; a genuine photopeak has large prominence."""
    h = ys[peak_idx]
    n = len(ys)
    left_col = h
    for j in range(peak_idx - 1, -1, -1):
        if ys[j] > h:
            break
        left_col = min(left_col, ys[j])
    right_col = h
    for j in range(peak_idx + 1, n):
        if ys[j] > h:
            break
        right_col = min(right_col, ys[j])
    return h - max(left_col, right_col)


def _prominence_min_gap(ys: List[float], peak_idx: int, *,
                        higher_factor: float = 1.5,
                        min_sep: int = 30) -> float:
    """Prominence that ignores trivial neighbors.

    The descent from a local maximum only terminates at a point that
    (a) exceeds peak_height × higher_factor and
    (b) lies at least min_sep bins away.  This prevents the staircase of
    nearly-equal local maxima created by moving-average smoothing from
    collapsing every prominence to zero.  Genuine photopeaks retain their
    prominence; Compton ripples with only 1–4 count bumps fail."""
    h = ys[peak_idx]
    threshold = h * higher_factor
    n = len(ys)
    left_min = h
    j = peak_idx - 1
    while j >= 0:
        left_min = min(left_min, ys[j])
        if ys[j] > threshold and (peak_idx - j) >= min_sep:
            break
        j -= 1
    right_min = h
    j = peak_idx + 1
    while j < n:
        right_min = min(right_min, ys[j])
        if ys[j] > threshold and (j - peak_idx) >= min_sep:
            break
        j += 1
    return h - max(left_min, right_min)


def spectrum_peak_list(
    energies: List[float],
    ys: List[float],
    model: Optional[ResolutionModel] = None,
    *,
    smooth_window: int = 5,
    baseline_bins: int = 401,
    min_snr: float = 5.0,
) -> List[Dict[str, float]]:
    """Unabhaengige Peakliste fuer die Kettenkalibrierung.

    Rollender-Median-Baseline (breit genug, damit Peaks nicht in die Baseline
    wandern), lokale Maxima, integrierte Signifikanz (Flaeche ueber Baseline /
    sqrt(Count-Rauschen im ROI)). Breite, schwache Peaks werden dadurch
    gefunden, obwohl sie pro Bin keine 5 sigma erreichen. Buckel, die der
    Rollmedian selbst einsackt, werden zusaetzlich gegen eine
    Sideband-Baseline gemessen (siehe Kommentar im Loop).
    """
    n = len(ys)
    if n < 8:
        return []
    ys_s = smooth_counts(ys, max(1, int(smooth_window)))
    base = _rolling_median(ys_s, min(int(baseline_bins), max(21, n // 4)))
    resid = [ys_s[i] - base[i] for i in range(n)]
    sig_glob = max(_mad_sigma(resid), 1e-9)
    peaks: List[Dict[str, float]] = []
    for i in range(2, n - 2):
        if not (ys_s[i] > ys_s[i - 1] and ys_s[i] >= ys_s[i + 1]):
            continue
        h = ys_s[i] - base[i]
        if h <= 1.5 * sig_glob:
            continue  # lokale Maxima auf Rampen/unter der Baseline aussen vor
        half = base[i] + h / 2.0
        l = i
        while l > 0 and ys_s[l] > half:
            l -= 1
        r = i
        while r < n - 1 and ys_s[r] > half:
            r += 1
        area = sum(max(ys_s[k] - base[k], 0.0) for k in range(l, r + 1))
        noise = math.sqrt(sum(max(base[k], 1.0) for k in range(l, r + 1)))
        snr = area / noise if noise > 0 else 0.0
        base_use = base
        # --- Sideband-Baseline fuer breite Buckel -----------------------------
        # Eine Rollmedian-Baseline (Fenster deutlich breiter als der Peak)
        # zieht breite, flache Erhöhungen mit in die Baseline: Hoehe und
        # integrierte SNR erscheinen viel zu klein, der Peak faellt durch die
        # Auswahl (z. B. ein ~25 keV breiter Buckel). Deshalb wird dieselbe
        # Kandidatenstelle zusaetzlich gegen die Sideband-Mediane ausserhalb
        # der Kernzone gemessen; die ueberzeugendere Variante gewinnt.
        core = min(max(r - l, 30), 90)      # Kernhalbweite in Bins (~10..30 keV)
        sb = max(20, core // 2)             # Breite je Sideband
        lo_sb, hi_sb = max(0, i - core - sb), min(n, i + core + sb)
        sb_vals = ys_s[lo_sb:max(0, i - core)] + ys_s[min(n, i + core):hi_sb]
        if len(sb_vals) >= 8:
            base_sb = median(sb_vals)
            h_sb = ys_s[i] - base_sb
            # Korrektur nur, wenn die Rollmedian-Baseline den Buckel klar
            # einsackt: deutlich groesere Hoehe UND deutlich breiteres
            # Halbwertsfenster als bei der Rollmedian-Variante.
            if h_sb > 1.4 * h:
                half_sb = base_sb + h_sb / 2.0
                l2 = i
                while l2 > lo_sb and ys_s[l2] > half_sb:
                    l2 -= 1
                r2 = i
                while r2 < n - 1 and r2 < hi_sb and ys_s[r2] > half_sb:
                    r2 += 1
                area_sb = sum(max(ys_s[k] - base_sb, 0.0)
                              for k in range(l2, r2 + 1))
                noise_sb = math.sqrt(sum(max(base_sb, 1.0)
                                         for k in range(l2, r2 + 1)))
                snr_sb = area_sb / noise_sb if noise_sb > 0 else 0.0
                if snr_sb > snr and (r2 - l2) > 2 * (r - l):
                    h, l, r, snr = h_sb, l2, r2, snr_sb
                    base_use = [base_sb] * n
        if h <= 1.5 * sig_glob or snr < min_snr:
            continue
        # Centroid nur aus POSITIVEN Ueberschuessen: auf einer geneigten
        # Baseline kann ys_s[k] > half sein, waehrend (ys_s[k] - base[k])
        # negativ ist. Solche Negativgewichte zogen den Centroid frueher
        # Dutzende keV vom eigentlichen Peakmaximum weg (falsche NA-Position).
        num = 0.0
        den = 0.0
        for k in range(l, r + 1):
            w = max(ys_s[k] - base_use[k], 0.0)
            if w <= 0.0:
                continue
            num += w * energies[k]
            den += w
        cen = num / den if den > 0 else energies[i]
        # Der Centroid darf nicht aus dem Peakfenster (Halbwertsbreite)
        # herauswandern: sonst markiert die NA-Position eine Schulter.
        if not (energies[l] <= cen <= energies[r]):
            cen = energies[i]
        peaks.append({
            "x": energies[i], "x_centroid": cen, "height": h,
            "fwhm": energies[r] - energies[l], "snr": snr,
        })
    peaks.sort(key=lambda p: p["x"])
    merged: List[Dict[str, float]] = []
    for p in peaks:
        if merged and p["x"] - merged[-1]["x"] < 1.5:
            if p["height"] > merged[-1]["height"]:
                merged[-1] = p
        else:
            merged.append(p)
    dedup: List[Dict[str, float]] = []
    for p in sorted(merged, key=lambda p: p["x_centroid"]):
        # adaptive Deduplizierung: Noise-Rippen innerhalb eines Blobs
        # (Centroid-Abstand < 0.35 * groesste Blob-FWHM) werden verschmolzen,
        # getrennte Peaks bleiben erhalten.
        if dedup and abs(p["x_centroid"] - dedup[-1]["x_centroid"]) < max(
            2.5, 0.35 * max(p["fwhm"], dedup[-1]["fwhm"])
        ):
            # Auswahl: ueberlegene Peakhoehe (Faktor >= 1.7) schlaegt die
            # SNR, wenn das Maximum des hoeheren Peaks im Halbwertsfenster
            # des niedrigeren liegt - dann naehlt die SNR des niedrigeren
            # die Fremdflaeche des Nachbarn mit und ist aufgeblasen
            # (alte Uranprobe: Buckel 81.8-88 keV ZWISCHEN ~71- und ~97-keV-Blob,
            # Fenster 64-105 keV, SNR 419 erschlug beide echten Blobs mit
            # je SNR ~290). Ohne diese Fensterueberlappung entscheidet wie
            # bisher die SNR.
            prev = dedup[-1]
            taller, shorter = (p, prev) if p["height"] >= prev["height"] else (prev, p)
            lo_s = shorter["x_centroid"] - 0.5 * shorter["fwhm"]
            hi_s = shorter["x_centroid"] + 0.5 * shorter["fwhm"]
            if (
                taller["height"] >= 1.7 * shorter["height"]
                and taller["snr"] >= 50.0
                and lo_s <= taller["x"] <= hi_s
            ):
                dedup[-1] = taller
            elif p["snr"] > prev["snr"]:
                dedup[-1] = p
        else:
            dedup.append(p)
    return dedup


def parse_calib_grid(raw_list: Optional[List[str]]) -> List[float]:
    """--calib-grid-Eingaben -> Energieliste (keV).

    Acceptiert Komma-/Semikolon-getrennte Eintraege der Form
    'Nuklid Energie', 'Energie keV' oder nur 'Energie' (Komma als Dezimalpunkt
    oder -komma erlaubt)."""
    out: List[float] = []
    for raw in (raw_list or []):
        for tok in re.split(r"[,;]+", str(raw)):
            tok = tok.strip().lower().replace("kev", "").strip()
            if not tok:
                continue
            m = re.search(r"(\d+(?:[.,]\d+)?)\s*$", tok)
            if m:
                out.append(float(m.group(1).replace(",", ".")))
    return out


def merge_peak_lists(lists_by_scale: List[List[dict]]) -> List[dict]:
    """Fusion mehrerer Peak-Listen aus unterschiedlichen Glaettungsskalen.

    Starke Einzelkanal-Rauschspitzen (FWHM < 3 % der Energie) sind bei
    verrauschten Spektren auf feiner Skala unvermeidlich; echte CsI(Tl)-
    Peaks haben nirgends unter ~4 % Aufloesung. Deshalb: Kandidaten mit
    unwahrscheinlich schmaler Form und maessiger SNR fliegen, uberkreuzende
    Kandidaten werden ueber die SNR der eigenen Skala entschieden, und die
    Skala mit dem ueberzeugendsten Kandidaten setzt die Position.
    """
    merged: List[dict] = []
    for pl in lists_by_scale:
        for c in pl:
            xe = max(abs(float(c["x_centroid"])), 1.0)
            if float(c["fwhm"]) / xe < 0.03 and float(c["snr"]) < 15.0:
                continue
            conflicts = [
                m for m in merged
                if abs(m["x_centroid"] - c["x_centroid"])
                <= 0.75 * max(m["fwhm"], c["fwhm"])
            ]
            if conflicts:
                best = max(conflicts + [c], key=lambda q: float(q["snr"]))
                if best is c:
                    merged = [m for m in merged if m not in conflicts]
                    merged.append(c)
            else:
                merged.append(c)
    merged.sort(key=lambda p: float(p["x_centroid"]))
    return merged


def grid_bump_candidates(
    energies: List[float],
    ys: List[float],
    center: float,
    window_keV: float,
    min_snr: float,
) -> List[Dict[str, float]]:
    """Gezielte Buckel-Suche um eine Grid-Energie ( fuer --calib-grid ).

    Im Gegensatz zur vollen Peakliste nutzt diese Suche ein LOKALES Rauschen
    ( MAD im Suchfenster ) statt der globalen Prominenz-Huerde: in
    zaehlerarmen, aber ruhigen Hochenergie-Regionen (z. B. um Tl208 2614 keV )
    bekommen kleine Buckel eine faire Chance, die eine globale, an der
    rauschreichen Niedrigenergie-Region kalibrierte Huerde wuerge wuerde.
    Kandidaten erhalten in chain_calibrate halbes Anker-Gewicht."""
    n = len(ys)
    if n < 8:
        return []
    lo = bisect.bisect_left(energies, center - window_keV)
    hi = bisect.bisect_right(energies, center + window_keV) - 1
    if hi - lo < 6:
        return []
    seg = ys[lo:hi + 1]
    seg_e = energies[lo:hi + 1]
    base_local = _rolling_median(seg, max(5, len(seg) // 2))
    resid = [seg[i] - base_local[i] for i in range(len(seg))]
    sig_loc = max(_mad_sigma(resid), 1e-9)
    out: List[Dict[str, float]] = []
    for i in range(1, len(seg) - 1):
        if not (seg[i] > seg[i - 1] and seg[i] >= seg[i + 1]):
            continue
        h = seg[i] - base_local[i]
        if h <= 1.5 * sig_loc:
            continue
        half = base_local[i] + h / 2.0
        l = i
        while l > 0 and seg[l] > half:
            l -= 1
        r = i
        while r < len(seg) - 1 and seg[r] > half:
            r += 1
        area = sum(max(seg[k] - base_local[k], 0.0) for k in range(l, r + 1))
        noise = math.sqrt(sum(max(base_local[k], 1.0) for k in range(l, r + 1)))
        snr = area / noise if noise > 0 else 0.0
        if snr < min_snr:
            continue
        num = 0.0
        den = 0.0
        for k in range(l, r + 1):
            w = max(seg[k] - base_local[k], 0.0)
            if w <= 0.0:
                continue
            num += w * seg_e[k]
            den += w
        cen = num / den if den > 0 else seg_e[i]
        if not (seg_e[l] <= cen <= seg_e[r]):
            cen = seg_e[i]
        out.append({
            "x": seg_e[i], "x_centroid": cen, "height": h,
            "fwhm": seg_e[r] - seg_e[l], "snr": snr,
        })
    out.sort(key=lambda p: -p["snr"])
    return out[:3]


def fuse_chain_groups(
    lines: List[Tuple[str, float, float]],
    model: Optional[ResolutionModel],
    *,
    fuse_factor: float = 0.8,
) -> List[Dict[str, object]]:
    """Kettenlinien, die naeher als 0.8*FWHM beieinander liegen, zu Gruppen
    fusionieren (intensitaetsgewichteter Centroid).

    Bei NaI/CsI-Aufloesung verschmelzen benachbarte Linien (z. B.
    1120+1155, 1378+1408, 1729+1764) zu einem Blob. Kalibriert wird der
    Gruppen-Centroid gegen den Blob-Centroid, nicht die Einzellinie.
    """
    srt = sorted(lines, key=lambda t: float(t[1]))
    if not srt:
        return []
    groups: List[List[Tuple[str, float, float]]] = [[srt[0]]]
    for ln in srt[1:]:
        prev_e = float(groups[-1][-1][1])
        cur_e = float(ln[1])
        mid = (prev_e + cur_e) / 2.0
        f = (model.fwhm(mid) if model is not None else None) or 0.06 * max(mid, 1.0)
        if cur_e - prev_e < fuse_factor * float(f):
            groups[-1].append(ln)
        else:
            groups.append([ln])
    out: List[Dict[str, object]] = []
    for g in groups:
        wsum = sum(float(a) for _, _, a in g)
        if wsum <= 0:
            continue
        cen = sum(float(a) * float(e) for _, e, a in g) / wsum
        label = "+".join(f"{n} {float(e):.1f}" for n, e, a in g)
        out.append({
            "cen": cen, "wsum": wsum, "label": label, "n": len(g),
            "lines": [(float(e), float(a)) for _n, e, a in g],
        })
    return out


def merge_unresolved_groups(
    groups: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
) -> List[Dict[str, object]]:
    """Benachbarte Ketten-Gruppen zu einem Anker verschmelzen, wenn das
    gemessene Spektrum sie nicht trennen kann.

    Zwei Gruppen gelten als nicht aufgelost, wenn
      a) ihr Abstand kleiner ist als die Breite des gemessenen Blobs dort
         (gemessene Peak-FWHM, nicht das Modell) und
      b) zwischen ihnen kein Peak liegt (im mittleren Drittel des Abstands).
    Der Anker ist dann der intensitaetsgewichtete Centroid aller beteiligten
    Linien -- genau das, was ein einzelner Blob zeigt. Ohne diese Regel
    verliert z. B. eine chemisch getrennte Uranprobe drei von vier starken Ankern
    an ein einziges 40-keV-Breitband bei 84 keV.
    """
    if len(groups) < 2:
        return [dict(g) for g in groups]
    srt = sorted((dict(g) for g in groups), key=lambda g: float(g["cen"]))
    out: List[Dict[str, object]] = [srt[0]]
    for cur in srt[1:]:
        prev = out[-1]
        lo, hi = float(prev["cen"]), float(cur["cen"])
        gap = hi - lo
        if gap <= 0:
            continue
        mid = (lo + hi) / 2.0
        near = [p for p in peaks if abs(float(p["x_centroid"]) - mid) <= gap + 20.0]
        width = max((float(p["fwhm"]) for p in near if float(p["fwhm"]) > 0), default=0.0)
        if width <= 0:
            width = float(model.fwhm(mid)) if model is not None else 0.0
        resolved = any(
            lo + gap / 3.0 <= float(p["x_centroid"]) <= hi - gap / 3.0 for p in peaks
        )
        # Kontendierter Blob: wenn beide Gruppen nur denselben einzelnen
        # Peak-Kandidaten erreichen koennen, gehoert der Blob zum Komplex
        # beider Gruppen (schwache U-238-Probe: {46.5,63.3,77.1} und {92.4} streiten um
        # den einen 80-keV-Blob - die 0.061-Linie darf nicht allein den
        # Anker gewinnen). Auch bei gap > Blobbreite verschmelzen.
        solo = False
        if not resolved:
            def _solo_peaks(e: float) -> List[Dict[str, object]]:
                w = max(25.0, 0.10 * e)
                return [
                    p for p in peaks
                    if abs(float(p["x_centroid"]) - e) <= w
                    and float(p["snr"]) >= 8.0
                ]
            cp1, cp2 = _solo_peaks(lo), _solo_peaks(hi)
            solo = (
                len(cp1) == 1 and len(cp2) == 1
                and abs(float(cp1[0]["x_centroid"]) - float(cp2[0]["x_centroid"])) <= 1.0
            )
        if (width > 0 and gap < width and not resolved) or solo:
            w1, w2 = float(prev["wsum"]), float(cur["wsum"])
            prev["cen"] = (w1 * lo + w2 * hi) / (w1 + w2)
            prev["wsum"] = w1 + w2
            prev["n"] = int(prev["n"]) + int(cur["n"])
            prev["label"] = f"{prev['label']}+{cur['label']}"
            prev["lines"] = (
                list(prev.get("lines") or [(lo, w1)]) + list(cur.get("lines") or [(hi, w2)])
            )
            c1, c2 = str(prev.get("chain") or ""), str(cur.get("chain") or "")
            if c2 and c2 not in c1:
                prev["chain"] = f"{c1}+{c2}" if c1 else c2
            # Anker-Hinweis: liegt genau EINE der beteiligten Linien im
            # gemessenen Blob (Halbwertsfenster des strongest peak dort),
            # vertritt diese Linie den Komplex - nicht der rechnerische
            # Centroid (schwache U-238-Probe: Blob bei roh 79.9 enthaelt von
            # {46.5,63.3,77.1,92.4} nur Pb214 77.11 -> 77.11 wird Anker).
            near_best = max(near, key=lambda p: float(p["snr"]), default=None)
            if near_best is not None:
                bx = float(near_best["x_centroid"])
                bw = float(near_best["fwhm"]) or 0.0
                inside = [
                    float(e) for e, _a in (prev.get("lines") or [])
                    if abs(float(e) - bx) <= 0.5 * max(bw, 1.0)
                ]
                prev["hint"] = inside[0] if len(inside) == 1 else None
        else:
            out.append(cur)
    return out


def _poly_eval(coef: List[float], e: float) -> float:
    return sum(float(c) * float(e) ** k for k, c in enumerate(coef))


def _polyfit_wls(pts: List[Tuple[float, float, float]], deg: int) -> Optional[List[float]]:
    """Gewichtetes least squares: y = sum a_k * x^k. pts = (x, y, gewicht)."""
    m = deg + 1
    if len(pts) < m:
        return None
    A = [[0.0] * m for _ in range(m)]
    b = [0.0] * m
    for x, y, w in pts:
        for j in range(m):
            for k in range(m):
                A[j][k] += w * x ** (j + k)
            b[j] += w * x ** j * y
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-12:
            return None
        A[col], A[piv] = A[piv], A[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(col + 1, m):
            f = A[r][col] / A[col][col]
            for c in range(col, m):
                A[r][c] -= f * A[col][c]
            b[r] -= f * b[col]
    coef = [0.0] * m
    for r in range(m - 1, -1, -1):
        s = b[r] - sum(A[r][c] * coef[c] for c in range(r + 1, m))
        coef[r] = s / A[r][r]
    return coef


def _robust_polyfit(
    pts: List[Tuple[float, float, float]], deg: int, iters: int = 4
) -> Tuple[Optional[List[float]], List[Tuple[float, float, float]], float]:
    """Polynomfit mit wiederholtem Ausreisser-Verwurf; gibt (coef, kept, RMS)."""
    pts = list(pts)
    coef = _polyfit_wls(pts, deg)
    if coef is None:
        return None, pts, float("inf")
    for _ in range(iters):
        res = [y - _poly_eval(coef, x) for x, y, w in pts]
        rms = math.sqrt(
            sum(w * r * r for (_, _, w), r in zip(pts, res))
            / max(sum(w for _, _, w in pts), 1e-12)
        )
        keep = [p for p, r in zip(pts, res) if abs(r) <= max(2.5 * rms, 0.5)]
        if len(keep) < deg + 2 or len(keep) == len(pts):
            if len(keep) >= deg + 2:
                pts = keep
            break
        pts = keep
        new = _polyfit_wls(pts, deg)
        if new is None:
            break
        coef = new
    res = [y - _poly_eval(coef, x) for x, y, w in pts]
    rms = math.sqrt(
        sum(w * r * r for (_, _, w), r in zip(pts, res))
        / max(sum(w for _, _, w in pts), 1e-12)
    )
    return coef, pts, rms


def _poly_monotone(coef: List[float], lo: float, hi: float, steps: int = 60) -> bool:
    """Kalibrierkurve muss auf der ganzen Achse streng monoton steigend sein."""
    prev = _poly_eval(coef, lo)
    for i in range(1, steps + 1):
        v = _poly_eval(coef, lo + (hi - lo) * i / steps)
        if v <= prev:
            return False
        prev = v
    return True


def _poly_slope_range(coef: List[float], lo: float, hi: float, steps: int = 60) -> Tuple[float, float]:
    """Min/Max der Ableitung dg/dx auf [lo, hi] (numerisch, robust)."""
    n = max(4, int(steps))
    h = max((hi - lo) / (2.0 * n), 1e-6)
    slopes: List[float] = []
    for i in range(n + 1):
        x = lo + (hi - lo) * i / n
        slopes.append((_poly_eval(coef, x + h) - _poly_eval(coef, x - h)) / (2.0 * h))
    return min(slopes), max(slopes)


def _pw_eval_arrays(xs: List[float], ys: List[float], x: float) -> float:
    """Stueckweise lineare Interpolation durch Anker-Paare (xs streng steigend,
    ys streng steigend). Ausserhalb des Ankerbereichs lineare Extrapolation
    mit der Endslope des jeweiligen Randsegments."""
    x = float(x)
    n = len(xs)
    if n == 0:
        return x
    if n == 1:
        return float(ys[0])
    if x <= xs[0]:
        s = (ys[1] - ys[0]) / (xs[1] - xs[0])
        return float(ys[0] + s * (x - xs[0]))
    if x >= xs[-1]:
        s = (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
        return float(ys[-1] + s * (x - xs[-1]))
    for i in range(n - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / (xs[i + 1] - xs[i])
            return float(ys[i] + t * (ys[i + 1] - ys[i]))
    return x


def _calib_span(result: Dict[str, object]) -> Optional[Tuple[float, float]]:
    """Roh-Energie-Spanne der Kalibrier-Anker (lo, hi) - die Region, in der
    das Polynom gemessen ist. Quellen: interaktiver Fit (x_lo/x_hi),
    Ketten-Fit (matched[].x) oder Einzelanker (anchors[].x). None = keine
    Spanne bekannt (dann wird wie bisher global evaluiert)."""
    lo = result.get("x_lo")
    hi = result.get("x_hi")
    if lo is not None and hi is not None:
        return float(lo), float(hi)
    xs: List[float] = []
    for m in (result.get("matched") or []):
        if m.get("x") is not None:
            xs.append(float(m["x"]))
    if not xs:
        for a in (result.get("anchors") or []):
            if a.get("x") is not None:
                xs.append(float(a["x"]))
    if len(xs) >= 2:
        return min(xs), max(xs)
    return None


def _calib_eval(result: Dict[str, object], x: float) -> float:
    """Energieachse g(x) des gewaehlten Kalibriermodells: Polynom oder
    stueckweise lineare Anker-Interpolation (result['pw']).

    Ausserhalb der Anker-Spanne ist das Polynom eine Hochrechnung: ein Kubik
    aus wenigen Ankern kann die Achse weit ueber das gemessene Ende hinaus
    aufblaeuen (Bug 11.12.2026: Spektrum im manuellen Modus "bis 5000 keV"
    statt 3000 keV, Marker daneben). Ausserhalb der Spanne wird deshalb wie
    im Interactive-Modus (interactive_apply_fit, Bugfix 10.12.2026) linear
    mit der lokalen Steigung am Spann-Rand fortgesetzt."""
    pw = result.get("pw")
    if pw:
        return _pw_eval_arrays([float(v) for v in pw[0]], [float(v) for v in pw[1]], x)
    coef = result.get("coef")
    x = float(x)
    span = _calib_span(result)
    if coef and span:
        lo, hi = span
        if x < lo:
            return float(_poly_eval(coef, lo)) + float(_poly_deriv(coef, lo)) * (x - lo)
        if x > hi:
            return float(_poly_eval(coef, hi)) + float(_poly_deriv(coef, hi)) * (x - hi)
    return _poly_eval(coef, x)


def _calib_model_name(
    result: Dict[str, object], english: bool = False,
) -> str:
    """Name of the axis correction, for the console and the plots."""
    if result.get("offset_only"):
        return "constant offset only (no gain)"
    if result.get("pw"):
        return f"piecewise linear ({len(result['pw'][0])} anchors)"
    return f"poly degree {result['degree']}"


def groups_in_blob(
    chain_groups: List[Dict[str, object]],
    chain_matched: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
) -> List[Dict[str, object]]:
    """Erwartete Linien-Gruppen, die in einem gemessenen Peak-Komplex stecken.

    Ein Peak, der deutlich breiter ist als die Aufloesung, ist ein Multiplett:
    die darin liegenden Kettenlinien sind nachweisbar vorhanden, lassen sich
    aber einzeln nicht zuordnen. Sie zaehlen deshalb als 'enthalten' und nicht
    als 'fehlend'.
    """
    matched_ids = {id(m.get("group")) for m in chain_matched}
    peak_by_x = {float(p["x_centroid"]): p for p in peaks}
    out: List[Dict[str, object]] = []
    for g in chain_groups:
        if id(g) in matched_ids or float(g["wsum"]) < 0.04:
            continue
        cen_g = float(g["cen"])
        for m in chain_matched:
            p = peak_by_x.get(float(m["x"]))
            if p is None:
                continue
            pw = float(p["fwhm"])
            mw = (model.fwhm(float(m["x"])) if model is not None else None) or 0.0
            if pw <= 0 or pw < 1.5 * mw:
                continue  # schmaler, aufgeloster Peak -> kein Komplex
            if abs(cen_g - float(m["x"])) <= AUTO_BLOB_LINE_SPAN * pw:
                out.append(g)
                break
    return out


def chain_calibrate(
    groups: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
    *,
    allow_pw: bool = True,
    max_degree: int = 3,
    min_lines: int = 5,
    max_rms_fwhm: float = 1.0,
    vote_cap: int = 2,
    combo_cap: int = 40000,
    max_tol: float = 15.0,
    tol_fwhm_frac: float = 0.5,
    min_snr_match: float = 8.0,
    max_missing_strong_frac: float = 0.35,
    min_score: float = 70.0,
    warn_score: float = 50.0,
    aux_groups: Optional[List[Dict[str, object]]] = None,
    min_strong_frac: float = 0.5,
    max_slope_dev: float = 0.30,
    max_axis_shift_frac: float = 0.08,
) -> Optional[Dict[str, object]]:
    """RANSAC ueber Polynommodelle Grad 0..max_degree.

    Jede Linien-Gruppe stimmt fuer nahe Peaks einen Vote ab
    (gemessener Centroid -> Literatur-Centroid), gewichtet mit relAmp * SNR.
    k = Grad+1 Votes werden gesampelt, das Polynom gefittet und der gewichtete
    Konsens gezaehlt. Fehlende Linien (z. B. Th234 in einer Ra226-Probe) sind
    damit automatisch toleriert. Das Modell wird in der Richtung
    Literatur = g(gemessene Achse) gefittet, damit g direkt auf die Energieachse
    anwendbar ist. Guards: strenge Monotonie auf der ganzen Achse,
    Mindestanzahl gematchter Gruppen, Kern-RMS-Grenze in FWHM-Einheiten.

    Verdikt dreistufig: 'ok' (Score >= min_score, ohne Befund), 'warn'
    (Score warn_score..min_score oder weiche Befunde -> Uebernahme mit
    Warnung im Plot, Overlay evtl. nicht passend), 'reject' (Score <
    warn_score oder Kern-RMS-Guard verletzt).

    Wichtig fuer die Guete: Fit und Bewertung arbeiten in Einheiten der
    lokalen Toleranz (resid / tol(E)). Sonst dominieren die breiten
    Hochenergie-Linien (tol 20-30 keV) den Fit und die scharfen
    Niederenergie-Linien (Pb210 46.5, Pb214 77.1) werden 6-8 keV weit
    verschoben. max_tol begrenzt zusaetzlich, wie weit ein "Match" bei
    breiten Peaks sein darf; min_snr_match haelt Noise-Blobs raus.
    """
    if not groups or not peaks:
        return None

    # Zusatzanker (Einzelnuklide, manuelle Such-Energien): stuetzen den Fit,
    # zaehlen aber NICHT in die Ketten-Abdeckung -- der Score bleibt damit eine
    # Aussage ueber die gewaehlte Zerfallsreihe.
    chain_groups = [dict(g) for g in groups]
    for g in chain_groups:
        g.setdefault("aux", False)
    aux_list: List[Dict[str, object]] = []
    for g in (aux_groups or []):
        gg = dict(g)
        gg["aux"] = True
        aux_list.append(gg)
    pool: List[Dict[str, object]] = chain_groups + aux_list

    def tol_for(e: float) -> float:
        f = (model.fwhm(e) if model is not None else None) or 0.06 * max(e, 1.0)
        return min(max(2.0, tol_fwhm_frac * float(f)), max(2.0, float(max_tol)))

    def fit_w(cen: float, w: float) -> float:
        """Fit-Gewicht: Signifikanz, normiert auf die lokale Toleranz."""
        t = tol_for(cen)
        return w / (t * t)

    def anchor_candidates(g: Dict[str, object]) -> List[Tuple[float, float]]:
        """Moegliche Anker-Energien einer Linien-Gruppe: der intensitaets-
        gewichtete Gruppen-Centroid und - bei Multipletten - jede Einzel-Linie.
        Welche davon der gemessene Peak wirklich ist, entscheidet der globale
        Fit (kleinste normierte Abweichung), nicht die Amplitude allein."""
        cen = float(g["cen"])
        hint = g.get("hint")
        prim = float(hint) if hint is not None else cen
        out: List[Tuple[float, float]] = [(prim, float(g["wsum"]))]
        for le, la in (g.get("lines") or []):
            le, la = float(le), float(la)
            if la < 0.04 or abs(le - cen) < 1e-6:
                continue
            out.append((le, la))
        return out

    # (x_peak, Anker-Energie, Gewicht, Gruppen-ID)
    votes: List[Tuple[float, float, float, int]] = []
    for g in pool:
        # Sehr schwache Linien (relAmp < 0.04) werden nicht als Anker
        # verwendet: sie matchen gern auf Blob-Schultern und erzeugen
        # scheinbare Restfehler von 10-20 keV.
        if float(g["wsum"]) < 0.04:
            continue
        for cen_g, amp in anchor_candidates(g):
            win = max(0.10 * cen_g, 25.0)
            cand = [p for p in peaks if abs(p["x_centroid"] - cen_g) <= win]
            cand.sort(key=lambda p: -p["snr"])
            for p in cand[:vote_cap]:
                if float(p["snr"]) < min_snr_match and not p.get("grid"):
                    continue
                gw = 0.5 if p.get("grid") else 1.0  # nachgesuchte Grid-Anker: weich
                if g.get("multi"):
                    gw *= 0.4  # Multiplet-Verdacht: Blob-Centroid unzuverlaessig

                votes.append((
                    float(p["x_centroid"]), cen_g,
                    amp * min(float(p["snr"]), 25.0) * gw, id(g),
                ))
    if not votes:
        return None
    strong = [v for v in votes if v[2] >= 1.5] or votes

    def consensus(
        coef: Optional[List[float]],
        ev=None,
        pos_key: Optional[str] = None,
    ) -> List[Dict[str, object]]:
        # pos_key: fuer die stueckweise Kalibrierung wird die Peak-Position am
        # Maximum (p["x"]) verankert, nicht am Centroid. Bei asymmetrischen
        # Blobs (alte Uranprobe: Sattel/Compton-Schulter rechts) liegt der Centroid
        # mehrerer keV rechts vom sichtbaren Maximum - eine Centroid-Ankerung
        # bog die Achse krumm, damit die TABELLE 0.00 zeigte, waehrend die
        # Overlay-Linien im Plot neben den Peaks standen. Maximum-Ankerung
        # trifft, was der Nutzer sieht.
        evalf = ev if ev is not None else (lambda x: _poly_eval(coef or [], x))
        def peak_pos(p: Dict[str, object]) -> float:
            if pos_key is not None and p.get(pos_key) is not None:
                return float(p[pos_key])
            return float(p["x_centroid"])
        matched: List[Dict[str, object]] = []
        used: set = set()
        # Starke Gruppen zuerst: wenn eine Kettenlinie und ein Zusatzanker
        # denselben Peak beanspruchen, gewinnt die signifikanzstaerkere Zuordnung.
        for g in sorted(pool, key=lambda gg: -float(gg["wsum"])):
            if float(g["wsum"]) < 0.04:
                continue
            cen = float(g["cen"])
            cands = anchor_candidates(g)
            best_p, bw, best_anchor = None, 0.0, cen
            for p in peaks:
                if p["x_centroid"] in used:
                    continue
                if float(p["snr"]) < min_snr_match and not p.get("grid"):
                    continue
                px = evalf(peak_pos(p))
                ok = [
                    (abs(px - c) / tol_for(c), -a, c)
                    for c, a in cands if abs(px - c) <= tol_for(c)
                ]
                if not ok:
                    continue
                ok.sort()
                w = float(g["wsum"]) * min(float(p["snr"]), 25.0)
                if p.get("grid"):
                    w *= 0.5  # nachgesuchter Grid-Anker: halbes Gewicht
                if w > bw:
                    best_p, bw, best_anchor = p, w, ok[0][2]
            if best_p is not None:
                used.add(best_p["x_centroid"])
                anchor = best_anchor
                matched.append({
                    "label": str(g["label"]), "cen_lit": anchor,
                    "cen_group": cen, "group": g,
                    "x": float(best_p["x_centroid"]), "wsum": float(g["wsum"]),
                    "snr": float(best_p["snr"]), "n": int(g["n"]),
                    "aux": bool(g.get("aux")),
                    "chain": str(g.get("chain") or ""),
                    "x_anchor": peak_pos(best_p),
                    "resid": anchor - evalf(peak_pos(best_p)),
                })
        return matched

    axis_floor = -max(10.0, 0.02 * max(axis_hi, 1.0))
    pool_strong = sum(1 for g in chain_groups if float(g["wsum"]) >= 0.15)
    pool_groups = len(chain_groups)
    per_deg: List[Dict[str, object]] = []
    def score_candidate(
        deg: int,
        coef: Optional[List[float]],
        matched: List[Dict[str, object]],
        score: float,
        pw: Optional[Tuple[List[float], List[float]]] = None,
    ) -> Optional[Dict[str, object]]:
        wts = [float(m["wsum"]) * min(float(m["snr"]), 25.0) for m in matched]
        res = [float(m["resid"]) for m in matched]
        tols = [tol_for(float(m["cen_lit"])) for m in matched]
        wsum = sum(wts) or 1e-12
        rms_all = math.sqrt(sum(r * r for r in res) / max(len(res), 1))
        rms_keV = math.sqrt(sum(w * r * r for w, r in zip(wts, res)) / wsum)
        core = [(w, r) for w, r in zip(wts, res) if abs(r) <= max(2.5 * rms_keV, 0.5)]
        if core:
            cw = sum(w for w, _ in core) or 1e-12
            rms_core = math.sqrt(sum(w * r * r for w, r in core) / cw)
        else:
            rms_core = rms_keV
        chi2 = sum(w * (r / t) ** 2 for w, r, t in zip(wts, res, tols))
        rms_tol = math.sqrt(chi2 / wsum)
        if pw is not None:
            # Fuer stueckweise Interpolation ist der Anker-Residuum per
            # Definition 0 (zirkulaer). Stattdessen zaehlt die Plausibilitaet
            # der lokalen Achsensteigungen: mittlere Abweichung der
            # Segment-Steigungen von 1.
            _xs, _ys = pw
            _devs = [abs((_ys[j + 1] - _ys[j]) / (_xs[j + 1] - _xs[j]) - 1.0)
                     for j in range(len(_xs) - 1)]
            # max(Steigungs-Plausibilitaet, Residuen nicht-Anker-gestuetzter
            # Matches) - eine 3-Anker-Interpolation, die eine starke Linie
            # 6 keV weit verfehlt, darf nicht besser scores als eine
            # 4-Anker-Interpolation, die alle Anker exakt trifft.
            rms_tol = max(sum(_devs) / max(1, len(_devs)), rms_tol)
        chi2_red = math.sqrt(chi2 / (wsum * max(1, len(matched) - (deg + 1))))
        chain_matched = [m for m in matched if not m["aux"]]
        aux_matched = [m for m in matched if m["aux"]]
        # Linien in einem NICHT aufloesbaren Peak-Komplex: ist ein gemessener
        # Peak deutlich breiter als die Aufloesung, steckt in ihm ein ganzes
        # Multiplett. Die darin liegenden Kettenlinien sind dann vorhanden,
        # lassen sich aber einzeln nicht zuordnen - sie zaehlen deshalb als
        # "im Komplex enthalten" und nicht als fehlend.
        in_blob = groups_in_blob(chain_groups, chain_matched, peaks, model)
        in_blob_strong = sum(1 for g in in_blob if float(g["wsum"]) >= 0.15)
        strong_matched = sum(1 for m in chain_matched if m["wsum"] >= 0.15)
        strong_total_all = sum(1 for g in chain_groups if float(g["wsum"]) >= 0.15)
        aux_total = sum(1 for g in aux_list if float(g["wsum"]) >= 0.04)
        # Kurz-Linienlisten (z. B. chem-sptd-Uran: 5 bzw. 6 Linien) koennen eine
        # absolute Mindestzahl von 5 starken Linien nie erfuellen. Deshalb wird
        # die Anforderung an die Groesse des Pools gekoppelt: mindestens die
        # Haelfte der starken Gruppen, aber nie weniger als 3.
        min_strong_required = min(
            int(min_lines), max(3, int(math.ceil(min_strong_frac * strong_total_all)))
        )
        # --- MatchingScore 0..100 (ein einziger, vergleichbarer Wert) -------
        #  55 %: Anteil der STARKEN Kettenlinien, die gefunden wurden
        #  15 %: Anteil aller erwarteten Linien-Gruppen (auch schwacher)
        #  30 %: Restfehler, normiert auf die je Energie geltende Toleranz
        # Ohne mindestens die Haelfte der starken Linien wird der Score auf 55
        # gedeckelt: eine halbe Kette ist kein belastbarer Kalibrierbeleg.
        strong_cov = (
            (strong_matched + in_blob_strong) / strong_total_all if strong_total_all else 0.0
        )
        all_cov = (len(chain_matched) + len(in_blob)) / max(1, len(chain_groups))
        resid_q = max(0.0, 1.0 - min(1.0, float(rms_tol)))
        matching_score = 100.0 * (0.55 * strong_cov + 0.15 * all_cov + 0.30 * resid_q)
        if strong_cov < 0.5:
            matching_score = min(matching_score, 55.0)
        matching_score = max(0.0, min(100.0, matching_score))
        fwhms = [float(model.fwhm(m["cen_lit"]) or 0.0) for m in matched] if model else []
        fwhms = [f for f in fwhms if f > 0]
        fwhm_med = median(fwhms) if fwhms else 0.0
        # Fehlende STARKE Linien sind ein starkes Gegenargument: eine Kette,
        # deren Hauptlinien im Spektrum fehlen, passt nicht (z. B. Th232 mit
        # 583/911/969/2615 keV auf einem Ra226-Spektrum).
        missing_allowed = max(2.0, max_missing_strong_frac * strong_total_all)
        hard_reasons: List[str] = []
        soft_reasons: List[str] = []
        if strong_matched < min_strong_required:
            soft_reasons.append(
                f"only {strong_matched} strong chain lines found "
                f"(needed {min_strong_required} of {strong_total_all})"
            )
        if fwhm_med > 0 and rms_core > max_rms_fwhm * fwhm_med:
            hard_reasons.append(
                f"Kern-RMS {rms_core:.1f} keV > {max_rms_fwhm:.1f} x FWHM ({fwhm_med:.1f} keV)"
            )
        strong_missing = strong_total_all - strong_matched - in_blob_strong
        if strong_missing > missing_allowed:
            soft_reasons.append(
                f"{strong_missing} strong lines missing "
                f"(allowed at most {missing_allowed:.0f})"
            )
        if matching_score < min_score:
            soft_reasons.append(f"MatchingScore {matching_score:.0f} < {min_score:.0f}")
        # Overfitting-Schutz: ein Polynom Grad d mit nur d+2 Ankern trifft
        # praktisch jede Linie auf 0.0 keV genau (Kern-RMS ~ 0), ohne dass die
        # Kalibrierung damit bewiesen waere. Ab Grad 2 wird ein Anker mehr
        # verlangt. Zaehlend sind nur die EVIDENZEN DER KETTE selbst: Zusatz-
        # anker (Nuklid/Such-Energie) stuetzen den Fit, duerfen den Schutz aber
        # nicht fuellen, sonst legitimiert ein falsch zugeordneter Suchpeak
        # einen Zufallsfit der Kette.
        if pw is None and deg >= 2 and len(chain_matched) < deg + 3:
            soft_reasons.append(
                f"too few chain anchors for polynomial degree {deg}: {len(chain_matched)} "
                f"(min. {deg + 3}), a residual near 0 is no proof"
            )
        # Dreistufiges Verdikt:
        #  'ok'    = ohne Befund (Score >= min_score, alle Guetestimmen erfuellt)
        #  'warn'  = Durchwinken mit Warnung: Score unter min_score, aber noch
        #            >= warn_score, und nur "weiche" Befunde (zu wenige/fehlende
        #            Linien, Overfitting-Verdaacht). Der Plot traegt eine Warnung,
        #            dass der Reihen-Overlay moeglicherweise nicht passt.
        #  'reject'= harte Ablehnung: Score < warn_score oder physikalischer
        #            Kern-Guard (Kern-RMS > max_rms_fwhm x FWHM) verletzt.
        if hard_reasons or matching_score < warn_score:
            verdict_status = "reject"
            reasons = hard_reasons + soft_reasons
        elif soft_reasons:
            verdict_status = "warn"
            reasons = list(soft_reasons)
        else:
            verdict_status = "ok"
            reasons = []
        verdict = verdict_status != "reject"
        matched_labels = {m["label"] for m in matched}
        in_blob_labels = [str(g["label"]) for g in in_blob]
        in_blob_set = {id(g) for g in in_blob}
        strong_total = strong_total_all
        return {
            "degree": deg, "coef": coef, "matched": matched, "pw": pw,
            "groups_total": len(chain_groups),
            "chain_matched": len(chain_matched),
            "in_blob": in_blob_labels,
            "in_blob_count": len(in_blob),
            "in_blob_strong": in_blob_strong,
            "unmatched": [
                str(g["label"]) for g in chain_groups
                if str(g["label"]) not in matched_labels and id(g) not in in_blob_set
            ],
            "unmatched_strong": [
                str(g["label"]) for g in chain_groups
                if float(g["wsum"]) >= 0.15 and str(g["label"]) not in matched_labels
                and id(g) not in in_blob_set
            ],
            "rms_core": rms_core, "rms_all": rms_all,
            "rms_tol": rms_tol, "chi2_red": chi2_red,
            "score": score,
            "matching_score": matching_score,
            "strong_cov": strong_cov, "all_cov": all_cov, "resid_q": resid_q,
            "strong_matched": strong_matched,
            "strong_total": strong_total,
            "strong_missing": strong_missing,
            "weak_matched": len(chain_matched) - strong_matched,
            "aux_total": aux_total, "aux_matched": len(aux_matched),
            "min_strong_required": min_strong_required,
            "verdict": verdict,
            "verdict_status": verdict_status,
            "verdict_reasons": list(reasons),
            "anchor_lo": min(m["cen_lit"] for m in matched),
            "anchor_hi": max(m["cen_lit"] for m in matched),
            "fwhm_med": fwhm_med,
        }

    for deg in range(0, max_degree + 1):
        k = deg + 1
        if len(strong) < k:
            continue
        combos = list(itertools.combinations(range(len(strong)), k))
        if len(combos) > combo_cap:
            combos = combos[:: len(combos) // combo_cap + 1]
        best_deg: Optional[Tuple[float, List[float], List[Dict[str, object]]]] = None
        for idx in combos:
            sel = [strong[i] for i in idx]
            if len({s[3] for s in sel}) < k:  # verschiedene Gruppen
                continue
            coef = _polyfit_wls([(x, c, fit_w(c, w)) for x, c, w, _g in sel], deg)
            if coef is None:
                continue
            matched = consensus(coef)
            if len(matched) < max(3, deg + 2):
                continue
            # Kalibrierung muss monoton sein; ein kleiner negativer
            # Achsenoffset (Kanal 0 ist keine physikalische Energie) ist erlaubt.
            if not _poly_monotone(coef, axis_lo, axis_hi) or _poly_eval(coef, axis_lo) < axis_floor:
                continue
            pts = [
                (m["x"], m["cen_lit"],
                 fit_w(m["cen_lit"], m["wsum"] * min(m["snr"], 25.0))
                 * (0.4 if (m.get("group") or {}).get("multi") else 1.0))
                for m in matched
            ]
            coef2, _kept, _rms_norm = _robust_polyfit(pts, deg)
            if coef2 is None:
                continue
            if not _poly_monotone(coef2, axis_lo, axis_hi) or _poly_eval(coef2, axis_lo) < axis_floor:
                continue
            matched2 = consensus(coef2)
            if len(matched2) < max(3, deg + 2):
                continue
            # Physikalische Plausibilitaets-Pruefung: eine Energiekalibrierung
            # ist nahezu linear. Ein Polynom, das z. B. 779 keV auf 402 keV
            # zusammenstaucht (slope 0.3), ist kein Messoffset, sondern ein
            # Zufallsfit durch zu wenige Anker (Overfitting).
            xs2 = [float(m["x"]) for m in matched2]
            if max(xs2) > min(xs2) + 1.0:
                s_lo, s_hi = _poly_slope_range(coef2, min(xs2), max(xs2))
                if s_lo < 1.0 - max_slope_dev or s_hi > 1.0 + max_slope_dev:
                    continue
                if any(
                    abs(_poly_eval(coef2, float(m["x"])) - float(m["x"]))
                    > max(12.0, max_axis_shift_frac * float(m["x"]))
                    for m in matched2
                ):
                    continue
            score = sum(m["wsum"] * min(m["snr"], 25.0) for m in matched2)
            # Kandidaten ranking = derselbe MatchingScore, den der Nutzer sieht
            # (Abdeckung + Restfehler), bei Gleichstand die Anker-Gewichtung.
            # Zwei Zuordnungen koennen dieselben Gruppen matchen und damit
            # dieselbe Gewichtung haben (Blob bei 84.4 keV <-> Th231 84.2 oder
            # <-> Gruppen-Centroid 91.1): dann entscheidet der Restfehler.
            cm2 = [m for m in matched2 if not m.get("aux")]
            wsum2 = sum(float(m["wsum"]) * min(float(m["snr"]), 25.0) for m in matched2)
            chi2_2 = sum(
                float(m["wsum"]) * min(float(m["snr"]), 25.0)
                * (0.4 if (m.get("group") or {}).get("multi") else 1.0)
                * (float(m["resid"]) / tol_for(float(m["cen_lit"]))) ** 2
                for m in matched2
            )
            rms_tol2 = math.sqrt(chi2_2 / max(1e-12, wsum2))
            blob2 = groups_in_blob(chain_groups, cm2, peaks, model)
            blob_strong2 = sum(1 for g in blob2 if float(g["wsum"]) >= 0.15)
            strong_cov2 = (
                (sum(1 for m in cm2 if m["wsum"] >= 0.15) + blob_strong2) / pool_strong
                if pool_strong else 0.0
            )
            all_cov2 = (len(cm2) + len(blob2)) / max(1, pool_groups)
            ms2 = 100.0 * (
                0.55 * strong_cov2 + 0.15 * all_cov2
                + 0.30 * max(0.0, 1.0 - min(1.0, rms_tol2))
            )
            if strong_cov2 < 0.5:
                ms2 = min(ms2, 55.0)
            metric = (ms2, score)
            if best_deg is None or metric > best_deg[0]:
                best_deg = (metric, coef2, matched2)
        if best_deg is None:
            continue
        metric, coef, matched = best_deg
        res_c = score_candidate(deg, coef, matched, float(metric[1]))
        if res_c is not None:
            per_deg.append(res_c)

    # --- Stueckweise lineare Anker-Interpolation (Fallback bei krummer Achse)
    # Globale Polynome Grad 1..3 koennen eine lokal nichtlineare Energieachse
    # (Gain-Kruemmung bei niedrigen Energien) nicht ausgleichen: weichen die
    # Roh-Offsets benachbarter Anker stark voneinander ab (alte Uranprobe: +6, +11,
    # +3.5, +6 keV), bleibt jeder globale Fit bei Residuen mehrerer keV - die
    # Overlay-Linien sitzen sichtbar neben den Peaks. Deshalb wird zusaetzlich
    # stueckweise lineare Interpolation durch die Anker angeboten (Standard-
    # Kalibrierpraxis): sie trifft alle Anker exakt und laeuft ausserhalb des
    # Ankerbereichs mit der Rand-Slope weiter. Angeboten nur, wenn die besten
    # Polynom-Kandidaten schlechte Restfehler zeigen (rms_tol >= 0.3 x
    # Toleranz) - bei gerader Achse bleibt das Polynom das Modell der Wahl.
    # Guards: >= 3 Anker, streng monoton, lokale Steigungen in +/-0.45 um 1,
    # Anker-Versatz <= max(12 keV, 8 % der Rohenergie).
    pw_dev_cap = 0.45
    best_poly_rms_tol = min((float(r["rms_tol"]) for r in per_deg), default=9.0)
    if allow_pw and best_poly_rms_tol >= 0.30 and len(strong) >= 3:
        seen_pw: set = set()
        peak_by_centroid = {float(p["x_centroid"]): p for p in peaks}
        for k in range(3, min(len(strong), 6) + 1):
            combos = list(itertools.combinations(range(len(strong)), k))
            if len(combos) > combo_cap:
                combos = combos[:: len(combos) // combo_cap + 1]
            for idx in combos:
                sel = sorted((strong[i] for i in idx), key=lambda s: float(s[0]))
                if len({s[3] for s in sel}) < k:
                    continue
                # Anker-Rohposition = Peak-Maximum (p["x"]), nicht Centroid:
                # die Overlay-Linie soll auf dem sichtbaren Peak sitzen.
                xs_ = []
                for s in sel:
                    pk = peak_by_centroid.get(float(s[0]))
                    xs_.append(float(pk["x"]) if pk is not None else float(s[0]))
                ys_ = [float(s[1]) for s in sel]
                if any(b <= a for a, b in zip(ys_, ys_[1:])):
                    continue
                if any(x2 - x1 < 1.0 for x1, x2 in zip(xs_, xs_[1:])):
                    continue
                if any(
                    abs((y2 - y1) / (x2 - x1) - 1.0) > pw_dev_cap
                    for x1, x2, y1, y2 in zip(xs_, xs_[1:], ys_, ys_[1:])
                ):
                    continue
                if any(
                    abs(y - x) > max(12.0, max_axis_shift_frac * x)
                    for x, y in zip(xs_, ys_)
                ):
                    continue
                key_pw = tuple(round(v, 2) for v in xs_) + tuple(round(v, 2) for v in ys_)
                if key_pw in seen_pw:
                    continue
                seen_pw.add(key_pw)
                matched_pw = consensus(
                    None,
                    lambda x, _a=xs_, _b=ys_: _pw_eval_arrays(_a, _b, x),
                    pos_key="x",
                )
                if len(matched_pw) < max(3, k):
                    continue
                score_pw = sum(
                    float(m["wsum"]) * min(float(m["snr"]), 25.0) for m in matched_pw
                )
                res_pw = score_candidate(k - 1, None, matched_pw, score_pw, pw=(xs_, ys_))
                if res_pw is not None:
                    per_deg.append(res_pw)

    if not per_deg:
        return None
    # Fit-Leiter pro Grad (Diagnose/Hilfe fuer den Nutzer).
    ladder = [
        {
            "degree": int(r["degree"]), "matched": len(r["matched"]), "pw": bool(r.get("pw")),
            "score": float(r["score"]), "rms_core": float(r["rms_core"]),
            "rms_all": float(r["rms_all"]), "rms_tol": float(r["rms_tol"]),
            "chi2_red": float(r["chi2_red"]), "verdict": bool(r["verdict"]),
            "verdict_status": str(r.get("verdict_status", "ok" if r["verdict"] else "reject")),
            "matching_score": float(r["matching_score"]),
            "strong_matched": int(r["strong_matched"]),
            "strong_total": int(r["strong_total"]),
            "weak_matched": int(r["weak_matched"]),
            "aux_matched": int(r.get("aux_matched", 0)),
            "min_strong_required": int(r.get("min_strong_required", 0)),
            "verdict_reasons": list(r.get("verdict_reasons", [])),
        }
        for r in per_deg
    ]
    # Auswahl: erst PASST-Modelle ('ok'), dann Modelle mit Warnung ('warn'),
    # dann beste Guete in Toleranz-Einheiten (reduziertes Chi^2 mit leichtem
    # Grad-Penalty -> kein Overfitting, aber auch kein zu niedriger Grad),
    # dann Score, dann niedrigerer Grad.
    per_deg.sort(
        key=lambda r: (
            {"ok": 2, "warn": 1}.get(str(r.get("verdict_status", "")), 0),
            float(r["matching_score"]),
            -(float(r["chi2_red"]) * (1.0 + 0.05 * int(r["degree"]))),
            float(r["score"]),
            -int(r["degree"]),
        ),
        reverse=True,
    )
    per_deg[0]["ladder"] = ladder
    return per_deg[0]


def chain_offset_fallback(
    chain_groups: List[Dict[str, object]],
    peak_list: List[Dict[str, object]],
    model: Optional[ResolutionModel],
    max_tol: float,
    min_snr: float,
    max_offset_keV: float,
) -> Optional[Dict[str, object]]:
    """Offset-Fallback fuer Ketten mit zu wenigen verankerbaren Linien.

    Eine kuratierte Kette wie U235:chem-sptd stellt nur zwei Anker-Linien (143,8 und
    185,7 keV). Hat die eine keinen Peak in Reichweite, findet der regulare Fit
    keinen Konsens - die Achse bleibt unbearbeitet, obwohl die andere Linie
    deutlich auf ihrem Peak sitzt. In einem solchen Fall wird hier
    ausschliesslich ein konstanter Offset gesetzt: kein Gain, kein Polynom,
    keine stueckweise Interpolation, die Achse wird also nicht gestaucht oder
    gebogen.

    Anker je Ketten-Gruppe ist der signifikanzstaerkste Peak im Suchfenster.
    Peaks, die deutlich breiter sind als die Detektorbreite (verschmolzene
    Multipletts, Röntgenlinien-Komplexe wie der Thorium-K-Komplex bei ~84 keV),
    werden verworfen: ihr Centroid gehoert keiner einzelnen Linie. Mehrere Anker
    müssen denselben Offset innerhalb der halben Peakbreite bestaetigen, sonst
    gibt es keinen Fallback. Das Ergebnis traegt 'offset_only' und wird nur mit
    Warnung uebernommen.
    """
    if not chain_groups or not peak_list or float(max_offset_keV) <= 0.0:
        return None

    def fwhm_model(e: float) -> float:
        if model is not None:
            try:
                v = float(model.fwhm(e) or 0.0)
            except Exception:
                v = 0.0
            if v > 0.0:
                return v
        return max(2.0, 0.06 * max(float(e), 1.0))

    matched: List[Dict[str, object]] = []
    used: set = set()
    for g in sorted(chain_groups, key=lambda gg: -float(gg.get("wsum") or 0.0)):
        try:
            cen = float(g["cen"])
        except (TypeError, ValueError, KeyError):
            continue
        win = max(float(max_tol), 0.10 * cen)
        best_p: Optional[Dict[str, object]] = None
        for p in peak_list:
            try:
                snr = float(p.get("snr") or 0.0)
                px = float(p["x_centroid"])
            except (TypeError, ValueError, KeyError):
                continue
            if snr < float(min_snr) or abs(px - cen) > win or px in used:
                continue
            f_meas = float(p.get("fwhm") or 0.0)
            if f_meas > 1.8 * fwhm_model(cen):
                continue      # breiter als der Detektor: Komplex, kein Anker
            if best_p is None or snr > float(best_p["snr"]):
                best_p = p
        if best_p is None:
            continue
        used.add(float(best_p["x_centroid"]))
        matched.append({
            "label": str(g["label"]), "cen_lit": cen, "cen_group": cen,
            "group": g, "x": float(best_p["x_centroid"]),
            "wsum": float(g.get("wsum") or 0.0), "snr": float(best_p["snr"]),
            "n": int(g.get("n") or 1), "aux": bool(g.get("aux")),
            "chain": str(g.get("chain") or ""),
            "x_anchor": float(best_p["x_centroid"]),
            "resid": cen - float(best_p["x_centroid"]),
            "fwhm": float(best_p.get("fwhm") or 0.0),
        })
    if not matched:
        return None

    offs = sorted(float(m["resid"]) for m in matched)
    offset = offs[len(offs) // 2]
    if abs(offset) > float(max_offset_keV):
        return None
    f_med = sorted(float(m["fwhm"]) or fwhm_model(float(m["cen_lit"])) for m in matched)
    f_med = f_med[len(f_med) // 2] or fwhm_model(float(matched[0]["cen_lit"]))
    spread = max(abs(float(m["resid"]) - offset) for m in matched)
    if len(matched) > 1 and spread > max(3.0, 0.6 * f_med):
        return None       # Anker zeigen in verschiedene Richtungen

    strong_total = sum(1 for g in chain_groups if float(g.get("wsum") or 0.0) >= 0.15)
    strong_matched = sum(1 for m in matched if float(m["wsum"]) >= 0.15)
    matched_labels = {str(m["label"]) for m in matched}
    resids = [float(m["cen_lit"]) - (float(m["x"]) + offset) for m in matched]
    tols = [max(float(max_tol), 0.10 * float(m["cen_lit"])) for m in matched]
    rms_all = math.sqrt(sum(r * r for r in resids) / max(len(resids), 1))
    rms_tol = math.sqrt(
        sum((r / t) ** 2 for r, t in zip(resids, tols)) / max(len(resids), 1)
    )
    strong_cov = strong_matched / max(1, strong_total)
    all_cov = len(matched) / max(1, len(chain_groups))
    strong_missing = max(0, strong_total - strong_matched)
    resid_q = float(strong_missing) * 12.0
    matching_score = min(
        100.0, 30.0 + 14.0 * strong_matched + 5.0 * (len(matched) - strong_matched)
        - resid_q + (2.0 if abs(offset) <= 0.25 * f_med else 0.0)
    )
    return {
        "degree": 0, "coef": [float(offset), 1.0], "pw": None,
        "offset_only": True, "offset_keV": float(offset),
        "matched": matched,
        "groups_total": len(chain_groups), "chain_matched": len(matched),
        "in_blob": [], "in_blob_count": 0, "in_blob_strong": 0,
        "unmatched": [str(g["label"]) for g in chain_groups
                      if str(g["label"]) not in matched_labels],
        "unmatched_strong": [str(g["label"]) for g in chain_groups
                             if float(g.get("wsum") or 0.0) >= 0.15
                             and str(g["label"]) not in matched_labels],
        "rms_core": rms_all, "rms_all": rms_all, "rms_tol": rms_tol,
        "chi2_red": 1.0, "score": matching_score,
        "matching_score": matching_score,
        "strong_cov": strong_cov, "all_cov": all_cov, "resid_q": resid_q,
        "strong_matched": strong_matched, "strong_total": strong_total,
        "strong_missing": strong_missing,
        "weak_matched": len(matched) - strong_matched,
        "aux_total": 0, "aux_matched": 0, "min_strong_required": 3,
        "verdict": True, "verdict_status": "warn",
        "verdict_reasons": [
            f"offset fallback: {len(matched)} anchors "
            f"(strong {strong_matched}/{strong_total}) - constant offset only "
            f"{offset:+.2f} keV, axis not squeezed"
        ],
        "anchor_lo": min(float(m["cen_lit"]) for m in matched),
        "anchor_hi": max(float(m["cen_lit"]) for m in matched),
        "fwhm_med": f_med,
    }


def _verdict_status(result: Dict[str, object]) -> str:
    status = str(result.get("verdict_status") or ("ok" if result.get("verdict") else "reject"))
    return status if status in {"ok", "warn", "reject"} else "reject"


def _verdict_rank(result: Dict[str, object]) -> int:
    return {"ok": 2, "warn": 1}.get(_verdict_status(result), 0)


def _verdict_tag(result: Dict[str, object]) -> str:
    return {
        "ok": "adopted",
        "warn": "adopted (with warning)",
        "reject": "NOT adopted",
    }[_verdict_status(result)]


def make_chain_overlay_annotation(
    energy: float,
    label: str,
    chain_key: str,
    color: str,
    rel_amp: Optional[float] = None,
    variant: Optional[str] = None,
) -> Dict[str, object]:
    """Reine Overlay-Markierung einer Zerfallsreihen-Linie.

    Keine Peak-Suche, keine ROI-Integration, keine Kalibrierung.
    rel_amp = erwartete relative Intensität (Literatur) für den Amplituden-Balken.
    """
    e = float(energy)
    amp: Optional[float] = None
    if rel_amp is not None:
        try:
            amp = max(0.0, min(1.0, float(rel_amp)))
        except (TypeError, ValueError):
            amp = None
    return make_annotation(
        x=e, label=label, peak_text=label, expected_energy=e,
        overlay=True, mark_only=True, chain=chain_key, variant=variant,
        color=color, rel_amp=amp,
    )


def find_local_peak_scaled(
    energies: List[float],
    search_ys: List[float],
    center: float,
    args: argparse.Namespace,
    search_smooth: int,
    model: Optional[ResolutionModel] = None,
    multi_scale: bool = False,
    raw_ys: Optional[List[float]] = None,
    max_drift_fwhm: Optional[float] = None,
) -> Optional[Dict[str, object]]:
    """Peak-Suche mit Glaettungs-Skalenwahl.

    multi_scale=True (Einzelnuklid-Auswertung): die feinste Skala kann bei
    verrauschten Spektren nur Einzelkanal-Rauschspitzen zeigen. Ein echter
    CsI(Tl)-Peak ist nie schmaler als ~3 % seiner Energie; ist der Fund auf
    der feinsten Skala schmaler, wird die Suche auf groberen Skalen (12/30/60
    Bins) wiederholt und der erste Form-genuegende Fund gewonnen. Sonst bleibt
    es beim Befund der feinsten Skala (bisheriges Verhalten).

    raw_ys: ungeglaettete Netto-Counts fuer die Integral-Schiene
    (--peak-integrated-snr); ohne Angabe bleibt es bei der Hoehe-Schwelle.
    """
    scales = [max(1, int(search_smooth))]
    if multi_scale:
        for s in (12, 30, 60):
            if s > scales[-1]:
                scales.append(s)
    integ_snr = float(getattr(args, "peak_integrated_snr", PEAK_INTEGRAL_MIN_SNR))
    # Nutzer-Vereinbarung 12.12.2026: X-R-Komplex-Linien duerfen eine groessere
    # Drift-Grenze haben (XRAY_COMPLEX_MAX_DRIFT_FWHM); sonst gilt der globale Wert.
    drift_fwhm = (float(max_drift_fwhm) if max_drift_fwhm is not None
                  else float(getattr(args, "peak_max_drift_fwhm",
                                     PEAK_MAX_DRIFT_FWHM)))
    def _no_peak_no_width(att: Dict[str, object]) -> Dict[str, object]:
        """Ohne eigenen Peak gehoert die gemessene Halbwertsbreite einem fremden
        Gipfel. Die Felder wandern sonst als kleine Kreise an die Kurve (z. B.
        Eu152 1408,0 keV: Halbwertsbreite des K40-Peaks bei 1449/1450 keV) und
        erscheinen im Report als Breitenangabe einer Linie ohne Signal."""
        if not att.get("detected") and not att.get("local_max"):
            att["fwhm"] = None
            att["fwhm_left"] = None
            att["fwhm_right"] = None
            att["fwhm_half_y"] = None
            att["peak_index"] = -1
        return att

    fallback: Optional[Dict[str, object]] = None
    for s in scales:
        att = find_local_peak_relative(
            energies,
            search_ys,
            center=center,
            relative_window=args.peak_relative_window,
            threshold=args.peak_threshold,
            min_height=args.peak_min_height,
            smooth_window=s,
            neighbor_bins=args.peak_neighbor_bins,
            model=model,
            max_drift_fwhm=drift_fwhm,
            raw_ys=raw_ys,
            integrated_min_snr=integ_snr,
        )
        if att is None:
            continue
        if fallback is None:
            fallback = att
        f = att.get("fwhm")
        if f is not None and float(f) >= 0.03 * max(abs(float(center)), 1.0):
            return _no_peak_no_width(att)
        if att.get("via_integral"):
            # Integral-Fund: die gemessene Halbwertsbreite ist hier oft ein
            # Mess-Artefact (zu schmal), das Signal ueber die FWHM aber klar.
            return _no_peak_no_width(att)
    return _no_peak_no_width(fallback) if fallback is not None else None


def re_search_annotation(
    ann: Dict[str, object],
    energies: List[float],
    search_ys: List[float],
    args: argparse.Namespace,
    nuclide_key: Optional[str],
    search_smooth: int,
    model: Optional[ResolutionModel] = None,
    multi_scale: bool = False,
    raw_ys: Optional[List[float]] = None,
    max_drift_fwhm: Optional[float] = None,
) -> Dict[str, object]:
    """Peak-Suche für eine Annotation nach Kalibrierung erneut durchführen.

    Die Counts bleiben unverändert, nur die Energieachse wurde verschoben.
    Overlay-Markierungen (Zerfallsreihen) bleiben auf ihrer Nominalenergie
    und werden nicht neu gesucht. Einzelnuklid-Markierungen (nuclide_mark)
    bleiben ebenfalls auf ihrer Nominalenergie: die Suche dient nur der
    ehrlichen Auskunft, ob an dieser Stelle ein Peak sitzt - der gefundene
    Peak verschiebt die Markierung NICHT. Annotationen ohne Soll-Energie
    werden unverändert zurückgegeben. Label und mark_only-Flag bleiben erhalten.
    """
    if ann.get("mark_only") or ann.get("overlay"):
        return ann
    exp = ann.get("expected_energy")
    if exp is None:
        return ann
    exp = float(exp)
    # Nutzer-Vereinbarung 12.12.2026: X-R-Komplex-Linien (Nuercleus-Schluessel
    # in XRAY_SUPPLEMENT_KEYS, z. B. LuX bei Lu176) bekommen bei JEDEM Neu-Suchen
    # die groesserzuegige Drift-Grenze - auch nach der Kalibrierung (dort war der
    # Komplex um 0.007 keV durchgefallen). Gamma-Linien bleiben bei 0.75 x FWHM.
    if max_drift_fwhm is None and str(ann.get("nuclide_key") or "") in XRAY_SUPPLEMENT_KEYS:
        max_drift_fwhm = XRAY_COMPLEX_MAX_DRIFT_FWHM
    result = find_local_peak_scaled(
        energies, search_ys, exp, args, search_smooth, model,
        multi_scale=bool(multi_scale or ann.get("nuclide_mark")),
        raw_ys=raw_ys,
        max_drift_fwhm=max_drift_fwhm,
    )
    if ann.get("nuclide_mark"):
        out = dict(ann)
        out["x"] = exp  # Marke bleibt auf der Nominalenergie der Linie
        if result is None:
            out["detected"] = False
            out["local_max"] = False
        else:
            fx = float(result.get("x") or exp)
            tol = max(2.0, 0.5 * float(result.get("fwhm") or 0.0))
            out["detected"] = bool(abs(fx - exp) <= tol)
            out["local_max"] = bool(result.get("detected") or result.get("local_max"))
            drift_x = result.get("drift_peak_x")
            if not out["detected"] and drift_x is not None:
                fx = float(drift_x)
            out["mark_peak_x"] = fx
        return out
    if result is None:
        return ann
    result["expected_energy"] = exp
    # V0.19c: die Zugehoerigkeit bleibt erhalten - eine umbenannte Linie (Ba-X 37,3 keV)
    # bleibt eine Linie ihres Nuklids, auch nach jedem Neu-Suchen.
    if ann.get("nuclide_key") is not None:
        result["nuclide_key"] = ann.get("nuclide_key")
    label = ann.get("label")
    if not label or str(label).startswith("expected "):
        if nuclide_key is not None:
            label = nuclide_line_label(nuclide_key, exp)
        else:
            label = f"manuell {exp:.1f} keV"
    result["label"] = label
    if ann.get("rel_amp") is not None:
        result["rel_amp"] = ann["rel_amp"]
    if ann.get("mark_only"):
        result["mark_only"] = True
    if ann.get("nuclide_mark"):
        result["nuclide_mark"] = True
    if ann.get("no_calib"):
        result["no_calib"] = True
    if ann.get("calib_only"):
        # Rolle 'anchor' darf den Flag-Verlust beim Neu-Suchen nicht ueberstehen:
        # keine ROI/FWHM-Auswertung, auch nicht nach Kalibrierung/Verfeinerung.
        result["calib_only"] = True
    return result


def merge_same_peak_nuclide_marks(annotations: List[Dict[str, object]]) -> List[Dict[str, object]]:
    """Erwartete Linien desselben Nuklids, die alle auf demselben gemessenen Peak
    landen, zu einem einzigen Marker zusammenfassen.

    Ohne das bekommt ein nicht aufloesbarer Komplex so viele 'erkannt'-Eintraege
    wie er Literatur-Linien hat: die Lutetium-K-Linien 54.9 / 56.0 / 62.7 / 64.8
    keV liegen alle in einem Blob und wuerden denselben Peak viermal markieren.
    """
    grouped: Dict[Tuple[str, int], List[int]] = {}
    order: List[Tuple[str, int]] = []
    for idx, a in enumerate(annotations):
        exp = a.get("expected_energy")
        pi = a.get("peak_index")
        if exp is None or pi is None:
            continue
        if not (a.get("detected") or a.get("local_max")):
            continue
        prefix = str(a.get("label") or "").split()[0]
        if not prefix or prefix == "manuell":
            continue
        key = (prefix, int(pi))
        if key not in grouped:
            grouped[key] = []
            order.append(key)
        grouped[key].append(idx)

    drop: set = set()
    for key in order:
        idxs = grouped[key]
        if len(idxs) < 2:
            continue
        items = sorted(
            (annotations[i] for i in idxs),
            key=lambda a: (float(a.get("rel_amp") or 0.0),
                           float(a.get("roi_counts") or 0.0),
                           float(a.get("peak_height") or 0.0)),
            reverse=True,
        )
        keep = dict(items[0])
        energies = sorted(float(a["expected_energy"]) for a in items)
        keep["label"] = f"{key[0]} {energies[0]:.1f}-{energies[-1]:.1f} keV ({len(energies)} lines)"
        keep["peak_text"] = str(keep["label"])
        keep["multiplet_lines"] = energies
        annotations[idxs[0]] = keep
        drop.update(idxs[1:])
    if not drop:
        return annotations
    return [a for i, a in enumerate(annotations) if i not in drop]


def add_roi_fields(
    ann: Dict[str, object],
    xs: List[float],
    integration_ys: List[float],
    analysis_ys: List[float],
    args: argparse.Namespace,
    x_unit: str,
    foot_smoothing: Optional[int] = None,
) -> None:
    # Nur-Markierung / Overlay (Zerfallsreihen-Peaks): keine Fuss-/ROI-Integration,
    # keine FWHM-Auswertung -- nur Peak-Position mit Label (Nuklid + keV).
    if ann.get("mark_only") or ann.get("overlay"):
        ann["peak_text"] = str(ann.get("label") or "")
        return
    n = min(len(xs), len(integration_ys), len(analysis_ys))
    if n == 0:
        return
    xs = xs[:n]
    integration_ys = integration_ys[:n]
    analysis_ys = analysis_ys[:n]
    if not ann.get("detected"):
        # Kein als Peak erkanntes Signal: keine ROI-, FWHM- und keine
        # Integrations-Auswertung. Ubrig bleibt die Aussage, an welcher Stelle
        # die Linie zu erwarten gewesen waere (Label = Nuclid + Energie).
        ann["peak_text"] = str(ann.get("label") or "")
        return
    cx = ann.get("x")
    if cx is None or not math.isfinite(float(cx)):
        return
    peak_i = ann.get("peak_index")
    if peak_i is None or peak_i < 0 or peak_i >= n:
        return
    baseline = ann.get("baseline")
    if baseline is None or not math.isfinite(float(baseline)):
        baseline = median(analysis_ys) if analysis_ys else 0.0
    sigma = ann.get("sigma")
    if sigma is None or not math.isfinite(float(sigma)):
        sigma = robust_std(analysis_ys, baseline)
    peak_y = ann.get("y")
    if peak_y is None or not math.isfinite(float(peak_y)):
        peak_y = analysis_ys[peak_i]
    fwhm = ann.get("fwhm")
    fwhm_left = ann.get("fwhm_left")
    fwhm_right = ann.get("fwhm_right")
    fwhm_half = ann.get("fwhm_half_y")
    if fwhm is None or fwhm_left is None or fwhm_right is None:
        win = ann.get("window") if ann.get("has_window") else None
        fwhm, fwhm_left, fwhm_right = estimate_fwhm(
            xs, analysis_ys, peak_i, baseline=baseline,
            lo=win[0] if win else None, hi=win[1] if win else None,
            min_height=args.peak_min_height,
        )
        fwhm_half = baseline + 0.5 * (peak_y - baseline) if fwhm is not None else None
    ann["fwhm"] = fwhm
    ann["fwhm_left"] = fwhm_left
    ann["fwhm_right"] = fwhm_right
    ann["fwhm_half_y"] = fwhm_half
    ann["fwhm_percent"] = fwhm_percent_value(fwhm, cx) if x_unit == "keV" else None
    spacing = median_bin_spacing(xs)
    min_width = max(float(args.roi_min_width), float(args.roi_min_bins) * spacing)
    foot_left, foot_right = estimate_peak_foot(
        xs, analysis_ys, peak_i,
        baseline=baseline, sigma=sigma, peak_y=peak_y, fwhm=fwhm,
        foot_fraction=args.foot_fraction, foot_sigma=args.foot_sigma,
        max_fwhm=args.foot_max_fwhm, confirm=args.foot_confirm,
        smoothing=(args.foot_smoothing if foot_smoothing is None else foot_smoothing),
        min_height=args.peak_min_height,
    )
    if foot_left is not None and foot_right is not None and foot_right > foot_left:
        roi_lo, roi_hi, roi_basis = foot_left, foot_right, "foot"
    elif fwhm is not None and fwhm > 0:
        width = max(min_width, float(args.roi_factor) * float(fwhm))
        roi_lo, roi_hi, roi_basis = cx - 0.5 * width, cx + 0.5 * width, "fwhm"
    elif ann.get("has_window") and ann.get("window"):
        lo, hi = ann["window"]
        width = max(min_width, float(hi) - float(lo))
        roi_lo, roi_hi, roi_basis = cx - 0.5 * width, cx + 0.5 * width, "window"
    else:
        width = max(min_width, 5.0 * spacing)
        roi_lo, roi_hi, roi_basis = cx - 0.5 * width, cx + 0.5 * width, "window"
    if roi_hi - roi_lo < min_width:
        mid = 0.5 * (roi_lo + roi_hi)
        roi_lo, roi_hi = mid - 0.5 * min_width, mid + 0.5 * min_width
    roi_lo = max(roi_lo, xs[0])
    roi_hi = min(roi_hi, xs[-1])
    if roi_hi <= roi_lo:
        return
    ann["roi_lo"] = roi_lo
    ann["roi_hi"] = roi_hi
    ann["roi_width"] = roi_hi - roi_lo
    ann["roi_basis"] = roi_basis
    ann["integration_method"] = args.integration_method
    ann["roi_counts"] = integrate_roi(xs, integration_ys, roi_lo, roi_hi, args.integration_method)
    ann["roi_counts_int"] = format_counts(ann["roi_counts"])
    parts: List[str] = []
    if ann["roi_counts_int"] is not None:
        parts.append(f"ROI {ann['roi_counts_int']}")
    fwhm_percent = ann.get("fwhm_percent")
    if fwhm_percent is not None:
        parts.append(f"FWHM {float(fwhm_percent):.2f}%")
    elif fwhm is not None and fwhm > 0:
        parts.append(f"FWHM {float(fwhm):.3g} {x_unit}")
    ann["peak_text"] = "   ".join(parts)


def _fit_plot_title(title: object, width_px: float,
                    avail_pts: Optional[float] = None) -> Tuple[str, float]:
    """Plot-Titel so verkleinen/umbrechen, dass er in den Raum ueber dem Plot passt.

    Gibt (text, schriftgroesse in pt) zurueck. Ohne diese Anpassung wird ein
    langer Titel (Overlay + Kalibrier-Info) rechts abgeschnitten.
    avail_pts: vorhandener Raum in Punkten - ohne Angabe die Bildbreite (bis zu
    94 %), mit Angabe z. B. der Platz links neben der Kopfzeilen-Legende.
    """
    fig_w_pts = max(6.0, float(width_px) / 100.0) * 72.0
    avail = float(avail_pts) if avail_pts else 0.94 * fig_w_pts
    fs = 11.0
    text = str(title)
    last_budget: Optional[int] = None
    for _ in range(12):
        longest = max((len(s) for s in text.split("\n")), default=1)
        if longest * 0.55 * fs <= avail:
            break
        if fs > 7.5:
            fs = max(7.5, fs - 1.0)
            continue
        budget = max(14, int(avail / (0.55 * fs)))
        if budget == last_budget:
            break
        last_budget = budget
        text = textwrap.fill(text, width=budget)
    return text, fs


def svg_escape(s: str) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _svg_table_block(
    title: Optional[str],
    cols: List[str],
    rows: List[List[str]],
    x: float,
    y: float,
    width: float,
    row_height: float = 18.0,
    font_size: float = 10.0,
    note: Optional[str] = None,
    note_font: float = 7.5,
) -> str:
    if not cols:
        return ""
    fs = max(5.0, float(font_size))
    parts: List[str] = []
    if title:
        parts.append(
            f'<text x="{x + width / 2:.2f}" y="{y + fs + 2.0:.2f}" '
            f'font-size="{fs + 2.0:.1f}" text-anchor="middle" font-weight="bold">'
            f'{svg_escape(title)}</text>'
        )
        y += fs + 12.0
    if note:
        # Warn-/Ghost-Zeile: einfacher Text ohne Rahmen, unter der
        # MatchingScore-Zeile, oberhalb der Tabelle.
        _note_lines = str(note).split("\n")
        for _ni, _nl in enumerate(_note_lines):
            parts.append(
                f'<text x="{x + width / 2:.2f}" '
                f'y="{y + note_font * 1.35 + _ni * (note_font + 3.0):.2f}" '
                f'font-size="{note_font:.1f}" text-anchor="middle" '
                f'fill="#8a1c1c">{svg_escape(_nl)}</text>'
            )
        y += note_font * 1.35 + (len(_note_lines) - 1) * (note_font + 3.0) + 6.0
    if not rows:
        parts.append(
            f'<text x="{x + width / 2:.2f}" y="{y + row_height / 2 + 4:.2f}" '
            f'font-size="{fs:.1f}" text-anchor="middle" fill="#666666">no peaks</text>'
        )
        return "".join(parts)
    min_chars = 6
    max_chars: List[int] = []
    for j, c in enumerate(cols):
        vals = [str(c)] + [str(r[j]) if len(r) > j else "" for r in rows]
        max_chars.append(max(min_chars, min(max((len(v) for v in vals), default=min_chars), 40)))
    total_units = sum(max_chars)
    col_widths = [max(24.0, width * c / total_units) for c in max_chars]
    if sum(col_widths) > width:
        scale = width / sum(col_widths)
        col_widths = [w * scale for w in col_widths]
    total_w = sum(col_widths)
    start_x = x + max(0.0, (width - total_w) / 2)
    header_y = y
    parts.append(
        f'<rect x="{start_x:.2f}" y="{header_y:.2f}" '
        f'width="{total_w:.2f}" height="{row_height:.2f}" '
        f'fill="#eeeeee" stroke="#999999" stroke-width="0.5"/>'
    )
    cx = start_x
    for j, c in enumerate(cols):
        w = col_widths[j]
        parts.append(
            f'<text x="{cx + w / 2:.2f}" y="{header_y + row_height / 2 + fs * 0.35:.2f}" '
            f'font-size="{fs + 0.5:.1f}" text-anchor="middle" font-weight="bold">'
            f'{svg_escape(str(c))}</text>'
        )
        cx += w
    y = header_y + row_height
    for i, row in enumerate(rows):
        fill = "#ffffff" if i % 2 == 0 else "#f7f7f7"
        parts.append(
            f'<rect x="{start_x:.2f}" y="{y:.2f}" '
            f'width="{total_w:.2f}" height="{row_height:.2f}" '
            f'fill="{fill}" stroke="#bbbbbb" stroke-width="0.5"/>'
        )
        cx = start_x
        for j, c in enumerate(cols):
            w = col_widths[j]
            val = row[j] if j < len(row) else ""
            txt_color = "#111111"
            if c == "detected":
                sv = str(val).lower()
                if sv in {"ja", "true", "yes", "1"}:
                    txt_color = "#d62728"
                elif sv in {"nein", "false", "no", "0"}:
                    txt_color = "#666666"
            s = str(val)
            max_text_chars = max(3, int(w / max(3.6, 0.60 * fs)))
            if len(s) > max_text_chars:
                s = s[: max_text_chars - 3] + "..."
            parts.append(
                f'<text x="{cx + w / 2:.2f}" y="{y + row_height / 2 + fs * 0.35:.2f}" '
                f'font-size="{fs:.1f}" text-anchor="middle" fill="{txt_color}">'
                f'{svg_escape(s)}</text>'
            )
            cx += w
        y += row_height
    return "".join(parts)


def _svg_overlay_legend(
    annotations: List[Dict[str, object]], left: float, right: float, top: float
) -> str:
    """Kleine Legende oben rechts: eine Zeile pro Zerfallsreihe."""
    entries: List[Tuple[str, str]] = []
    seen = set()
    for a in annotations:
        if not (a.get("overlay") or a.get("nuclide_mark")):
            continue
        var = str(a.get("variant") or "")
        if a.get("nuclide_mark"):
            name = "Single nuclide (mark only)"
        else:
            name = nuclide_label(a.get("chain") or "Overlay")
            if var and var != "default":
                name = f"{name} [{chain_variant_short(var)}]"
        if name in seen:
            continue
        seen.add(name)
        entries.append((name, str(a.get("color") or (
            "#888888" if a.get("nuclide_mark") else "#2ca02c"))))
    if not entries:
        return ""
    parts: List[str] = []
    x = right - 150
    y = top + 14
    for name, col in entries:
        parts.append(
            f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{x + 22:.2f}" y2="{y:.2f}" '
            f'stroke="{col}" stroke-width="1.5" stroke-dasharray="4,4"/>'
        )
        parts.append(
            f'<text x="{x + 28:.2f}" y="{y + 4:.2f}" font-size="10" '
            f'fill="{col}">{svg_escape(name)}</text>'
        )
        y += 14
    return "".join(parts)


def _overlay_label_layout(
    overlay_anns: List[Dict[str, object]],
    minx: float,
    maxx: float,
    chunk_rows: int = OVERLAY_CHUNK_ROWS,
    char_frac: float = OVERLAY_LABEL_CHAR_FRAC,
    gap_frac: float = 0.012,
) -> Dict[int, Tuple[int, str, float, float]]:
    """Overlay-Labels in Blöcken von je `chunk_rows` eigenen Höhen stapeln.

    Block 1: Label 0..6 -> Höhen 0..6; Block 2: Label 7..13 -> Höhen 0..6
    (Reset). Da die Labels nach Energie sortiert sind, belegen die Blöcke
    unterschiedliche x-Bereiche, ein Reset ist daher unkritisch.

    Returns: dict id(annotation) -> (row, side, x0_frac, x1_frac)
    """
    span = maxx - minx
    if span <= 0:
        span = 1.0
    result: Dict[int, Tuple[int, str, float, float]] = {}
    for i, a in enumerate(overlay_anns):
        x = float(a.get("x", minx))
        if _is_manual_search_line(a) and a.get("expected_energy") is not None:
            # Nutzer-Regel 12.12.2026 / Bugfix 13.12.: das Label haengt an der
            # gestrichelten Literatur-Linie - die Seitenwahl muss am Literatur-
            # Ort rechnen, nicht am (versetzten) gemessenen Peak.
            x = float(a["expected_energy"])
        fx = (x - minx) / span
        label = band_label_text(a)
        char_frac_row = char_frac * (COMPTON_LABEL_FONT_EXTRA_FRAC
                                     if a.get("compton_marker") else 1.0)
        amp = a.get("rel_amp")
        if amp is not None:
            try:
                label = f"{label} ({float(amp):.2f})"
            except (TypeError, ValueError):
                pass
        w = max(0.05, len(label) * char_frac_row)
        # Seite wählen: rechts, wenn Platz; sonst links.
        if fx + gap_frac + w <= 1.0:
            side = "right"
            x0 = fx + gap_frac
        else:
            side = "left"
            x0 = max(0.0, fx - gap_frac - w)
        result[id(a)] = (i % max(1, int(chunk_rows)), side, x0, x0 + w)
    return result


def save_svg_plot(
    path: str,
    energies: List[float],
    nets: List[float],
    annotations: List[Dict[str, object]],
    title: str = "Net Spectrum",
    xlabel: str = "Energy [keV]",
    ylabel: str = "Net counts",
    width: int = 1200,
    height: int = 650,
    table_title: Optional[str] = None,
    table_cols: Optional[List[str]] = None,
    table_rows: Optional[List[List[str]]] = None,
    calibration_offset: Optional[float] = None,
    calibration_source: Optional[str] = None,
    calibration_note: Optional[str] = None,
    relamp_bar_frac: float = RELAMP_BAR_FRAC,
    show_relamp: bool = True,
    badge: Optional[str] = None,
    warning: Optional[str] = None,
    y_log: bool = False,
    unfitted: bool = False,
) -> bool:
    if not energies or not nets:
        return False
    x, y = _sorted_series(energies, nets)
    if len(x) < 2:
        x, y = [0.0, 1.0], [0.0, 0.0]
    minx = min(x)
    maxx = max(x)
    if maxx == minx:
        maxx = minx + 1.0
    miny = min(min(y), 0.0)
    maxy = max(max(y), 0.0)
    if maxy == miny:
        maxy = miny + 1.0
    table_cols = list(table_cols or [])
    table_rows = [list(r) for r in (table_rows or [])]
    base_height = max(100, int(height))
    row_height = 18.0
    table_font = 10.0
    table_extra = 0.0
    if table_cols:
        n_tab = max(1, len(table_rows)) + 1
        title_h = 22.0 if table_title else 0.0
        # Bei vielen Zeilen: Zeilenhoehe und Schrift verkleinern, damit der Plot
        # nicht uebermaessig hoch wird.
        row_height = min(18.0, max(11.0, (0.45 * base_height - 36.0 - title_h) / n_tab))
        table_font = max(6.0, min(10.0, row_height * 0.62))
        table_extra = 10.0 + title_h + row_height * n_tab + 14.0
    # Overlay-Label-Band ueber dem Spektrum (Reihen-Overlay + Einzelnuklide + NA
    # + Nur-Achsenanker 'anchor')
    overlay_anns = [a for a in annotations
                    if a.get("overlay") or a.get("nuclide_mark") or a.get("foreign")
                    or a.get("calib_only") or is_expected_but_undetected(a)]
    overlay_anns.sort(key=lambda a: float(a.get("x", minx)))
    overlay_layout = _overlay_label_layout(overlay_anns, minx, maxx)
    n_overlay_rows = min(OVERLAY_CHUNK_ROWS, len(overlay_anns))
    overlay_header = (10 + OVERLAY_LABEL_ROW_PX * n_overlay_rows) if overlay_anns else 0
    # Titel: Schriftgroesse und Anzahl Zeilen an die Bildbreite anpassen.
    title_text, title_fs = _fit_plot_title(title, width)
    title_lines = title_text.split("\n")
    title_extra = max(0.0, (len(title_lines) - 1) * (title_fs + 3.0))
    # Warn-/Ghost-Banner: nicht mehr ueber dem Spektrum, sondern unterhalb
    # der x-Achse (ueber der Tabelle); dafuer wird die SVG-Hoehe erweitert.
    warn_lines = str(warning).split("\n") if warning else []
    warn_fs = 7.5
    warn_h = (len(warn_lines) * (warn_fs + 3.0) + 9.0) if warn_lines else 0.0
    warn_extra = (warn_h + 12.0) if warn_lines else 0.0
    height = base_height + table_extra + overlay_header + title_extra + warn_extra
    pad = 45
    left, bottom, right = pad, base_height - pad, width - pad
    top = pad + overlay_header + title_extra

    def X(v: float) -> float:
        return left + (v - minx) / (maxx - minx) * (right - left)

    # Log-Ansicht: dieselbe symmetrisch-logarithmische Achse wie im
    # matplotlib-Pfad (Null und negative Counts bleiben darstellbar).
    log_on = bool(y_log) and maxy > 0.0
    log_lt = _log_linthresh(miny, maxy)
    log_ls = float(LOG_LINSCALE)
    log_t_lo = _symlog_fwd(miny, log_lt, log_ls)
    log_t_hi = _symlog_fwd(maxy, log_lt, log_ls)

    def Y(v: float) -> float:
        if log_on:
            span = (log_t_hi - log_t_lo) or 1.0
            t = _symlog_fwd(v, log_lt, log_ls)
            return bottom - (t - log_t_lo) / span * (bottom - top)
        return bottom - (v - miny) / (maxy - miny) * (bottom - top)

    base_y = Y(0.0)

    def relamp_bar(px: float, color: str, amp_value: object) -> List[str]:
        """Amplituden-Balken auf der Nullinie, aus dem die Markierung nach oben wächst."""
        if not show_relamp or amp_value is None:
            return []
        try:
            amp = max(0.0, min(1.0, float(amp_value)))
        except (TypeError, ValueError):
            return []
        bar_h = float(relamp_bar_frac) * (bottom - top) * amp
        if bar_h < 0.5:
            return []
        return [
            f'<rect x="{px - RELAMP_BAR_PX / 2.0:.2f}" y="{base_y - bar_h:.2f}" '
            f'width="{RELAMP_BAR_PX:.2f}" height="{bar_h:.2f}" '
            f'fill="{color}" fill-opacity="0.8" '
            f'stroke="{color}" stroke-width="0.6"/>'
        ]

    polyline = " ".join(f"{X(xi):.2f},{Y(yi):.2f}" for xi, yi in zip(x, y))
    ann_lines: List[str] = []

    for a in annotations:
        overlay = bool(a.get("overlay"))
        nuclide_mark = bool(a.get("nuclide_mark"))
        detected = bool(a.get("detected"))
        # Overlay-Farbe pro Zerfallsreihe statt festem Gruen; fremde Peaks (NA)
        # tragen eine eigene Farbe; Einzelnuklide (nur Markierung) grau.
        # Nicht erkannte Erwartungslinien sind ebenfalls grau - sie sagen, WO ein
        # Peak zu erwarten gewesen waere, und zeigen kein Signal an.
        if a.get("color"):
            color = plot_color(str(a["color"]))
        elif nuclide_mark or a.get("calib_only"):
            color = plot_color("#888888")
        elif overlay:
            color = plot_color("#2ca02c")
        else:
            color = plot_color("#d62728") if detected else plot_color("#888888")
        roi_lo = a.get("roi_lo")
        roi_hi = a.get("roi_hi")
        if (roi_lo is not None and roi_hi is not None
                and not nuclide_mark and not a.get("calib_only") and detected):
            seg = _segment_points(x, y, float(roi_lo), float(roi_hi))
            if seg:
                lo_use = min(p[0] for p in seg)
                hi_use = max(p[0] for p in seg)
                pts = [(X(lo_use), base_y)]
                pts.extend((X(px), Y(py)) for px, py in seg)
                pts.append((X(hi_use), base_y))
                polygon_points = " ".join(f"{px:.2f},{py:.2f}" for px, py in pts)
                ann_lines.append(
                    f'<polygon points="{polygon_points}" '
                    f'fill="{color}" fill-opacity="0.22" '
                    f'stroke="{color}" stroke-opacity="0.7" stroke-width="1"/>'
                )
        fwhm_left = a.get("fwhm_left")
        fwhm_right = a.get("fwhm_right")
        fwhm_half_y = a.get("fwhm_half_y")
        if (fwhm_left is not None and fwhm_right is not None
                and fwhm_half_y is not None and not nuclide_mark
                and not a.get("calib_only") and detected):
            if minx <= float(fwhm_left) <= maxx and minx <= float(fwhm_right) <= maxx:
                if miny <= float(fwhm_half_y) <= maxy:
                    lx, rx = X(float(fwhm_left)), X(float(fwhm_right))
                    hy = Y(float(fwhm_half_y))
                    ann_lines.append(
                        f'<line x1="{lx:.2f}" y1="{hy:.2f}" '
                        f'x2="{rx:.2f}" y2="{hy:.2f}" '
                        f'stroke="{color}" stroke-width="1" stroke-dasharray="3,3"/>'
                    )
                    ann_lines.append(f'<circle cx="{lx:.2f}" cy="{hy:.2f}" r="3" fill="{color}"/>')
                    ann_lines.append(f'<circle cx="{rx:.2f}" cy="{hy:.2f}" r="3" fill="{color}"/>')
        ax_val = a.get("x")
        ay_val = a.get("y")
        if ax_val is not None and minx <= float(ax_val) <= maxx:
            px = X(float(ax_val))
            ann_lines.append(
                f'<line x1="{px:.2f}" y1="{top:.2f}" '
                f'x2="{px:.2f}" y2="{bottom:.2f}" '
                f'stroke="{color}" stroke-width="1" stroke-dasharray="4,4"/>'
            )
            ann_lines.extend(relamp_bar(px, color, a.get("rel_amp")))
            if (overlay or nuclide_mark or a.get("foreign") or a.get("calib_only")
                    or is_expected_but_undetected(a)):
                info = overlay_layout.get(id(a))
                if info is not None:
                    r, side, x0f, x1f = info
                    row_y = top - 10 - r * OVERLAY_LABEL_ROW_PX
                    if side == "right":
                        lx = left + x0f * (right - left)
                        anchor = "start"
                    else:
                        lx = left + x1f * (right - left)
                        anchor = "end"
                    # senkrechte Verbindung hoch in die Label-Zeile
                    ann_lines.append(
                        f'<line x1="{px:.2f}" y1="{top:.2f}" '
                        f'x2="{px:.2f}" y2="{row_y:.2f}" '
                        f'stroke="{color}" stroke-width="0.8"/>'
                    )
                    # horizontale Verbindungslinie zum Label
                    ann_lines.append(
                        f'<line x1="{px:.2f}" y1="{row_y:.2f}" '
                        f'x2="{lx:.2f}" y2="{row_y:.2f}" '
                        f'stroke="{color}" stroke-width="0.8"/>'
                    )
                    label_text = str(a.get("peak_text") or a.get("label") or "")
                    amp = a.get("rel_amp")
                    if amp is not None:
                        try:
                            label_text = f"{label_text} ({float(amp):.2f})"
                        except (TypeError, ValueError):
                            pass
                    label_dy = OVERLAY_LABEL_FONT_SVG * 0.54   # Textmittelpunkt auf der Zeile
                    ann_lines.append(
                        f'<text x="{lx:.2f}" y="{row_y + label_dy:.2f}" '
                        f'font-size="{OVERLAY_LABEL_FONT_SVG}" fill="{color}" '
                        f'text-anchor="{anchor}">'
                        f'{svg_escape(label_text)}</text>'
                    )
            else:
                if ay_val is not None and miny <= float(ay_val) <= maxy:
                    py = Y(float(ay_val))
                    ann_lines.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="4" fill="{color}"/>')
                else:
                    py = base_y
                text = a.get("peak_text") or a.get("label")
                if text:
                    text = str(text)
                    approx_width = len(text) * 6.2
                    if px + 8 + approx_width <= right - 5:
                        tx, anchor = px + 8, "start"
                    else:
                        tx, anchor = px - 8, "end"
                    ty = max(top + 10, min(bottom - 10, py))
                    ann_lines.append(
                        f'<text x="{tx:.2f}" y="{ty:.2f}" dy="4" '
                        f'font-size="12" text-anchor="{anchor}" fill="{color}">'
                        f'{svg_escape(text)}</text>'
                    )
        elif a.get("label"):
            ann_lines.append(
                f'<text x="{(left + right) / 2:.2f}" y="{top + 14:.2f}" '
                f'font-size="12" text-anchor="middle" fill="{color}">'
                f'{svg_escape(str(a["label"]))}</text>'
            )

    title_parts = "".join(
        f'<text x="50%" y="{22.0 + i * (title_fs + 3.0):.2f}" '
        f'font-size="{title_fs:.1f}" text-anchor="middle">'
        f'{svg_escape(line)}</text>\n'
        for i, line in enumerate(title_lines)
    )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">\n'
        f'<rect width="100%" height="100%" fill="white"/>\n'
        f'{title_parts}'
    )
    calib_text = calibration_note or ""
    if not calib_text and calibration_offset:
        calib_text = f"Offset Calibration: {calibration_offset:+.2f} keV"
        if calibration_source:
            calib_text += f" (Ref: {calibration_source})"
    if calib_text:
        svg += (
            f'<text x="50%" y="{22.0 + len(title_lines) * (title_fs + 3.0) + 4.0:.2f}" '
            f'font-size="11" text-anchor="middle" '
            f'fill="blue">{svg_escape(calib_text)}</text>\n'
        )
    svg += f'<polyline points="{polyline}" fill="none" stroke="#1f77b4" stroke-width="1"/>\n'
    if badge:
        svg += (
            f'<text x="{left + 6:.2f}" y="{top + 14:.2f}" font-size="9" '
            f'font-style="italic" fill="#555555">{svg_escape(str(badge))}</text>\n'
        )
    svg += _svg_overlay_legend(annotations, left, right, top)
    svg += "".join(ann_lines)
    svg += (
        f'\n<line x1="{left:.2f}" y1="{bottom:.2f}" x2="{right:.2f}" y2="{bottom:.2f}" '
        f'stroke="black" stroke-width="1"/>\n'
        f'<line x1="{left:.2f}" y1="{top:.2f}" x2="{left:.2f}" y2="{bottom:.2f}" '
        f'stroke="black" stroke-width="1"/>\n'
        f'<text x="{(left + right) / 2:.2f}" y="{bottom + 22:.2f}" font-size="12" '
        f'text-anchor="middle">{svg_escape(xlabel)}</text>\n'
        f'<text x="15" y="{(top + bottom) / 2:.2f}" font-size="12" text-anchor="middle" '
        f'transform="rotate(-90 15 {(top + bottom) / 2:.2f})">{svg_escape(ylabel)}</text>\n'
    )
    if warn_lines and not table_cols:
        # Tabellelose SVG-Seiten: einfacher Text unterhalb der x-Achse
        warn_cx = (left + right) / 2.0
        warn_y0 = bottom + 30.0
        for _wi, _wl in enumerate(warn_lines):
            svg += (
                f'<text x="{warn_cx:.2f}" y="{warn_y0 + 11.5 + _wi * (warn_fs + 3.0):.2f}" '
                f'font-size="{warn_fs}" text-anchor="middle" '
                f'fill="#8a1c1c">{svg_escape(_wl)}</text>\n'
            )
    if table_cols:
        svg += _svg_table_block(
            table_title or "Peaks / ROI", table_cols, table_rows,
            left, bottom + 34, right - left,
            row_height=row_height, font_size=table_font,
            note="\n".join(warn_lines) if warn_lines else None,
            note_font=warn_fs,
        )
    svg += "</svg>"
    try:
        with open(path, "w", encoding="utf-8") as f:
            f.write(svg)
        return True
    except Exception as exc:
        print(f"SVG plot could not be written: {exc}", file=sys.stderr)
        return False


def _fmt_table_number(v: object, unit: str = "", force_int: bool = False) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    try:
        fv = float(v)
    except Exception:
        return str(v)
    if not math.isfinite(fv):
        return str(v)
    if force_int:
        s = f"{int(round(fv)):,}".replace(",", " ")
    elif abs(fv) >= 10000:
        s = f"{fv:,.0f}".replace(",", " ")
    elif abs(fv) >= 10:
        s = f"{fv:,.1f}".replace(",", " ")
    elif abs(fv) >= 1:
        s = f"{fv:.2f}"
    elif abs(fv) >= 0.01:
        s = f"{fv:.3f}"
    else:
        s = f"{fv:.4g}"
    return f"{s} {unit}".strip() if unit else s


def _fmt_count(v: object) -> str:
    return _fmt_table_number(v, force_int=True)


def annotation_delta_keV(a: Dict[str, object]) -> Optional[float]:
    """Literature energy minus the energy found at x, in keV.

    delta = expected_energy - found energy: positive means the found peak sits
    below the literature line, negative above it. The found energy is the peak
    position on the (already calibrated) axis, so the column says how far this
    line is still off after the calibration. For a nuclide mark - a mark that
    deliberately stays on the nominal energy of the line - the searched peak
    position is used instead, so the column is not a constant zero.
    """
    exp = a.get("expected_energy")
    if exp is None:
        return None
    found = a.get("mark_peak_x") if a.get("nuclide_mark") else a.get("x")
    if found is None:
        found = a.get("x")
    if found is None:
        return None
    try:
        delta = float(exp) - float(found)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(delta):
        return None
    return delta


TABLE_COLS_PREFERRED = [
    "label", "detected", "x", "delta", "fwhm", "fwhm_percent",
    "roi_lo", "roi_hi", "roi_width", "roi_counts", "rel_amp", "roi_basis",
]


def _fmt_cell(c: str, v: object, x_unit: str = "") -> str:
    if c in ("detected", "local_max"):
        return "yes" if v else "no"
    if c == "fwhm_percent":
        try:
            return f"{float(v):.2f}%"
        except Exception:
            return str(v)
    if c == "rel_amp":
        try:
            return f"{float(v):.3f}"
        except Exception:
            return str(v)
    if c == "roi_counts":
        return _fmt_count(v)
    if c == "delta":
        # delta = literature energy - energy found at x (see annotation_delta_keV)
        if v is None:
            return ""
        try:
            return f"{float(v):+.2f}"
        except Exception:
            return str(v)
    if c in ("x", "fwhm", "roi_lo", "roi_hi", "roi_width"):
        return _fmt_table_number(v, x_unit)
    return str(v) if v is not None else ""


def _build_table_rows_from_annotations(
    annotations: List[Dict[str, object]], x_unit: str, calibration_type: str = "",
) -> Tuple[List[str], List[List[str]]]:
    cols = list(TABLE_COLS_PREFERRED)
    if calibration_type:
        cols = cols + ["calib"]   # letzter Spalt: welcher Kalibrier-Typ galt
    no_eval = ("delta", "fwhm", "fwhm_percent", "roi_lo", "roi_hi", "roi_width",
               "roi_counts", "roi_basis")
    # ROI-/FWHM-Spalten gehoeren nur zu Linien, die auch nach ROI/FWHM
    # ausgewertet wurden. Ein Nur-Achsenanker (Rolle 'anchor', calib_only) wird
    # bewusst NICHT nach ROI/FWHM ausgewertet - fuer ihn bleiben diese Felder
    # leer. Hat ueberhaupt keine Zeile ROI-Daten (reiner Anker-/Overlay-Lauf),
    # entfallen die Spalten ganz, damit die Tabelle nicht leer wirkt (Nutzer
    # 11.12.2026: auch ohne ROI/FWHM soll die alte Tabelle mit Signal Ja/Nein,
    # Literaturwert, Centroid und Delta gezeigt werden).
    roi_fwhm_cols = ("fwhm", "fwhm_percent", "roi_lo", "roi_hi", "roi_width",
                     "roi_counts", "roi_basis")
    rows: List[List[str]] = []
    any_roi = False
    for a in annotations:
        # Overlay-Markierungen (Zerfallsreihen) gehören nicht in die ROI-Tabelle.
        if a.get("overlay") or a.get("mark_only"):
            continue
        detected = bool(a.get("detected"))
        calib_only = bool(a.get("calib_only"))
        cells = []
        for c in cols:
            if c == "calib":
                cells.append(calibration_type)
            elif calib_only and c in roi_fwhm_cols:
                cells.append("")   # Achsenanker: keine ROI/FWHM-Auswertung
            elif not detected and c in no_eval:
                cells.append("")   # ROI-/FWHM-Auswertung nur bei erkanntem Signal
            elif c == "delta":
                cells.append(_fmt_cell("delta", annotation_delta_keV(a), x_unit))
            else:
                v = _fmt_cell(c, a.get(c), x_unit)
                cells.append(v)
                if c in roi_fwhm_cols and v:
                    any_roi = True
        rows.append(cells)
    if rows and not any_roi:
        keep = [c for c in cols if c not in roi_fwhm_cols]
        idx = [cols.index(c) for c in keep]
        rows = [[r[i] for i in idx] for r in rows]
        cols = keep
    return cols, rows


def _build_table_rows_from_csv(path: str) -> Tuple[List[str], List[List[str]]]:
    try:
        with open(path, newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            fields = list(reader.fieldnames or [])
            cols = [c for c in TABLE_COLS_PREFERRED if c in fields] or [c for c in fields if c != "peak_y"]
            rows: List[List[str]] = []
            for rec in reader:
                row: List[List[str]] = []
                row = []
                for c in cols:
                    v = rec.get(c)
                    v = "" if v is None else v
                    if c in ("detected", "local_max"):
                        sv = str(v).strip().lower()
                        row.append("ja" if sv in ("1", "true", "t", "yes", "ja") else ("no" if str(v).strip() else ""))
                    elif c == "fwhm_percent":
                        try:
                            row.append(f"{float(v):.2f}%" if str(v).strip() else "")
                        except Exception:
                            row.append(str(v))
                    elif c == "rel_amp":
                        try:
                            row.append(f"{float(v):.3f}" if str(v).strip() else "")
                        except Exception:
                            row.append(str(v))
                    elif c == "delta":
                        try:
                            row.append(f"{float(v):+.2f}" if str(v).strip() else "")
                        except Exception:
                            row.append(str(v))
                    elif c in ("x", "fwhm", "roi_lo", "roi_hi", "roi_width"):
                        row.append(_fmt_table_number(v))
                    elif c == "roi_counts":
                        row.append(_fmt_count(v))
                    else:
                        row.append(str(v))
                rows.append(row)
        return cols, rows
    except Exception as exc:
        print(f"ROI csv for the table could not be read: {exc}", file=sys.stderr)
        return [], []


def _peak_annotation_text(a: Dict[str, object]) -> str:
    label = str(a.get("label") or "").strip()
    if label:
        if re.search(r"\d+(?:[.,]\d+)?\s*kev?", label, flags=re.I):
            return label
        if re.search(r"(?<!\w)\d+(?:[.,]\d+)?\s*$", label):
            return f"{label} keV"
        x = a.get("x")
        if x is not None:
            try:
                x = float(x)
            except Exception:
                return label
            if math.isfinite(x):
                return f"{label} {x:.1f} keV".strip()
        return label
    try:
        x = float(a.get("x"))
    except (TypeError, ValueError):
        return "Peak"
    if not math.isfinite(x):
        return "Peak"
    return f"{x:.1f} keV"


def band_label_text(a: Dict[str, object]) -> str:
    """Text fuer das Label-Band oben im Spektrum.

    Compton-Marker (Kante, Backscatter) nennen im Band ihre Energie - ihr
    peak_text ("Compton edge (of K40 1461)") wiederholt nur, was die zugehoerige
    Senkrechte schon zeigt, und waer fuer eine Bandzeile zu lang."""
    if a.get("compton_marker"):
        return str(a.get("label") or a.get("peak_text") or "")
    if _is_manual_search_line(a):
        # Nutzer-Regel 12.12.2026: im Label-Band steht der LINEN-NAME (er haengt
        # an die gestrichelte Literatur-Position); die ROI-Zahlen stehen in der
        # Tabelle, nicht am Signal.
        return str(a.get("label") or a.get("peak_text") or "")
    return str(a.get("peak_text") or a.get("label") or "")


def _compact_line_label(s: object) -> str:
    """'Bi214 1729.6+Bi214 1764.5' -> 'Bi214 1729.6+1764.5' (kompakt fuer Tabellen).

    Ab funf beteiligten Linien wird der Eintrag zum Kurzvermerk
    'Multiplett E_lo-E_hi (k Linien)', sonst sprengt ein nicht aufloesbarer
    Linienkomplex die Tabelle.
    """
    text = str(s)
    parts = [p.strip() for p in text.split("+")]
    if len(parts) < 2:
        return text
    energies: List[float] = []
    for p in parts:
        m_e = re.search(r"(\d+(?:[.,]\d+)?)\s*$", p)
        if m_e:
            energies.append(float(m_e.group(1).replace(",", ".")))
    if len(parts) >= 5 and len(energies) >= 5:
        return f"Multiplet {min(energies):.1f}-{max(energies):.1f} ({len(parts)} lines)"
    m = re.match(r"^\s*([A-Za-z][A-Za-z0-9]*)\s+", parts[0])
    nuc = m.group(1) if m else ""
    out = [parts[0]]
    for p in parts[1:]:
        if nuc and p.startswith(nuc + " "):
            p = p[len(nuc):].strip()
        out.append(p)
    return "+".join(out)


# --- Ausgabestimmung hell / dunkel ------------------------------------------
# Dark-Modus (CLI --dark, GUI-Haerkchen 'Dark output'): gespiegelte Ausgabe -
# schwarzer Grund, weisse Schrift, hellgruene Spektralkurve. Wirkt auf PDF-
# Seiten, PNG-Plots, Uebersichts-Sheet und Report-Seiten.
PLOT_MODE: str = "light"
# Matrix-Stimmung (CLI --matrix): PLOT_MODE bleibt "dark", aber die Gruen-
# farben weichen ab. Das filigrane Hintergrundgitter waehlt seine Toene
# hierueber (siehe grid_palette) - wie im Interactive-Fenster.
MATRIX_OUTPUT: bool = False

PLOT_DARK_COLORS: Dict[str, str] = {
    "#1f77b4": "#90ee90",      # Spektralkurve -> hellgruen
    "#111111": "#ffffff",      # Titel
    "#222222": "#ffffff",      # Tabellenueberschrift
    "#555555": "#d8d8d8",      # Betaetzchen, Achsentitel
    "#666666": "#c8c8c8",
    "#888888": "#bcbcbc",      # Einzelnuklid-Markierung
    "#2ca02c": "#7fd87f",      # Overlay / Reihen
    "#d62728": "#ff7a7a",      # erkannte Linie
    "#ff7f0e": "#ffb066",      # lokales Maximum
    "#9467bd": "#c8a6f0",
    "#17becf": "#5fd8e8",
    "#8c564b": "#d8a890",
    "#e377c2": "#f0a8d0",
    "#8a1c1c": "#ff8a8a",      # Warnungen
    "#444444": "#cfcfcf",      # Amplituden-Balken
    "#f4f4f4": "#1c1c1c",      # Betaetzchen-Hintergrund
    "#bbbbbb": "#5a5a5a",      # Betaetzchen-Rahmen
    "#fff7e6": "#241a08",      # NA-Markierung (Hintergrund)
    "#d97706": "#a8781f",      # NA-Markierung (Rand)
    # Auto-Detect-Nuklid-Farben (NUCLIDE_MARK_COLORS): eigene helle Dark-Variante,
    # damit Peak-Marke und Zusammenfassungs-Box in beiden Stimmungen identisch sind.
    "#bcbd22": "#d8d84a",      # Olive
    "#ff6f00": "#ff9a4d",      # Orange
    "#00897b": "#4fd0c0",      # Türkis
    "#c2185b": "#ff6f9d",      # Magenta
    "#1a4a8a": "#8ab4ff",      # Uebersichts-Sheet: Reihenueberschrift
                                  # (Auto-Detect-Nuklidfarbe Navy, nicht #1f77b4)
    "#8a4b00": "#ffb066",      # Uebersichts-Sheet: NA-Zeile
    "white": "#000000",        # Deckflaeche hinter Peak-Labels
    "blue": "#8ab4ff",         # Kalibrierzeile
}


def plot_color(lit: str) -> str:
    """Farbe der aktuellen Ausgabestimmung (hell = Original, dunkel = gespiegelt)."""
    if PLOT_MODE != "dark":
        return str(lit)
    return PLOT_DARK_COLORS.get(str(lit), str(lit))


def apply_light_plot_mode() -> None:
    """Zuruck zur hellen Ausgabe. Wichtig, wenn das Programm mehrfach in einem
    Prozess laeuft (GUI): ohne diesen Zweig blieb ein frueherer Dark-Lauf stehen."""
    global PLOT_MODE, MATRIX_OUTPUT
    PLOT_MODE = "light"
    MATRIX_OUTPUT = False
    if not HAS_MATPLOTLIB:
        return
    import matplotlib as mpl
    mpl.rcdefaults()


def apply_dark_plot_mode() -> None:
    """Schaltet die Plot-Ausgabe auf dunkel: schwarzer Hintergrund, weisse
    Schrift, hellgruene Kurve, dunkle Gitternetzlinien, dunkle Legende."""
    global PLOT_MODE, MATRIX_OUTPUT
    PLOT_MODE = "dark"
    MATRIX_OUTPUT = False
    if not HAS_MATPLOTLIB:
        return
    import matplotlib as mpl
    mpl.rcParams.update({
        "figure.facecolor": "#000000",
        "axes.facecolor": "#000000",
        "savefig.facecolor": "#000000",
        "text.color": "#ffffff",
        "axes.labelcolor": "#ffffff",
        "axes.edgecolor": "#d0d0d0",
        "xtick.color": "#d8d8d8",
        "ytick.color": "#d8d8d8",
        "grid.color": "#3a3a3a",
        "patch.facecolor": "#90ee90",
        "legend.facecolor": "#101010",
        "legend.edgecolor": "#5a5a5a",
    })


def apply_matrix_plot_mode() -> None:
    """Matrix mode in the output (V0.23): black background, glowing green
    text, ticks and grid - the terminal look. The plot mode stays "dark" so
    scheme pages and seals keep their dark geometry; only the colours change.
    Functional colours (nuclide/chain marks) are chosen by the drawing code
    and stay as in dark mode - the legends keep their meaning."""
    global PLOT_MODE, MATRIX_OUTPUT
    PLOT_MODE = "dark"
    MATRIX_OUTPUT = True
    if not HAS_MATPLOTLIB:
        return
    import matplotlib as mpl
    mpl.rcParams.update({
        "figure.facecolor": "#000000",
        "axes.facecolor": "#000000",
        "savefig.facecolor": "#000000",
        "text.color": "#00ff66",
        "axes.labelcolor": "#00ff66",
        "axes.edgecolor": "#00aa44",
        "xtick.color": "#00cc55",
        "ytick.color": "#00cc55",
        "grid.color": "#005522",
        "patch.facecolor": "#00ff66",
        "legend.facecolor": "#000000",
        "legend.edgecolor": "#00aa44",
    })


# ---------------------------------------------------------------------------
# Filigranes Hintergrundgitter (V0.24) - wie im Interactive-Fenster
# ---------------------------------------------------------------------------
# Zweistufig: Hauptlinien ("faint") + 10x feinere Unterteilung ("micro").
# Die Schritt-Logik (1-2-5-Leiter fuer die Energie, Counts-Leiter fuer die
# y-Achse) ist die vom Interactive-Fenster uebernommene. Im PDF-Backend sind
# alle Linien Vektorgrafik - beim Zoom schaerfer als am Bildschirm.

GRID_MICRO_PITCH_PT = 12.0     # Seitenraster: Abstand der Mikro-Linien in pt
GRID_MAJOR_PITCH_PT = 120.0    # Seitenraster: Abstand der Hauptlinien in pt


def grid_palette() -> Tuple[str, str]:
    """(faint, micro) der aktuellen Ausgabestimmung - die Toene des
    Interactive-Fensters (light / dark / matrix)."""
    if MATRIX_OUTPUT:
        return "#0b3a22", "#062b17"
    if PLOT_MODE == "dark":
        return "#1c3844", "#142b34"
    return "#d9e7f4", "#eaf3fb"


def _nice_step_grid(raw: float) -> float:
    """1-2-5-Leiter um raw (wie im Interactive-Fenster)."""
    if raw <= 0 or not math.isfinite(raw):
        return 1.0
    mag = 10.0 ** math.floor(math.log10(raw))
    for m in (1.0, 2.0, 5.0, 10.0):
        if mag * m >= raw:
            return mag * m
    return mag * 10.0


def _y_grid_step_grid(top: float) -> float:
    """Counts-Leiter der horizontalen Schritte (wie im Interactive-Fenster):
    <=100 -> 10, 100-500 -> 100, 500-1000 -> 200, ...; darueber 1-2-5 von
    top/5."""
    for lim, step in ((100.0, 10.0), (500.0, 100.0), (1000.0, 200.0),
                      (2000.0, 500.0), (5000.0, 1000.0),
                      (10000.0, 2000.0), (20000.0, 5000.0)):
        if top <= lim:
            return step
    return _nice_step_grid(top / 5.0)


def draw_faint_grid(ax, y_top: float, log_on: bool = False) -> None:
    """Zweistufiges Hintergrundgitter einer Spektrum-Achse (Data-Koordinaten).
    Vertikal: 1-2-5-Schritt der sichtbaren Energiespanne, Mikro = Schritt/10.
    Horizontal: Counts-Leiter vom sichtbaren Maximum; die symlog-Ansicht
    platziert dieselben Werte von selbst logarithmisch. Liegt unter allen
    Ueberlagerungen (zorder 0.4)."""
    from matplotlib.collections import LineCollection
    faint, micro = grid_palette()
    # alpha-Zaehmung: die Linien bleiben hinter Kurve und Labels (wie das
    # zaghaft-interactive-Gitter am Bildschirm).
    def _rgba(hexcol: str, alpha: float):
        r = int(hexcol[1:3], 16) / 255.0
        g = int(hexcol[3:5], 16) / 255.0
        b = int(hexcol[5:7], 16) / 255.0
        return (r, g, b, alpha)
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    segs: List[List[Tuple[float, float]]] = []
    cols: List = []
    lws: List[float] = []
    step_x = _nice_step_grid((x1 - x0) / 7.0)
    micro_x = step_x / 10.0
    k = int(math.ceil(x0 / micro_x))
    while k * micro_x <= x1:
        xv = k * micro_x
        major = (k % 10 == 0)
        segs.append([(xv, y0), (xv, y1)])
        cols.append(_rgba(faint, 0.85) if major else _rgba(micro, 0.55))
        lws.append(0.6 if major else 0.35)
        k += 1
    top = max(1.0, float(y_top))
    step_y = _y_grid_step_grid(top)
    micro_y = step_y / 10.0
    k = 1
    while True:
        yv = k * micro_y
        if yv > y1 or yv > top * 10.0:
            break
        major = (k % 10 == 0)
        segs.append([(x0, yv), (x1, yv)])
        cols.append(_rgba(faint, 0.85) if major else _rgba(micro, 0.55))
        lws.append(0.6 if major else 0.35)
        k += 1
    if segs:
        ax.add_collection(LineCollection(segs, colors=cols, linewidths=lws,
                                         zorder=0.4, clip_on=True))


def _symlog_fwd(v: float, linthresh: float, linscale: float) -> float:
    """Counts -> Position auf der symlog-Achse (wie matplotlibs SymLogScale)."""
    av = abs(float(v))
    if av >= linthresh:
        w = math.log(av / linthresh, LOG_BASE) + linscale
    else:
        w = av * linscale / linthresh
    return w if v >= 0 else -w


# ---------------------------------------------------------------------------
# Logarithmische y-Achse (optionale Zusatz-Ansichten, --log-plot)
# ---------------------------------------------------------------------------
# "symlog" statt "log": die Netto-Serie hat Nullen (und bei --clip none auch
# negative Werte). Eine reine log-Achse kann die nicht darstellen - symlog
# laesst einen schmalen linearen Bereich um die Null, der Rest laeuft
# logarithmisch.
LOG_BASE = 10.0
LOG_LINTHRESH = 1.0     # linearer Bereich -1..+1 Counts um die Null
LOG_LINSCALE = 0.5      # wie viele Dezimalstellen dieser lineare Bereich belegt
LOG_TITLE_SUFFIX = "[log scale]"


def _symlog_inv(t: float, linthresh: float, linscale: float) -> float:
    """Position auf der symlog-Achse -> Counts (Umkehrfunktion)."""
    at = abs(float(t))
    if at <= linscale:
        v = float(t) * linthresh / linscale
    else:
        v = linthresh * (LOG_BASE ** (at - linscale))
    return v if t >= 0 else -v


def _log_linthresh(miny: float, maxy: float) -> float:
    """Breite des linearen Bereichs um die Null. Standard 1 Count: die Null
    bleibt sichtbar, alles ab 1 Count aufwaerts wird logarithmisch gelesen.
    Bei sehr zahmen Spektren (maxy unter 10 Counts) rueckt die Grenze auf
    maxy / 10 - sonst waere die ganze Achse linear und die Log-Ansicht leer."""
    return max(1e-9, min(float(LOG_LINTHRESH), max(float(maxy), 1e-9) / 10.0))


def _log_axis_headroom(miny: float, plot_top: float, band_frac: float,
                       linthresh: float, linscale: float) -> float:
    """Oberkante inkl. Overlay-Label-Band, auf der log-Achse ausgerechnet.
    Das Label-Band soll auch hier band_frac der Achsenhoehe belegen - auf einer
    log-Achse ist das ein anderer Counts-Wert als im Linearen."""
    t_top = _symlog_fwd(plot_top, linthresh, linscale)
    t_min = _symlog_fwd(miny, linthresh, linscale)
    t_band = (t_top - band_frac * t_min) / (1.0 - band_frac)
    return _symlog_inv(t_band, linthresh, linscale)


def _log_y_mix(a: float, b: float, frac: float,
               linthresh: float, linscale: float) -> float:
    """Anteilige Position zwischen zwei Achsenwerten - auf der log-Achse gleich-
    maessig in Achsenabstaenden (sonst kleben die Label-Zeilen oben zusammen)."""
    t_a = _symlog_fwd(a, linthresh, linscale)
    t_b = _symlog_fwd(b, linthresh, linscale)
    return _symlog_inv(t_a + frac * (t_b - t_a), linthresh, linscale)


def _fmt_log_tick(v: object) -> str:
    """Counts-Wert eines log-Ticks, so geschrieben wie in den Tabellen:
    1 / 2 / 5 / 10 ... 100 000, ab 1e6 kurz als 1e6 (sonst wird es zu lang)."""
    try:
        fv = float(v)
    except (TypeError, ValueError):
        return str(v)
    av = abs(fv)
    if av == 0.0:
        return "0"
    lg = math.log10(av)
    if lg >= 6.0 and abs(lg - round(lg)) < 1e-9:
        s = f"1e{int(round(lg))}"
    elif av >= 1000.0:
        s = f"{int(round(av)):,}".replace(",", " ")
    elif av >= 1.0:
        s = str(int(round(av))) if abs(av - round(av)) < 1e-9 else f"{av:.2f}"
    else:
        s = f"{av:.3g}"
    return ("-" + s) if fv < 0 else s


def _log_tick_values(miny: float, plot_top: float, linthresh: float) -> List[float]:
    """Tick-Stufen der log-Achse: 1-2-5 je Dekade, plus die Null. Bewusst bis
    zur Spektrum-Oberkante - ueber ihr liegt nur das Overlay-Label-Band, dort
    stehen keine Counts-Ticks."""
    steps: List[float] = []
    # Die Leiter sitzt auf Zehnerpotenzen (1 / 10 / 100 ...), nicht auf dem
    # genauen linthresh-Wert - sonst bekamen schwache Spektren krumme
    # Beschriftungen wie 0.413 / 1.03 / 2.06 statt 0.1 / 0.2 / 0.5 / 1 / 2.
    # Unterhalb von linthresh (linearer Bereich um die Null) gibt es nur die Null.
    top_pow = int(math.floor(math.log10(max(float(plot_top), 1e-12))))
    start_pow = min(top_pow,
                    int(math.floor(math.log10(max(float(linthresh), 1e-12)))))
    for p in range(start_pow, top_pow + 1):
        d = 10.0 ** p
        for mult in (1.0, 2.0, 5.0):
            v = d * mult
            if v <= plot_top:
                steps.append(v)
    if not steps:
        steps.append(max(1e-9, float(plot_top)))
    ticks: List[float] = []
    if miny <= 0.0:
        ticks.append(0.0)
        for v in reversed(steps):
            if miny <= -v:
                ticks.append(-v)
    ticks.extend(steps)
    return ticks


def _apply_log_ticks(ax, miny: float, plot_top: float,
                     linthresh: float, linscale: float) -> None:
    """Tick-Auswahl und Beschriftung der log-Achse (sonst 10**-Notation und
    Ticks bis weit in das Label-Band hinein)."""
    try:
        from matplotlib.ticker import FuncFormatter
        ticks = _log_tick_values(miny, plot_top, linthresh)
        if ticks:
            ax.set_yticks(ticks)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _pos: _fmt_log_tick(v)))
        try:
            ax.yaxis.get_offset_text().set_visible(False)
        except Exception:
            pass
    except Exception:
        pass


def is_expected_but_undetected(ann: Dict[str, object]) -> bool:
    """Erwartete Literatur-Linie, an der kein als Peak erkanntes Signal sitzt.

    Solche Annotationen zeigen nur die zu erwartende Position und die relative
    Amplitude - in Grau und ohne ROI-, FWHM- oder Dreiecks-Auswertung.
    """
    return bool(ann.get("x") is not None
                and not ann.get("detected")
                and not ann.get("overlay") and not ann.get("nuclide_mark")
                and not ann.get("foreign") and not ann.get("compton_marker")
                and not ann.get("compton_band"))


def _is_manual_search_line(ann: Dict[str, object]) -> bool:
    """Manuelle Overlay-Suchlinie (Einzelnuklid-Abfrage inkl. X-R-Beigabe).

    Nutzer-Regel 12.12.2026: Bei diesen Linien sind Literatur-Position und
    gemessenes Signal ENTKOPPELT: die gestrichelte Linie steht immer auf der
    Literatur-Energie (und wandert nie), die Signal-Marke sitzt am gemessenen
    Peak - mit ROI als Integralband, ohne ROI als kleiner Strich nach oben;
    der Nuklid-Name steht im Label-Band (an der Literatur-Position), nicht am
    Signal."""
    return bool(ann.get("nuclide_key")) and not ann.get("auto_mark") \
        and not ann.get("overlay") and not ann.get("nuclide_mark") \
        and not ann.get("foreign") and not ann.get("compton_marker") \
        and not ann.get("compton_band")


# ---------------------------------------------------------------------------
# Legende und Status-Kaestchen in der Kopfzeile (neben dem Titel)
# ---------------------------------------------------------------------------
# Frueher stand die Legende mit loc="best" direkt im Diagramm und hat dort
# Peak-Labels und Kurventeile ueberdeckt; das Status-Kaestchen ("fitted" /
# "unfitted") lag oben links ueber der Kurve. Jetzt steht der Titel linksbuendig
# in der Kopfzeile ueber dem Spektrum und rechts daneben das Status-Kaestchen
# mit der Legende. Das Spektrum behaelt dadurch seine volle Breite - nur die
# Kopfzeile wird ein wenig hoeher, wenn die Legende zwei Zeilen braucht.
LEGEND_HEAD_SPAN_FRAC = 0.84    # Breite des Kopfbereichs (Spanne der Achse)
LEGEND_TITLE_MAX_FRAC = 0.42    # Anteil der Figurenbreite, den der Titel maximal bekommt
LEGEND_HEADER_MAX_ROWS_FLAT = 2 # zuerst wird eine zweizeilige Legende versucht
LEGEND_HEADER_MAX_ROWS = 3      # erst danach bis zu drei Zeilen
LEGEND_HEADER_GAP = 0.006       # Abstand Achsenoberkante -> Legende / Kaestchen
LEGEND_HEADER_SIDE_GAP = 0.014  # Abstand Status-Kaestchen -> Legende
LEGEND_FONT_PT = 8.0
LEGEND_MIN_FONT_PT = 5.5
BADGE_FONT_PT = 7.5


def _legend_entries(
    annotations: List[Dict[str, object]], show_relamp: bool,
    unfitted: bool = False, log_on: bool = False,
) -> List[Tuple[str, str, str]]:
    """Die Legenden-Zeilen (Text, Farbe, Art) - bewusst ohne matplotlib-Objekte.
    Die Breite des Spektrums und die Titelgroesse haengen von der Legende ab und
    müssen bekannt sein, bevor die Figur angelegt wird.
    Art: "line" = Kurve, "dash" = gestrichelte Senkrechte, "dash2" =
    Erwartungslinie, "patch" = Amplituden-Balken. Reihenfolge = Legendenzeilen."""
    items: List[Tuple[str, str, str]] = [("net", plot_color("#1f77b4"), "line")]
    chain_seen: Dict[str, str] = {}
    for a in annotations:
        if a.get("overlay"):
            var = str(a.get("variant") or "")
            name = nuclide_label(a.get("chain") or "Overlay")
            if var and var != "default":
                name = f"{name} [{chain_variant_short(var)}]"
            chain_seen.setdefault(name, plot_color(str(a.get("color") or "#2ca02c")))
    if (show_relamp and not log_on
            and any(a.get("rel_amp") is not None
                    and not (unfitted and _is_manual_search_line(a))
                    for a in annotations)):
        # Der Legenden-Eintrag folgt den TATSAECHlich gezeichneten Balken: auf
        # der ungefitteten Seite (manuelle Linien) traegt kein Balken bei.
        items.append(("rel. amplitude (literature)", plot_color("#444444"), "patch"))
    for name, col in chain_seen.items():
        items.append((f"{name} (overlay)", col, "dash"))
    if any(a.get("nuclide_mark") for a in annotations):
        items.append(("Single nuclide (mark only) (overlay)", plot_color("#888888"), "dash"))
    if any(_is_manual_search_line(a) for a in annotations):
        # Nutzer-Regel 12.12.2026: gestrichelt = Literatur-Position, immer da.
        items.append(("expected line (literature)", plot_color("#888888"), "dash2"))
    elif any(is_expected_but_undetected(a) for a in annotations):
        # Graue Senkrechte = Position, an der die Literatur-Linie erwartet wurde;
        # ein als Peak erkanntes Signal sitzt dort nicht.
        items.append(("expected line (no peak detected)", plot_color("#888888"), "dash2"))
    return items


def _legend_block_geometry(
    items: List[Tuple[str, str, str]], avail_pts: float,
) -> Tuple[float, int, int, float]:
    """Massstab der Kopfzeilen-Legende: (Schriftgroesse, Spalten, Zeilen, Breite in pt).

    Die Legende steht rechts neben dem Titel und bekommt den Rest der Kopfzeile
    (avail_pts). Zunaechst wird die groesste Schrift gesucht, die in diesen Raum
    passt und dabei mit zwei Zeilen auskommt; reicht das nicht, sind es bis zu
    drei Zeilen. So bleibt die Kopfzeile flach und das Spektrum behaelt seine
    volle Breite."""
    labels = [str(t[0]).strip() for t in items if str(t[0]).strip()]
    if not labels:
        return LEGEND_FONT_PT, 1, 0, 0.0
    avail = max(120.0, float(avail_pts))
    sizes = [s for s in (LEGEND_FONT_PT, 7.2, 6.4, 5.8, LEGEND_MIN_FONT_PT)
             if s >= LEGEND_MIN_FONT_PT]

    def _block(ncol: int, fs: float) -> Tuple[int, float]:
        # matplotlib fuellt die Legende Spalte fuer Spalte: Spalte i bekommt die
        # Eintraege i, i+ncol, i+2*ncol ...
        cols = [c for c in (labels[i::ncol] for i in range(ncol)) if c]
        w_pts = (sum(max(len(s) for s in c) * 0.58 * fs + 2.6 * fs for c in cols)
                 + (len(cols) - 1) * 1.3 * fs)
        return max(len(c) for c in cols), w_pts

    for max_rows in (LEGEND_HEADER_MAX_ROWS_FLAT, LEGEND_HEADER_MAX_ROWS):
        for fs in sizes:                    # groesste Schrift zuerst
            for ncol in range(1, len(labels) + 1):
                rows, w_pts = _block(ncol, fs)
                if rows > max_rows or w_pts > avail:
                    continue
                return fs, ncol, rows, w_pts
    # Passt nichts: engste Schrift, so schmal wie moeglich.
    fs = LEGEND_MIN_FONT_PT
    ncol = max(1, (len(labels) + LEGEND_HEADER_MAX_ROWS - 1) // LEGEND_HEADER_MAX_ROWS)
    rows, w_pts = _block(ncol, fs)
    return fs, ncol, rows, w_pts


def _badge_width_pts(badge: Optional[str]) -> float:
    """Breite des Status-Kaestchens ("fitted" / "unfitted") in Punkten."""
    txt = str(badge).strip() if badge else ""
    if not txt:
        return 0.0
    return (len(txt) * 0.58 + 2.4) * BADGE_FONT_PT


def _draw_legend_header(
    fig, ax_pos, handles, badge, leg_frac: float, fs_leg: float, ncol: int,
) -> None:
    """Setzt Status-Kaestchen und Legende in die Kopfzeile: rechtsbuendig ueber
    der Achse, das Kaestchen links neben der Legende, der Titel links daneben.
    Beides wachst von der Achsenoberkante nach oben - nichts davon liegt mehr
    ueber dem Spektrum."""
    badge_txt = str(badge).strip() if badge else ""
    if not handles and not badge_txt:
        return
    x_right = min(float(ax_pos.x1), 0.994)
    y_bottom = min(float(ax_pos.y1) + LEGEND_HEADER_GAP, 0.988)
    legend = None
    if handles:
        legend = fig.legend(handles=handles, loc="lower right",
                            bbox_to_anchor=(x_right, y_bottom), ncol=ncol,
                            fontsize=fs_leg, borderaxespad=0.0, handlelength=1.4,
                            handletextpad=0.5, columnspacing=1.3, labelspacing=0.5,
                            borderpad=0.35)
    if badge_txt:
        x_badge = x_right
        y_badge = y_bottom
        va_badge = "bottom"
        if legend is not None:
            # Die wirkliche Lage der Legende sitzt praeziser als der
            # Rechenschieber oben: das Kaestchen bekommt exakt den Platz links
            # von der Legende, auf Hoehe ihrer ersten Zeile.
            try:
                ext = legend.get_window_extent(fig.canvas.get_renderer())
                inv = fig.transFigure.inverted()
                x_badge = float(inv.transform((ext.x0, ext.y0))[0]) - LEGEND_HEADER_SIDE_GAP
                y_badge = float(inv.transform((ext.x1, ext.y1))[1])
                va_badge = "top"
            except Exception:
                x_badge = x_right - (leg_frac + LEGEND_HEADER_SIDE_GAP)
        x_badge = max(0.02, x_badge)
        fig.text(x_badge, y_badge, badge_txt, fontsize=BADGE_FONT_PT, style="italic",
                 ha="right", va=va_badge, color=plot_color("#555555"), zorder=6,
                 bbox=dict(boxstyle="round,pad=0.25",
                           facecolor=plot_color("#f4f4f4"),
                           edgecolor=plot_color("#bbbbbb"), alpha=0.9))


def save_matplotlib_plot(
    path: str,
    energies: List[float],
    nets: List[float],
    annotations: List[Dict[str, object]],
    title: str = "Net Spectrum",
    xlabel: str = "Energy [keV]",
    ylabel: str = "Net counts",
    width: int = 1200,
    height: int = 650,
    dpi: int = 160,
    table_title: Optional[str] = None,
    table_cols: Optional[List[str]] = None,
    table_rows: Optional[List[List[str]]] = None,
    calibration_offset: Optional[float] = None,
    calibration_source: Optional[str] = None,
    calibration_note: Optional[str] = None,
    relamp_bar_frac: float = RELAMP_BAR_FRAC,
    show_relamp: bool = True,
    badge: Optional[str] = None,
    warning: Optional[str] = None,
    pdf_pages: Optional[object] = None,
    y_log: bool = False,
    auto_summary_lines: Optional[List[Tuple[str, str]]] = None,
    unfitted: bool = False,
    overlays: Optional[List[Tuple[List[float], List[float], str, str]]] = None,
) -> bool:
    if not HAS_MATPLOTLIB:
        return False
    x, y = _sorted_series(energies, nets)
    if not x:
        return False
    table_cols = list(table_cols or [])
    table_rows = [list(r) for r in (table_rows or [])]
    has_table = bool(table_cols)
    # Legende und Status-Kaestchen stehen in der Kopfzeile rechts neben dem
    # Titel. Ihr Mass ist schon vor dem Figurenbau bekannt, weil Titelbreite und
    # Kopfraum davon abhaengen - das Spektrum selbst bleibt so breit wie bisher.
    fig_w_pts0 = max(6.0, width / 100.0) * 72.0
    legend_items = _legend_entries(annotations, show_relamp, unfitted=unfitted,
                                   log_on=bool(y_log))
    # 26.12.2026 (Nutzer-Bug, interactive PDF): wenn Ueberlagerungs-Spektren
    # (sample/background/history) gezeichnet werden, wandert der "net"-Eintrag
    # in die Legenden-Box IM Diagramm (zu den anderen Spektrum-Legenden) und
    # faellt in der Kopfzeilen-Legende weg - alle Spektrum-Legenden sitzen in
    # EINER Box innerhalb des Spektrum-Fensters, kein doppeltes "net" mehr.
    if overlays:
        legend_items = [it for it in legend_items if it[0] != "net"]
    head_span_pts = LEGEND_HEAD_SPAN_FRAC * fig_w_pts0
    side_gap_pts = LEGEND_HEADER_SIDE_GAP * fig_w_pts0
    title_natural_pts = max(1.0, len(str(title))) * 0.55 * 11.0
    title_share_pts = min(title_natural_pts, LEGEND_TITLE_MAX_FRAC * fig_w_pts0)
    badge_pts = _badge_width_pts(badge)
    leg_avail_pts = max(120.0, head_span_pts - title_share_pts - badge_pts
                        - 2.0 * side_gap_pts)
    fs_legend, leg_ncol, leg_rows, leg_pts = _legend_block_geometry(
        legend_items, leg_avail_pts)
    title_avail_pts = max(150.0, head_span_pts - leg_pts - badge_pts
                          - 2.0 * side_gap_pts)
    title_text, fs_title = _fit_plot_title(title, width, avail_pts=title_avail_pts)
    title_lines = max(1, len(title_text.split("\n")))
    # Kopfzeile: mehr Kopfraum, wenn der Titel umbrochen wird oder die Legende
    # mehrere Zeilen braucht (sonst wird oben etwas abgeschnitten).
    fig_h_pts0 = max(4.0, height / 100.0) * 72.0
    head_title_pts = title_lines * (fs_title + 3.0) + 6.0
    head_side_pts = leg_rows * fs_legend * 1.35 + 1.2 * fs_legend + 4.0
    head_frac = min(0.30, max(0.045,
                              head_title_pts / fig_h_pts0,
                              head_side_pts / fig_h_pts0))
    fig, ax = plt.subplots(
        figsize=(max(6.0, width / 100.0), max(4.0, height / 100.0)), dpi=dpi,
    )
    # Die Spektrumlinie etwas zarter (dünner) gezeichnet, bleibt aber klar sichtbar.
    ax.plot(x, y, color=plot_color("#1f77b4"), linewidth=0.6, label="net")
    # 25.12.2026 (Nutzer-Wunsch): optionale Ueberlagerungskurven (Rohspektren
    # und/oder historische Spektren) auf DERSELBEN Seite - jede in ihrer
    # eigenen Farbe (wie im interaktiven Fenster), mit kleiner Legende.
    if overlays:
        for oe, oy, ocol, olbl in overlays:
            try:
                ax.plot(oe, oy, color=ocol, linewidth=0.6, label=olbl)
            except Exception:
                pass
        _h, _l = ax.get_legend_handles_labels()
        # 26.12.2026 (Nutzer-Bug): "net" steht jetzt AUCH in dieser Box - die
        # Diagramm-Legende zeigt net + alle Ueberlagerungen als EINE Box
        # (zuvor wurde "net" hier rausgefiltert und sass in der Kopfzeilen-
        # Legende aussen ueber dem Spektrum: zwei Boxen, grosses Durcheinander).
        _keep = [(h, l) for h, l in zip(_h, _l) if l]
        if _keep:
            ax.legend([h for h, _ in _keep], [l for _, l in _keep],
                      loc="best", fontsize=7, framealpha=0.8,
                      ncol=2 if len(_keep) > 4 else 1)
    all_ys = list(y)
    if overlays:
        for _oe, oy, _oc, _ol in overlays:
            all_ys.extend(oy)
    minx = min(x)
    maxx = max(x)
    if maxx == minx:
        maxx = minx + 1.0
    miny = min(min(all_ys), 0.0)
    maxy = max(max(all_ys), 0.0)
    if maxy == miny:
        maxy = maxy + 1.0
    plot_top = maxy * 1.05
    plot_hi = plot_top

    # --- Log-Ansicht (y-Achse symmetrisch-logarithmisch) -------------------
    # symlog, nicht log: die Netto-Serie hat Nullen (Fussbereich, bei --clip
    # negative auf 0 gesetzt) und manchmal negative Werte. Eine reine log-Achse
    # koennte die nicht zeigen. Der lineare Bereich um die Null bleibt schmal
    # (LOG_LINSCALE Dezimalstellen), alles darueber läuft ueber Dekaden.
    log_on = bool(y_log) and maxy > 0.0
    log_lt = _log_linthresh(miny, maxy)
    log_ls = float(LOG_LINSCALE)
    if log_on:
        ax.set_yscale("symlog", linthresh=log_lt, linscale=log_ls)
        _apply_log_ticks(ax, miny, plot_top, log_lt, log_ls)

    def y_mix(a: float, b: float, frac: float) -> float:
        """Position zwischen zwei Achsenwerten. Im Linearen wie bisher gerade,
        auf der log-Achse gleichmaessig in Achsenabstaenden (sonst kleben die
        Label-Zeilen oben aneinander und der Fussbereich wird ueberwuelft)."""
        if not log_on:
            return a + frac * (b - a)
        return _log_y_mix(a, b, frac, log_lt, log_ls)

    bar_w = RELAMP_BAR_WIDTH_FRAC * (maxx - minx)

    def relamp_bar(x_pos: float, color: str, amp_value: object) -> None:
        """Amplituden-Balken auf der Achsenunterkante; Höhe in Achsenprozent."""
        if log_on:
            # Nutzer-Regel 12.12.2026: in Logarithmus-Darstellungen der PDF
            # erscheinen keine relativen Amplituden-Balken (wie auch kein
            # ROI-Band/FWHM) - das symlog-Bild bleibt ruhig.
            return
        if not show_relamp or amp_value is None:
            return
        if blended_transform_factory is None or Rectangle is None:
            return
        try:
            amp = max(0.0, min(1.0, float(amp_value)))
        except (TypeError, ValueError):
            return
        bar_h = float(relamp_bar_frac) * amp
        if bar_h <= 0.0:
            return
        ax.add_patch(
            Rectangle(
                (float(x_pos) - 0.5 * bar_w, 0.0), bar_w, bar_h,
                transform=blended_transform_factory(ax.transData, ax.transAxes),
                facecolor=color, edgecolor=color,
                alpha=0.8, linewidth=0.6, zorder=3.5,
            )
        )

    # --- Peak-Beschriftungen: Anker ist die Spitze, Kollisionen ruecken hoch ----
    # Jede Beschriftung sitzt auf der Spitze ihres Peaks. Steht eine zweite
    # Beschriftung direkt daneben (z. B. "Ba-X 37.3 keV" und "Am241 59.5 keV"
    # nebeneinander), wuerden die Textkaesten sich decken - dann rueckt die
    # spaetere Beschriftung eine Zeile hoeher, die naechste zwei Zeilen usw.
    # Der Anker bleibt, nur die Zeile wechselt; gemessen wird in Achsenanteilen,
    # damit es in linearen und in logarithmischen Ansichten gleich aussieht.
    peak_label_boxes: List[Tuple[float, float, float, float]] = []

    def peak_label_row(x0: float, y0: float, text: str, fs: float,
                       ha: str) -> Tuple[int, float]:
        """Zeile der Beschriftung: 0 = direkt auf der Spitze, 1 = eine Zeile
        hoeher, 2 = zwei Zeilen hoeher ... Gerechnet wird in Bildpunkten des
        Achsenbereichs (ax.transData rechnet die log-Achse von selbst mit),
        gemessen an der echten Textbreite des beschrifteten Wortes."""
        ax_bb = ax.get_window_extent()
        ax_w = max(1e-6, float(ax_bb.width))
        ax_h = max(1e-6, float(ax_bb.height))
        try:
            _w_px, _h_px, _d_px = fig.canvas.get_renderer().get_text_width_height_descent(
                str(text), fs, False)
            width_px = float(_w_px) + 10.0          # + Rahmen des Textkaestchens
        except Exception:
            width_px = (0.58 * float(fs) * max(1, len(str(text))) + 12.0) * float(fig.dpi) / 72.0
        try:
            px0, py0 = ax.transData.transform((float(x0), float(y0)))
            ax_px = float(ax_bb.x0)
            ax_py = float(ax_bb.y0)
        except Exception:
            return 0, fs + 9.0
        half = (width_px / 2.0 + 5.0) / ax_w
        if ha == "left":
            c1, c2 = -0.25 * half, 2.0 * half
        elif ha == "right":
            c1, c2 = -2.0 * half, 0.25 * half
        else:
            c1, c2 = -half, half
        bx1 = (float(px0) - ax_px) / ax_w + c1
        bx2 = (float(px0) - ax_px) / ax_w + c2
        base = (float(py0) - ax_py) / ax_h
        row_pt = float(fs) + 9.0
        row_frac = (row_pt * float(fig.dpi) / 72.0) / ax_h

        def free_row(k: float) -> bool:
            lo = base + k * row_frac - 0.05 * row_frac
            hi = base + (k + 1.0) * row_frac + 0.05 * row_frac
            box = (bx1, lo, bx2, hi)
            if any(b[0] < box[2] and b[2] > box[0] and b[1] < box[3] and b[3] > box[1]
                   for b in peak_label_boxes):
                return False
            peak_label_boxes.append(box)
            return True

        # vorzugsweise auf der Peakhoehe und dabei innerhalb des Achsenbereichs;
        # ist nach oben kein Platz (hoher Peak nahe der Achsendecke), rueckt die
        # Beschriftung unter die Spitze - der Verbindungsfaden zur Spitze bleibt
        # dann als dezente Linie sichtbar
        for k in range(16):
            if base + (k + 1.10) * row_frac <= 1.00 and free_row(k):
                return k, row_pt
        for k in range(-1, -9, -1):
            if base + (k + 1.10) * row_frac >= -0.05 and free_row(k):
                return k, row_pt
        peak_label_boxes.append((bx1, base, bx2, base + 1.1 * row_frac))
        return 0, row_pt

    for a in annotations:
        detected = bool(a.get("detected"))
        overlay = bool(a.get("overlay"))
        nuclide_mark = bool(a.get("nuclide_mark"))
        # Overlay-Farbe pro Zerfallsreihe statt festem Gruen; fremde Peaks (NA)
        # tragen eine eigene Farbe; Einzelnuklide (nur Markierung) grau.
        # Nicht erkannte Erwartungslinien sind ebenfalls grau - sie sagen, WO ein
        # Peak zu erwarten gewesen waere, und zeigen kein Signal an.
        if a.get("color"):
            color = plot_color(str(a["color"]))
        elif nuclide_mark or a.get("calib_only"):
            color = plot_color("#888888")
        elif overlay:
            color = plot_color("#2ca02c")
        else:
            color = plot_color("#d62728") if detected else plot_color("#888888")
        # Einzelnuklid-Markierung: gleiche Optik wie Reihen-Overlay (graue
        # gestrichelte Senkrechte + horizontales Label im Band), ohne
        # FWHM-/Dreiecks-/ROI-Zeichen. Nur-Achsenanker (Rolle 'anchor',
        # calib_only) bekommen dieselbe Strichlinie - ohne ROI/FWHM-Auswertung
        # gehoert hier keine Peak-Markierung hin (Nutzer-Wunsch 11.12.2026).
        if nuclide_mark or a.get("calib_only"):
            if a.get("x") is not None and minx <= float(a["x"]) <= maxx:
                ax.plot([float(a["x"]), float(a["x"])], [miny, plot_top],
                        color=color, linestyle="--", linewidth=1.0)
                relamp_bar(float(a["x"]), color, a.get("rel_amp"))
            continue
        # Overlay: nur gestrichelte Linie bis Oberkante Spektrum,
        # Amplituden-Balken, Label folgt später im Label-Band.
        if overlay and a.get("x") is not None and minx <= float(a["x"]) <= maxx:
            ax.plot([float(a["x"]), float(a["x"])], [miny, plot_top],
                    color=color, linestyle="--", linewidth=1.0)
            relamp_bar(float(a["x"]), color, a.get("rel_amp"))
            continue
        # Fremde Peaks (NA): gleiche Optik wie Overlay - Senkrechte durchs
        # Spektrum, Label im Band. Vorher Dreieck + Text direkt am Peak, was
        # in Zooms (NA-Cluster) die Labels uebereinander legte.
        if a.get("foreign") and a.get("x") is not None and minx <= float(a["x"]) <= maxx:
            ax.plot([float(a["x"]), float(a["x"])], [miny, plot_top],
                    color=color, linestyle="--", linewidth=1.0)
            relamp_bar(float(a["x"]), color, a.get("rel_amp"))
            continue
        # Compton-Integral: Flaeche unter der Kurve zwischen Backscatter-
        # Buckel und Comptonkante, schraffiert (visuelle Klammer des
        # Compton-Bereichs). Owner-Annotation traegt das Textlabel.
        band = a.get("compton_band")
        if (
            band and minx <= float(band[1]) and maxx >= float(band[0])
        ):
            seg_b = _segment_points(x, y, float(band[0]), float(band[1]))
            if len(seg_b) >= 2:
                ax.fill_between(
                    [p[0] for p in seg_b], 0.0, [p[1] for p in seg_b],
                    color=color, alpha=0.15, hatch="///", edgecolor=color,
                    linewidth=0.7, zorder=1.5,
                )
                if a.get("compton_band_owner") and \
                        float(band[1]) - float(band[0]) >= 80.0:
                    mid_x = 0.5 * (float(band[0]) + float(band[1]))
                    mid_y = median([p[1] for p in seg_b])
                    ax.text(
                        mid_x, max(float(mid_y) * 1.3, maxy * 0.06),
                        str(a.get("compton_band_label") or "Compton region"),
                        color=color, fontsize=8,
                        alpha=0.9, ha="center", zorder=4.0,
                    )
        # Compton-Marker (Kante/Backscatter): gestrichelte Senkrechte durchs
        # ganze Spektrum. Das Label steht oben im Label-Band (siehe unten) und
        # nicht mehr halbhoeher im Spektrum: dort lag es genau auf den
        # Peak-Beschriftungen (z. B. "Compton edge 1212 keV" ueber
        # "K40 1460,8 keV"). Die Senkrechte selbst fuehrt von der Achse bis in
        # das Band, ist also als Zuordnung klar erkennbar.
        if (
            a.get("compton_marker") and a.get("x") is not None
            and minx <= float(a["x"]) <= maxx
        ):
            ax.plot([float(a["x"]), float(a["x"])], [miny, plot_top],
                    color=color, linestyle="--", linewidth=1.1, zorder=3.0)
            continue
        # Erwartete Linie, aber kein als Peak erkanntes Signal: gezeigt wird nur
        # die Stelle, an der der Peak zu erwarten gewesen waere (graue
        # Senkrechte) und die relative Amplitude aus der Literatur (grauer
        # Balken). Ohne ROI-Flaeche, ohne FWHM-Linie, ohne Dreieck - diese
        # Auswertung gehoert Signalen, die als nicht detektiert behandelt werden
        # nicht. Die Beschriftung steht spaeter im Label-Band.
        if (not detected and a.get("x") is not None
                and not a.get("compton_marker") and not a.get("compton_band")
                and not _is_manual_search_line(a)
                and minx <= float(a["x"]) <= maxx):
            ax.plot([float(a["x"]), float(a["x"])], [miny, plot_top],
                    color=color, linestyle=(0, (5.0, 3.0)), linewidth=1.1,
                    zorder=3.0)
            relamp_bar(float(a["x"]), color, a.get("rel_amp"))
            continue
        # Nutzer-Regel 12.12.2026: die Literatur-Linie (gestrichelt) steht
        # immer an ihrer Nominalenergie - auch wenn dort ein Signal gefunden
        # wurde. Der Restfehler wird so im Bild sichtbar, nicht versteckt.
        manual_line = _is_manual_search_line(a)
        lit_x = a.get("expected_energy") if manual_line else None
        if lit_x is not None and minx <= float(lit_x) <= maxx:
            ax.plot([float(lit_x), float(lit_x)], [miny, plot_top],
                    color=plot_color("#888888"), linestyle=(0, (5.0, 3.0)),
                    linewidth=1.1, zorder=3.0)
            if not unfitted:
                # Nutzer-Regel 12.12.2026: Seite 1 ist die reine Literatur-
                # Ansicht - Amplituden-Balken und Signal-Marken gehonren auf
                # die gefittete Bewertungsseite.
                relamp_bar(float(lit_x), color, a.get("rel_amp"))
        roi_lo = a.get("roi_lo")
        roi_hi = a.get("roi_hi")
        # Nutzer-Regel 12.12.2026: die Integralauswertung (Band + FWHM) gilt
        # erst auf der GEFITTETEN Seite - auf der ungefitteten Seite steht die
        # Literatur-Linie fix an ihrer Position, das Signal zeigt nur den Strich.
        # Nutzer-Regel 12.12.2026: in Logarithmus-Darstellungen wird die
        # Integraldarstellung (ROI-Band + FWHM) NICHT gezeichnet - die
        # Auswertung steht in der Tabelle, das Bild in symlog bleibt ruhig.
        if roi_lo is not None and roi_hi is not None \
                and not (unfitted and manual_line) and not log_on:
            seg = _segment_points(x, y, float(roi_lo), float(roi_hi))
            if len(seg) >= 2:
                ax.fill_between([p[0] for p in seg], 0.0, [p[1] for p in seg],
                                color=color, alpha=0.25)
            elif len(seg) == 1:
                px, py = seg[0]
                ax.vlines(px, 0.0, py, color=color, alpha=0.25)
        fwhm_left = a.get("fwhm_left")
        fwhm_right = a.get("fwhm_right")
        fwhm_half_y = a.get("fwhm_half_y")
        if (fwhm_left is not None and fwhm_right is not None
                and fwhm_half_y is not None
                and not (unfitted and manual_line) and not log_on):
            if minx <= float(fwhm_left) <= maxx and minx <= float(fwhm_right) <= maxx:
                if miny <= float(fwhm_half_y) <= maxy:
                    ax.plot(
                        [float(fwhm_left), float(fwhm_right)],
                        [float(fwhm_half_y), float(fwhm_half_y)],
                        marker="o", color=color, linestyle=":", markersize=4,
                    )
        px = a.get("x")
        py = a.get("y")
        if px is not None and minx <= float(px) <= maxx:
            if py is None or not (miny <= float(py) <= maxy):
                # Keine Spitze gefunden: die Beschriftung gehoert trotzdem an die
                # Stelle, an der die Kurve an dieser Energie steht - nicht auf den
                # Achsenboden (dort lag sie bisher und war unlesbar).
                _j = bisect.bisect_left(x, float(px))
                if _j >= len(x):
                    _j = len(x) - 1
                if _j > 0 and abs(float(x[_j - 1]) - float(px)) < abs(float(x[_j]) - float(px)):
                    _j -= 1
                py = float(y[_j])
                if not (miny <= float(py) <= maxy):
                    py = 0.0 if miny <= 0.0 <= maxy else 0.5 * (miny + maxy)
            text = ""
            if manual_line:
                # Signal-Marke ohne Nuklid-Annotation: mit ROI ist das Band
                # oben die Darstellung, ohne ROI ein kleiner Strich nach oben.
                if ((not unfitted) and (roi_lo is None or roi_hi is None)
                        and a.get("detected")
                        and py is not None and miny <= float(py) <= maxy):
                    ax.plot([float(px), float(px)],
                            [float(py), float(py) + 0.03 * (maxy - miny)],
                            color=color, linewidth=1.6, zorder=4.0)
            else:
                if py is not None and miny <= float(py) <= maxy:
                    ax.plot([float(px)], [float(py)], marker="v", color=color, markersize=7)
                else:
                    ax.axvline(float(px), color=color, linestyle=":", linewidth=1.0)
                relamp_bar(float(px), color, a.get("rel_amp"))
                text = _peak_annotation_text(a)
            if text:
                if float(px) < minx + 0.7 * (maxx - minx):
                    dx, ha = 10, "left"
                else:
                    dx, ha = -10, "right"
                row_k, row_pt = peak_label_row(float(px), float(py), text, 8.0, ha)
                kwargs: Dict[str, object] = dict(
                    textcoords="offset points", ha=ha, va="center",
                    color=color, fontsize=8, zorder=5.0,
                )
                if row_k != 0:
                    # Die Beschriftung rueckte eine Zeile hoch (oder runter):
                    # ein duenner Faden zeigt, zu welcher Spitze sie gehoert.
                    kwargs["arrowprops"] = dict(
                        arrowstyle="-", color=color, linewidth=0.7,
                        alpha=0.55, shrinkA=3.0, shrinkB=2.0,
                        connectionstyle="angle,angleA=0,angleB=90,rad=4",
                    )
                ax.annotate(
                    str(text), xy=(float(px), float(py)),
                    xytext=(dx, (0.55 + row_k) * row_pt),
                    **kwargs,
                )
        elif a.get("label"):
            ax.text(0.5, 1.02, str(a["label"]), transform=ax.transAxes,
                    ha="center", fontsize=8, color=color)

    # --- Overlay-Labels: horizontal, Blocks mit Reset (Reihen + Einzelnuklide + NA) ---
    # Dazu auch die nicht erkannten Erwartungslinien: ihre Senkrechte steht an
    # der erwarteten Stelle, der Name gehoert in dasselbe Label-Band.
    overlay_anns = [a for a in annotations
                    if (a.get("overlay") or a.get("nuclide_mark") or a.get("foreign")
                        or a.get("calib_only") or is_expected_but_undetected(a)
                        or (_is_manual_search_line(a) and a.get("expected_energy") is not None)
                        # Compton-Kante und Backscatter: Label oben im Band statt
                        # im Spektrum (nur wenn die Markierung im Ausschnitt liegt).
                        or (a.get("compton_marker") and a.get("x") is not None
                            and minx <= float(a["x"]) <= maxx))
                    and a.get("x") is not None]
    if overlay_anns:
        overlay_anns.sort(key=lambda a: float(a["x"]))
        layout = _overlay_label_layout(overlay_anns, minx, maxx)
        n_rows = min(OVERLAY_CHUNK_ROWS, len(overlay_anns))
        # Das Label-Band bekommt einen festen Anteil der Achsenhoehe. Vorher
        # wurde es aus maxy berechnet (maxy * (1 + 0.035*n_rows)); bei wenigen
        # Labels in Zooms lag band_hi UNTER plot_top und die Labels landeten
        # oberhalb der Achse -> abgeschnitten (z. B. Zoom 1000-2000, 2000-3000).
        band_frac = min(0.45, 0.035 * n_rows)
        band_hi = (plot_top / (1.0 - band_frac) if not log_on else
                   _log_axis_headroom(miny, plot_top, band_frac, log_lt, log_ls))
        for a in overlay_anns:
            r, side, x0f, x1f = layout[id(a)]
            y_r = y_mix(plot_top, band_hi, (r + 0.5) / n_rows)
            x_pos = float(a["x"])
            if _is_manual_search_line(a) and a.get("expected_energy") is not None:
                # Bugfix 13.12.: die Leaderein muss auf die gestrichelte
                # Literatur-Linie zeigen - sonst "wandert" die Annotation bei
                # Restfehler zwischen gemessenem Peak und Literatur-Position
                # seitlich weg (z. B. Ba-X 37.3 Literatur vs. Peak 38.4).
                x_pos = float(a["expected_energy"])
            col = plot_color(str(a.get("color") or (
                "#2ca02c" if a.get("overlay") else "#888888")))
            ax.plot([x_pos, x_pos], [plot_top, y_r], color=col, linewidth=0.8)
            if side == "right":
                xl, ha = minx + x0f * (maxx - minx), "left"
            else:
                xl, ha = minx + x1f * (maxx - minx), "right"
            ax.plot([x_pos, xl], [y_r, y_r], color=col, linewidth=0.8)
            label_text = band_label_text(a)
            fs_row = (COMPTON_LABEL_FONT_PT if a.get("compton_marker")
                      else OVERLAY_LABEL_FONT_PT)
            amp = a.get("rel_amp")
            if amp is not None:
                try:
                    label_text = f"{label_text} ({float(amp):.2f})"
                except (TypeError, ValueError):
                    pass
            # Auto Detect marks: coloured frame around the label if it has an assignment
            if a.get("auto_mark") and col != plot_color(AUTO_UNASSIGNED_COLOR):
                bbox_kwargs = dict(boxstyle="round,pad=0.15",
                                   facecolor=plot_color("white"), edgecolor=col,
                                   alpha=0.9, linewidth=1.2)
            else:
                bbox_kwargs = dict(boxstyle="round,pad=0.15",
                                   facecolor=plot_color("white"), edgecolor="none",
                                   alpha=0.85)
            ax.annotate(
                label_text, xy=(xl, y_r), fontsize=fs_row, color=col,
                ha=ha, va="center", zorder=5.0,
                bbox=bbox_kwargs,
            )
        plot_hi = band_hi

    # Der Titel steht linksbuendig ueber dem Spektrum; rechts daneben sitzen
    # Status-Kaestchen und Legende (siehe _draw_legend_header unten).
    ax.set_title(title_text, fontsize=fs_title, loc="left",
                 color=plot_color("#111111"))
    ax.set_ylabel(ylabel)
    ax.set_xlabel(xlabel if not has_table else "")
    ax.set_ylim(miny, plot_hi)
    # Filigranes Hintergrundgitter wie im Interactive-Fenster (zweistufig,
    # Themenfarben); das matplotlib-Default-Gitter bleibt aus.
    draw_faint_grid(ax, plot_top, log_on=log_on)
    ax.tick_params(labelsize=8.0, length=3.0)
    if not log_on:
        # Label = Gitterlinie (wie im Interactive-Fenster): die y-Ticks
        # sitzen auf denselben Hauptlinien des Counts-Leiter-Gitters.
        _step_y = _y_grid_step_grid(max(1.0, float(plot_top)))
        _yticks = []
        _v = 0.0
        while _v <= plot_hi:
            _yticks.append(_v)
            _v += _step_y
        ax.set_yticks(_yticks)
    _spine_col = ("#005522" if MATRIX_OUTPUT
                  else "#3a3a3a" if PLOT_MODE == "dark" else "#cccccc")
    for _sp in ax.spines.values():
        _sp.set_linewidth(0.7)
        _sp.set_color(_spine_col)

    # Legende: Kurve, Amplituden-Balken, Overlay-Eintraege pro Zerfallsreihe
    # (+ Variante), Einzelnuklide und Erwartungslinien. Die Zeilen stehen
    # schon in legend_items fest (also vor dem Figurenbau) -
    # hier werden daraus die matplotlib-Handle-Objekte.
    handles: List[object] = []
    for label_txt, col, kind in legend_items:
        if kind == "patch":
            if Patch is None:
                continue
            handles.append(Patch(facecolor=col, alpha=0.8, label=label_txt))
        elif Line2D is None:
            continue
        elif kind == "line":
            handles.append(Line2D([0], [0], color=col, linewidth=0.8,
                                  label=label_txt))
        elif kind == "dash2":
            handles.append(Line2D([0], [0], color=col, linestyle=(0, (5.0, 3.0)),
                                  label=label_txt))
        else:
            handles.append(Line2D([0], [0], color=col, linestyle="--",
                                  label=label_txt))
    # Die Legende wird nicht ins Diagramm gesetzt (loc="best" hat Peaks und
    # Overlay-Labels ueberdeckt) - sie steht in der Kopfzeile ueber dem Spektrum.

    # Calibration Text
    calib_text = calibration_note or None
    show_calib = bool(calib_text) or (
        bool(calibration_source) and calibration_offset is not None
        and abs(float(calibration_offset)) > 0.0
    )
    if show_calib and not calib_text:
        calib_text = f"Offset Calibration: {calibration_offset:+.2f} keV"
        if calibration_source:
            calib_text += f" (Ref: {calibration_source})"

    # Status-Kaestchen ("fitted" / "unfitted"): sitzt nicht mehr ueber der Kurve
    # im Diagramm, sondern in der Kopfzeile rechts neben dem Titel (siehe
    # _draw_legend_header unten).
    # Warn-/Ghost-Banner wird NICHT mehr ueber dem Spektrum platziert (hat
    # Labels und Peaks ueberlagert): einfacher Text OHNE Rahmen, kleiner,
    # direkt unter der MatchingScore-Zeile und oberhalb der Score-Tabelle
    # (Seiten mit Tabelle) bzw. unterhalb der Achse (Zoom-Seiten ohne
    # Tabelle); dafuer wird der Spektrum-Achsenraum entsprechend gekuerzt.
    warn_lines = str(warning).split("\n") if warning else []
    fs_warn = 6.5
    warn_text_frac = (len(warn_lines) * fs_warn * 1.35) / fig_h_pts0 if warn_lines else 0.0
    warn_extra = (warn_text_frac + 0.014) if warn_lines else 0.0

    if has_table:
        cell_text = table_rows or ([["no peaks"]] * len(table_cols) if table_cols else [])
        # Tablegroesse adaptiv: Schriftgroesse und Zeilenhoehe so waehlen, dass
        # die Tabelle sicher unterhalb des Spektrums Platz findet (kein Ueberlauf).
        fig_h_pts = max(4.0, height / 100.0) * 72.0
        fig_w_pts = max(6.0, width / 100.0) * 72.0
        max_tab_frac = 0.34
        title_pts = 13.0 if table_title else 0.0
        n_all = max(1, len(cell_text)) + 1
        split = n_all > 12
        n_rows = (n_all + 1) // 2 if split else n_all
        fs_tab = 7.0
        if n_rows * fs_tab * 1.5 + title_pts > max_tab_frac * fig_h_pts:
            fs_tab = max(4.2, (max_tab_frac * fig_h_pts - title_pts) / (max(1, n_rows) * 1.5))
        tab_h = min(
            max_tab_frac,
            max(0.075, (n_rows * fs_tab * 1.5 + title_pts) / fig_h_pts),
        )
        # Die Achse behaelt ihre volle Breite: Legende und Status-Kaestchen stehen
        # in der Kopfzeile ueber dem Spektrum, rechts neben dem Titel.
        ax.set_position([0.08, tab_h + 0.115 + warn_extra, 0.84,
                         1.0 - (tab_h + 0.115 + warn_extra) - head_frac])
        _draw_legend_header(fig, ax.get_position(), handles, badge,
                            leg_pts / fig_w_pts0, fs_legend, leg_ncol)

        def _col_fracs(rows_chunk: List[List[str]]) -> List[float]:
            fracs: List[float] = []
            for j, c in enumerate(table_cols):
                vals = [str(c)] + [str(r[j]) if len(r) > j else "" for r in rows_chunk]
                fracs.append(max(6.0, float(max((len(v) for v in vals), default=6))))
            total = sum(fracs) or 1.0
            return [f / total for f in fracs]

        def _fit_fontsize(rows_chunk: List[List[str]], rect_w: float) -> float:
            """Schrift so weit verkleinern, dass die Zellen horizontal passen."""
            fs_try = fs_tab
            for _ in range(8):
                fr = _col_fracs(rows_chunk)
                fits = True
                for j, c in enumerate(table_cols):
                    vals = [str(c)] + [str(r[j]) if len(r) > j else "" for r in rows_chunk]
                    max_chars = max(len(v) for v in vals)
                    avail = rect_w * fig_w_pts * fr[j]
                    if max_chars * 0.55 * fs_try > avail - 5.0:
                        fits = False
                        break
                if fits:
                    break
                fs_try = max(4.2, fs_try * 0.88)
            return fs_try

        def _draw_table(rect: List[float], rows_chunk: List[List[str]],
                        title_text: Optional[str],
                        note: Optional[str] = None) -> None:
            tab_ax = fig.add_axes(rect)
            tab_ax.axis("off")   # verbirgt auch den Achsentitel -> Titel separat setzen
            if not rows_chunk:
                return
            fs_use = _fit_fontsize(rows_chunk, rect[2])
            # Warn-/Ghost-Zeile (einfacher Text, ohne Rahmen) direkt ueber
            # der Tabelle; die MatchingScore-Zeile rueckt darueber.
            title_off = (warn_text_frac + 0.008) if warn_lines else 0.0
            if title_text:
                fs_title = max(5.0, fs_use + 0.5)
                fs_title = min(fs_title, (rect[2] * fig_w_pts) / (0.55 * max(1, len(title_text))))
                fig.text(rect[0], rect[1] + rect[3] + 0.012 + title_off, title_text,
                         fontsize=fs_title, ha="left", va="bottom",
                         color=plot_color("#222222"))
            if note:
                fig.text(0.5, rect[1] + rect[3] + 0.014, str(note),
                         fontsize=fs_warn, color=plot_color("#8a1c1c"), ha="center",
                         va="bottom")
            tab = tab_ax.table(
                cellText=rows_chunk, colLabels=table_cols,
                cellLoc="center", bbox=[0.0, 0.0, 1.0, 1.0],
                colWidths=_col_fracs(rows_chunk),
            )
            tab.auto_set_font_size(False)
            tab.set_fontsize(fs_use)
            if PLOT_MODE == "dark":
                # Tabellenzellen spiegeln: dunkle Zellen, weisse Schrift.
                for (_crow, _ccol), _cell in tab.get_celld().items():
                    _cell.set_facecolor("#262626" if _crow == 0 else "#0d0d0d")
                    _cell.set_text_props(color="#ffffff")
                    _cell.set_edgecolor("#3a3a3a")

        if split:
            half = (len(cell_text) + 1) // 2
            _draw_table([0.03, 0.025, 0.455, tab_h], cell_text[:half], table_title,
                        "\n".join(warn_lines) if warn_lines else None)
            _draw_table([0.515, 0.025, 0.455, tab_h], cell_text[half:],
                        "(Fortsetzung)" if table_title else None)
        else:
            _draw_table([0.06, 0.025, 0.88, tab_h], cell_text, table_title,
                        "\n".join(warn_lines) if warn_lines else None)
        fig.text(0.5, tab_h + 0.062 + warn_extra, xlabel, ha="center", fontsize=8)
        if show_calib:
            fig.text(0.5, 0.004, calib_text, ha="center", va="bottom",
                     fontsize=6.5, color=plot_color("blue"))
    else:
        # Zoom-Seiten ohne Tabelle: ebenfalls die volle Breite. tight_layout holt
        # sich den Kopfplatz fuer Titel und Legende über head_frac, danach erst
        # kommt die Kopfzeilen-Legende dazu.
        fig.tight_layout(
            rect=[0, (0.045 if show_calib else 0.0) + warn_extra, 1, 1.0 - head_frac]
        )
        _draw_legend_header(fig, ax.get_position(), handles, badge,
                            leg_pts / fig_w_pts0, fs_legend, leg_ncol)
        if warn_lines:
            # Zoom-/Tabellelose Seiten: einfacher Text unterhalb der Achse,
            # nicht ueber dem Spektrum.
            fig.text(0.5, 0.022 if show_calib else 0.012, "\n".join(warn_lines),
                     ha="center", va="bottom", fontsize=fs_warn,
                     color=plot_color("#8a1c1c"),
                     zorder=7)
        if show_calib:
            fig.text(0.5, 0.004 if warn_lines else 0.012, calib_text, ha="center",
                     va="bottom", fontsize=7, color=plot_color("blue"))

    # --- V0.17: Auto Detect summary text box above the spectrum --------------
    if auto_summary_lines is not None:
        # Each line is (text, colour_hex). The box sits at the top of the figure,
        # left-aligned, compact. Colour matches the frame colour of the peaks.
        # V0.19: this block is drawn on every Auto Detect page - the CAUTION note is
        # not part of the verdict, it is part of the mode, so it stays when the
        # verdict has nothing to show.
        n_lines = len(auto_summary_lines)
        # Reserve a little headroom: push the plot title down when summary is present
        line_spacing = 0.022
        summary_extra = line_spacing * max(n_lines, 4) + 0.010
        fig.subplots_adjust(top=1.0 - head_frac - summary_extra)
        # CAUTION block: left of the page centre (25 % of the width), orange, no frame
        _caution_x = 0.25
        # The summary boxes move by the same amount: they used to start at 60 %.
        _summary_x = _caution_x + 0.10
        _caution_text = ("CAUTION: AUTO-DETECT MODE\n"
                         "HAS ITS LIMITATIONS &\n"
                         "DEPENDS HIGHLY ON GOOD\n"
                         "SPECTROMETER CALIBRATION AND SNR")
        fig.text(_caution_x, 0.99, _caution_text,
                 ha="center", va="top", fontsize=7.0,
                 color="#e67e00", zorder=8, fontweight="bold")
        # Summary lines: same x for every line (flush left alignment)
        for i, (txt, colour) in enumerate(auto_summary_lines):
            fig.text(_summary_x, 0.99 - line_spacing * i, txt,
                     ha="left", va="top", fontsize=7.5,
                     color=plot_color(colour), zorder=8,
                     bbox=dict(boxstyle="round,pad=0.10",
                               facecolor=plot_color("white"),
                               edgecolor=plot_color(colour),
                               alpha=0.90, linewidth=0.8))

    try:
        if pdf_pages is not None:
            pdf_pages.savefig(fig)
        else:
            fig.savefig(path)
        plt.close(fig)
        return True
    except Exception as exc:
        print(f"Matplotlib plot could not be written: {exc}", file=sys.stderr)
        plt.close(fig)
        return False


def write_roi_csv(path: str, annotations: List[Dict[str, object]], x_unit: str) -> None:
    def fmt(v: Optional[float]) -> str:
        if v is None:
            return ""
        try:
            return f"{float(v):.10g}"
        except Exception:
            return str(v)

    def fmt_percent(v: Optional[float]) -> str:
        if v is None:
            return ""
        try:
            return f"{float(v):.6f}"
        except Exception:
            return str(v)

    try:
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([
                "label", "detected", "local_max", "x", "delta", "peak_y",
                "fwhm", "fwhm_units", "fwhm_percent", "fwhm_left", "fwhm_right",
                "roi_lo", "roi_hi", "roi_width", "roi_counts",
                "integration_method", "rel_amp", "roi_basis",
            ])
            for a in annotations:
                if a.get("foreign"):
                    continue  # "NA - keV"-Markierung, kein ROI-Eintrag
                if a.get("calib_only"):
                    continue  # Nur-Achsenanker (Rolle 'anchor'): keine ROI-Auswertung
                detected = bool(a.get("detected"))
                w.writerow([
                    str(a.get("label", "")),
                    detected,
                    bool(a.get("local_max")),
                    fmt(a.get("x")),
                    fmt(annotation_delta_keV(a)) if detected else "",
                    fmt(a.get("y")),
                    fmt(a.get("fwhm")),
                    x_unit,
                    fmt_percent(a.get("fwhm_percent")),
                    fmt(a.get("fwhm_left")),
                    fmt(a.get("fwhm_right")),
                    fmt(a.get("roi_lo")),
                    fmt(a.get("roi_hi")),
                    fmt(a.get("roi_width")),
                    format_counts(a.get("roi_counts")) or "",
                    str(a.get("integration_method", "")),
                    (f"{float(a['rel_amp']):.4f}" if a.get("rel_amp") is not None else ""),
                    str(a.get("roi_basis", "")),
                ])
    except Exception as exc:
        fail(f"Could not write {path}: {exc}")


def open_path(path: str) -> None:
    if not os.path.exists(path):
        print(f"Skip open, file not present: {path}")
        return
    try:
        if sys.platform.startswith("darwin"):
            subprocess.Popen(["open", path])
        elif sys.platform.startswith("win"):
            os.startfile(path)
        else:
            subprocess.Popen(["xdg-open", path])
        print(f"Opening: {path}")
    except Exception as exc:
        print(f"Could not open the file: {exc}")


def _ask_yes_no(prompt: str) -> bool:
    while True:
        try:
            answer = input(prompt).strip().lower()
        except EOFError:
            fail("Aborted: no answer received.")
        if answer in {"j", "ja", "yes", "y", "1", "true"}:
            return True
        if answer in {"n", "nein", "no", "0", "false"}:
            return False
        print("Please answer with Y or N.")


def _ask(prompt: str, parse=None, default=None, bad: str = "Invalid input."):
    """Generische Eingabeschleife: EOF/none -> default, sonst parse(value) bis gültig."""
    while True:
        try:
            val = input(prompt)
        except EOFError:
            return default
        s = val.strip()
        if not s or s.lower() in NONE_TERMS:
            return default
        if parse is None:
            return s
        r = parse(s)
        if r is not None:
            return r
        print(bad)


def ask_chain_variant(chain_key: str) -> str:
    """Fragt die Variante einer Zerfallsreihe ab, wenn es mehrere gibt."""
    variants = chain_variants(chain_key)
    if not variants:
        return ""
    if len(variants) == 1 or not sys.stdin.isatty():
        return variants[0]
    labels = ", ".join(f"{v} = {CHAIN_VARIANT_LABELS.get(v, v)}" for v in variants)
    return _ask(
        f"Variant for {nuclide_label(chain_key)}: {labels} (default: {variants[0]}): ",
        parse=lambda s: known_chain_variant(chain_key, s),
        default=variants[0],
        bad=f"Unknown variant. Available: {labels}",
    ) or variants[0]


def ask_decay_chain(
    args: argparse.Namespace, do_annotation: bool
) -> List[Tuple[str, str]]:
    """Fragt Zerfallsreihe(n) + Variante ab. Rückgabe: [(chain_key, variant_key), ...]."""
    if args.chain:
        specs: List[Tuple[str, str]] = []
        for raw in args.chain:
            ck, cv, ok = parse_chain_spec(raw)
            if ck is None:
                if normalize_chain(raw) not in NONE_TERMS:
                    print(f"Unknown decay chain: {raw}")
                    print("See the known chains with: --list-nuclides")
                continue
            if not ok:
                variants = chain_variants(ck)
                labels = ", ".join(
                    f"{v} = {CHAIN_VARIANT_LABELS.get(v, v)}" for v in variants
                )
                print(f"Unknown variant for {raw}. Available: {labels}")
                cv = ask_chain_variant(ck) if sys.stdin.isatty() else (
                    variants[0] if variants else ""
                )
            if not cv:
                cv = ask_chain_variant(ck)
            if cv and (ck, cv) not in specs:
                specs.append((ck, cv))
        return specs
    if not do_annotation or not sys.stdin.isatty():
        return []
    if not _ask_yes_no("Mark a decay chain as overlay? [Y/N] "):
        return []
    known = ", ".join(sorted(manual_chain_keys()))
    specs = []
    while True:
        try:
            val = input(
                f"Which decay chain? (available: {known}, or none; "
                "several separated by comma, variant optional e.g. U238:chem-sptd): "
            )
        except EOFError:
            break
        parts = [p for p in re.split(r"[,;+]", val) if p.strip()] or [val]
        unknown: List[str] = []
        for p in parts:
            if normalize_chain(p) in NONE_TERMS:
                return specs
            ck, cv, ok = parse_chain_spec(p)
            if ck is None:
                unknown.append(p.strip())
                continue
            if not ok or not cv:
                cv = ask_chain_variant(ck)
            if cv and (ck, cv) not in specs:
                specs.append((ck, cv))
        if unknown:
            print(f"Unknown decay chain(s): {', '.join(unknown)}. Available: {known}")
        if specs:
            try:
                again = input("Add another decay chain? [Y/N] ")
            except EOFError:
                break
            if again.strip().lower() not in {"j", "ja", "yes", "y", "1", "true"}:
                break
    return specs


def ask_nuclide(
    args: argparse.Namespace,
    do_annotation: bool,
    chain_specs: Optional[List[Tuple[str, str]]] = None,
) -> str:
    if args.nuclide:
        return str(args.nuclide)
    if not do_annotation or not sys.stdin.isatty():
        return "none"
    hint = ""
    if chain_specs:
        members: List[str] = []
        for ck, cv in chain_specs:
            for n, _e, _a in chain_lines(ck, cv):
                if str(n) not in members:
                    members.append(str(n))
        if members:
            hint = (
                "Nuclides of the chosen chain: " + ", ".join(members)
                + ". Single nuclides are only marked when a chain is chosen "
                "(no ROI, no calibration anchor). "
            )
    known = ", ".join(sorted(NUCLIDES.keys(), key=str.lower)[:8])
    return _ask(
        f"Which radionuclide? ({hint}several separated by commas, e.g. {known}, Cs137, none): ",
        default="none",
    ) or "none"


# ---------------------------------------------------------------------------
# Uebersichts-Sheet: alle Linien der Zerfallsreihen + Referenznuklide
# ---------------------------------------------------------------------------

def _foreign_candidate_hints(
    center: float, fwhm_p: float,
    cand_db: List[Tuple[float, str, str]],
    peaks: List[Tuple[float, float]],
    max_candidates: int = 6,
    max_chain_bonus: int = 3,
    max_per_nuclide: int = 2,
) -> Tuple[List[Tuple[float, float, str, str, int, List[float]]],
           List[Tuple[float, float, str, str, int, List[float]]]]:
    """Vorschlaege fuer einen fremden Peak: Energienaehe und Ketten-Beleg.

    Erster Block - die naechsten Kandidaten, wie es die NA-Liste schon immer
    gemacht hat. Zweiter Block - Kandidaten, die man sonst nie sieht, weil
    ihre Linie ein Stueck weiter liegt, die aber im Spektrum mehrere Linien
    auf Peaks haben: eine Nuclid, deren 77-, 242- und 352-keV-Linien allesamt
    besetzt sind, erklaert einen Restpeak bei 284 keV besser als ein
    Zufallstreffer 0,5 keV weiter (Pb214 in einem Th232-Granitspektrum).
    Beide Bloecke zusammen beantworten die Frage, ob man jeden Kandidaten
    von Hand nachschauen muss - die Zustaetze sagen es."""
    tol = max(2.5, 0.75 * float(fwhm_p or 0.0))
    window = max(3.0, 1.2 * tol)
    bonus_window = max(6.0, 2.0 * tol)
    # Ketten-Eintrag und Referenz-Eintrag beschreiben oft dieselbe Linie
    # (Pb214 295.22 in der U238-Kette, 295.2 in der Referenzliste). Der
    # Ketten-Eintrag sagt mehr aus, also gewinnt er.
    dedup: Dict[Tuple[str, int], Tuple[float, str, str]] = {}
    for ce, n, src in cand_db:
        key = (str(n).upper(), int(round(float(ce))))
        cur = dedup.get(key)
        if cur is None or (cur[2] == "Referenznuklid" and str(src) != "Referenznuklid"):
            dedup[key] = (float(ce), str(n), str(src))
    cand_db = list(dedup.values())
    lines_of: Dict[str, List[float]] = {}
    for ce, n, _src in cand_db:
        lines_of.setdefault(str(n).upper(), []).append(float(ce))

    def hits(n_up: str, own_e: float) -> Tuple[int, List[float]]:
        found: Dict[int, float] = {}
        for other_e in lines_of.get(n_up, []):
            if abs(other_e - own_e) < 0.05 or int(round(other_e)) in found:
                continue  # dieselbe Linie aus einem anderen Datensatz
            for px, pf in peaks:
                if abs(px - other_e) <= max(3.0, 0.75 * float(pf or 0.0)):
                    found[int(round(other_e))] = other_e
                    break
        return len(found), [found[k] for k in sorted(found)][:4]

    scored: List[Tuple[float, Tuple[float, float, str, str, int, List[float]]]] = []
    for ce, n, src in cand_db:
        diff = abs(float(center) - float(ce))
        if diff > bonus_window:
            continue
        sup, matched = hits(str(n).upper(), float(ce))
        scored.append((diff, (diff, float(ce), str(n), str(src), sup, matched)))
    scored.sort(key=lambda s: s[0])

    def pick(items, limit: int) -> List[Tuple[float, float, str, str, int, List[float]]]:
        out: List[Tuple[float, float, str, str, int, List[float]]] = []
        used_nuclide: Dict[str, int] = {}
        used_line: set = set()
        for _diff, item in items:
            n_up = str(item[2]).upper()
            line_key = (n_up, int(round(float(item[1]))))
            if line_key in used_line:
                continue
            if used_nuclide.get(n_up, 0) >= int(max_per_nuclide):
                continue
            used_line.add(line_key)
            used_nuclide[n_up] = used_nuclide.get(n_up, 0) + 1
            out.append(item)
            if len(out) >= int(limit):
                break
        return out

    primary = pick([s for s in scored if s[0] <= window], max_candidates)
    taken = {id(i) for i in primary}
    # Ketten-Beleg zaehlt auch dann, wenn die Linie weiter weg liegt als die
    # übliche Toleranz oder wenn die sechs naechsten Kandidaten schon voll sind
    # Ketten-Beleg zaehlt auch dann, wenn die Linie weiter weg liegt als die
    # übliche Toleranz oder wenn die sechs naechsten Kandidaten schon voll
    # sind: dann aber nach Zahl der Linien, nicht nach Energiedifferenz
    bonus_items = [s for s in scored if s[1][4] >= 2 and id(s[1]) not in taken]
    bonus_items.sort(key=lambda s: (-s[1][4], s[0]))
    bonus = pick(bonus_items, max_chain_bonus)
    return primary, bonus


def _format_foreign_candidate(
    item: Tuple[float, float, str, str, int, List[float]], bonus: bool = False
) -> str:
    """Eine 'Vorschlag'-Zeile, inklusive des Hinweises, wie viel der Nuclid
    sonst noch im Spektrum steht (der eigentliche Beleg)."""
    diff, ce, n, src, sup, matched = item
    tail = ""
    if sup:
        tail = (", " + (f"{sup} more lines of the same nuclide hit peaks: "
                        if sup > 1 else "one more line of the same nuclide hits a peak: ")
                + " / ".join(f"{float(e):.1f}" for e in matched) + " keV")
    tag = "suggestion (several lines in the spectrum)" if bonus else "suggestion"
    return f"      {tag}: {n} {ce:.1f} keV [{src}] (difference {diff:.1f} keV{tail})"


def _format_foreign_verdict(
    items: Sequence[Tuple[float, float, str, str, int, List[float]]]
) -> str:
    """Eine Zeile Antwort: welche Nuclid erklaert den Peak, wenn man sich
    nicht auf eine einzelne Energiedifferenz verlassen will."""
    best: Optional[Tuple[int, float, Tuple[float, float, str, str, int, List[float]]]] = None
    for it in items:
        sup = int(it[4])
        if sup < 2:
            continue
        key = (-sup, float(it[0]))
        if best is None or key < (-best[0], best[1]):
            best = (sup, float(it[0]), it)
    if best is None:
        return ""
    sup, diff, it = best
    return (f"      several lines speak for: {it[2]} [{it[3]}] - "
            f"{sup + 1} lines of this nuclide lie on peaks, "
            f"the next one of them {diff:.1f} keV beside the peak")


def _foreign_best_suggestion_name(fp: Dict[str, object]) -> str:
    """Der Nuclid-Name fuer das Plot-Label 'NA - <E> keV (Nuclid)'.

    Bevorzugt wird der Kandidat, den auch die 'mehrere Linien'-Verdiktwaahl
    wuerde (Beleg >= 2, hoechster Beleg zuerst, Gleichstand nach kleinerer
    Energiedifferenz). Gibt es keinen, ist der Kandidat mit der geringsten
    Energiedifferenz die Antwort. Leer, wenn es gar keinen Kandidaten gibt -
    dann bleibt das Label einfach 'NA - <E> keV'."""
    items = list(fp["cands"]) + list(fp.get("cands_bonus", []))
    best: Optional[Tuple[int, float, str]] = None
    for it in items:
        sup = int(it[4])
        if sup < 2:
            continue
        key = (-sup, float(it[0]))
        if best is None or key < (-best[0], best[1]):
            best = (sup, float(it[0]), str(it[2]))
    if best is not None:
        return best[2]
    if fp["cands"]:
        return str(fp["cands"][0][2])
    return ""


def _foreign_label_text(na_id: str, x_cal: float, fp: Dict[str, object]) -> str:
    """Plot-Label eines fremden Peaks: 'NA1 - 83 keV' oder, wenn es einen
    Vorschlag gibt, 'NA1 - 83 keV (Pb212)'."""
    lbl = f"{na_id} - {x_cal:.0f} keV"
    sug = _foreign_best_suggestion_name(fp)
    if sug:
        lbl += f" ({sug})"
    return lbl


def build_lines_overview_sections(
    foreign_peaks: Optional[List[Dict[str, object]]] = None,
) -> List[Tuple[str, List[Tuple[str, str]]]]:
    # Liefert (Titel, [(Zeile, NA-Markierung), ...]). NA-Markierung ist "" oder
    # z. B. "NA1 (+0.4 keV)" - Kandidaten-Vorschlaege fuer fremde Peaks.
    fp_list = foreign_peaks or []
    cand_marks: Dict[Tuple[str, int], List[str]] = {}
    solo_marks: Dict[str, List[str]] = {}
    for fp in fp_list:
        na = str(fp.get("na_id") or "NA")
        for chain_key in ("cands", "cands_bonus"):
            for d, ce, n, src, *_rest in fp.get(chain_key, []):
                n_up = str(n).upper()
                key = (n_up, int(round(float(ce) * 10)))
                cand_marks.setdefault(key, []).append(f"{na} ({float(d):+.1f} keV)")
                solo_marks.setdefault(n_up, []).append(
                    f"{na}@{float(ce):.1f} ({float(d):+.1f} keV)"
                )
    sections: List[Tuple[str, List[Tuple[str, str]]]] = []
    for ck in sorted(manual_chain_keys()):
        for cv in chain_variants(ck):
            label = (
                f"{nuclide_label(ck)} ({CHAIN_DISPLAY_NAMES_EN.get(ck, ck)}) "
                f"[{CHAIN_VARIANT_LABELS_EN.get(cv, cv)}]"
            )
            rows: List[Tuple[str, str]] = []
            for n, e, a in chain_lines(ck, cv):
                key = (str(n).upper(), int(round(float(e) * 10)))
                marks = list(dict.fromkeys(cand_marks.get(key, [])))
                rows.append((
                    f"{str(n):8s} {float(e):8.1f} keV   relAmp {float(a):.3f}",
                    " / ".join(marks),
                ))
            sections.append((label, rows))
    solo_rows: List[Tuple[str, str]] = []
    for key in sorted(NUCLIDES.keys(), key=str.lower):
        if key in CHAIN_MEMBER_KEYS or key in DECAY_CHAINS:
            continue
        txt = f"{nuclide_label(key):8s} " + ", ".join(f"{float(e):.1f}" for e in NUCLIDES[key])
        solo_rows.append((txt, " / ".join(dict.fromkeys(solo_marks.get(key.upper(), [])))))
    if solo_rows:
        sections.append(("Reference nuclides (single-nuclide query)", solo_rows))
    # Kettenmitglieder (Pb214, Bi214, Tl208 ...) fehlten in dieser Liste - wer
    # einen Fremdpiek einzeln nachfragen will, sucht sie genau dort
    chain_solo_rows: List[Tuple[str, str]] = []
    for key in sorted(NUCLIDES.keys(), key=str.lower):
        if key not in CHAIN_MEMBER_KEYS and key not in DECAY_CHAINS:
            continue
        txt = f"{nuclide_label(key):8s} " + ", ".join(f"{float(e):.1f}" for e in NUCLIDES[key])
        chain_solo_rows.append(
            (txt, " / ".join(dict.fromkeys(solo_marks.get(key.upper(), []))))
        )
    if chain_solo_rows:
        sections.append(
            ("Reference nuclides that are decay-chain members", chain_solo_rows)
        )
    return sections


_MARK_LINE_WEIGHT = 1.45      # Zeile mit umrandetem NA-Kandidaten


def _overview_unit_weight(unit: List[Tuple[str, str, str]]) -> float:
    """Zeilenabstand in Einheiten 'eine Normalzeile'.

    Die umrandeten Kandidaten-Zeilen ('m') brauchen mehr Platz als eine
    Textzeile: ihr Kasten ist hoeher als die Schrift. Rechnet man sie als
    1,45 Zeilen, beruehrt der Kasten die Nachbarzeile nicht mehr."""
    return sum(_MARK_LINE_WEIGHT if kind == "m" else 1.0 for kind, _t, _m in unit)


def _overview_rows(
    txt: str, mark: str, chars_col: int,
) -> List[Tuple[str, str, str]]:
    """Eine Tabellenzeile, bei Bedarf ueber mehrere Zeilen der Spalte gebrochen.

    Laengere Nuklide (lange Linienlisten) liefen bisher in die Nachbar-Spalte
    hinein. Jetzt bricht die Zeile innerhalb ihrer eigenen Spalte, die
    Fortsetzung rueckt unter die Energien. Ein Kandidaten-Hinweis bekommt eine
    eigene Zeile, wenn er nicht mehr angehaengt werden kann."""
    indent = " " * 10
    mark = str(mark or "")
    if mark and len(mark) > chars_col - 14:
        mark = mark.split(" / ")[0]          # Platz: nur ersten Kandidaten zeigen
    if not mark:
        lines = textwrap.wrap(txt, width=chars_col, subsequent_indent=indent)
        return [("r", ln, "") for ln in (lines or [txt[:chars_col]])]
    if len(txt) + len(mark) + 4 <= chars_col:
        return [("m", txt, mark)]
    lines = textwrap.wrap(txt, width=chars_col, subsequent_indent=indent) \
        or [txt[:chars_col]]
    out: List[Tuple[str, str, str]] = [("r", ln, "") for ln in lines[:-1]]
    last = lines[-1]
    if len(last) + len(mark) + 4 <= chars_col:
        out.append(("m", last, mark))
    else:
        out.append(("r", last, ""))
        out.append(("m", indent, mark))
    return out


def _overview_blocks(
    sections: List[Tuple[str, List[Tuple[str, str]]]],
    chars_col: int, chars_head: int,
) -> List[List[List[Tuple[str, str, str]]]]:
    """Abschnitte als Gruppen von Zeilen: Titel, dann pro Tabellenzeile eine
    Gruppe (eine Gruppe kann wegen des Umbruchs mehrere Zeilen haben)."""
    blocks: List[List[List[Tuple[str, str, str]]]] = []
    for title, rows in sections:
        units: List[List[Tuple[str, str, str]]] = [
            [("h", t, "")] for t in textwrap.wrap(title, width=chars_head)
        ]
        for txt, mark in rows:
            units.append(_overview_rows(txt, mark, chars_col))
        blocks.append(units)
    return blocks


def _overview_split_blocks(
    blocks: List[List[List[Tuple[str, str, str]]]], cap: int, chars_head: int,
) -> List[List[Tuple[str, str, str]]]:
    """Abschnitte, die nicht in eine Spalte passen, in Stuecke teilen.

    Ohne diese Aufteilung stand die ganze Liste der Referenznuklide in einer
    Spalte (fast 160 Zeilen); der Zeilenabstand wurde so weit zusammengeschoben,
    dass sich die Eintraege ueberdeckten. Geteilt wird nur zwischen vollständigen
    Tabellenzeilen, und jeder Fortsetzungsteil erhaelt den Abschnittstitel erneut
    ('... (cont.)'), damit klar ist, wo es weitergeht."""
    pieces: List[List[Tuple[str, str, str]]] = []
    for units in blocks:
        if not units:
            continue
        head = units[0]
        body = units[1:]
        hdr_n = _overview_unit_weight(head)
        if not body or hdr_n + sum(_overview_unit_weight(u) for u in body) + 1 <= cap:
            pieces.append([l for u in units for l in u] + [("b", "", "")])
            continue
        cont = [
            ("h", t, "") for t in textwrap.wrap(
                f"{head[0][1] if head and head[0][0] == 'h' else 'continued'} (cont.)",
                width=chars_head)
        ]
        cur: List[Tuple[str, str, str]] = []
        cur_w = 0.0
        first = True
        for unit in body:
            room = cap - (hdr_n if first else _overview_unit_weight(cont))
            uw = _overview_unit_weight(unit)
            if cur and cur_w + uw > room:
                pieces.append((head if first else cont) + cur)
                cur, cur_w = [], 0.0
                first = False
            cur.extend(unit)
            cur_w += uw
        if cur:
            pieces.append((head if first else cont) + cur + [("b", "", "")])
    return pieces


def _overview_pages(
    pieces: List[List[Tuple[str, str, str]]], n_cols: int, cap: int,
) -> List[List[List[Tuple[str, str, str]]]]:
    """Stuecke greedig in Spalten, Spalten in Seiten; keine Spalte ueber cap."""
    pages: List[List[List[Tuple[str, str, str]]]] = []
    cols: List[List[Tuple[str, str, str]]] = [[] for _ in range(n_cols)]
    ci, used = 0, 0.0
    for piece in pieces:
        pw = _overview_unit_weight(piece)
        if used and used + pw > cap:
            ci += 1
            used = 0.0
            if ci >= n_cols:
                pages.append(cols)
                cols = [[] for _ in range(n_cols)]
                ci = 0
        cols[ci].extend(piece)
        used += pw
    if any(cols):
        pages.append(cols)
    return pages


def save_lines_overview(path: str, fmt: str, width: int, height: int,
                        pdf_pages: Optional[object] = None,
                        foreign_peaks: Optional[List[Dict[str, object]]] = None) -> bool:
    # Zusaetzliche Plot-Seite(n): alle gaengigen Gamma-Linien, nach Reihen
    # gruppiert, mit Energien und relativen Amplituden (monospace-Tafel).
    # Kandidaten fuer fremde Peaks (NA1, NA2, ...) sind umrandet markiert.
    # Bei PNG/PDF wird bei Bedarf auf mehrere Seiten aufgeteilt.
    sections = build_lines_overview_sections(foreign_peaks)
    n_cols = 2        # zwei Spalten: die NA-Kaesten haben dort Platz
    if fmt in ("png", "pdf") and HAS_MATPLOTLIB:
        try:
            fig_w = max(6.0, width / 100.0)
            fig_h = max(4.0, height / 100.0)
            pt_w, pt_h = fig_w * 72.0, fig_h * 72.0
            body_fs, head_fs = 7.5, 8.5
            # Zeichen pro Spalte (monospace: ~0.6 * Schriftgroesse pt pro Zeichen).
            chars_col = max(30, int((pt_w / n_cols - 14.0) / (0.6 * body_fs)))
            chars_head = max(22, int((pt_w / n_cols - 14.0) / (0.6 * head_fs)))
            line_pt = body_fs * 1.55
            # Fuellhoehe: die Tafel beginnt unterhalb des Seitenzeichens (siehe
            # PDF_LOGO_FRACTION in gui/hard_subtract_gui.py) und laeuft genauso
            # weit nach unten wie vorher - die Kapazität bleibt also gleich.
            max_lines_col = max(12, int((0.845 * pt_h) / line_pt))
            # Abschnitte zu Blocks, uebergroesse Blocks teilen, dann verteilen:
            # jede Spalte bleibt innerhalb der Seite und der Zeilenabstand bleibt
            # konstant (frueher: 160 Zeilen in einer Spalte -> Ueberlappung).
            blocks = _overview_blocks(sections, chars_col, chars_head)
            pages = _overview_pages(
                _overview_split_blocks(blocks, max_lines_col, chars_head),
                n_cols, max_lines_col)
            total = max(1, len(pages))
            written = 0
            for pi, page_cols in enumerate(pages, start=1):
                fig = matplotlib.figure.Figure(figsize=(fig_w, fig_h), dpi=100)
                ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
                ax.axis("off")
                head = "Gamma line overview: decay chains and reference nuclides"
                if total > 1:
                    head += f"  (page {pi}/{total})"
                ax.text(0.5, 0.975, head, ha="center", va="top",
                        fontsize=12, fontweight="bold", color=plot_color("#111111"))
                sub = ("Literature energies (keV); relAmp normalized to the strongest "
                       "line of each chain")
                if foreign_peaks:
                    sub += ("; boxed candidates: foreign-peak candidates "
                            "(NA index, offset in keV)")
                if total > 1 and pi < total:
                    sub += "   -   the list continues on the next page"
                ax.text(0.5, 0.947, sub, ha="center", va="top",
                        fontsize=8, color=plot_color("#555555"))
                # Fester Zeilenabstand (Punkte -> Achsenanteil): gleichbleibend
                # und gross genug fuer die umrandeten Kandidaten-Zeilen.
                line_h = line_pt / pt_h
                for ci2, chunk in enumerate(page_cols):
                    x = 0.015 + ci2 * (1.0 / n_cols)
                    # Start unterhalb des Seitenzeichens (SNE-Siegel, oben links):
                    # 0.880 laesst rund 5 pt Luft zwischen Siegel und der ersten
                    # Zeile; die Tafel laeuft bis 0.035 von unten, wie zuvor.
                    y = 0.880
                    for kind, txt, mark in chunk:
                        if kind == "h":
                            ax.text(x, y, txt, fontsize=head_fs, fontweight="bold",
                                    family="monospace", color=plot_color("#1a4a8a"),
                                    va="top")
                        elif kind == "r":
                            ax.text(x, y, txt, fontsize=body_fs,
                                    family="monospace", va="top",
                                    color=plot_color("#111111"))
                        elif kind == "m":
                            ax.text(x, y, f"{txt}  << {mark}", fontsize=body_fs,
                                    family="monospace", va="top",
                                    color=plot_color("#8a4b00"),
                                    bbox=dict(boxstyle="round,pad=0.14",
                                              facecolor=plot_color("#fff7e6"),
                                              edgecolor=plot_color("#d97706"),
                                              linewidth=0.9))
                        y -= line_h * (_MARK_LINE_WEIGHT if kind == "m" else 1.0)
                if fmt == "pdf" and pdf_pages is not None:
                    pdf_pages.savefig(fig)
                elif total == 1:
                    fig.savefig(path)
                else:
                    stem, ext = os.path.splitext(path)
                    out = f"{stem}_{pi}{ext}"
                    fig.savefig(out)
                    print(f"Overview sheet page {pi}/{total}: {out}")
                matplotlib.pyplot.close(fig)
                written += 1
            return written
        except Exception as exc:
            print(f"Overview sheet (PNG/PDF) failed: {exc}")
            return False
    # --- ohne matplotlib: SVG-Tafel, gleiche Aufteilung (mehrere Dateien) ----
    svg_fs, svg_head_fs, svg_line = 10.0, 11.0, 14.0
    chars_col = max(30, int((width / n_cols - 18.0) / (0.6 * svg_fs)))
    chars_head = max(22, int((width / n_cols - 18.0) / (0.6 * svg_head_fs)))
    max_lines_col = max(10, int((height - 92.0) / svg_line))
    blocks = _overview_blocks(sections, chars_col, chars_head)
    pages = _overview_pages(
        _overview_split_blocks(blocks, max_lines_col, chars_head),
        n_cols, max_lines_col)
    total = max(1, len(pages))
    stem, ext = os.path.splitext(path)
    written = 0
    try:
        for pi, page_cols in enumerate(pages, start=1):
            head = "Gamma line overview: decay chains and reference nuclides"
            if total > 1:
                head += f"  (page {pi}/{total})"
            parts = [
                f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
                f'viewBox="0 0 {width} {height}">',
                f'<rect width="{width}" height="{height}" fill="white"/>',
                f'<text x="{width / 2:.0f}" y="28" text-anchor="middle" font-family="monospace" '
                f'font-size="15" font-weight="bold">{svg_escape(head)}</text>',
                f'<text x="{width / 2:.0f}" y="46" text-anchor="middle" font-family="monospace" '
                f'font-size="10" fill="#555555">Literature energies (keV); relAmp normalized to the strongest line of each chain</text>',
            ]
            top = 64.0
            for ci, chunk in enumerate(page_cols):
                x = 18.0 + ci * (width / n_cols)
                y = top
                for kind, txt, mark in chunk:
                    line = txt + (f"  << {mark}" if mark else "")
                    if kind == "h":
                        parts.append(
                            f'<text x="{x:.0f}" y="{y:.0f}" font-family="monospace" '
                            f'font-size="{svg_head_fs:g}" font-weight="bold" fill="#1a4a8a">'
                            f'{svg_escape(line)}</text>'
                        )
                    elif kind == "r":
                        parts.append(
                            f'<text x="{x:.0f}" y="{y:.0f}" font-family="monospace" '
                            f'font-size="{svg_fs:g}">{svg_escape(line)}</text>'
                        )
                    elif kind == "m":
                        parts.append(
                            f'<text x="{x:.0f}" y="{y:.0f}" font-family="monospace" '
                            f'font-size="{svg_fs:g}" fill="#8a4b00">{svg_escape(line)}</text>'
                        )
                    y += svg_line * (_MARK_LINE_WEIGHT if kind == "m" else 1.0)
            parts.append("</svg>")
            out = path if total == 1 else f"{stem}_{pi}{ext}"
            with open(out, "w", encoding="utf-8") as fh:
                fh.write("\n".join(parts))
            if total > 1:
                print(f"Overview sheet page {pi}/{total}: {out}")
            written += 1
        return written
    except Exception as exc:
        print(f"Overview sheet (SVG) failed: {exc}")
        return bool(written)


# ---------------------------------------------------------------------------
# Plot-Energiebereiche
# ---------------------------------------------------------------------------

def parse_range_spec(text: str) -> Optional[Tuple[float, float]]:
    """Parse '30-700', '30:700', '30..700', '30 bis 700' oder '30 700' -> (lo, hi)."""
    s = str(text or "").strip()
    if not s or s.lower() in NONE_TERMS:
        return None
    m = re.match(r"^(\d+(?:[.,]\d+)?)\s*(?:-|:|\.\.|\bbis\b)\s*(\d+(?:[.,]\d+)?)$", s, re.I)
    if m:
        lo, hi = parse_float(m.group(1)), parse_float(m.group(2))
    else:
        parts = re.split(r"[ ,;]+", s)
        if len(parts) != 2:
            return None
        lo, hi = parse_float(parts[0]), parse_float(parts[1])
    if lo is None or hi is None or hi <= lo or lo < 0:
        return None
    return (lo, hi)


def ask_plot_ranges(args: argparse.Namespace) -> List[Tuple[float, float]]:
    """Fragt nach Plot-Energiebereichen; mehrere Bereiche möglich.

    Die Bereiche sind reine Plot-Ausschnitte -- Peak-Suche, ROI und
    Kalibrierung bleiben auf dem vollen Spektrum.
    """
    if args.plot_range:
        ranges: List[Tuple[float, float]] = []
        for raw in args.plot_range:
            r = parse_range_spec(raw)
            if r is None:
                print(f"Invalid plot range: {raw} (expected for example 30-700)")
            elif r not in ranges:
                ranges.append(r)
        return ranges
    if args.no_plot or args.no_range_prompt or not sys.stdin.isatty():
        # Standard-Zooms: drei Ansichten 0-1000 / 1000-2000 / 2000-3000 keV.
        return [(0.0, 1000.0), (1000.0, 2000.0), (2000.0, 3000.0)]
    if not _ask_yes_no(
        "Create extra plots only for certain energy ranges? [Y/N] "
        "(default without an answer: 0-1000, 1000-2000, 2000-3000 keV) "
    ):
        return [(0.0, 1000.0), (1000.0, 2000.0), (2000.0, 3000.0)]
    ranges = []
    while True:
        r = _ask(
            "Enter energy range (e.g. 30-700, or none): ",
            parse=parse_range_spec,
            bad="Please enter the format 'lo-hi', e.g. 30-700.",
        )
        if r is None:
            break
        ranges.append(r)
        try:
            again = input("Add another range as its own plot? [Y/N] ")
        except EOFError:
            break
        if again.strip().lower() not in {"j", "ja", "yes", "y", "1", "true"}:
            break
    # Keine eigenen Bereiche gewaehlt -> Standard-Zooms.
    return ranges or [(0.0, 1000.0), (1000.0, 2000.0), (2000.0, 3000.0)]


def _filter_series_to_range(
    energies: List[float],
    nets: List[float],
    annotations: List[Dict[str, object]],
    lo: float,
    hi: float,
) -> Optional[Tuple[List[float], List[float], List[Dict[str, object]]]]:
    """Schneidet Spektrum und Annotationen auf [lo, hi] zurecht (Kopien)."""
    keep = [i for i, e in enumerate(energies) if lo <= e <= hi]
    if len(keep) < 2:
        return None
    fe = [energies[i] for i in keep]
    fn = [nets[i] for i in keep]
    fa = [a for a in annotations if a.get("x") is not None and lo <= float(a["x"]) <= hi]
    return fe, fn, fa
# ---------------------------------------------------------------------------
# Auto Detect: first the peak inventory, then the chains, then the nuclides
# ---------------------------------------------------------------------------
#
# Auto Detect (command line: --auto-suggest, window: 'Auto Detect') works in
# three fixed steps and does nothing else:
#
#   1) peak inventory : every local maximum that the smoothed net spectrum
#      shows, numbered NA1, NA2, NA3 ... in energy order. The census runs on the
#      NET counts smoothed with AUTO_DETECT_SMOOTH bins (the "Smooth 30" of the
#      window), independent of the smoothing the plot uses. Every NA peak is
#      marked in the spectrum plot ('NA1 - 82 keV'), same mark the foreign-peak
#      report uses.
#   2) decay chains   : every NA peak against the line pattern of every chain
#      variant - peak by peak, with a score. A peak that reaches the score line
#      belongs to that chain, a peak that does not is reported as
#      'no chain match found'. A series is a fingerprint - its lines come in a
#      fixed order and with fixed strengths - so this cross-check always comes
#      first.
#   3) single nuclides: the peaks the chains did NOT explain, worked through one
#      by one (NA1 first, then NA2 ...) against the gamma line list of every
#      known single nuclide. If step 2 found no chain match at all, step 3 runs
#      over every NA peak.
#
# Listed is only what scores above AUTO_SHOW_MIN_SCORE. Nothing is adjusted
# here: no calibration, no axis shift, no ROI integration, no FWHM evaluation,
# no fit. Results: console block, table pages in the result PDF and
# OUTPUT/auto_detect.csv - always in the order above.

AUTO_RESOLVE_FWHM_FACTOR = 1.50  # a maximum this much broader than the sharp peaks
                                 # of the same spectrum is a complex and gets
                                 # searched again with a finer window
AUTO_RESOLVE_DIVISOR = 5         # ... with the smoothing window divided by this
AUTO_RESOLVE_MIN_SHARE = 0.15    # a peak inside a complex must carry this share of it
AUTO_RESOLVE_MIN_SNR = 8.0       # ... and must be a solid signal on its own
AUTO_LOCAL_BASELINE_KEV = 45.0   # second census pass: baseline width for the maxima a
                                 # 130 keV rolling median swallows on the flank of a
                                 # strong complex (0 switches the pass off)
AUTO_LOCAL_BASELINE_MIN_BINS = 61
AUTO_LOCAL_BASELINE_GAP_KEV = 6.0    # a maximum of this pass must stand this clear
AUTO_LOCAL_BASELINE_MIN_SNR = 8.0    # ... and it must be a solid signal on that baseline
AUTO_DETECT_SMOOTH = 30          # census smoothing in bins (window: "Smooth 30")
AUTO_PEAK_MIN_SNR = 3.0          # integrated SNR a local maximum must reach
AUTO_PEAK_MIN_SIGMA = 2.0        # ... and this much net height above the baseline
# V0.17: prominence gate – a local maximum must stand out from its surroundings
# (key-col descent to the nearest higher peak) by at least K × Poisson-noise at
# the local baseline, with an absolute floor so that very-low-baseline regions
# (high-energy Compton tail) do not pass every 2-count ripple.  This replaces
# the MAD-sigma height gate which was near-zero after 30-bin smoothing and
# filtered nothing in the Compton continuum.
AUTO_PEAK_PROM_K = 1.5           # prominence must reach K × √(baseline at peak)
AUTO_PEAK_PROM_FLOOR = 10.0      # ... or at least this many counts (absolute floor)
# V0.24 (2026-12-13): "Auge"-Gate fuer das Inventar (Nutzer-Regel: was das
# Auge unter Smooth 30 als Peak erkennt, ist ein Signal). Zwei physikalische
# Pruefungen zusaetzlich zu SNR/Hoehe/Prominenz:
# 1) Breite: ein Maximum, das weit breiter ist als die Detektor-Aufloesung
#    bei dieser Energie, ist kein Photopeak, sondern Huegel/Schulter/Textur
#    (K40-Schulter, Co60-Huegelwellen).
# 2) Ueberragung uebers umgebende Kontinuum-Niveau: ein Peak muss DEUTLICH
#    ueber dem lokalen Kontinuum-Niveau (Rolling-Median) ragen, relativ zu
#    diesem Niveau - Wellen auf einem Plateau (Verhaeltnis ~0.4) sind
#    Textur, ein Doublet auf flacher Basis (Verhaeltnis ~2.7) ein Peak.
AUTO_EYE_WIDTH_FACTOR = 2.0      # gemessene halbe Breite <= 2 x Modell-FWHM ...
AUTO_EYE_WIDTH_MARGIN_BINS = 20  # ... plus diese Marge (Bins)
AUTO_EYE_H_SIGMA = 2.5           # ... und mind. so viel sigma uebers Kontinuum
AUTO_EYE_H_FLOOR = 5.0           # ... oder so viele Counts
AUTO_EYE_RATIO = 0.7             # Ueberragung >= 0.7 x Kontinuum-Niveau
AUTO_EYE_CONT_WINDOW = 1200      # Bins fuer den Kontinuum-Spiegel (~440 keV)
AUTO_LINE_MIN_INTENSITY = 2.0    # percent per 100 decays (BIPM tables)
AUTO_LINE_MIN_ENERGY = 30.0      # keV, below that lies X-radiation
AUTO_MAX_LINES = 14              # strongest lines per candidate
# V0.18: Was ein Nuklid in einem NaI(Tl)/CsI(Tl)-Spektrum als Signal hat, entscheidet
# diese Tabelle - nicht die Intensitaetstabelle. NUCLIDE_LINE_INTENSITY fuehrt Am-241 mit
# 59,5 bei 78 %, 33,2 bei 23,3 % und 43,4 bei 12,9 %: das sind die Uebergaenge (Gamma
# plus interne Konversion), und ihre relativen Amplituden 1.00 / 0,30 / 0,17 machen daraus
# drei starke Linien. Die App suchte also ein Dreiliniensignal, bestrafte die zwei nicht
# gefundenen Linien mit -36 Punkten auf der Peak-Zeile und fuehrte Am-241 in Auto Detect 3b
# - wo ein Nuklid mit einem Signal nichts verloren hat. Am-241 ist in diesem Programm ein
# Einliniennuklid: sein Signal ist 59,54 keV. Die Linienuebersicht und die Schema-Seiten
# zeigen weiterhin alle Linien der Tabellen.
NUCLIDE_SIGNAL_LINES: Dict[str, Tuple[Tuple[float, float], ...]] = {
    "am241": ((59.54, 1.00),),      # one signal, at 59,54 keV
}
AUTO_MIN_REL_AMP = 0.03          # below that a line is no evidence
AUTO_STRONG_REL_AMP = 0.15       # "strong line" - same mark as the chain scoring
# ---------------------------------------------------------------------------
# V0.19a (SNE-OPEN LAB, 28.11.2026): which lines of a decay chain are a strong
# signal in a NaI(Tl)/CsI(Tl) spectrum is stated here, not derived from the
# intensity tables alone. A chain variant named here is scored, ranked and
# coloured on exactly these lines: completeness, the missing-line penalty, the
# pattern search of Auto Detect 3b and the pattern term of the peak score all use
# this list. The intensities themselves are untouched, so the carrier guard of
# the fingerprint (AUTO_CHAIN_CARRIER_AMP), the must-lines (variant_must in
# chain_schemes.py) and the scheme pages keep their table values. A variant that
# is not named here keeps the old amplitude rule.
# U238 in secular equilibrium: the Pb-214 lines and Bi-214 609,3. Bi-214 1120,3
# and 1764,5 are table-strong but sit far above what a NaI measurement of a weak
# sample shows; they are no longer held against the series.
# Th-232: the Pb-212, Ac-228 and Tl-208 lines that a scintillation spectrum shows.
# Tl-208 2614,5 (table-strong, 0,82) is out of reach of these measurements.
# ---------------------------------------------------------------------------
CHAIN_STRONG_SIGNALS: Dict[Tuple[str, str], Tuple[float, ...]] = {
    ("u238", "sec"): (77.1, 242.0, 295.2, 351.9, 609.3),
    ("th232", "default"): (77.1, 238.6, 338.3, 583.2, 911.2),
}
CHAIN_STRONG_SIGNAL_TOL_KEV = 1.5   # a group belongs to a named line if a member is that near

# --- V0.22 (SNE-OPEN LAB, 01.12.2026): the fingerprint is one question, one rule --
# A decay chain is judged as a fingerprint: its named signal lines (the table above)
# and the presence test of auto_detect_chain_fingerprint. That test asked 1.5 match
# windows (AUTO_CHAIN_FLANK_FACTOR) and allowed the candidate's own axis note - while
# V0.22 (chain reading). The fingerprint of a series is the set of its strong lines, so
# the questions asked about a chain have to agree with each other. Two of them did not:
# auto_detect_chain_fingerprint asks "is a maximum of the census standing at this line at
# all?" with 1.5 match windows, a weak maximum included and the candidate's own axis note
# allowed, while auto_detect_match_peaks asked the completeness question with ONE strict
# window and no note - and wrote a line as "missing strong line" that the presence test
# had just admitted (a natural mineral sample: 242,0 and 295,2 keV missed their window by 2,8 and 2,9 keV,
# 16 points and the score line were lost against an equally shifted spectrum). From
# V0.22 the completeness of a chain counts the lines the fingerprint admits as present:
# shown, not claimed - such a line restores the missing line but earns no peak score, no
# cover and no peak bonus. A single nuclide has no must-lines and no fingerprint; its
# window, its distances and its scores are exactly the ones of V0.21.
AUTO_CHAIN_FINGERPRINT_FLANK = 1.5     # fingerprint window: the 1.5 match windows the
                                       # presence test asks (AUTO_CHAIN_FLANK_FACTOR)
AUTO_FINGERPRINT_DELTA_STRONG = True   # delta_q of a chain: its strong lines only, not
                                       # every weak line it happens to reach (10 % of the
                                       # candidate score; a reached weak line is still
                                       # printed in the tables)
# A fused group (1729,6 + 1764,5 keV read as one blob at 1758,9) CAN be measured against
# the member line its peak sits on (1729,6 - 0,3 keV instead of 29,3 keV). Measured over
# the reference spectra of this project: that reading manufactures chains that are not there. U-235 [sec]
# came to 98 points in two natural mineral samples, U-235 [chem-sptd] appeared as a chain
# in the Co-60 spectrum - because a 9,6 SNR blob at 141,2 keV suddenly sat 2,6 keV from
# the 143,8 keV line instead of 12,8 keV from the centre of the 143,8/154,2/163,4 group.
# A fused maximum is one maximum whose centre the detector decided, not the table's split.
# So the fused group keeps its centroid distance; the switch is left here because the
# question belongs in one place, and the reference spectra answer it in minutes.
AUTO_FINGERPRINT_GROUP_LINE = False    # fused groups keep their centroid distance
# A diagnostic anchor is the fingerprint of a series. If the peak that would prove a
# series is closer to the diagnostic line of another, anchored series, the second
# series does not get a runner-up place - its proof peak belongs to the first one.
AUTO_ANCHOR_REFUTE_MARGIN_KEV = 4.0    # ... the other chain must be this much closer
AUTO_CHAIN_PARASITE_SHARE = 0.75       # ... and this share of the refuted chain's peaks
                                       # carrying its SIGNAL lines must already be claimed
                                       # by the anchored chain
AUTO_CHAIN_BORROWED_SHARE = 0.95       # ... a series whose signal-line peaks are ALL
                                       # claimed by an anchored series has no fingerprint
                                       # of its own here, whatever its distances say
                                       # (a weak Th-232 sample: U-238 [sec] 4/4 peaks, every one of
                                       # them a Tl-208/Pb-212 peak of the thorium series)
AUTO_CHAIN_PARASITE_CAP = 68.0         # ... then the series stays under the score line

AUTO_SPIKE_FRACTION = 0.30       # peak narrower than 30 % of the model: noise ridge
# V0.14: the window follows the measured width. A broad NaI blob (multiplet,
# Compton shoulder, a photopeak that sits on a continuum) is as wide as it is
# measured - a line that lies inside that width is ON the peak, and the table
# shows the distance instead of pretending there was no candidate.
AUTO_TOLERANCE_MAX = 35.0        # largest match window in keV
AUTO_TOLERANCE_SPAN = 0.10       # window at most 10 % of the energy
AUTO_MATCH_FWHM_FACTOR = 0.90    # window = 0.9 x measured width (was 0.6)
AUTO_AREA_CAP = 10.0             # one peak weighs at most ten times the median peak
AUTO_AREA_SHARE = 0.60           # ... and at most 60 % of the inventory's peak weight
AUTO_SHOW_MIN_SCORE = 70.0       # scores at or above this line are listed as matches
AUTO_LIST_BELOW = True           # every peak still gets its best candidate (marked "below")
AUTO_SHOW_VARIANTS = 4           # offers listed in the window (A, B, C, D)
AUTO_CHAIN_ROWS = 4              # chain rows shown per signal
AUTO_NUC_ROWS = 5                # nuclide rows shown per signal
AUTO_AMP_SPREAD = 2.0            # two decades of over/under-promising count as wrong
# score build-up of a CANDIDATE (adds up to 1.0)
# V0.14: what a candidate is worth is decided by the peaks it explains, not by
# how many of its own lines it lists. "cover" is the share of the significant
# spectrum (peak height x width, X-ray complexes damped) that its STRONG lines
# sit on - so the candidate that owns the big peaks of the sample comes first.
AUTO_W_PATTERN = 0.35            # evidence: how good its own hits are (peak score of the strong hits)
AUTO_W_COMPLETE = 0.25           # completeness: its own strong lines found on peaks
AUTO_W_COVER = 0.15              # cover: share of the significant peak weight it claims
AUTO_W_PEAKS = 0.0               # (kept for compatibility; claiming noise peaks earns nothing)
AUTO_W_LINES = 0.0               # (kept for compatibility)
AUTO_W_DELTA = 0.10              # how well the hits sit (window-normalised)
AUTO_W_AMPLITUDE = 0.15          # promised line strengths vs measured peak heights
AUTO_MISSING_LINE_PENALTY = 8.0  # per strong line that should be there and is not
AUTO_MISSING_LINE_CAP = 24.0     # ... and never more than this off
AUTO_DOMINANT_BONUS = 6.0        # per one of the three biggest peaks it carries
AUTO_DOMINANT_CAP = 12.0         # ... and never more than this on top
AUTO_DOMINANT_PEAKS = 3          # how many peaks count as "the big ones"
AUTO_MIN_PEAK_SHARE = 0.03         # a peak must carry this share of the biggest peak to count as evidence
AUTO_MIN_HALFLIFE_DAYS = 365.0   # V0.14: single nuclides below this half-life are left out (stored sample)
AUTO_ONE_LINE_CAP = 55.0         # one strong line of several stays below this score
AUTO_NO_LINE_CAP = 30.0          # no strong line on a peak at all
AUTO_SINGLE_LINE_CAP = 78.0      # a nuclide with one known line: a hint, still a real one
AUTO_STRONG_PEAK_SNR = 8.0       # integrated SNR from which a signal counts as solid
AUTO_WEAK_SCORE_CAP = 68.0       # a weak maximum never leads the list
AUTO_XRAY_SCORE_CAP = 100.0      # no cap: a signal is judged by its own score
# --- 15.12. Fingerprint-Routine (ketten-gefuehrte Suche schwacher Linien) ---
AUTO_GUIDED_MIN_SCORE = 50.0     # Kandidaten ab dieser Score-Schwelle sagen ihre
                                 # Literatur-Linien vorher (Kette oder Einzelnuklid)
AUTO_GUIDED_WINDOW_KEV = 20.0    # Suchfenster um die vorhergesagte Linie (der Nutzer
                                 # pickt ohne Kalibration - Positionen liegen 5-25 keV
                                 # neben dem Literaturwert)
AUTO_GUIDED_MIN_EXCESS = 2.2     # lokaler Ueberschuss >= 2.2 x sqrt(Baseline) ...
AUTO_GUIDED_MIN_LOGSIG = 3.0     # ... oder Log-Residuum >= 3.0 sigma
AUTO_GUIDED_MERGE_KEV = 10.0     # zwei Vorhersagen im selben Bereich: staerkste bleibt
AUTO_GUIDED_CAP = 8              # maximal so viele gefuehrte Linien pro Spektrum
# score build-up of one SIGNAL x one CANDIDATE (adds up to 1.0)
# V0.14: a peak score answers "is THIS peak the line of THIS candidate". What
# counts is how close the peak sits to the line, how significant the peak is and
# how strong the line is. The pattern of the candidate only decides the small
# remainder and may subtract: a candidate whose other strong lines are missing
# is discounted instead of being paid for its pattern. (In V0.12/V0.13 the
# pattern part was worth 35 points and a single line could never pass the score
# line - that is what hid Cs-137, Kr-85 and Co-60 behind noise candidates.)
AUTO_W_HIT_MATCH = 0.45          # distance to the line, window-normalised
AUTO_W_HIT_PEAK = 0.25           # how significant the measured peak is (integrated SNR)
AUTO_W_HIT_LINE = 0.15           # strength of the matched line
AUTO_W_HIT_PATTERN = 0.15        # signed: + rest of the pattern present, - strong lines missing
AUTO_PATTERN_MISS_WEIGHT = 1.35  # a missing strong line weighs more than a found one
AUTO_PEAK_Q_SCALE = 25.0         # SNR scale of the peak-significance term
# --- V0.13: who may decide a candidate score, and what counts as "established"
AUTO_XRAY_ENERGY = 150.0         # the region the weighting rule below applies to
AUTO_XRAY_RULE_TEXT = (
    "weighting rule, not a statement about a single peak: in this detector and "
    "container the region under 150 keV is nearly always a mixture of K X-rays "
    "and Compton pile-up, so the app counts a maximum there as a hint and not as "
    "proof - which nuclide or process produced it is never assumed and never "
    "claimed")
AUTO_ANNIHILATION_KEV = 511.0    # the annihilation line: pair production, not a nuclide line
AUTO_ANNIHILATION_TOL = 4.0      # ... window around it
AUTO_ANNIHILATION_WEIGHT = 0.35  # ... and this weight: 511 keV is in almost every spectrum
AUTO_XRAY_WEIGHT = 1.00          # off by default: every signal counts in full
                                 # (--auto-low-energy-weight 0.35 restores the old damping)
# --- 18.12.: Abschirm-Fluoreszenz (Pb-K-X-Roentgen) - das breite Muester ---
# Die K-X-Roentgen des Blei-Abschirms (72,80/74,97/84,94/87,24 keV) verschmelzen
# bei NaI-Aufloesung zu EINEM breiten Huegel ueber ~55-110 keV - der "dicke Blob"
# im unteren Teil des Spektrums (Nutzer-Befund 18.12.: K40 -> Th234, Kr85 ->
# U234/U236, Co60 -> Rausch-Zuordnungen). Ein Kandidat, der sich NUR auf Maxima
# unter AUTO_XRAY_ENERGY beweist, bekommt im Vorhandensein dieses Huegels keinen
# Anspruch dort - ausser eine etablierte Kette oder ein Kandidat mit massiven
# Linien ueber AUTO_XRAY_ENERGY traegt das Maximum (U238_weak: Pb214 77,1;
# Uran_20y: die chem-sptd-Linien; Lu176: der Lux-Komplex ueber die Mutter).
AUTO_SHIELD_LEFT_KEV = (35.0, 55.0)     # Schulter links vom verschmolzenen Pb-K-Komplex
AUTO_SHIELD_CORE_KEV = (55.0, 110.0)    # der Komplex selbst, mit Detektorbreite
AUTO_SHIELD_RIGHT_KEV = (110.0, 160.0)  # Schulter rechts davon
AUTO_SHIELD_BIN_KEV = 2.0               # Plateau-Test-Bins
AUTO_SHIELD_MIN_EXCESS = 8.0            # Counts/Kanal ueber der hoeheren Schulter...
AUTO_SHIELD_MIN_EXCESS_SIG = 2.5        # ...oder so viele sqrt-Sigmas des Kern-Niveaus
AUTO_SHIELD_MIN_PLATEAU = 0.50          # Anteil der Kern-Bins ueber Basis + 2 sigma
AUTO_MULTI_PEAK_BONUS = 6.0      # per solid peak a candidate covers beyond the first
AUTO_MULTI_PEAK_CAP = 12.0       # ... and never more than this on top of the score
AUTO_ESTABLISH_PEAKS = 2         # a chain with this many peaks above the line is established
AUTO_CHAIN_MEMBER_BONUS = 10.0   # a member of an established chain is favoured
AUTO_PATTERN_MIN_SCORE = 58.0    # candidate score from which a nuclide counts as a pattern
AUTO_PATTERN_EXTRA_ROWS = 4      # extra peaks of a pattern candidate shown per signal
AUTO_OFFSET_MAX_KEV = 40.0       # largest axis note Auto Detect looks for (never applied)
AUTO_OFFSET_MIN_KEV = 8.0        # smaller offsets are noise, not an axis note
AUTO_OFFSET_PEAKS = 2            # an axis note must bring this many solid peaks home
AUTO_OFFSET_SPREAD_MAX = 20.0    # ... with the hits sitting this close to each other
AUTO_OFFSET_PENALTY = 0.80       # an axis-note score counts this much against the plain one
AUTO_NOTE_SCORE_CAP = 85.0       # a candidate that only fits with a shifted axis never leads the list alone
AUTO_OFFSET_AMP_MIN = 0.50       # amplitude plausibility an axis note must reach to count
AUTO_ROW_BLEND = 0.5             # order at one peak: half candidate strength, half hit quality
AUTO_COMPLETE_PATTERN_LINES = 2  # from this many strong lines a complete pattern is rewarded
AUTO_COMPLETE_PATTERN_BONUS = 10.0  # ... and this much: every strong line the candidate has was found
AUTO_PROTECT_PEAKS = 3             # the most prominent peaks whose carriers must be offered
AUTO_PROTECT_PER_PEAK = 1          # ... with the strongest candidate that carries each of them
AUTO_PROTECT_MIN_SCORE = 55.0      # ... as long as it reaches this candidate score at all
AUTO_PROTECT_MAX_GAP = 18.0        # ... and stays this close to the offer it replaces
AUTO_CHAIN_LEAD_MARGIN = 15.0    # an established chain leads the list this close behind
AUTO_LEADERBOARD_ROWS = 12         # candidates shown in the score ranking of the report
AUTO_TOP_MARKS = 3                 # the first this many candidates are marked ">>" there

# --- V0.15: signals that belong together (pattern groups in Auto Detect 3) ---
# A single nuclide is more than its strongest line. When one signal already sits
# on a line of a nuclide that has several strong lines in the measured axis, Auto
# Detect looks for the OTHER signals of the same pattern: a second solid signal on
# another line of the same nuclide is a confirmation, and the two rows are graded
# as what they are - one pattern, not two coincidences. The reverse is just as
# honest: a signal that was handed to a multi-line nuclide whose remaining strong
# lines are nowhere in the spectrum loses certainty.
# Only strong lines take part (relative amplitude AUTO_STRONG_REL_AMP), so a
# 2 %-pups line of Eu-152 never starts a search.
AUTO_GROUP_MIN_STRONG = 2             # a candidate needs this many strong lines in the axis
AUTO_GROUP_COMPANION_MIN_SCORE = 55.0  # a companion signal must reach this peak score
AUTO_GROUP_BONUS = 8.0                # per companion signal the pattern brings
AUTO_GROUP_BONUS_CAP = 16.0           # ... and never more than this on a row
AUTO_GROUP_MISSING_PENALTY = 18.0     # per strong line of the pattern no signal carries
AUTO_GROUP_MISSING_CAP = 40.0         # ... and never more than this off a row
AUTO_GROUP_SCORE_FLOOR = 10.0         # an adjusted row never falls below this

# Nuclide key → X-ray supplement key. When the main candidate's pattern
# has a missing strong line, the supplement's matched peaks count as
# additional evidence (characteristic X-rays are decay signatures).
NUCLIDE_XRAY_SUPPLEMENTS: Dict[str, str] = {"lu176": "lux"}
# Nutzer-Vereinbarung 12.12.2026 (Lu176, manuelle Auswertung): der unaufloesbare
# Lu-K-X-R-Komplex ist EIN Signal bei ca. 56 keV. Sein gemessener Centroid darf
# legit bis zu EINE ganze Detektorbreite von einer einzelnen Literatur-Linie
# abweichen (Lu176-Testspektrum: Komplex bei ~65 keV auf der kalibrierten Achse,
# 9.114 keV von der 55.96-Linie - die uebliche Drift-Grenze 0.75 x FWHM = 9.103
# lies ihn um 0.007 keV durchfallen). X-R-Komplex-Linien bekommen deshalb eine
# groesserzuegige Drift-Grenze (1.0 x FWHM); GAMMA-Linien behalten 0.75. Der
# ehrliche Bericht ("Peak X keV ueber/unter der Linie") bleibt unveraendert.
XRAY_SUPPLEMENT_KEYS: frozenset = frozenset(NUCLIDE_XRAY_SUPPLEMENTS.values())
XRAY_COMPLEX_MAX_DRIFT_FWHM: float = 1.0

AUTO_GROUP_MAX_SIGNALS = 8            # signals of one pattern shown in the tables

# --- V0.19: characteristic Roentgenstrahlung als Musterlinie ---------------
# Ein Gamma-Uebergang mit innerer Umwandlung hinterlaesst eine K-Luecke im
# Tochteratom; die charakteristische K-Roentgenstrahlung der Tochter ist damit
# eine Linie *dieses* Zerfalls, nicht eines fremden Nuklids. Cs137: 661,657 keV
# geht zu einem merklichen Anteil durch innere Umwandlung, Barium fuellt die
# K-Luecke und strahlt seine K-Linie (~32,1 / 36,9 keV) - im Spektrum das scharfe
# Signal am Low-Energy-Anstieg, in der Datenbank 'BaX' (NUCLIDES["cs137"]).
# Solche Zeilen bekommen zwei eigene Regeln, weil sie am Rand der Achse liegen:
# (a) die Mustersuche darf dort weiter greifen als im Normalfall, denn die
# untersten Kanaele einer Achse sind der unzuverlaessigste Bereich;
# (b) fehlt eine solche Zeile, kostet das deutlich weniger als eine fehlende
# Gamma-Linie - eine gekapselte Praeparation und die Elektronik schlucken die
# Roentgenlinie, ohne dass das Nuklid deshalb zweifelhaft waere.
NUCLIDE_XRAY_COMPLEMENTS: Dict[str, Tuple[float, ...]] = {"cs137": (37.3,)}
# V0.19c (SNE-OPEN LAB): auf den manuellen Seiten wird so eine Linie nach dem Element
# benannt, dessen Huelle strahlt. Der Anstieg bei 37,3 keV in einer Cs137-Probe ist
# Barium-K-Strahlung (der 661,7-keV-Uebergang entregt teilweise durch innere Umwandlung),
# deshalb heissen Marker im Spektrum, Peaktext und ROI-Zeile 'Ba-X 37.3 keV'. Die Linie
# bleibt eine Linie des Cs137: die Annotation behaelt ihren Nuklid-Schluessel, ihre
# relative Amplitude (NUCLIDE_RELAMP) und ihre Rolle als Kalibrier-Anker dieses Nuklids.
NUCLIDE_XRAY_LINE_NAMES: Dict[str, str] = {"cs137": "Ba-X"}


def nuclide_line_label(key: Optional[str], energy: float) -> str:
    """Name of one search line in the manual run, with its energy."""
    e = float(energy)
    name = NUCLIDE_XRAY_LINE_NAMES.get(str(key or ""))
    if name and any(abs(e - float(x)) <= 1.0
                    for x in (NUCLIDE_XRAY_COMPLEMENTS.get(str(key or "")) or ())):
        return f"{name} {e:.1f} keV"
    return f"{nuclide_label(key)} {e:.1f} keV"
AUTO_XRAY_COMPANION_WINDOW_KEV = 8.0     # how far the pattern search may reach at such a line
AUTO_XRAY_COMPANION_WIDTH_FACTOR = 1.5   # ... and only on a peak this much broader than the distance
AUTO_XRAY_MISSING_PENALTY = 6.0          # a missing X-ray line, per line, instead of 18
AUTO_XRAY_COMPANION_MIN_SCORE = 45.0     # ... and such a line counts as a pattern
# signal already at this peak score: the first pass put it there on purpose, with
# the wider window above, and a companion that sits 6 keV off a wide maximum at
# the bottom of the axis is weaker evidence than a gamma companion - but it is
# evidence, and the second line of the nuclide.

# --- V0.16: one maximum - one line, and what a sample says about its nuclides ---
# Three findings from measured samples (an old uranium sample, a Ra-226 sample, a mixed sample):
#  a) A maximum wider than the resolution is a blob, and every line that happens
#     to fall inside it used to count as "found". Am-241 in the old uranium sample
#     completed its whole pattern on ONE and the same 49 keV maximum (three
#     strong lines on one peak -> completeness 1.00, candidate score 79) and beat
#     the uranium chain. Completeness is a statement about signals: one maximum
#     completes at most one strong line of a candidate, the strongest one on it.
#  b) A candidate that only fits when its lines are moved by a common distance is
#     an axis hint - the note is shown, never applied. A note that makes the fit
#     nearly perfect (Co-60 in a Co-60 sample sits 36 keV off and hits its two
#     lines within 0,1 keV) is a real calibration finding and may lead the list.
#     A note that only slides the lines into the windows of broad maxima is a
#     guess: it stays a hint (AUTO_NOTE_ONLY_CAP) even when a pattern bonus would
#     lift it - that is how Eu-155 with its plain score 0,0 ended up on top of the
#     old uranium sample.
#  c) A sample rules nuclides out: chemically separated uranium (chem-sptd): that is
#     old holds no Ra-226 and no Pb-214, so a single nuclide the offered chain
#     variant rules out cannot win against that chain. And the two isotopes of
#     such a sample come together: where U-235 and U-238 both stand on their own,
#     they confirm each other (the 185.7 keV peak is the U-235 line, the 1001 keV
#     blob is the Pa-234m daughter of U-238 - one sample, both patterns).
AUTO_SIGNAL_PER_PEAK = True           # one maximum completes one strong line
AUTO_NOTE_ONLY_CAP = 68.0             # a fit that needs a loose axis note stays under this
AUTO_NOTE_TIGHT_DELTA = 0.90          # a note fit that tight is a calibration finding:
AUTO_NOTE_TIGHT_AMP = 0.85            # ... plausible amplitudes, hits sitting on the lines,
AUTO_NOTE_TIGHT_HITS = 2              # ... and at least this many strong lines on peaks
AUTO_XRAY_SINGLE_CAP = 68.0           # one single strong line, and that one under 150 keV
# V0.19a (SNE-OPEN LAB): the ceiling above is a rule about the RANKING of candidates -
# one line in the low band must not outrank a pattern. Since V0.18 Am-241 is a
# one-signal nuclide (NUCLIDE_SIGNAL_LINES: its signal is 59,54 keV), the ceiling
# reached exactly the nuclides it was written to hold back. It now applies only to a
# maximum that is not shaped by the detector. A maximum whose measured width lies in
# the band of the nominal resolution, and that is solid by itself, is a photopeak:
# Am-241 59,54 keV in a long-count mixed sample measures 13,6 against 14,1 keV nominal
# (ratio 0,96) at SNR 481. The uranium maxima at 52,0 / 53,6 / 51,8 keV measure
# 23,0 / 21,3 / 21,2 against 13,0 / 13,2 / 13,0 (ratio 1,77 / 1,62 / 1,64): broad
# blobs, still capped. A maximum narrower than the instrument is no photopeak either
# (Cd-109 88,0 keV on a 13,8 against 17,4 keV maximum in a La-138 sample, 0,79).
AUTO_XRAY_SHARP_FWHM_MIN = 0.85      # measured width as a multiple of the nominal one
AUTO_XRAY_SHARP_FWHM_MAX = 1.40      # ... wider than this is a blob, not a photopeak
AUTO_XRAY_SHARP_SNR = 20.0           # ... and only a solid maximum can be a photopeak
# The shape test must not use the width model measured from the spectrum itself: a
# spectrum whose own low-energy maxima are broad would judge its own blobs as sharp.
# AUTO_REF_MODEL is the nominal resolution of this run (--fwhm-at / --fwhm-ref).
AUTO_REF_MODEL: Optional["ResolutionModel"] = None
AUTO_PAIR_MIN_SCORE = 58.0            # both members of a sample pair must stand on their own
AUTO_PAIR_BONUS = 10.0                # ... then they confirm each other (once per candidate)
AUTO_SERIES_ABSENT_PENALTY = 22.0     # a nuclide the leading chain variant rules out
AUTO_CHAIN_MIN_SIGNALS = 2            # a series is a fingerprint: this many peaks of
                                      # its own lines must be there, or the series is
                                      # dropped with score 0 and its peaks stay free
#  V0.16c: the exclusion works on the intensities the series promises. A series in
#  secular equilibrium owes its strong lines to the spectrum: U-238 owes Bi-214
#  609,3 (1.00), Pb-214 351,9 (0.82), Pb-214 295,2 (0.42), Bi-214 1764,5 (0.33),
#  Bi-214 1120,3 (0.33); U-235 owes Ra-223 83,8 (0.41) and 269,5 (0.23), Bi-211
#  351,1 (0.21), Th-227 236,0 (0.21). A variant that shows none of them is not a
#  "weak match", it is ruled out: the daughters are the series. The numbers below
#  are the relative amplitudes of the scheme tables (1.00 = strongest line of that
#  series), so this rule needs no new data.
AUTO_CHAIN_CARRIER_AMP = 0.10         # a line the series promises to show (>= 10 %
                                      # of its strongest line) - reported in section 2
AUTO_CHAIN_CARRIER_MIN_SNR = 8.0      # ... and only on a solid maximum (SNR at least this)
AUTO_CHAIN_MIN_CARRIER_SHARE = 0.55   # the carriers found must carry this share of the
                                      # intensity all carriers promise (sum over the
                                      # series) - below that the variant is dropped
                                      # with score 0
# V0.19: die Ausschluss-Regel ist eine Anwesenheits-Prüfung, keine Rechnerei mit
# Counts. Gefragt wird nur nach den Muss-Linien der Variante (chain_schemes.py:
# CHAIN_SCHEMES[kette]["variant_must"][variante]); eine Muss-Linie ist da, wenn in
# AUTO_CHAIN_FLANK_FACTOR Match-Fenstern um sie herum überhaupt ein Maximum des
# Inventars steht - auch ein schwaches, und die Achsen-Notiz der Kette ist erlaubt.
# Fehlt eine dieser Linien komplett, ist die Variante nicht die Reihe (Note 0).
# Bewusst kein Intensitäts-Vergleich: die Amplituden der Schemata sind relativ, in
# NaI- und CsI-Detektoren fällt die gezeigte Intensität mit der Energie, deshalb
# wäre ein "du schuldest N Counts" an einer 242-keV-Linie eine Forderung, die die
# Messtechnik nicht hergibt. Die Zahlen der Zeile-für-Zeile-Prüfung aus V0.18
# (anteilige Counts, Obergrenze der Messung) sind deshalb ersatzlos entfallen.
AUTO_CHAIN_MUST_RELAMP = 0.40         # fallback for a variant that names no
                                      # must-lines: its strongest lines (>= 40 % of
                                      # its own strongest line) are the must-lines
AUTO_CHAIN_MUST_MIN_ENERGY = 150.0    # ... and only at or above this energy: under it
                                      # every spectrum carries the K X-ray complex of
                                      # shield, sample and detector, so a line there
                                      # proves nothing
AUTO_CHAIN_FLANK_FACTOR = 1.5         # a line counts as shown when a maximum of the
                                      # census stands within this many match windows
                                      # of it (multiplets and Compton shoulders included)
AUTO_JOINT_VARIANT_MARGIN = 20.0      # ... a variant joins a sample pattern only if it
                                      # is the version its own chain is read as (within
                                      # this many points of the leading variant)
AUTO_JOINT_CHEM_CHAIN = True         # V0.16e: U-238 [chem-sptd] and U-235 [chem-sptd] are evaluated
                                    # as ONE chain candidate when both halves stand
AUTO_BLOB_LINE_SPAN = 0.50          # ... a line counts as 'inside a multiplet' only
                                    # inside the half-maximum span of that maximum
AUTO_MATCH_MIN_WIDTH_SHARE = 0.50   # ... a broad maximum never gets a match window
                                    # narrower than half of its own measured width
AUTO_CHAIN_PARTNER_EXEMPT = True      # ... unless its partner variant of the same
                                      # sample is established: a U-235 pattern that
                                      # only shows 185,7 next to an established U-238
                                      # chem-sptd pattern is that uranium too


def auto_detect_peak_number(peak: Dict[str, float]) -> float:
    """Raw number of a measured peak: height over baseline x width, capped.

    The pure size of the peak, with no energy weighting - this is the number a
    line of a given strength should produce."""
    try:
        h = float(peak.get("height") or 0.0)
        f = max(float(peak.get("fwhm") or 0.0), 1.0)
        cap = float(peak.get("weight_cap") or 1e18)
    except (TypeError, ValueError):
        return 0.0
    return max(0.0, min(h * f, cap))


def auto_detect_peak_weight(peak: Dict[str, float]) -> float:
    """Weight of a measured peak in a candidate score.

    The SNR of a peak depends on the background under it: a thin line on flat
    ground reaches the same SNR as a wide Compton hill but contributes almost
    nothing to the spectrum. Who fills the spectrum is decided by the number,
    capped (weight_cap) so that one over-driven giant cannot decide a score.

    V0.13 adds the other half of that thought as a pure weighting rule: a maximum
    under AUTO_XRAY_ENERGY counts AUTO_XRAY_WEIGHT of a peak. Many nuclides in the
    tables have a strong line in that region, and a candidate that only lands
    there would otherwise outrank the fingerprint of the sample. The rule weights
    a region, it says nothing about where a particular maximum comes from."""
    number = auto_detect_peak_number(peak)
    try:
        e = float(peak.get("x_centroid") or peak.get("x") or 0.0)
    except (TypeError, ValueError):
        e = 0.0
    factor = AUTO_XRAY_WEIGHT if 0.0 < e < AUTO_XRAY_ENERGY else 1.0
    return number * factor


def auto_detect_evidence_peaks(peaks: List[Dict[str, float]]) -> set:
    """Which measured peaks count as evidence at all (V0.14).

    A line that lands on a 2-count ripple of the Compton continuum is not
    evidence, and a candidate that 'completes' its pattern on three of those
    ripples has completed nothing. A peak counts when it is solid and carries
    at least AUTO_MIN_PEAK_SHARE of the weight of the heaviest peak of the
    inventory (weight = height x width, X-ray complexes damped)."""
    if not peaks:
        return set()
    solid = [p for p in peaks if not bool(p.get("weak"))]
    base = solid or list(peaks)
    top_w = max((auto_detect_peak_weight(p) for p in base), default=0.0)
    if top_w <= 0.0:
        return set()
    need = AUTO_MIN_PEAK_SHARE * top_w
    return {int(p["idx"]) for p in base
            if auto_detect_peak_weight(p) >= need}


def auto_detect_smoothing(
    energies: List[float], ys: List[float], window: int
) -> Tuple[List[float], float]:
    """Census series and its noise level (the gate of the inventory)."""
    ys_s = smooth_counts(list(ys), max(1, int(window)))
    n = len(ys_s)
    if n < 8:
        return ys_s, 1e-9
    base = _rolling_median(ys_s, min(401, max(21, n // 4)))
    resid = [ys_s[i] - base[i] for i in range(n)]
    return ys_s, max(_mad_sigma(resid), 1e-9)


def auto_detect_peak_inventory(
    energies: List[float],
    ys: List[float],
    *,
    smooth_window: int = AUTO_DETECT_SMOOTH,
) -> Tuple[List[Dict[str, float]], float]:
    """Step 1: every local maximum of the net counts smoothed with 30 bins.

    The search itself is the one the app uses everywhere (rolling-median
    baseline, half-maximum window, sideband baseline for wide humps,
    integrated significance = area over baseline / sqrt(counts in the ROI)) -
    only the gate is the Auto Detect gate: integrated SNR >= AUTO_PEAK_MIN_SNR,
    height >= AUTO_PEAK_MIN_SIGMA x noise sigma, AND topographic prominence
    >= max(K x sqrt(baseline), FLOOR). No candidate is involved here: this
    is the raw result of the search, listed as it is, in energy order.
    """
    _ys_s, sigma = auto_detect_smoothing(energies, ys, smooth_window)
    found = spectrum_peak_list(
        energies, ys, None,
        smooth_window=max(1, int(smooth_window)),
        min_snr=AUTO_PEAK_MIN_SNR,
    )
    # V0.17: compute baseline array for prominence gating.
    _n = len(_ys_s)
    _base = _rolling_median(_ys_s, min(401, max(21, _n // 4)))
    peaks: List[Dict[str, float]] = []
    for p in found:
        try:
            if float(p["height"]) < AUTO_PEAK_MIN_SIGMA * sigma:
                continue
        except (TypeError, ValueError):
            continue
        # V0.17: prominence gate – keep only maxima that stand out from their
        # surroundings.  A ripple on a declining Compton slope has near-zero
        # prominence; a real photopeak has large prominence.
        try:
            x_pos = float(p["x"])
            # Find the actual peak index via bisect (energies are not uniform)
            idx = bisect.bisect_left(energies, x_pos)
            idx = max(1, min(idx, _n - 2))
            # Find the highest local max within the FWHM window around x_pos
            _fwhm = float(p.get("fwhm") or 10.0)
            _half_bins = max(5, int(_fwhm / 0.35))
            _lo = max(1, idx - _half_bins)
            _hi = min(_n - 2, idx + _half_bins)
            _best_idx = idx
            _best_val = _ys_s[idx]
            for _k in range(_lo, _hi + 1):
                if _ys_s[_k] >= _ys_s[_k - 1] and _ys_s[_k] >= _ys_s[_k + 1]:
                    if _ys_s[_k] > _best_val:
                        _best_val = _ys_s[_k]
                        _best_idx = _k
            idx = _best_idx
            prom = _prominence_min_gap(_ys_s, idx,
                                       higher_factor=1.5, min_sep=smooth_window)
            gate = max(AUTO_PEAK_PROM_K * math.sqrt(max(_base[idx], 1.0)),
                       AUTO_PEAK_PROM_FLOOR)
            if prom < gate:
                continue
        except (TypeError, ValueError, IndexError):
            pass  # if prominence cannot be computed, keep the peak (conservative)
        peaks.append(dict(p))
    # A maximum that is clearly broader than the sharp peaks of the same spectrum
    # is not one line: the window that found it was too coarse to see the peaks
    # inside it - the same peaks that are visible by eye in the smoothed plot.
    # For every such maximum the search runs again inside its own energy span
    # with a finer window, and the maxima found there replace the wide one.
    peaks = auto_detect_resolve_complex_peaks(peaks, energies, ys, smooth_window)
    peaks = auto_detect_local_baseline_peaks(peaks, energies, ys, smooth_window)

    for i, p in enumerate(peaks):
        p["idx"] = float(i)
        p["sigma"] = sigma
        # The census lists every maximum it can see; from AUTO_STRONG_PEAK_SNR on
        # a signal counts as solid. Weak maxima stay in the list (the user asked
        # for the complete inventory) but carry a flag: they do not count in the
        # "share of the inventory" a candidate claims, and their signal score
        # stays under AUTO_WEAK_SCORE_CAP.
    weights = sorted(auto_detect_peak_weight(p) for p in peaks)
    total_w = sum(weights)
    cap = max(AUTO_AREA_CAP * (median(weights) if weights else 0.0),
              AUTO_AREA_SHARE * total_w)
    for p in peaks:
        p["weight_cap"] = cap if cap > 0.0 else 1e18
        p["weak"] = 1.0 if float(p["snr"]) < AUTO_STRONG_PEAK_SNR else 0.0
    return peaks, sigma


def auto_detect_guided_lines(
    peaks: List[Dict[str, float]],
    chains: List[Dict[str, object]],
    nuclides: List[Dict[str, object]],
    energies: List[float],
    ys: List[float],
    *,
    smooth_window: int = AUTO_DETECT_SMOOTH,
    min_score: float = AUTO_GUIDED_MIN_SCORE,
) -> List[Dict[str, float]]:
    """15.12. Fingerprint-Routine: ketten-gefuehrte Suche schwacher echter Linien.

    Eine Zerfallsreihe (oder ein Einzelnuklid), die durch starke Linien schon
    gestuetzt wird, sagt ihre uebrigen Literatur-Linien vorher. Fuer jede Linie,
    die noch kein Inventar-Peak deckt, wird im Fenster +/- AUTO_GUIDED_WINDOW_KEV
    nach einem lokalen Ueberschuss gesucht: die Schwelle ist niedrig, weil die
    Position durch die uebrigen Linien derselben Reihe schon plausibel gemacht
    wurde. Das ist die Umkehrung der blinden Suche nach lokalen Maxima: erst
    sagt die Reihe, welche Linien sie verspricht, dann wird das Spektrum nur an
    diesen Stellen gefragt. Gefundene Linien haengen als schwache Merkmale
    ("guided") am Inventar - sie leiten keine Liste allein."""
    n = len(ys)
    if n < 40 or not peaks:
        return []
    Ys = smooth_counts(list(ys), smooth_window)
    base = _rolling_median(Ys, min(401, max(21, n // 4)))
    _ys_s, sigma = auto_detect_smoothing(energies, ys, smooth_window)
    L = [math.log1p(max(0.0, v)) for v in ys]
    Ls = smooth_counts(L, smooth_window)
    baseL = _rolling_median(Ls, min(401, max(21, n // 4)))
    residL = [Ls[i] - baseL[i] for i in range(n)]
    sigmaL = max(_mad_sigma(residL), 1e-12)

    predicted: Dict[float, str] = {}
    for cand in chains:
        eff, _note = auto_detect_effective(cand)
        if eff < min_score:
            continue
        label = str(cand.get("label") or cand.get("key") or "")
        try:
            lines = chain_lines(str(cand["key"]), str(cand.get("variant") or ""))
        except Exception:
            continue
        for _name, e_line, _amp in lines:
            predicted.setdefault(float(e_line), label)
    for cand in nuclides:
        eff, _note = auto_detect_effective(cand)
        if eff < min_score:
            continue
        label = str(cand.get("label") or cand.get("key") or "")
        try:
            lines = auto_detect_nuclide_lines(str(cand["key"]))
        except Exception:
            continue
        for e_line, _amp in lines:
            predicted.setdefault(float(e_line), label)

    covered = [float(p["x_centroid"]) for p in peaks]
    found: List[Tuple[float, float, float, str]] = []
    for e_line in sorted(predicted):
        label = predicted[e_line]
        if any(abs(e_line - c) <= max(8.0, 0.015 * e_line) for c in covered):
            continue  # Linie ist schon durch einen Inventar-Peak gedeckt
        lo = max(2, bisect.bisect_left(
            energies, e_line - AUTO_GUIDED_WINDOW_KEV))
        hi = min(n - 2, bisect.bisect_left(
            energies, e_line + AUTO_GUIDED_WINDOW_KEV))
        if hi <= lo:
            continue
        best = None
        for i in range(lo, hi + 1):
            if not (Ys[i] >= Ys[i - 1] and Ys[i] >= Ys[i + 1]):
                continue
            excess = Ys[i] - base[i]
            if excess <= 0.0:
                continue
            sig_lin = excess / math.sqrt(max(base[i], 1.0))
            sig_log = residL[i] / sigmaL
            if (sig_lin >= AUTO_GUIDED_MIN_EXCESS
                    or sig_log >= AUTO_GUIDED_MIN_LOGSIG):
                score = max(sig_lin, sig_log)
                if best is None or score > best[0]:
                    best = (score, i, excess)
        if best is None:
            continue
        score, i, excess = best
        pos_e = float(energies[i])
        # Der gefundene Ueberschuss darf kein bereits existierender
        # Inventar-Peak sein: das Suchfenster ist weiter als der
        # Deckungsradius - sonst doppeln gefuehrte Linien starke Peaks.
        if any(abs(pos_e - c) <= max(8.0, 0.015 * e_line) for c in covered):
            continue
        found.append((pos_e, float(excess), score, label))
    found.sort(key=lambda t: -t[2])
    kept: List[Tuple[float, float, float, str]] = []
    for pos, excess, score, label in found:
        if all(abs(pos - k[0]) >= AUTO_GUIDED_MERGE_KEV for k in kept):
            kept.append((pos, excess, score, label))
        if len(kept) >= AUTO_GUIDED_CAP:
            break
    kept.sort(key=lambda t: t[0])
    # Peak-Dictsinventar-kompatibel: schwach, leitet keine Liste allein.
    weights = sorted(auto_detect_peak_weight(p) for p in peaks)
    total_w = sum(weights)
    cap = max(AUTO_AREA_CAP * (median(weights) if weights else 0.0),
              AUTO_AREA_SHARE * total_w)
    out: List[Dict[str, float]] = []
    for pos, excess, score, label in kept:
        out.append({
            "x": pos, "x_centroid": pos, "height": float(excess),
            "fwhm": 10.0,
            "snr": 2.0 + min(score, 5.0),  # bleibt unter AUTO_STRONG_PEAK_SNR
            "idx": 0.0, "sigma": sigma,
            "weight_cap": cap if cap > 0.0 else 1e18,
            "weak": 1.0, "guided": label,
        })
    return out


def auto_detect_resolve_complex_peaks(
    peaks: List[Dict[str, float]],
    energies: List[float],
    ys: List[float],
    smooth_window: int,
) -> List[Dict[str, float]]:
    """Split the maxima that are far broader than this detector shows at that energy.

    The width of a maximum says how much of the spectrum it covers. A maximum
    much broader than the resolution this detector shows at that energy cannot be
    one line - the window that found it was too coarse to see the peaks inside
    it. For every such maximum the same search runs again inside its own energy
    span with a finer window, and the maxima found there replace it. When nothing
    separates, the broad maximum stays as it is.

    "Far broader" is measured at the energy of the maximum itself. Comparing the
    widths of all maxima against one median does not work: a photopeak at
    1461 keV is several times as wide as a peak at 100 keV, and the median of the
    widths is set by the many small maxima in the lower half of the spectrum,
    which a 30-bin search all measures at about 19 keV. The one strong peak at
    1461 keV then looks like a complex of three lines and is cut into three
    ripples - and those ripples, a fifth of the width the detector really has at
    that energy, no longer count as a peak at all. So every width is reduced to
    one scale, width / sqrt(energy), over the significant maxima of this
    spectrum; its median is the resolution this spectrum actually shows. Only a
    maximum that is much broader than that scale at its own energy is looked at
    again with the finer window."""
    solid = [p for p in peaks
             if not float(p.get("weak") or 0.0)
             and float(p.get("snr") or 0.0) >= AUTO_STRONG_PEAK_SNR
             and float(p.get("fwhm") or 0.0) > 0.0]
    if len(solid) < 2 or len(energies) < 8:
        return peaks
    scales = sorted(float(p["fwhm"])
                    / math.sqrt(max(float(p.get("x_centroid") or 0.0), 1.0)) for p in solid)
    scale = float(scales[len(scales) // 2])
    if scale <= 0.0:
        return peaks
    sub_window = max(3, int(round(max(1, int(smooth_window)) / AUTO_RESOLVE_DIVISOR)))
    if sub_window >= max(1, int(smooth_window)):
        return peaks
    out: List[Dict[str, float]] = []
    for p in peaks:
        width = float(p.get("fwhm") or 0.0)
        centre = float(p.get("x_centroid") or p.get("x") or 0.0)
        expect = scale * math.sqrt(max(centre, 1.0))
        if width <= AUTO_RESOLVE_FWHM_FACTOR * max(expect, 1.0):
            out.append(p)
            continue
        lo, hi = centre - 1.7 * width, centre + 1.7 * width
        try:
            i0 = min(i for i, e in enumerate(energies) if e >= lo)
            i1 = max(i for i, e in enumerate(energies) if e <= hi)
        except ValueError:
            out.append(p)
            continue
        if i1 - i0 < 8:
            out.append(p)
            continue
        inner = spectrum_peak_list(
            list(energies[i0:i1 + 1]), list(ys[i0:i1 + 1]), None,
            smooth_window=sub_window, min_snr=AUTO_PEAK_MIN_SNR)
        keep: List[Dict[str, float]] = []
        floor = max(float(p.get("height") or 0.0) * AUTO_RESOLVE_MIN_SHARE, 1e-9)
        for q in sorted(inner, key=lambda k: float(k.get("x_centroid") or k.get("x") or 0.0)):
            # a maximum inside the complex only counts when it carries a real part
            # of it - a ripple of the noise under the hump is not a peak
            if float(q.get("height") or 0.0) < floor:
                continue
            if float(q.get("snr") or 0.0) < AUTO_RESOLVE_MIN_SNR:
                continue
            qx = float(q.get("x_centroid") or q.get("x") or 0.0)
            if keep and abs(qx - float(keep[-1].get("x_centroid")
                                      or keep[-1].get("x") or 0.0)) < 1.0:
                continue
            item = dict(q)
            item["from_complex"] = centre
            keep.append(item)
        if len(keep) < 2:
            out.append(p)
            continue
        out.extend(keep)
    return out


def auto_detect_local_baseline_peaks(
    peaks: List[Dict[str, float]],
    energies: List[float],
    ys: List[float],
    smooth_window: int,
) -> List[Dict[str, float]]:
    """The maxima that a wide baseline hides on the flank of a strong complex.

    The search the app uses measures every maximum against a rolling median over
    about 130 keV. Over a Compton continuum that is the right baseline. In the
    first hundred keV of a sample with a strong X-ray complex it is the wrong
    one: there the median IS the complex, so everything to the right of it sits
    below the baseline and no maximum there passes the search, however clear it
    is in the plot. An old uranium sample is that case: its U K X-rays reach to about
    115 keV, and the 143,8 keV line of U-235, the shoulder between that complex
    and the 185,7 keV line, was measured against a baseline of 506 counts while
    the continuum beside it is about 380. The strongest line of the whole upper
    half of that spectrum dropped out of the inventory.

    So the same search runs a second time with a baseline of
    AUTO_LOCAL_BASELINE_KEV: wide enough that it does not follow a peak of its own
    width, narrow enough to follow the continuum beside a strong complex. Taken
    over are only maxima that stand clear of the peaks already found and that are
    signals (AUTO_LOCAL_BASELINE_MIN_SNR) on that local continuum. Heights and
    widths of the peaks the first pass found stay as they are; this pass adds what
    the wide baseline swallowed, it does not re-measure the rest."""
    if AUTO_LOCAL_BASELINE_KEV <= 0.0 or len(energies) < 32 or not peaks:
        return peaks
    bin_w = (float(energies[-1]) - float(energies[0])) / max(1, len(energies) - 1)
    if bin_w <= 0.0:
        return peaks
    bins = int(max(AUTO_LOCAL_BASELINE_MIN_BINS,
                   min(401, AUTO_LOCAL_BASELINE_KEV / bin_w)))
    if bins >= 401:
        return peaks
    near = spectrum_peak_list(
        energies, ys, None,
        smooth_window=max(1, int(smooth_window)),
        baseline_bins=bins,
        min_snr=max(AUTO_PEAK_MIN_SNR, AUTO_LOCAL_BASELINE_MIN_SNR))
    taken: List[Dict[str, float]] = [dict(p) for p in peaks]
    added = 0
    for q in sorted(near, key=lambda k: float(k.get("x_centroid") or k.get("x") or 0.0)):
        qx = float(q.get("x_centroid") or q.get("x") or 0.0)
        q_w = float(q.get("fwhm") or 0.0)
        if qx <= 0.0:
            continue
        crowded = False
        for p in taken:
            px = float(p.get("x_centroid") or p.get("x") or 0.0)
            pw = float(p.get("fwhm") or 0.0)
            if abs(qx - px) <= max(AUTO_LOCAL_BASELINE_GAP_KEV,
                                   0.75 * max(q_w, pw, 1.0)):
                crowded = True
                break
        if crowded:
            continue
        item = dict(q)
        item["local_baseline_keV"] = bins * bin_w
        taken.append(item)
        added += 1
    if not added:
        return peaks
    taken.sort(key=lambda k: float(k.get("x_centroid") or k.get("x") or 0.0))
    return taken


def auto_detect_nuclide_lines(key: str) -> List[Tuple[float, float]]:
    """(energy, relative strength 0..1) of the gamma lines of one nuclide.

    Basis is the line set the app also evaluates with: BIPM intensities
    (percent per 100 decays, from AUTO_LINE_MIN_INTENSITY) and, where no table
    exists, the nuclide list with its relative amplitudes. A known line without
    a stored intensity counts as medium strong - otherwise a nuclide with one
    single handed-down line would always look like a one-line lucky hit.

    NUCLIDE_SIGNAL_LINES overrides all of it for the nuclides it names: their
    signals in a scintillation spectrum are exactly the lines listed there. Am-241
    is that case - one signal, 59,54 keV - so the pattern machinery of Auto Detect
    3b never looks for Am-241 lines it does not have, and no peak row of Am-241 is
    pulled down by lines this detector does not show as peaks of their own."""
    override = NUCLIDE_SIGNAL_LINES.get(key)
    if override:
        return sorted((float(e), float(a)) for e, a in override)
    per_cent: Dict[float, float] = {}
    for e, p in (NUCLIDE_LINE_INTENSITY.get(key) or {}).items():
        try:
            e_f, p_f = float(e), float(p)
        except (TypeError, ValueError):
            continue
        if p_f >= AUTO_LINE_MIN_INTENSITY and e_f >= AUTO_LINE_MIN_ENERGY:
            per_cent[e_f] = per_cent.get(e_f, 0.0) + p_f
    amps = [(float(e), float(a)) for e, a in (NUCLIDE_RELAMP.get(key) or [])
            if float(e) >= AUTO_LINE_MIN_ENERGY and float(a) > 0.0]
    if not per_cent:
        per_cent = {e: a for e, a in amps}
    else:
        ref = max(per_cent.values())
        for e, a in amps:
            if any(abs(e - o) <= NUCLIDE_LINE_MATCH_TOL for o in per_cent):
                continue
            per_cent[e] = a * ref
    for e in (NUCLIDES.get(key) or []):
        e_f = float(e)
        if e_f < AUTO_LINE_MIN_ENERGY:
            continue
        if any(abs(e_f - o) <= NUCLIDE_LINE_MATCH_TOL for o in per_cent):
            continue
        per_cent[e_f] = 0.5 * max(per_cent.values(), default=1.0)
    if not per_cent:
        return []
    keep = sorted(per_cent.items(), key=lambda t: (-t[1], t[0]))[:AUTO_MAX_LINES]
    top = max(p for _e, p in keep) or 1.0
    return sorted(((e, p / top) for e, p in keep), key=lambda t: t[0])


def chain_strong_signals(key: object, variant: object) -> Tuple[float, ...]:
    """The named signal lines of one chain variant; () when the variant names none."""
    return CHAIN_STRONG_SIGNALS.get((str(key or ""), str(variant or "")), ())


def auto_group_strong(g: Dict[str, object]) -> bool:
    """Is this line group a strong line of its candidate?

    A candidate that names its signal lines (CHAIN_STRONG_SIGNALS) is strong on those
    and only on those. Every other candidate keeps the amplitude rule of V0.13."""
    named = g.get("strong_named")
    if named is not None:
        return bool(named)
    return float(g.get("wsum") or 0.0) >= AUTO_STRONG_REL_AMP

def auto_detect_line_groups(
    lines: List[Tuple[float, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
    xray_lines: Sequence[float] = (),
    strong_signals: Sequence[float] = (),
) -> List[Dict[str, object]]:
    """Line groups of a candidate: lines nearer than 0.8 x FWHM are one group.

    In a NaI(Tl)/CsI(Tl) spectrum neighbouring lines merge into one blob, so
    the group centroid is compared with the measured blob, not each single
    line. Groups below AUTO_MIN_REL_AMP, or outside the measured axis, are out.

    V0.19: `xray_lines` are the characteristic X-ray energies this decay itself
    produces (NUCLIDE_XRAY_COMPLEMENTS - Cs137 -> BaX). A group built on such a
    line is flagged "xray" and carries that flag through the whole evaluation:
    it is searched with the wider low-energy reach described there, it is not
    held against the nuclide when the spectrum does not show it, and a found one
    counts as the second line of the pattern.
    """
    fused = fuse_chain_groups([("", float(e), float(a)) for e, a in lines],
                              model, fuse_factor=0.8)
    groups = [g for g in fused
              if float(g["wsum"]) >= AUTO_MIN_REL_AMP and axis_lo <= float(g["cen"]) <= axis_hi]
    xrefs = [float(e) for e in (xray_lines or ())]
    named = [float(e) for e in (strong_signals or ())]
    for g in groups:
        g["xray"] = bool(xrefs) and any(abs(float(g["cen"]) - e) <= 1.0 for e in xrefs)
        if named:
            g["strong_named"] = any(abs(float(le) - e) <= CHAIN_STRONG_SIGNAL_TOL_KEV
                                    for le, _a in (g.get("lines") or []) for e in named)
    return groups


def auto_detect_match_window(peak: Dict[str, float], model: Optional[ResolutionModel]) -> float:
    """Match window at a measured peak: about one measured width around its centre.

    The model width alone is too narrow - a wide blob (multiplet, Compton
    shoulder) is as wide as it is measured. V0.14 widens the window to
    AUTO_MATCH_FWHM_FACTOR x the measured width: a line that sits inside the
    width of the blob that carries it is on that peak, and the table prints the
    distance instead of dropping the candidate. The window stays bounded by a
    share of the energy and by AUTO_TOLERANCE_MAX, so a giant hill at 2 MeV does
    not swallow half a chain; at low energies it stays small."""
    e = max(float(peak["x_centroid"]), 1.0)
    f_model = (model.fwhm(e) if model is not None else None) or 0.0
    # the measured width decides; the model width only stands in when nothing was
    # measured. Taking the larger of both inflates the window at high energies
    # until a line 36 keV away still "matches" - that is the axis question, and
    # the axis note is the honest place to answer it (see auto_detect_axis_note_variant)
    f = float(peak.get("fwhm") or 0.0) or float(f_model)
    if peak.get("from_complex") is not None and f_model > f:
        # V0.16: one exception. A maximum that the census separated out of a complex
        # is a piece of a blob, and its half-maximum width is the width of the ripple
        # that separated it - not the width this detector really has at that energy.
        # For such a piece the instrument width is the floor.
        f = f_model
    # V0.16e: a maximum that is measurably broader than the instrument (a multiplet,
    # a Compton hill) cannot be judged by a window of a few keV - a line 6 keV away
    # from a 20 keV wide hill is inside it, and the table prints the distance. The
    # window therefore never falls below half the measured width, and never exceeds
    # 0.9 x the measured width, AUTO_TOLERANCE_MAX or 10 % of the energy.
    floor = AUTO_TOLERANCE_SPAN * e
    if f_model > 0.0 and float(f) >= 1.5 * float(f_model):
        # only a maximum that is measurably wider than this detector can be has the
        # floor of half its own width; an ordinary resolved peak keeps its window
        floor = max(floor, AUTO_MATCH_MIN_WIDTH_SHARE * float(f))
    return max(2.0, min(AUTO_MATCH_FWHM_FACTOR * float(f), AUTO_TOLERANCE_MAX, floor))


def auto_detect_snr_quality(snr: float) -> float:
    """Significance of a measured maximum from its integrated SNR (0..1).

    A photopeak with an integrated SNR of 200 is a different kind of evidence
    than a 3.5-SNR ripple on the Compton continuum, and a score that ignores
    that puts both on the same line. The term saturates: SNR 8 -> 0.18,
    15 -> 0.39, 30 -> 0.66, 60 -> 0.90, 100 and above -> 1.0."""
    try:
        value = float(snr)
    except (TypeError, ValueError):
        return 0.0
    if value <= AUTO_PEAK_MIN_SNR:
        return 0.0
    return max(0.0, min(1.0, 1.0 - math.exp(-(value - AUTO_PEAK_MIN_SNR) / AUTO_PEAK_Q_SCALE)))


def auto_detect_peak_quality(peak: Optional[Dict[str, float]]) -> float:
    """Significance of one measured peak (see auto_detect_snr_quality)."""
    if peak is None:
        return 0.0
    return auto_detect_snr_quality(peak.get("snr") or 0.0)


def auto_apply_low_energy_weight(fraction: float) -> float:
    """Set the weight of a maximum under AUTO_XRAY_ENERGY for this run.

    0.35 is the value the scores are tuned for; 1.0 switches the rule off, which
    is what a spectrum needs whose nuclide of interest shows itself only below
    150 keV (Am-241 with 59.5 keV, Eu-152 with 121.8 keV, the L X-rays of
    uranium). With the rule off the low-energy maxima count in full, and the
    report says so on every page."""
    global AUTO_XRAY_WEIGHT, AUTO_XRAY_SCORE_CAP
    value = max(0.05, min(1.0, float(fraction)))
    AUTO_XRAY_WEIGHT = value
    AUTO_XRAY_SCORE_CAP = 100.0 if value >= 0.999 else 66.0
    return AUTO_XRAY_WEIGHT


def auto_detect_shield_fluorescence(
    energies: List[float], ys: List[float]
) -> Optional[Dict[str, object]]:
    """The broad Pb K X-ray hump of the shielding, measured on the net spectrum.

    The test is local and conservative (calibrated 18.12. on the TestSpektren):
    the mean level of the core window (55-110 keV) must stand above BOTH the
    left (35-55 keV) and the right (110-160 keV) shoulder by a real margin, and
    the excess must be a PLATEAU - at least AUTO_SHIELD_MIN_PLATEAU of the 2-keV
    bins above baseline + 2 sigma. A monotonic Compton continuum does not stand
    above both shoulders (La138, Cs137: rejected), and a single sharp peak on a
    flat continuum (Am-241 59.5 keV) never forms a plateau that wide. Fires on
    the spectra with the hump (K40 +109/Kanal, Kr85 +51, Lu176_10h +138 and the
    chain spectra). Returns the detail dict when the hump is there, None when it
    is not - when it is not, nothing about the low-energy region changes."""
    if not energies or not ys or len(energies) != len(ys) or len(ys) < 64:
        return None

    def _mean(lo: float, hi: float) -> Tuple[float, int]:
        vals = [float(ys[i]) for i in range(len(ys))
                if lo <= float(energies[i]) < hi]
        if not vals:
            return 0.0, 0
        return sum(vals) / len(vals), len(vals)

    left, n_left = _mean(*AUTO_SHIELD_LEFT_KEV)
    core, n_core = _mean(*AUTO_SHIELD_CORE_KEV)
    right, n_right = _mean(*AUTO_SHIELD_RIGHT_KEV)
    if n_core < 10 or n_left < 4 or n_right < 4:
        return None          # spectrum too short for the test - never flag it
    baseline = max(left, right)
    excess = core - baseline
    if excess < max(AUTO_SHIELD_MIN_EXCESS,
                    AUTO_SHIELD_MIN_EXCESS_SIG * math.sqrt(max(core, 0.0))):
        return None
    lo, hi = AUTO_SHIELD_CORE_KEV
    step = AUTO_SHIELD_BIN_KEV
    above = total = 0
    e = lo
    while e < hi:
        vals = [float(ys[i]) for i in range(len(ys))
                if e <= float(energies[i]) < e + step]
        if vals:
            m = sum(vals) / len(vals)
            total += 1
            if m > baseline + 2.0 * math.sqrt(max(m, 1.0)):
                above += 1
        e += step
    if total < 8 or above / total < AUTO_SHIELD_MIN_PLATEAU:
        return None
    return {
        "excess": float(excess),
        "core": float(core), "left": float(left), "right": float(right),
        "plateau": above / total,
        "detail": (f"core {core:.0f} vs shoulders {left:.0f}/{right:.0f} "
                   f"counts/channel, {100.0 * above / total:.0f} % plateau"),
    }


def _auto_shield_strip_unanchored(
    res: Dict[str, object], key: object,
    peaks: List[Dict[str, float]], model: Optional[ResolutionModel],
) -> bool:
    """True when this candidate only proves itself on the shield-fluorescence hump.

    Anchored = at least one solid maximum (SNR >= AUTO_STRONG_PEAK_SNR) above
    AUTO_XRAY_ENERGY among its own hits - a U chain with its 295/352/609 keV
    lines, Cs-137 with 662, Lu-176 with 306. X-ray-complement candidates (the Lu
    K complex) are anchored by their parent's own strong lines instead."""
    hits = list(res.get("matched") or []) + list(res.get("in_blob") or [])
    if not hits:
        return False
    for h in hits:
        if (float(h.get("x") or 0.0) >= AUTO_XRAY_ENERGY
                and float(h.get("snr") or 0.0) >= AUTO_STRONG_PEAK_SNR):
            return False
    if str(key) in XRAY_SUPPLEMENT_KEYS:
        parent = next((p for p, s in NUCLIDE_XRAY_SUPPLEMENTS.items()
                       if str(s) == str(key)), None)
        if parent is not None:
            for pe, pa in (NUCLIDE_RELAMP.get(parent) or []):
                pe, pa = float(pe), float(pa)
                if pa < AUTO_STRONG_REL_AMP or pe < AUTO_XRAY_ENERGY:
                    continue
                tol = max(2.0, 0.5 * float(model.fwhm(pe)) if model else 0.0)
                if any(abs(float(p.get("x_centroid") or 0.0) - pe) <= tol
                       for p in peaks if not bool(p.get("weak"))):
                    return False
    return True


def auto_detect_resolution_model(
    peak_list: List[Dict[str, float]], args: argparse.Namespace
) -> ResolutionModel:
    """Width model for the match windows (never a fit, only a median).

    The inventory contains noise ridges and wide Compton hills. A two-point fit
    on that would pull the model down to a few keV and make every window too
    narrow, until a candidate's own main line no longer finds its own peak. So:
    only peaks whose measured width plausibly matches the expected resolution,
    median instead of a fit, exponent 0.5 stays."""
    model = ResolutionModel(float(args.fwhm_at), float(args.fwhm_ref),
                            float(args.fwhm_exponent))
    default = ResolutionModel(float(args.fwhm_at), float(args.fwhm_ref),
                              float(args.fwhm_exponent))
    global AUTO_REF_MODEL
    AUTO_REF_MODEL = default      # V0.19a: nominal resolution, never moved by the median
    pts = []
    for p in peak_list:
        if float(p["fwhm"]) <= 0.0 or float(p["snr"]) < 20.0:
            continue
        expect = float(default.fwhm(float(p["x_centroid"]))) or 0.0
        if expect <= 0.0:
            continue
        ratio = float(p["fwhm"]) / expect
        if not (0.5 <= ratio <= 2.0):
            continue
        pts.append(p)
    if len(pts) < 2:
        return model
    refs = [float(p["fwhm"]) * (float(args.fwhm_ref) / max(float(p["x_centroid"]), 1.0)) ** 0.5
            for p in pts]
    model.fwhm_ref = max(2.0, median(refs))
    model.exponent = 0.5
    model.measured = [(float(p["x_centroid"]), float(p["fwhm"])) for p in pts]
    return model


def _group_line_distance(
    group: Dict[str, object], x: float, nearest_member: bool
) -> Tuple[float, float]:
    """Which line of a group a measured peak is compared with, and how far it is.

    A group of neighbouring lines (1729,6 + 1764,5 keV read as one blob at 1758,9) is
    normally compared with its intensity centroid - that is what the peak really is.
    The fingerprint look asks the sharper question: a maximum that sits on 1729,6 within
    0,3 keV is ON that line of the series, and blaming it for a distance of 29,6 keV -
    the distance to the point where two table intensities add up - was a bookkeeping
    mistake, not a measurement (V0.21, a natural mineral sample: mean distance 18,7 keV)."""
    cen = float(group.get("cen") or 0.0)
    if nearest_member:
        members = [float(le) for le, _a in (group.get("lines") or [])]
        if len(members) > 1:
            pick = min(members, key=lambda e: abs(x - e))
            return pick, abs(x - pick)
    return cen, abs(x - cen)


def auto_detect_match_peaks(
    groups: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    *,
    fingerprint: bool = False,
) -> Dict[str, object]:
    """Step 2/3 core: assign the candidate's line groups to peaks - on the axis
    exactly as it is.

    No axis shift and no fit: a line that would need a shift is listed with its
    distance (delta) and stays where it is. The assignment starts at the measured
    peak - every peak gets the line group that sits closest to it (window
    normalised, line strength breaks a tie), and one group stays on one peak.
    Ranking the groups first used to let a strong group 5 keV away grab a peak
    that a nearer group was sitting on, and the peak then looked like no match.
    A group that lies inside a peak clearly wider than the resolution counts as
    'in that blob': the multiplet cannot be resolved, but it is present, so the
    group is not 'missing'.

    V0.22: fingerprint=True is the chain reading. A series is judged by its
    fingerprint, and the fingerprint already has one agreed window: the presence test
    of auto_detect_chain_fingerprint asks 1.5 match windows and allows the candidate's
    own axis note. Auto Detect may not answer "is this line of the series there?" with
    two different windows - so the chain look uses the presence window, prints the
    distance, and measures a fused group against the member line the peak sits on.
    Single nuclides are never called with fingerprint=True: they have no must-lines and
    no fingerprint, and their window, distances and scores stayed exactly as in V0.21.
    """
    peak_at = {int(p["idx"]): p for p in peaks}
    strong_total = sum(1 for g in groups if auto_group_strong(g))
    matched: List[Dict[str, object]] = []
    in_blob: List[Dict[str, object]] = []
    claimed: set = set()
    group_line = bool(fingerprint and AUTO_FINGERPRINT_GROUP_LINE)

    if groups and peaks:
        # alle paarweisen Naechsten: (relativer Abstand, -Linienstaerke, Gruppe, Peak)
        pairs: List[Tuple[float, float, int, int]] = []
        for gi, g in enumerate(groups):
            for p in peaks:
                pi = int(p["idx"])
                if float(p["snr"]) < AUTO_PEAK_MIN_SNR:
                    continue
                tol = auto_detect_match_window(p, model)
                win = max(tol, 0.5 * float(p.get("fwhm") or 0.0))
                _pick, d = _group_line_distance(g, float(p["x_centroid"]), group_line)
                if d > win:
                    continue
                f_model = model.fwhm(float(p["x_centroid"])) if model is not None else None
                if f_model and float(p["fwhm"]) < AUTO_SPIKE_FRACTION * float(f_model):
                    continue      # higher than wide: noise ridge, no resolvable peak
                pairs.append((d / max(tol, 1e-9), -float(g["wsum"]), gi, pi))
        pairs.sort(key=lambda t: (t[0], t[1], t[2], t[3]))
        used_groups: set = set()
        for _rel, _neg, gi, pi in pairs:
            if gi in used_groups or pi in claimed:
                continue
            used_groups.add(gi)
            claimed.add(pi)
            g = groups[gi]
            p = peak_at[pi]
            tol = auto_detect_match_window(p, model)
            win = max(tol, 0.5 * float(p.get("fwhm") or 0.0))
            pick, d = _group_line_distance(g, float(p["x_centroid"]), group_line)
            matched.append({
                "group": g, "label": _compact_line_label(g["label"]),
                "cen_lit": float(g["cen"]), "wsum": float(g["wsum"]),
                "line_keV": pick, "x": float(p["x_centroid"]),
                "delta": float(p["x_centroid"]) - pick,
                # The window of a row stays the V0.21 match window: a peak score answers
                # "is this peak THIS line", and that answer may not be softened by the
                # presence window of the fingerprint (window_plain keeps the wider reach
                # for the tables, "tol" is what the score and the distance use).
                "abs_delta": d, "tol": tol, "window_plain": win,
                "snr": float(p["snr"]),
                "peak_idx": pi, "in_blob": False,
            })
        matched_ids = {id(m["group"]) for m in matched}
        for g in groups:
            if id(g) in matched_ids or float(g["wsum"]) < AUTO_MIN_REL_AMP:
                continue
            for m in matched:
                p = peak_at.get(int(m["peak_idx"]))
                if p is None:
                    continue
                pw = float(p.get("fwhm") or 0.0)
                mw = float((model.fwhm(float(m["x"])) if model is not None else None) or 0.0)
                if pw <= 0.0 or pw < 1.5 * mw:
                    continue      # a resolved peak is no multiplet
                if abs(_group_line_distance(g, float(m["x"]), group_line)[1]) <= AUTO_BLOB_LINE_SPAN * pw:
                    blob_pick, blob_d = _group_line_distance(g, float(m["x"]), group_line)
                    in_blob.append({
                        "group": g, "label": _compact_line_label(g["label"]),
                        "cen_lit": float(g["cen"]), "wsum": float(g["wsum"]),
                        "line_keV": blob_pick,
                        "x": float(m["x"]), "delta": float(m["x"]) - blob_pick,
                        "abs_delta": blob_d,
                        "tol": max(pw, 2.0), "window_plain": max(pw, 2.0),
                        "peak_idx": int(m["peak_idx"]),
                        "snr": float(p.get("snr") or 0.0), "in_blob": True,
                    })
                    break

    # V0.19: a characteristic X-ray line of this very decay (Cs137 -> BaX) that the
    # normal assignment left without a peak is looked for once more, with the wider
    # reach described at NUCLIDE_XRAY_COMPLEMENTS. The bottom of an axis is its
    # least reliable part, and a K-roentgen line the tables put at 37 keV shows up
    # as a maximum whose centre sits several keV away from it. Only a solid maximum,
    # only one wide enough to hold that distance - and the distance stays printed.
    assigned_groups = {id(m["group"]) for m in matched} | {id(b["group"]) for b in in_blob}
    for g in groups:
        if not bool(g.get("xray")) or float(g["wsum"]) < AUTO_STRONG_REL_AMP:
            continue
        if id(g) in assigned_groups:
            continue
        best_x: Optional[Dict[str, object]] = None
        for p in peaks:
            pi = int(p["idx"])
            if pi in claimed or bool(p.get("weak")):
                continue
            if float(p.get("snr") or 0.0) < AUTO_PEAK_MIN_SNR:
                continue
            tol = max(auto_detect_match_window(p, model),
                      min(AUTO_XRAY_COMPANION_WINDOW_KEV,
                          AUTO_XRAY_COMPANION_WIDTH_FACTOR * float(p.get("fwhm") or 0.0)))
            d = abs(float(p["x_centroid"]) - float(g["cen"]))
            if d > tol:
                continue
            if best_x is not None and d >= float(best_x["abs_delta"]):
                continue
            best_x = {"group": g, "label": _compact_line_label(g["label"]),
                      "cen_lit": float(g["cen"]), "wsum": float(g["wsum"]),
                      "line_keV": float(g["cen"]),
                      "x": float(p["x_centroid"]),
                      "delta": float(p["x_centroid"]) - float(g["cen"]),
                      "abs_delta": d, "tol": tol,
                      "window_plain": auto_detect_match_window(p, model),
                      "snr": float(p.get("snr") or 0.0),
                      "peak_idx": pi, "in_blob": False, "xray_companion": True}
        if best_x is not None:
            claimed.add(int(best_x["peak_idx"]))
            matched.append(best_x)

    strong_matched = sum(1 for m in matched if auto_group_strong(m["group"]))
    in_blob_strong = sum(1 for b in in_blob if auto_group_strong(b["group"]))
    covered = {id(m["group"]) for m in matched} | {id(b["group"]) for b in in_blob}
    unmatched_strong = [str(g["label"]) for g in groups
                        if auto_group_strong(g) and id(g) not in covered]
    # V0.22 (chain reading): the fingerprint question, asked exactly once.
    # auto_detect_chain_fingerprint already asks "is a maximum of the census standing at
    # this line at all?" with 1.5 match windows, a weak maximum included and the
    # candidate's own axis note allowed. The completeness term has to answer the same
    # question the same way - V0.21 answered it twice, with two windows, and wrote a
    # line as "missing strong line" that its own fingerprint test had just admitted as
    # present (a natural mineral sample: 242,0 keV, 2,8 keV outside its window, 16 points and the score
    # line lost). A line found this way is SHOWN, not claimed: it restores the missing
    # line, but it earns no peak score, no cover and no peak bonus - a maximum that far
    # off the line is a sign of the series, not a proof of it. Peaks already claimed by
    # this candidate are not counted twice (AUTO_SIGNAL_PER_PEAK stays in force).
    seen_lines: List[Dict[str, object]] = []
    if fingerprint and peaks:
        taken = {int(m["peak_idx"]) for m in matched} | {int(b["peak_idx"]) for b in in_blob}
        for g in groups:
            if not auto_group_strong(g) or id(g) in covered:
                continue
            best: Optional[Tuple[float, Dict[str, float], float]] = None
            for p in peaks:
                pi = int(p["idx"])
                if pi in taken:
                    continue
                pick, dist = _group_line_distance(g, float(p["x_centroid"]), group_line)
                window = max(auto_detect_match_window(p, model) * AUTO_CHAIN_FINGERPRINT_FLANK, 1.0)
                if dist > window:
                    continue
                if best is None or dist < best[0]:
                    best = (dist, p, pick)
            if best is not None:
                taken.add(int(best[1]["idx"]))
                seen_lines.append({
                    "group": g, "label": _compact_line_label(g["label"]),
                    "line_keV": best[2], "cen_lit": float(g["cen"]),
                    "x": float(best[1]["x_centroid"]), "peak_idx": int(best[1]["idx"]),
                    "abs_delta": best[0], "snr": float(best[1].get("snr") or 0.0),
                    "weak": bool(best[1].get("weak")),
                })
    seen_missing = [str(g["label"]) for g in groups
                    if auto_group_strong(g) and id(g) not in covered
                    and not any(id(s["group"]) == id(g) for s in seen_lines)]
    claimed_peaks = sorted({int(m["peak_idx"]) for m in matched}
                           | {int(b["peak_idx"]) for b in in_blob})
    # V0.16c: what the series promises against what it shows. The relative amplitude
    # in the scheme tables is the intensity of the line against the strongest line of
    # that series, so a line at 0.42 (Pb-214 351,9 keV in the U-238 series) is a line
    # an equilibrium sample cannot hide. Those lines are the carriers of the series.
    # ... and a series is only owed what this measurement could show: the carriers
    # above the reach of the spectrum (no solid maximum anywhere at or above that
    # energy) are not held against it. In a weak Th-232 measurement without a single
    # solid peak above 400 keV the Tl-208 line at 2614 keV cannot be demanded.
    reach = max([float(p["x_centroid"]) for p in peaks
                 if float(p.get("snr") or 0.0) >= AUTO_CHAIN_CARRIER_MIN_SNR
                 and not bool(p.get("weak"))] or [0.0])
    carriers = [g for g in groups if float(g["wsum"]) >= AUTO_CHAIN_CARRIER_AMP
                and float(g["cen"]) <= reach]
    out_of_reach = sum(1 for g in groups if float(g["wsum"]) >= AUTO_CHAIN_CARRIER_AMP
                       and float(g["cen"]) > reach)
    promised = sum(float(g["wsum"]) for g in carriers)
    # A carrier is only found where a real maximum stands: a line the series owes
    # at 82 % of its own strongest line cannot be carried by a five-count ripple at
    # SNR 3 in the Compton continuum (that is how U-238 [sec] looked complete in the
    # an old uranium sample: 609,3 keV on a 5,3 count bump). Solid peaks only.
    def _solid(hit: Dict[str, object]) -> bool:
        return float(hit.get("snr") or 0.0) >= AUTO_CHAIN_CARRIER_MIN_SNR
    found_ids = {id(m["group"]) for m in matched if _solid(m)}
    found_ids |= {id(b["group"]) for b in in_blob if _solid(b)}
    # V0.22: the carriers stay what they were. A line the fingerprint admits as present
    # (seen_lines above) is shown, and that is what the completeness of the series
    # counts - but a carrier is the intensity a series owes ON a peak of its own, and a
    # maximum 14 keV off the line is not that. Measured over the 16 test spectra: counting
    # shown lines as carriers weakens the fingerprint ruling itself - U-235 [chem-sptd]
    # in the La-138 spectrum went from "0 of 3 carriers, ruled out" to a chain that owns
    # the 171,1 keV peak. The carrier guard is the strict part of the fingerprint test;
    # it is left untouched.
    found_carriers = [g for g in carriers if id(g) in found_ids]
    found_amp = sum(float(g["wsum"]) for g in found_carriers)
    missing_carriers = [f"{float(g['cen']):.1f} keV" for g in carriers if id(g) not in found_ids]
    return {
        "groups_total": len(groups),
        "groups": groups,
        "strong_total": strong_total,
        "matched": matched,
        "in_blob": in_blob,
        "matched_count": len(matched),
        "in_blob_count": len(in_blob),
        "strong_matched": strong_matched,
        "in_blob_strong": in_blob_strong,
        "unmatched_strong": unmatched_strong,
        "seen_lines": seen_lines,
        "seen_missing": seen_missing,
        "seen_count": len(seen_lines),
        "claimed_peaks": claimed_peaks,
        "carrier_count": len(carriers),
        "carrier_found": len(found_carriers),
        "carrier_promised": float(promised),
        "carrier_share": (found_amp / promised) if promised > 0.0 else 1.0,
        "carrier_missing": missing_carriers,
        "carrier_out_of_reach": int(out_of_reach),
        "carrier_reach_keV": float(reach),
        "fingerprint": bool(fingerprint),
        "fingerprint_flank": (AUTO_CHAIN_FINGERPRINT_FLANK if fingerprint else 1.0),
    }


def auto_detect_pattern_confidence(strong_total: int) -> float:
    """How much a pattern can prove: one line is a hint, four lines are a print."""
    return min(1.0, 0.35 + 0.15 * max(0, int(strong_total)))


def auto_detect_line_peak_quality(peak: Optional[Dict[str, float]]) -> float:
    """How much a hit on this peak is worth in the pattern question.

    A strong line on a prominent photopeak is an argument, a strong line on a
    small bump is less. Two rules, both about weight and neither about origin: a
    maximum under AUTO_XRAY_ENERGY counts AUTO_XRAY_WEIGHT of a peak (the region
    is where the tables put a strong line for hundreds of nuclides, so it must
    not decide a candidate), and a maximum near 511 keV counts
    AUTO_ANNIHILATION_WEIGHT (it appears around every high-energy source). What
    sits under such a maximum is not claimed - the score only says how much the
    app trusts it as evidence."""
    if peak is None:
        return 1.0
    try:
        energy = float(peak.get("x_centroid") or peak.get("x") or 0.0)
    except (TypeError, ValueError):
        return 1.0
    if AUTO_XRAY_WEIGHT < 0.999 and 0.0 < energy < AUTO_XRAY_ENERGY:
        return AUTO_XRAY_WEIGHT
    if abs(energy - AUTO_ANNIHILATION_KEV) <= AUTO_ANNIHILATION_TOL:
        # 511 keV comes from pair production in the shielding around any
        # high-energy source (Co-60, Na-22 in the background) - it is there
        # whether the sample holds a nuclide or not
        return AUTO_ANNIHILATION_WEIGHT
    return 1.0


def _auto_strong_hit_rank(hit: Dict[str, object]) -> Tuple[float, float, float]:
    """Which strong line one maximum stands for.

    Order: a resolved match before a blob hit, the stronger line before the
    weaker one, the closer before the further. Used to give every maximum of the
    inventory at most one strong line of a candidate (AUTO_SIGNAL_PER_PEAK)."""
    return (1.0 if bool(hit.get("in_blob")) else 0.0,
            -max(float(hit.get("wsum") or 0.0), 0.0),
            float(hit.get("abs_delta") or 0.0) / max(float(hit.get("tol") or 1.0), 1e-9))


def auto_sharp_low_peak(peak_at: Dict[int, Dict[str, float]],
                        strong_hits: List[Dict[str, object]]) -> bool:
    """Does the one strong line of this candidate sit on a resolution-shaped photopeak?

    V0.19a: measured width within the band of the nominal resolution, on a maximum that
    is solid by itself. A blob (broader than the instrument) and a spike (narrower) both
    answer no, so the low-band ceiling of V0.16 keeps its meaning where it was built."""
    if not strong_hits:
        return False
    peak = peak_at.get(int(strong_hits[0]["peak_idx"])) or {}
    width = float(peak.get("fwhm") or 0.0)
    if width <= 0.0 or AUTO_REF_MODEL is None:
        return False
    nominal = float(AUTO_REF_MODEL.fwhm(float(peak.get("x_centroid") or 0.0)) or 0.0)
    if nominal <= 0.0:
        return False
    if not (AUTO_XRAY_SHARP_FWHM_MIN <= width / nominal <= AUTO_XRAY_SHARP_FWHM_MAX):
        return False
    return float(peak.get("snr") or 0.0) >= AUTO_XRAY_SHARP_SNR


def auto_detect_score_candidate(
    res: Dict[str, object],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
) -> Dict[str, object]:
    """Candidate score 0..100 - how much of THIS spectrum the candidate explains.

      35 %  evidence : how good the candidate's own hits are - the line-weighted
                    mean of the peak scores its strong lines reach on
                    significant peaks. This is the term that decides: a strong
                    line on a dominant photopeak is worth more than six lines
                    that each land on a ripple of the continuum.
      25 %  complete : how many of its own strong lines were found on peaks
      15 %  cover    : share of the significant peak weight (height x width,
                    X-ray complexes damped, one peak capped) that it claims
      15 %  amplitude: promised line strengths against measured peak heights
                    (decades, gross by nature - it is about the order)
      10 %  position : how well the hits sit in their windows

    On top of the 100-point base: +6 for every one of the three biggest peaks
    of the spectrum it carries (max +12), +6 for every solid peak beyond the
    first (max +12), +10 when every strong line it has was found.
    Off: -8 for every strong line that should be there and is not (max -24).
    Ceilings: a candidate whose strong lines sit on no peak stays under
    AUTO_NO_LINE_CAP, one single strong line of several stays under
    AUTO_ONE_LINE_CAP, a candidate that only lives on the X-ray complexes of
    the setup likewise. A peak that carries two candidates is claimed once: the
    greedy pass gives it to the stronger line group.
    """
    peak_at = {int(p["idx"]): p for p in peaks}
    solid = [p for p in peaks if not bool(p.get("weak"))]
    base_peaks = solid or peaks
    total_w = sum(auto_detect_peak_weight(p) for p in base_peaks) or 1e-9

    groups_total = int(res.get("groups_total") or 0)
    strong_total = int(res.get("strong_total") or 0)
    matched_count = int(res.get("matched_count") or 0)
    blob_count = int(res.get("in_blob_count") or 0)
    all_cov = ((matched_count + blob_count) / groups_total) if groups_total else 0.0

    hits = list(res.get("matched") or []) + list(res.get("in_blob") or [])
    strong_hit_list = [m for m in hits if auto_group_strong(m["group"])]
    # V0.16: one maximum completes at most ONE strong line of a candidate.
    # A blob wider than the resolution used to be credited with every line that
    # fell into it, so Am-241 "found" 33.2, 43.4 and 59.5 keV on one and the same
    # 49 keV maximum - completeness 1.00, candidate score 79, ahead of the uranium
    # chain that owns that maximum. Completeness counts signals, not lines that
    # happen to lie nearby; the blob still shows as what it is (a shared anchor).
    if AUTO_SIGNAL_PER_PEAK and strong_hit_list:
        best_on_peak: Dict[int, Dict[str, object]] = {}
        for m in strong_hit_list:
            pi = int(m["peak_idx"])
            cur = best_on_peak.get(pi)
            if cur is None or _auto_strong_hit_rank(m) < _auto_strong_hit_rank(cur):
                best_on_peak[pi] = m
        strong_hit_list = sorted(best_on_peak.values(), key=lambda m: float(m["cen_lit"]))
    strong_hits = len(strong_hit_list)
    res["strong_signals"] = strong_hits
    # V0.19: which lines this nuclide really has to show here. A strong line that
    # is characteristic Roentgen radiation of this very decay (NUCLIDE_XRAY_
    # COMPLEMENTS - Cs137 -> BaX) and that this measurement does not show is
    # neither evidence for the nuclide nor a line it owes: a encapsulated source
    # and the low-energy cut of the electronics hide it, and Auto Detect 3b is the
    # place that looks for it. Completeness, the pattern caps and the missing-line
    # penalty therefore count the CORE lines - everything the spectrum can show.
    hit_group_ids = {id(m["group"]) for m in hits}
    xray_groups = [g for g in (res.get("groups") or [])
                   if bool(g.get("xray")) and float(g["wsum"]) >= AUTO_STRONG_REL_AMP]
    xray_unmatched = [g for g in xray_groups if id(g) not in hit_group_ids]
    core_total = strong_total - len(xray_unmatched)
    res["strong_core"] = int(core_total)
    res["strong_core_hits"] = int(strong_hits)
    res["xray_total"] = int(len(xray_groups))
    res["xray_unmatched"] = int(len(xray_unmatched))
    cov_total = core_total if core_total > 0 else strong_total
    # V0.22 (chain reading): completeness and the missing-line penalty ask the
    # fingerprint question - "is a maximum of the census standing at this line at all?"
    # - and the window of that question is the one auto_detect_chain_fingerprint
    # already answers with: 1.5 match windows, a weak maximum included, this candidate's
    # own axis note allowed. auto_detect_match_peaks looked for exactly those lines and
    # collected them in res["seen_lines"]: SHOWN, not claimed - they restore the line,
    # they earn no peak score, no cover and no peak bonus. A single nuclide has no such
    # look; its completeness stays the strict completeness of V0.21.
    shown_extra = int(res.get("seen_count") or 0) if bool(res.get("fingerprint")) else 0
    signals_cov = strong_hits + shown_extra
    strong_cov = min(1.0, (signals_cov / cov_total) if cov_total else 0.0)
    # which peaks its strong lines actually sit on (cover, and nothing else)
    evidence = auto_detect_evidence_peaks(peaks)
    strong_peak_ids = sorted({int(m["peak_idx"]) for m in strong_hit_list})
    evidence_ids = [i for i in strong_peak_ids if i in evidence]
    cover_w = sum(auto_detect_peak_weight(peak_at[i]) for i in evidence_ids if i in peak_at)
    cover = min(1.0, cover_w / total_w)
    evidence_hits = len(evidence_ids)
    # V0.13 weighting kept: a hit on the low-energy complexes of the setup counts
    # AUTO_XRAY_WEIGHT (see auto_detect_line_peak_quality).
    strong_quality = sum(auto_detect_line_peak_quality(peak_at.get(int(m["peak_idx"])))
                         for m in strong_hit_list)
    strong_cov_w = min(1.0, strong_quality / cov_total) if cov_total else 0.0
    claimed_ids = [int(i) for i in (res.get("claimed_peaks") or [])]
    claimed_w = sum(auto_detect_peak_weight(peak_at[i]) for i in claimed_ids
                    if i in peak_at and not bool(peak_at[i].get("weak")))
    peak_cov = min(1.0, claimed_w / total_w)

    # V0.22 (chain reading): the position term used to be the weighted mean over
    # EVERY group a candidate reached - including the weak lines it only happened to
    # touch. In a spectrum with real peaks up to 1729 keV that punished the chain that
    # explains most of the inventory (a natural mineral sample: 23-30 keV distances at 1123,7 / 1246,6 /
    # 1388,3 / 1758,9 pulled mean_dist to 18,7 keV). A fingerprint is judged by how well
    # its OWN signal lines sit on the peaks; a weak line that is reached is printed in
    # the tables, but it does not drag the fingerprint term down. Single nuclides keep
    # the V0.21 behaviour: for a nuclide every line it shows is part of its pattern.
    fingerprint_view = bool(res.get("fingerprint"))
    delta_pool = (strong_hit_list
                  if (fingerprint_view and AUTO_FINGERPRINT_DELTA_STRONG and strong_hit_list)
                  else hits)
    wts = [float(m["wsum"]) * min(float(m["snr"]), 25.0) for m in delta_pool]
    wsum = sum(wts) or 1e-12
    rel_dist = (sum(w * (float(m["abs_delta"]) / max(float(m["tol"]), 1e-9))
                    for w, m in zip(wts, delta_pool)) / wsum) if delta_pool else 1.0
    delta_q = max(0.0, 1.0 - min(1.0, rel_dist))
    delta_basis = (f"{len(delta_pool)} strong line(s)" if delta_pool is strong_hit_list
                   else f"{len(delta_pool)} line group(s)")

    top_w = max((auto_detect_peak_number(p) for p in base_peaks), default=0.0) or 1e-9
    decades: List[float] = []
    for m in (res.get("matched") or []):
        p = peak_at.get(int(m["peak_idx"]))
        if p is None:
            continue
        a_pred = max(float(m["wsum"]), 1e-3)
        a_meas = max(auto_detect_peak_number(p) / top_w, 1e-3)
        decades.append(abs(math.log10(a_meas / a_pred)))
    amp_q = 0.0
    if decades:
        amp_q = max(0.0, 1.0 - (sum(decades) / len(decades)) / AUTO_AMP_SPREAD)

    # the three biggest peaks of this spectrum: they are where the sample shows
    # itself, so carrying one of them is worth a mark of its own
    ranked = sorted((p for p in base_peaks
                     if float(p.get("x_centroid") or 0.0) >= AUTO_XRAY_ENERGY),
                    key=lambda p: -auto_detect_peak_weight(p))[:max(1, int(AUTO_DOMINANT_PEAKS))]
    dominant_ids = {int(p["idx"]) for p in ranked}
    dominant_hits = sum(1 for i in evidence_ids if i in dominant_ids)
    dominant_bonus = min(AUTO_DOMINANT_CAP, AUTO_DOMINANT_BONUS * dominant_hits)

    solid_covered = sum(1 for i in claimed_ids
                        if i in peak_at and not bool(peak_at[i].get("weak")))
    pattern_conf = auto_detect_pattern_confidence(strong_total)
    # evidence term: the quality of this candidate's own hits (peak score of
    # every strong hit on a significant peak, weighted by the line strength)
    quality_view = dict(res)
    quality_sum = 0.0
    quality_w = 0.0
    for m in strong_hit_list:
        if int(m["peak_idx"]) not in evidence:
            continue
        w = max(float(m["wsum"]), 1e-3)
        quality_sum += w * auto_detect_hit_score(m, quality_view)
        quality_w += w
    hit_quality = (quality_sum / quality_w / 100.0) if quality_w > 0.0 else 0.0
    score = 100.0 * (AUTO_W_PATTERN * hit_quality
                     + AUTO_W_COMPLETE * strong_cov
                     + AUTO_W_COVER * cover
                     + AUTO_W_AMPLITUDE * amp_q + AUTO_W_DELTA * delta_q)
    # V0.16: does this candidate only live in the X-ray region under AUTO_XRAY_ENERGY?
    strong_low = bool(strong_hit_list) and all(
        0.0 < float((peak_at.get(int(m["peak_idx"])) or {}).get("x_centroid") or 0.0)
        < AUTO_XRAY_ENERGY for m in strong_hit_list)
    res["low_energy_only"] = strong_low
    xray_only = bool(AUTO_XRAY_WEIGHT < 0.999 and strong_total and strong_hits
                     and strong_cov_w <= AUTO_XRAY_WEIGHT * strong_cov + 1e-9)
    if strong_total and (strong_hits == 0 or evidence_hits == 0):
        # no significant peak of this spectrum carries a strong line of the
        # candidate: that is no evidence, whatever the rest of the arithmetic says
        score = min(score, AUTO_NO_LINE_CAP)
    elif xray_only:
        score = min(score, AUTO_ONE_LINE_CAP)   # a pattern made of X-ray complexes only
    elif strong_hits <= 1 and cov_total >= 3:
        score = min(score, AUTO_ONE_LINE_CAP)
    if cov_total <= 1:
        score = min(score, AUTO_SINGLE_LINE_CAP)   # one line this spectrum can show
    score += dominant_bonus
    evidence_claimed = sum(1 for i in claimed_ids if i in evidence)
    if evidence_claimed >= 2:
        score += min(AUTO_MULTI_PEAK_CAP,
                     AUTO_MULTI_PEAK_BONUS * (evidence_claimed - 1))
    # A candidate whose EVERY strong line is found on a peak is a complete
    # pattern - that completeness is worth a mark of its own, because a
    # candidate with six lines of which two are missing says less than one
    # with two lines, both there.
    complete = bool(cov_total >= AUTO_COMPLETE_PATTERN_LINES and strong_cov >= 0.999)
    if complete:
        score += AUTO_COMPLETE_PATTERN_BONUS
    # V0.14: a strong line that should show a peak and shows none is evidence
    # against the candidate - it costs points instead of being ignored. V0.19: an
    # X-ray complement of the decay that this spectrum does not show is not one of
    # those lines (cov_total leaves it out); Auto Detect 3b judges it, with the
    # softer AUTO_XRAY_MISSING_PENALTY.
    strong_missing = max(0, cov_total - signals_cov)
    score -= min(AUTO_MISSING_LINE_CAP, AUTO_MISSING_LINE_PENALTY * strong_missing)
    score = max(0.0, min(100.0, score))
    # V0.16: one single line, and that line in the X-ray region under
    # AUTO_XRAY_ENERGY. The region below 150 keV is where the tables put a strong
    # line for hundreds of nuclides (and where every alpha sample, every shielded
    # detector and every Compton continuum puts X-rays), so one line there is a
    # hint about a peak, not a proof of a nuclide. Such a candidate stays in the
    # tables and in the ranking, but it does not lead the offer list against a
    # pattern that reaches above that region: in an old uranium sample U-236 with its
    # one 49,5 keV line sat on the U K X-ray maximum of the sample and outranked
    # the uranium chain that owns it. A multi-line pattern in the same region
    # (Am-241 with 26/43/59 keV) is not covered by this rule - a pattern is what
    # makes a nuclide recognizable there.
    if strong_total <= 1 and strong_low and not auto_sharp_low_peak(peak_at, strong_hit_list):
        score = min(score, AUTO_XRAY_SINGLE_CAP)

    strong_deltas = [float(m["delta"]) for m in (res.get("matched") or [])
                     if auto_group_strong(m["group"])]
    axis_hint = median(strong_deltas) if len(strong_deltas) >= 3 else 0.0
    hint_spread = (max(strong_deltas) - min(strong_deltas)) if len(strong_deltas) >= 3 else 0.0
    # axis_guess: the shift this candidate would like to have (two anchors are
    # enough to guess it, three or more to show it in the report)
    axis_guess = median(strong_deltas) if len(strong_deltas) >= 2 else 0.0
    return {
        "score": score,
        "strong_cov": strong_cov,
        "strong_signals": strong_hits,
        "strong_line_hits": int(res.get("strong_matched") or 0) + int(res.get("in_blob_strong") or 0),
        "strong_cov_weighted": strong_cov_w,
        "complete_pattern": complete,
        "all_cov": all_cov,
        "peak_cov": peak_cov,
        "cover": cover,
        "cover_weight": cover_w,
        "hit_quality": hit_quality,
        "dominant_hits": dominant_hits,
        "evidence_hits": evidence_hits,
        "dominant_bonus": dominant_bonus,
        "strong_missing": strong_missing,
        "missing_penalty": min(AUTO_MISSING_LINE_CAP, AUTO_MISSING_LINE_PENALTY * strong_missing),
        "delta_q": delta_q,
        "delta_basis": delta_basis,
        "mean_dist": (sum(float(m["abs_delta"]) for m in delta_pool) / len(delta_pool)
                      if delta_pool else 0.0),
        "mean_dist_all": (sum(float(m["abs_delta"]) for m in hits) / len(hits)) if hits else 0.0,
        "amp_q": amp_q,
        "claimed_count": len(claimed_ids),
        "solid_covered": solid_covered,
        "peaks_total": len(peaks),
        "pattern_conf": auto_detect_pattern_confidence(strong_total),
        "axis_hint": axis_hint,
        "axis_guess": axis_guess,
        "hint_anchors": len(strong_deltas),
        "hint_spread": hint_spread,
    }


def auto_detect_hit_score(hit: Dict[str, object], res: Dict[str, object]) -> float:
    """Score 0..100 of ONE candidate for ONE signal.

    A score here answers a different question than the candidate score: not
    "does this candidate describe the whole spectrum" but "is THIS peak the
    line of THIS candidate". Four parts:
      45 %  how well the peak sits on the line (window-normalised distance)
      25 %  how significant the peak is (its integrated SNR - a dominant
            photopeak is stronger evidence than a ripple of the continuum)
      15 %  strength of the matched line
      15 %  signed pattern: + when the rest of the candidate's strong lines are
            present too, - when strong lines that should be here are missing
    A single strong line on a dominant peak therefore scores high - which is
    what Cs-137 (662 keV), K-40 (1461 keV) or Kr-85 (514 keV) deserve - while a
    candidate whose other lines are absent loses points. Caps are applied to
    the row: a weak maximum and a maximum under AUTO_XRAY_ENERGY never lead."""
    tol = max(float(hit.get("tol") or 1.0), 1e-9)
    match_q = 1.0 - min(1.0, float(hit.get("abs_delta") or 0.0) / tol)
    peak_q = auto_detect_snr_quality(hit.get("snr") or 0.0)
    strength = min(1.0, max(0.0, float(hit.get("wsum") or 0.0)))
    strong_total = int(res.get("strong_total") or 0)
    strong_hits = int(res.get("strong_matched") or 0) + int(res.get("in_blob_strong") or 0)
    # V0.19: a characteristic X-ray line of this very decay (Cs137 -> BaX) that the
    # first pass does not show is not held against the peak carrying the gamma
    # line. The low end of an axis is the least reliable part of a spectrum, and
    # Auto Detect 3b is the place that looks for such a line - there it costs the
    # softer AUTO_XRAY_MISSING_PENALTY. The pattern term of a peak score therefore
    # counts the CORE lines: everything this spectrum could show.
    core_total = int(strong_total if res.get("strong_core") is None
                     else (res.get("strong_core") or 0))
    strong_missing = max(0, core_total - strong_hits)
    pattern_signed = 0.0
    if core_total:
        pattern_signed = (strong_hits - AUTO_PATTERN_MISS_WEIGHT * strong_missing) / core_total
        pattern_signed = max(-1.0, min(1.0, pattern_signed))
    score = 100.0 * (AUTO_W_HIT_MATCH * match_q
                     + AUTO_W_HIT_PEAK * peak_q
                     + AUTO_W_HIT_LINE * strength
                     + AUTO_W_HIT_PATTERN * pattern_signed)
    return max(0.0, min(100.0, score))


def auto_detect_hit_row(
    cand: Dict[str, object], hit: Dict[str, object], res: Optional[Dict[str, object]] = None
) -> Dict[str, object]:
    """One row of the per-signal table: this candidate, this line, this peak.

    V0.14 fixes a real bug: a candidate that was looked at with its axis note
    (its own hits all sitting on one side of their lines) used to be scored
    against its PLAIN result, which has none of those hits - so its pattern
    support counted as zero and a Co-60 sitting 36 keV below the axis never
    reached the score line at its own two peaks. The row is now scored against
    the look that produced the hit."""
    view = res if isinstance(res, dict) else (cand.get("result") or {})
    return {
        "kind": str(cand.get("kind") or ""),
        "candidate": str(cand.get("label") or ""),
        "key": str(cand.get("key") or ""),
        "variant": str(cand.get("variant") or ""),
        "line": _compact_line_label(hit.get("label") or ""),
        "line_energy": float(hit.get("line_keV") or hit.get("cen_lit") or 0.0),
        "peak_energy": float(hit.get("x") or 0.0),
        "delta": float(hit.get("delta") or 0.0),
        "window": float(hit.get("tol") or 0.0),
        "strength": float(hit.get("wsum") or 0.0),
        "in_blob": bool(hit.get("in_blob")),
        "peak_quality": auto_detect_snr_quality(hit.get("snr") or 0.0),
        "score": auto_detect_hit_score(hit, view),
        "candidate_score": float(view.get("score") or 0.0),
    }


_CHAIN_MEMBER_OF: Optional[Dict[str, List[Tuple[str, str]]]] = None


def auto_detect_chain_member_of() -> Dict[str, List[Tuple[str, str]]]:
    """Which decay chains a nuclide belongs to: key -> [(chain key, variant), ...].

    The chains ship their line lists with the member name on every line, so the
    membership table is read from those lists - no hand-written list to keep in
    step. Built once and cached."""
    global _CHAIN_MEMBER_OF
    if _CHAIN_MEMBER_OF is not None:
        return _CHAIN_MEMBER_OF
    table: Dict[str, List[Tuple[str, str]]] = {}
    for ck in sorted(DECAY_CHAINS):
        for cv in chain_variants(ck):
            for name, _e, _a in chain_lines(ck, cv):
                nk = normalize_nuclide(str(name))
                if not nk:
                    continue
                entry = (ck, cv)
                if entry not in table.setdefault(nk, []):
                    table[nk].append(entry)
    _CHAIN_MEMBER_OF = table
    return table


def auto_detect_series_note(key: str) -> str:
    """'U235 series' for a nuclide that is a member of a decay chain, '' otherwise."""
    entries = auto_detect_chain_member_of().get(str(key or ""), [])
    if not entries:
        return ""
    return f"{nuclide_label(entries[0][0])} series"


def auto_detect_axis_note_votes(
    groups: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
) -> List[float]:
    """Offsets the strong lines of one candidate vote for, on the axis as it is.

    Every strong line looks for the nearest peak within AUTO_OFFSET_MAX_KEV and
    reports the distance. Several lines reporting the same distance is a vote
    for a shifted axis; distances that disagree are noise."""
    strong = [g for g in groups if auto_group_strong(g)]
    if len(strong) < AUTO_OFFSET_PEAKS:
        return []
    votes: List[float] = []
    for cen in (float(g["cen"]) for g in strong):
        best: Optional[Tuple[float, float]] = None
        for p in peaks:
            try:
                x = float(p.get("x_centroid") or p.get("x") or 0.0)
                snr = float(p.get("snr") or 0.0)
            except (TypeError, ValueError):
                continue
            delta = x - cen
            if abs(delta) > AUTO_OFFSET_MAX_KEV:
                continue
            weight = auto_detect_peak_number(p) * min(snr, 40.0)
            if best is None or weight > best[0]:
                best = (weight, delta)
        if best is not None:
            votes.append(best[1])
    if len(votes) < AUTO_OFFSET_PEAKS:
        return []
    votes.sort()
    found: List[float] = []
    for base in votes:
        agree = [v for v in votes if abs(v - base) <= AUTO_OFFSET_SPREAD_MAX]
        if len(agree) < AUTO_OFFSET_PEAKS:
            continue
        offset = median(agree)
        if abs(offset) < AUTO_OFFSET_MIN_KEV or abs(offset) > AUTO_OFFSET_MAX_KEV:
            continue
        if any(abs(offset - got) < 2.0 for got in found):
            continue
        found.append(offset)
    return found[:3]


def auto_detect_axis_note_variant(
    lines: List[Tuple[float, float]],
    plain: Dict[str, object],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
    strong_signals: Sequence[float] = (),
    fingerprint: bool = False,
) -> Optional[Dict[str, object]]:
    """Second look with an axis note - shown, never applied.

    A spectrum can be recorded with its energy axis a few tens of keV off (an
    old calibration, another gain). Auto Detect never shifts the axis, but it
    may say so. Two ways to find the shift: the hits of the candidate all
    sitting on one side of their lines (axis_guess), or its strong lines voting
    for the same distance to the nearest peak (auto_detect_axis_note_votes) -
    the second one works even when the candidate has no hit at all on the axis
    as it is.

    A note only counts when the shifted pattern brings at least
    AUTO_OFFSET_PEAKS solid peaks home, EVERY strong line of the candidate
    lands on a peak, the hits sit within AUTO_OFFSET_SPREAD_MAX of each other
    and the amplitude plausibility stays reasonable. The score is reduced by
    AUTO_OFFSET_PENALTY: an axis note is an offer to look again, not a match.

    V0.22 (the bug that hid the U-238 fingerprint): the shifted look moved the
    candidate's lines and its X-ray lines by the offset, but handed the NAMED
    signal lines of the series over unmoved. auto_group_strong then compared
    shifted lines with unshifted names, so in the shifted look a five-line series
    was left with one accidental strong line (a natural mineral sample: 92,38 keV sliding into the
    1,5-keV tolerance of the named 77,11) - completeness 1/1, single-line ceiling
    78, no dominant bonus, 68,0 instead of ~89, and the chain never reached the
    score line although the shifted look hit 12 of 14 peaks at 4,7 keV mean
    distance. A shifted look has to shift the whole question, names included."""
    offsets: List[float] = []
    guess = float(plain.get("axis_guess") or 0.0)
    if abs(guess) >= AUTO_OFFSET_MIN_KEV:
        offsets.append(guess)
    # V0.19: the X-ray complement lines of this decay (Cs137 -> BaX), taken from
    # the first look, where auto_detect_line_groups flagged them.
    xray_lines = [float(g["cen"]) for g in (plain.get("groups") or []) if g.get("xray")]
    groups = auto_detect_line_groups(lines, model, axis_lo, axis_hi, xray_lines=xray_lines,
                                      strong_signals=strong_signals)
    for vote in auto_detect_axis_note_votes(groups, peaks):
        if not any(abs(vote - got) < 2.0 for got in offsets):
            offsets.append(vote)
    named = [float(e) for e in (strong_signals or ())]
    best: Optional[Dict[str, object]] = None
    for offset in offsets[:3]:
        if abs(offset) > AUTO_OFFSET_MAX_KEV:
            continue
        shifted = auto_detect_line_groups(
            [(e + offset, a) for e, a in lines], model, axis_lo, axis_hi,
            xray_lines=[e + offset for e in xray_lines],
            strong_signals=[e + offset for e in named])
        res = auto_detect_match_peaks(shifted, peaks, model, fingerprint=fingerprint)
        res.update(auto_detect_score_candidate(res, peaks, model))
        solid = int(res.get("solid_covered") or 0)
        strong_total = int(res.get("strong_total") or 0)
        strong_hits = int(res.get("strong_signals") or 0)   # signals, not lines (V0.16)
        deltas = [float(m["delta"]) for m in (res.get("matched") or [])
                  if auto_group_strong(m["group"])]
        spread = (max(deltas) - min(deltas)) if deltas else 1e9
        if solid < AUTO_OFFSET_PEAKS or spread > AUTO_OFFSET_SPREAD_MAX:
            continue
        # V0.17: strong lines above the measured peak coverage are exempt from
        # the "all strong lines must land" check.  With a reduced peak inventory
        # (prominence filter) the highest peaks may only reach ~600 keV, while a
        # chain like U238_sec has Bi214 lines at 1120, 1764, 2204 keV — those
        # cannot be verified and should not block the axis note.
        if strong_total and strong_hits < strong_total and peaks:
            _max_peak_e = max(float(p.get("x_centroid") or p.get("x") or 0.0)
                              for p in peaks if not bool(p.get("weak")))
            _exempt_above = _max_peak_e + (model.fwhm(_max_peak_e) if model else 30.0) + 20.0
            _shifted_strong_above = sum(
                1 for e, a in lines
                if a >= AUTO_STRONG_REL_AMP and (e + offset) > _exempt_above)
            strong_total_effective = strong_total - _shifted_strong_above
            if strong_hits < max(strong_total_effective, AUTO_OFFSET_PEAKS):
                continue
        if float(res.get("amp_q") or 0.0) < AUTO_OFFSET_AMP_MIN:
            continue
        score = float(res.get("score") or 0.0) * AUTO_OFFSET_PENALTY
        if score <= float(plain.get("score") or 0.0):
            continue
        if best is None or score > float(best["score"]):
            res["score"] = score
            best = {"score": score, "offset": offset, "result": res,
                    "spread": spread, "solid_covered": solid}
    return best


def _auto_note_fit_is_tight(res: Dict[str, object]) -> bool:
    """How well a candidate sits on the peaks once its axis note is applied.

    A note that makes the fit nearly perfect is a calibration finding, not a
    guess: a Co-60 sample lies 36 keV off, and with that note Co-60 hits
    1173,2 and 1332,5 keV within 0,1 keV on two dominant peaks. That is the right
    answer and the note is the honest reason why the numbers look shifted. A note
    that only slides the lines into the wide windows of broad maxima (Eu-155 in the
    an old uranium sample: mean distance 2,5 keV, amplitude plausibility 0,80, plain score
    0,0) is an idea about the axis - worth showing, but not a match."""
    try:
        hits = int(res.get("strong_signals") or res.get("strong_matched") or 0)
        return (float(res.get("delta_q") or 0.0) >= AUTO_NOTE_TIGHT_DELTA
                and float(res.get("amp_q") or 0.0) >= AUTO_NOTE_TIGHT_AMP
                and hits >= AUTO_NOTE_TIGHT_HITS)
    except (TypeError, ValueError):
        return False


# --- V0.17: Diagnostic anchors -------------------------------------------------
# Each chain variant that has a gamma line unique to it (not producible by any
# other chain or common nuclide in the library) can anchor the chain identity.
# A chain is "anchored" when its diagnostic line falls on a solid peak (SNR
# >= AUTO_ANCHOR_MIN_SNR) within the match tolerance.  An anchored chain gets
# its axis-note evaluated without penalty (see auto_detect_effective), and
# competing chains that claim peaks the anchored chain explains with its offset
# are capped (see auto_detect_apply_diagnostic_anchors).
AUTO_ANCHOR_MIN_SNR = 15.0       # peak SNR a diagnostic anchor line must reach
AUTO_ANCHOR_MAX_DIST = 25.0      # max distance (keV) from the expected line energy
AUTO_ANCHOR_COMPETE_CAP = 72.0   # ceiling for a non-anchored chain overlapping anchored peaks

# (chain_key, variant) -> list of (energy_keV, rel_amp) unique to this chain
AUTO_DIAGNOSTIC_ANCHORS: Dict[Tuple[str, str], List[Tuple[float, float]]] = {
    ("u238", "sec"): [(609.3, 1.000), (1120.3, 0.149)],   # Bi214 – only U238 series
    ("u238", "chemsptd"): [(1001.0, 0.900)],                    # Pa234m – only U238 chem-sptd
    ("th232", "default"): [(583.2, 0.976)],                  # Tl208 – only Th232 series
}


def auto_detect_apply_diagnostic_anchors(
    chains: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float = 0.0,
    axis_hi: float = 3000.0,
) -> None:
    """Mark chains whose unique diagnostic line is present on a solid peak.

    For each chain candidate: if any of its diagnostic lines (from
    AUTO_DIAGNOSTIC_ANCHORS) falls within AUTO_ANCHOR_MAX_DIST keV of a solid
    peak with SNR >= AUTO_ANCHOR_MIN_SNR, the chain is marked as anchored.
    Competing chains that could claim that same peak but are NOT anchored
    themselves get a score penalty (they must not beat the anchored chain
    just by proximity tricks)."""
    if not AUTO_DIAGNOSTIC_ANCHORS or not peaks:
        return
    solid_peaks = [p for p in peaks if not bool(p.get("weak"))
                   and float(p.get("snr") or 0.0) >= AUTO_ANCHOR_MIN_SNR]
    if not solid_peaks:
        return
    anchored_peaks: Dict[float, str] = {}  # peak x → chain label that anchors it
    # Exclusivity: for each solid peak, find which chain's anchor line is CLOSEST.
    # This prevents Bi214 609.3 from stealing a Tl208 583.2 peak (or vice versa)
    # when both anchor lines are within AUTO_ANCHOR_MAX_DIST of the same peak.
    anchor_candidates: List[Tuple[float, float, Dict[str, object], str]] = []  # (dist, px, cand, label)
    for cand in chains:
        key = str(cand.get("key") or "")
        variant = str(cand.get("variant") or "")
        anchor_lines = AUTO_DIAGNOSTIC_ANCHORS.get((key, variant))
        if not anchor_lines:
            continue
        if (cand.get("result") or {}).get("fingerprint_failed"):
            continue   # V0.22: a series the fingerprint already ruled out cannot anchor
        note = cand.get("note")
        offsets: List[float] = [0.0]
        if isinstance(note, dict):
            offsets.append(float(note.get("offset") or 0.0))
        else:
            # No formal note yet — compute quick votes for potential offsets
            # so the anchor check is not handicapped vs chains that have a note.
            lines = cand.get("lines") or []
            if lines and model:
                groups = auto_detect_line_groups(
                    lines, model, axis_lo, axis_hi,
                    strong_signals=chain_strong_signals(key, variant))
                for v in auto_detect_axis_note_votes(groups, peaks):
                    if abs(v) <= AUTO_OFFSET_MAX_KEV:
                        offsets.append(v)
        for line_e, _rel_amp in anchor_lines:
            for p in solid_peaks:
                try:
                    px = float(p.get("x_centroid") or p.get("x") or 0.0)
                except (TypeError, ValueError):
                    continue
                dist = min(abs(px - (line_e + off)) for off in offsets)
                tol = min(AUTO_ANCHOR_MAX_DIST, auto_detect_match_window(p, model))
                if dist <= tol:
                    anchor_candidates.append((dist, px, cand, str(cand.get("label") or "")))
    # Assign each peak to the chain with the smallest distance only
    peak_best: Dict[float, Tuple[float, Dict[str, object], str]] = {}
    for dist, px, cand, label in anchor_candidates:
        if px not in peak_best or dist < peak_best[px][0]:
            peak_best[px] = (dist, cand, label)
    for px, (dist, cand, label) in peak_best.items():
        cand["anchored"] = True
        anchored_peaks[px] = label
    # V0.22: the same competition, read the other way round. A chain whose diagnostic
    # line reaches a solid peak but LOSES that peak to a closer diagnostic line of
    # another series has no proof peak of its own - the peak that would prove this
    # series is better explained by the other one. That is not a runner-up place, it
    # is a refuted fingerprint, and the report has to say so with the two distances.
    anchor_lost: Dict[int, List[Tuple[float, float, str, float]]] = {}
    for dist, px, cand, label in anchor_candidates:
        win_dist, win_cand, win_label = peak_best.get(px, (0.0, None, ""))
        if win_cand is cand:
            continue
        anchor_lost.setdefault(id(cand), []).append((dist, px, win_label, win_dist))

    # For anchored chains that have no axis note yet, attempt to create one
    # without the score >= plain gate.  The diagnostic anchor guarantees the
    # chain is present; the note is needed so auto_detect_effective can evaluate
    # its lines at the correct offset and unlock a higher score.
    for cand in chains:
        if not cand.get("anchored"):
            continue
        if cand.get("note") is not None:
            continue  # already has a valid note from the normal path
        res0 = cand.get("result") or {}
        if res0.get("fingerprint_failed"):
            # V0.22: the fingerprint said "this is not that series" and cleared its
            # hits. A forced axis note must not hand that series a second, uncleared
            # look - that is how a ruled-out U-238 [sec] came back with six signals
            # in a pure Th-232 spectrum.
            continue
        lines = cand.get("lines") or []
        res = cand.get("result") or {}
        if not lines or not model:
            continue
        _named = chain_strong_signals(cand.get("key"), cand.get("variant"))
        groups = auto_detect_line_groups(lines, model, axis_lo, axis_hi, strong_signals=_named)
        votes = auto_detect_axis_note_votes(groups, peaks)
        for offset in votes[:3]:
            if abs(offset) > AUTO_OFFSET_MAX_KEV:
                continue
            shifted = auto_detect_line_groups(
                [(e + offset, a) for e, a in lines], model, axis_lo, axis_hi,
                strong_signals=[float(e) + offset for e in _named])
            shifted_res = auto_detect_match_peaks(shifted, peaks, model, fingerprint=True)
            shifted_res.update(auto_detect_score_candidate(shifted_res, peaks, model))
            solid = int(shifted_res.get("solid_covered") or 0)
            deltas = [float(m["delta"]) for m in (shifted_res.get("matched") or [])
                      if auto_group_strong(m["group"])]
            spread = (max(deltas) - min(deltas)) if deltas else 1e9
            if solid < AUTO_OFFSET_PEAKS or spread > AUTO_OFFSET_SPREAD_MAX:
                continue
            if float(shifted_res.get("amp_q") or 0.0) < AUTO_OFFSET_AMP_MIN:
                continue
            # Create note without penalty — auto_detect_effective handles scoring
            cand["note"] = {"score": float(shifted_res.get("score") or 0.0),
                            "offset": offset, "result": shifted_res,
                            "spread": spread, "solid_covered": solid,
                            "forced": True}
            break

    # Penalty for competing unanchored chains: collect ALL peaks the anchored
    # chain matches (not just the anchor peak itself).  A competing chain that
    # claims peaks the anchored chain also reaches gets capped — at NaI resolution
    # Bi-211 340.1 and Pb-214 351.9 are not separable, so an ambiguous peak
    # belongs to the anchored chain.
    if not anchored_peaks:
        return
    # Collect all peak indices claimed by anchored chains
    anchored_peak_indices: set = set()
    anchored_owner: Dict[int, str] = {}     # peak idx -> label of the anchored series
    for cand in chains:
        if not cand.get("anchored"):
            continue
        res = cand.get("result") or {}
        for m in list(res.get("matched") or []) + list(res.get("in_blob") or []):
            anchored_peak_indices.add(int(m["peak_idx"]))
            anchored_owner.setdefault(int(m["peak_idx"]), str(cand.get("label") or ""))
    # Anchor score floor: the anchored chain's own effective score (after anchor
    # bonus).  Competitors capped just below it.
    anchor_floor = 0.0
    for cand in chains:
        if cand.get("anchored"):
            eff, _ = auto_detect_effective(cand)
            anchor_floor = max(anchor_floor, eff)
    for cand in chains:
        if cand.get("anchored"):
            continue
        res = cand.get("result") or {}
        hits = list(res.get("matched") or []) + list(res.get("in_blob") or [])
        overlap_count = sum(1 for m in hits if int(m["peak_idx"]) in anchored_peak_indices)
        if overlap_count < 1:
            continue
        # non-anchored chain relying on peaks the anchored chain claims:
        # cap its plain score just below the anchored chain's score
        anchor_cap = max(40.0, anchor_floor - 2.0)  # floor 40 prevents over-penalizing
        # V0.22: a series whose own diagnostic line loses its proof peak to the
        # diagnostic line of an anchored series - and which claims almost nothing that
        # the anchored series has not claimed first - is not the runner-up of this
        # spectrum. Its fingerprint is refuted and it stays under the score line,
        # with the two distances printed instead of a quiet runner-up place.
        lost = list(anchor_lost.get(id(cand)) or [])
        best_lost = min(lost, key=lambda t: t[0]) if lost else None
        # The share is measured on the peaks that carry this series' SIGNAL lines:
        # a fingerprint is its strong lines, and a series whose strong lines all sit
        # on peaks an anchored series already claims has no fingerprint of its own here.
        claimed_idx = {int(m["peak_idx"]) for m in hits}
        strong_idx = {int(m["peak_idx"]) for m in hits if auto_group_strong(m["group"])}
        share_base = strong_idx or claimed_idx
        share = (len(share_base & anchored_peak_indices) / len(share_base)
                 if share_base else 0.0)
        refuted = bool(share >= AUTO_CHAIN_BORROWED_SHARE) or bool(
            best_lost is not None
            and share >= AUTO_CHAIN_PARASITE_SHARE
            and best_lost[0] - best_lost[3] >= AUTO_ANCHOR_REFUTE_MARGIN_KEV)
        if refuted:
            owners = sorted({anchored_owner.get(int(i), "the anchored series") for i in share_base
                             if int(i) in anchored_peak_indices})
            cap = min(anchor_cap, AUTO_CHAIN_PARASITE_CAP)
            if best_lost is not None:
                d_own, px_lost, win_label, d_win = best_lost
                res["anchor_refuted"] = (
                    f"its diagnostic line reaches the peak at {px_lost:.1f} keV: that peak sits "
                    f"{d_win:.1f} keV from the diagnostic line of {win_label} and "
                    f"{d_own:.1f} keV from its own - the peak that would prove this series "
                    f"belongs to {win_label}, and {100.0 * share:.0f} % of the peaks carrying "
                    "its signal lines are claimed by that series too")
            else:
                res["anchor_refuted"] = (
                    f"every peak that carries a signal line of this series ({len(share_base)}) "
                    f"is claimed by {', '.join(owners)} - this series shows no peak of its own "
                    "in this spectrum")
            cand["anchor_refuted"] = True
        else:
            cap = anchor_cap
        if float(res.get("score") or 0.0) > cap:
            res["score"] = cap
            cand["anchor_penalized"] = True
        # V0.22: the cap holds for the axis-note look too - a note may not carry a
        # capped series back above the line it was capped below.
        note = cand.get("note")
        if isinstance(note, dict):
            note_res = note.get("result")
            if isinstance(note_res, dict) and float(note_res.get("score") or 0.0) > cap:
                note_res["score"] = cap
                note["score"] = cap
                cand["anchor_penalized"] = True


def auto_detect_effective(cand: Dict[str, object]) -> Tuple[float, bool]:
    """(score, from axis note): the better of the plain and the axis-note look.

    V0.14: a candidate that only fits when its lines are moved by a common
    distance is a second-class result - the shift is a hypothesis about the
    energy axis, not a match. Its score already carries AUTO_OFFSET_PENALTY and
    is additionally capped at AUTO_NOTE_SCORE_CAP, so it can lead the list only
    when nothing that fits on the axis as it is scores higher.

    V0.16: the ceiling now also holds when a pattern bonus is added on top of it
    afterwards (AUTO_NOTE_ONLY_CAP in auto_detect_offers) - but only for a note
    fit that is loose. In an old uranium sample Eu-155 led the offer list with 96
    points although on the axis as it is measured not ONE of its lines is there
    (plain score 0,0); the whole case was a shifted look (-9,3 keV) plus its
    pattern bonus. Co-60 in a Co-60 sample keeps its 88 points, because its
    note fit is exact. cand['note_only'] carries the mark for the tables.

    V0.17: diagnostic anchor - a chain whose unique diagnostic line is present
    on a solid peak (cand['anchored']) gets its tight axis note evaluated without
    the penalty and without the note-score cap, because the note is not a guess
    but a genuine calibration correction confirmed by the anchor peak."""
    plain = float((cand.get("result") or {}).get("score") or 0.0)
    if (cand.get("result") or {}).get("fingerprint_failed"):
        return 0.0, False      # V0.22: a ruled-out series stays ruled out in every look
    note = cand.get("note")
    if isinstance(note, dict):
        note_res = note.get("result") or {}
        note_score = float(note_res.get("score") or 0.0)
        anchored = bool(cand.get("anchored"))
        tight = _auto_note_fit_is_tight(note_res) or anchored
        if anchored:
            # A diagnostic anchor confirms the chain is present; the axis note
            # is a calibration correction, not a guess.  Undo the penalty only
            # for notes that had it baked in by the normal variant path.
            if not note.get("forced"):
                note_score = note_score / AUTO_OFFSET_PENALTY if AUTO_OFFSET_PENALTY > 0 else note_score
        else:
            note_score = min(note_score, max(plain, AUTO_NOTE_SCORE_CAP))
        if note_score > plain:
            if plain < AUTO_SHOW_MIN_SCORE and not tight:
                note_score = min(note_score, max(plain, AUTO_NOTE_ONLY_CAP))
            cand["note_only"] = not tight
            cand["axis_note_keV"] = float(note.get("offset") or 0.0)
            return note_score, True
    return plain, False


_AUTO_HALF_LIFE_FALLBACK: Dict[str, str] = {
    # half-lives the scheme table does not carry for these keys (published values)
    "lu176": "3,765e10 a",     # Lu-176, naturally occurring
    "ir192": "73,83 d",        # Ir-192
    "ba133m": "38,8 h",        # the 133 keV level of Ba-133
    "mg28": "20,911 h",        # Mg-28
    "fd18": "1,8288 h",        # F-18 (the list names it fd18)
    "tritiuh3": "12,312 a",    # H-3
}
_AUTO_HALF_LIFE_DAYS: Optional[Dict[str, float]] = None


def auto_detect_parse_half_life(text: object) -> Optional[float]:
    """Half-life text of a table ("30,05 a", "38,33 min", "1.2504e+9 a") in days."""
    raw = str(text or "").strip().lower()
    if not raw or raw in ("none", "stable", "-"):
        return None
    match = re.search(
        r"([0-9][0-9, .]*[0-9](?:[eE][+-]?[0-9]+)?)\s*(us|\u00b5s|ms|s|min|h|d|a|y)\b", raw)
    if not match:
        return None
    number = float(match.group(1).replace(",", ".").replace(" ", ""))
    unit = match.group(2)
    factors = {"us": 1.1574e-11, "\u00b5s": 1.1574e-11, "ms": 1.1574e-8, "s": 1.1574e-5,
               "min": 6.9444e-4, "h": 0.0416667, "d": 1.0, "a": 365.25, "y": 365.25}
    return number * factors.get(unit, 0.0)


def auto_detect_half_life_days(key: str) -> Optional[float]:
    """Half-life of one nuclide in days (None when no table names it)."""
    global _AUTO_HALF_LIFE_DAYS
    if _AUTO_HALF_LIFE_DAYS is None:
        table: Dict[str, float] = {}
        for nk, info in (SCHEME_INFO or {}).items():
            days = auto_detect_parse_half_life((info or {}).get("half_life"))
            if days is not None:
                table[str(nk)] = days
        for nk, text in _AUTO_HALF_LIFE_FALLBACK.items():
            days = auto_detect_parse_half_life(text)
            if days is not None:
                table.setdefault(nk, days)
        _AUTO_HALF_LIFE_DAYS = table
    return _AUTO_HALF_LIFE_DAYS.get(str(key or ""))


def auto_detect_half_life_text(key: str) -> str:
    """The half-life as printed in the tables, for the report ('T\u00bd 30,05 a')."""
    info = (SCHEME_INFO or {}).get(str(key or "")) or {}
    text = str(info.get("half_life") or _AUTO_HALF_LIFE_FALLBACK.get(str(key or "")) or "").strip()
    return text


def auto_detect_chain_nuclide_keys() -> set:
    """Every nuclide that belongs to one of the shipped decay chains.

    A short-lived daughter of a chain is present as soon as the chain is
    present - Bi-214 (19,9 min) is the main line carrier of a Ra-226 sample and
    Tl-208 (3,06 min) of a Th-232 sample. The half-life gate therefore never
    applies to a member of a decay chain, only to a single nuclide on its own."""
    keys: set = set()
    for ck in sorted(DECAY_CHAINS):
        for cv in chain_variants(ck):
            for name, _e, _a in chain_lines(ck, cv):
                nk = normalize_nuclide(str(name))
                if nk:
                    keys.add(nk)
    return keys


def chain_must_lines(
    chain_key: str,
    variant: str,
    axis_lo: float = 0.0,
    axis_hi: float = 0.0,
) -> List[Dict[str, object]]:
    """The lines a chain variant has to show to be that series at all (V0.19).

    Must-lines are data, not arithmetic: chain_schemes.py names them per chain and
    variant (CHAIN_SCHEMES[chain]["variant_must"][variant]) - U-238 in secular
    equilibrium Pb-214 242,0 / Pb-214 295,2 / Bi-214 609,3, the Th-232 series
    Pb-212 238,6 / Tl-208 583,2, chemically separated uranium Th-234 63,3 / 92,4
    and U-235 185,7, U-235 in secular equilibrium Ra-223 83,8 and U-235 185,7. The
    merged U-238 + U-235 pattern asks the must-lines of both halves of the sample.

    A variant that names none falls back to its strongest lines (relative amplitude
    at least AUTO_CHAIN_MUST_RELAMP) at or above AUTO_CHAIN_MUST_MIN_ENERGY keV.

    Why presence and not intensity: the relative amplitudes of the scheme tables are
    relative. In a NaI or CsI spectrometer the counts a line shows fall with its
    energy, so "this line owes 281 counts" is a demand the detector does not support,
    while "one of the strongest lines of the series is nowhere in the spectrum" is a
    statement the spectrum really answers.

    Each entry: member, energy (tabulated), relative amplitude, demanded (a line
    outside the measured range is named but never demanded)."""
    scheme_module = CHAIN_SCHEMES_MODULE
    scheme = (getattr(scheme_module, "CHAIN_SCHEMES", None) or {}) if scheme_module else {}
    entry = dict(scheme.get(str(chain_key)) or {})
    named: Dict[str, List[object]] = {str(k): list(v)
                                      for k, v in dict(entry.get("variant_must") or {}).items()}
    tags: List[Tuple[str, str]]
    if str(chain_key) == CHAIN_JOINT_KEY:
        tags = [("u238", CHAIN_JOINT_VARIANT), ("u235", CHAIN_JOINT_VARIANT)]
    else:
        tags = [(str(chain_key), str(variant or ""))]
    pairs: List[Tuple[str, float]] = []
    for tk, tv in tags:
        t_entry = dict((scheme.get(tk) or {}) if scheme else {})
        t_named = {str(k): list(v) for k, v in dict(t_entry.get("variant_must") or {}).items()}
        for pair in t_named.get(tv, []):
            try:
                name, energy = pair[0], float(pair[1])
            except (TypeError, ValueError, IndexError):
                continue
            pairs.append((str(name), energy))
    lines = list(chain_lines(str(chain_key), str(variant or "")))
    out: List[Dict[str, object]] = []

    def amplitude(energy: float) -> Tuple[float, float, str]:
        """(tabulated energy, relative amplitude, member) of the line this must-line means."""
        best = min(lines, key=lambda e: abs(float(e[1]) - energy)) if lines else None
        if best is None or abs(float(best[1]) - energy) > 2.0:
            return energy, 0.0, ""
        return float(best[1]), float(best[2]), str(best[0])

    if pairs:
        for name, energy in pairs:
            line_kev, amp, member = amplitude(energy)
            demanded = True
            if axis_hi > 0.0 and line_kev > axis_hi + 1.0:
                demanded = False      # above the measured range: nothing to demand
            if axis_lo > 0.0 and line_kev < axis_lo - 1.0:
                demanded = False
            out.append({"member": member or name, "energy": line_kev,
                        "rel_amp": amp, "demanded": demanded})
        return out
    for name, energy, amp in lines:
        if float(amp) < AUTO_CHAIN_MUST_RELAMP:
            continue
        if float(energy) < AUTO_CHAIN_MUST_MIN_ENERGY:
            continue
        demanded = not (axis_hi > 0.0 and float(energy) > axis_hi + 1.0)
        demanded = demanded and not (axis_lo > 0.0 and float(energy) < axis_lo - 1.0)
        out.append({"member": str(name), "energy": float(energy),
                    "rel_amp": float(amp), "demanded": demanded})
    return out


def auto_detect_chain_line_seen(
    energy: float,
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    offsets: Sequence[float] = (0.0,),
) -> Optional[Dict[str, object]]:
    """Is a maximum of the census standing at this line energy at all (V0.19)?

    Any maximum of the Auto Detect inventory counts, a weak one included: the
    question is whether the line is there, not how strong it looks. The window is
    the width of the maximum the line would land on, widened by AUTO_CHAIN_FLANK_FACTOR
    - so a line inside a multiplet, on a Compton shoulder or inside the low-energy
    complex of a sample counts as shown. The offsets are the axis notes this candidate
    carries: a chain that reads its whole series shifted is allowed to be seen shifted
    (U-238 in secular equilibrium in a weak spectrum: 280,7 keV is the 295,2 keV line
    with its -13,2 keV axis note, and demanding it at 295,2 with no window for the
    note was the mistake V0.18 made).

    Returns the closest maximum (na_id, energy, net counts, snr, distance, offset) or
    None when nothing at all stands near the line."""
    best: Optional[Dict[str, object]] = None
    for offset in list(offsets):
        off = float(offset or 0.0)
        target = float(energy) + off
        for p in peaks:
            window = max(auto_detect_match_window(p, model) * AUTO_CHAIN_FLANK_FACTOR, 1.0)
            dist = abs(float(p["x_centroid"]) - target)
            if dist > window:
                continue
            entry = {"na_id": str(p.get("na_id") or ""),
                     "energy": float(p["x_centroid"]),
                     "counts": float(p.get("height") or 0.0),
                     "snr": float(p.get("snr") or 0.0),
                     "weak": bool(p.get("weak")),
                     "dist": dist, "offset": off, "window": window}
            if best is None or dist < float(best["dist"]):
                best = entry
    return best


def auto_detect_chain_fingerprint(
    chains: List[Dict[str, object]],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float = 0.0,
    axis_hi: float = 0.0,
) -> List[str]:
    """A decay chain is a fingerprint: its lines, and the strongest of them.

    A long series (Th-232, U-238 in secular equilibrium) carries tens of lines
    over the whole spectrum; a short one (U-238 or U-235 as a chem-sptd separated
    sample) carries a handful, and those come together: Pa-234m 43,5 with Th-234
    63,3 and 92,4, Th-231 84,2 with U-235 143,8 and 185,7. Where such a series
    shows ONE line and nothing else, that is one peak that happens to lie near one
    tabulated energy - it is not the series, and the series is dropped with score 0.

    The second test is the presence test on the must-lines of the variant (see
    chain_must_lines): U-238 in secular equilibrium has to show Pb-214 242,0,
    Pb-214 295,2 and Bi-214 609,3, the Th-232 series Pb-212 238,6 and Tl-208 583,2,
    separated uranium Th-234 63,3 / 92,4 and U-235 185,7, U-235 in secular
    equilibrium Ra-223 83,8 and U-235 185,7. One question per line: is a maximum of
    this census standing there at all - any maximum, a weak one included, within the
    window of the maximum it would land on widened by AUTO_CHAIN_FLANK_FACTOR, and
    with this candidate's own axis note allowed. If one of these lines is completely
    missing, the variant is not "a weak match": it cannot be that series, and it is
    dropped with score 0. No peak of the inventory may be explained by a series that
    does not show its own strongest lines.

    The relative amplitudes are reported (section 2 prints what the strong lines of
    a chain carry) but they are no longer a demand: they are relative, and in a NaI
    or CsI spectrometer the counts a line shows fall with its energy, so a missing
    242,0 keV line in a spectrum whose strongest peak carries 222 counts is not a
    debt the measurement owes. What V0.18 computed there - counts owed per line -
    is gone; the sum rule over the carriers of the series (AUTO_CHAIN_MIN_CARRIER_
    SHARE) stayed.

    One exemption, because a sample is one object: when the partner variant of the
    same sample stands clean (U-238 as a chem-sptd separated sample), the U-235 side
    is still that uranium even if only its 185,7 keV line is above the line -
    AUTO_CHAIN_PARTNER_EXEMPT. It stays, and says which pattern it belongs to.

    The consequence that matters is what happens to the peak afterwards: a peak the
    chain no longer holds stays in the inventory for the next step, the single
    nuclides. NA1 that only one U-238 line reaches is not a U-238 signal; it goes
    back into the census and is examined against the single nuclides."""
    notes: List[str] = []
    verdicts: Dict[Tuple[str, str], Dict[str, object]] = {}
    for cand in chains:
        res = dict(cand.get("result") or {})
        hits: set = set()
        lines_found: List[str] = []
        views: List[Dict[str, object]] = [res]
        note = cand.get("note")
        if isinstance(note, dict) and isinstance(note.get("result"), dict):
            views.append(note["result"])
        for view in views:
            for m in list(view.get("matched") or []):
                hits.add(int(m["peak_idx"]))
                lines_found.append(f"{float(m['cen_lit']):.1f} keV")
            for m in list(view.get("in_blob") or []):
                lines_found.append(f"{float(m['cen_lit']):.1f} keV (in a blob)")
        strong_signals = int(res.get("strong_signals") or 0)
        strong_found = int(res.get("strong_matched") or 0) + int(res.get("in_blob_strong") or 0)
        reasons: List[str] = []
        if len(hits) < AUTO_CHAIN_MIN_SIGNALS and strong_signals < AUTO_CHAIN_MIN_SIGNALS:
            reasons.append(
                f"one line of this series fits "
                f"({', '.join(lines_found) if lines_found else 'none'}), none of its "
                "other lines is there - a series is a fingerprint, one line is not one")
        share = float(res.get("carrier_share") if res.get("carrier_share") is not None else 1.0)
        if res.get("carrier_count") and share < AUTO_CHAIN_MIN_CARRIER_SHARE:
            missing = [str(x) for x in list(res.get("carrier_missing") or [])]
            reasons.append(
                f"its strong lines carry only {100.0 * share:.0f} % of the intensity they "
                f"promise ({int(res.get('carrier_found') or 0)} of "
                f"{int(res.get('carrier_count') or 0)} carriers found"
                + (f", missing: {', '.join(missing[:8])}" if missing else "")
                + " - the daughters are the series, without them the series is ruled out")
        # V0.19: the presence test on the must-lines of this variant. One question
        # per line: does a maximum of this census stand there at all - a weak one
        # included, with this candidate's axis note allowed (see chain_must_lines and
        # auto_detect_chain_line_seen). A must-line that is completely missing rules
        # the variant out; how many counts it might have owed is not asked.
        offsets = [0.0]
        if isinstance(note, dict):
            offsets.append(float(note.get("offset") or 0.0))
        musts = chain_must_lines(str(cand["key"]), str(cand.get("variant") or ""),
                                 axis_lo, axis_hi)
        must_seen: List[str] = []
        must_absent: List[str] = []
        must_out: List[str] = []
        for item in musts:
            member = str(item.get("member") or "")
            line_kev = float(item.get("energy") or 0.0)
            amp = float(item.get("rel_amp") or 0.0)
            tag = f"{member} {line_kev:.1f} keV (relative amplitude {amp:.2f})"
            if not item.get("demanded"):
                must_out.append(tag)
                continue
            found = auto_detect_chain_line_seen(line_kev, peaks, model, offsets)
            if found is None:
                must_absent.append(tag)
            else:
                where = (f"{found['na_id']} {float(found['energy']):.1f} keV "
                         f"{float(found['counts']):.0f} counts"
                         + (" (weak)" if found["weak"] else ""))
                if float(found["offset"] or 0.0):
                    where += f" with the axis note {float(found['offset']):+.1f} keV"
                must_seen.append(f"{tag} on {where}")
        res["must_lines"] = [f"{str(i.get('member'))} {float(i.get('energy')):.1f}"
                             for i in musts if i.get("demanded")]
        res["must_missing"] = must_absent
        res["must_shown"] = must_seen
        res["must_out_of_range"] = must_out
        cand["result"] = res
        if must_absent:
            reasons.append(
                "its strongest lines are not all in this spectrum: "
                + ", ".join(must_absent) + " - a series that does not show one of its"
                " own strongest lines cannot be that series")
        verdicts[(str(cand["key"]), str(cand.get("variant") or ""))] = {
            "label": str(cand["label"]),
            "reasons": reasons,
            "strong_found": strong_found,
        }

    def partner_ok(tag: Tuple[str, str]) -> Optional[str]:
        if not AUTO_CHAIN_PARTNER_EXEMPT:
            return None
        for pt in CHAIN_VARIANT_PARTNERS.get(tag, []):
            other = verdicts.get(pt)
            if other is None or list(other.get("reasons") or []):
                continue
            if int(other.get("strong_found") or 0) < AUTO_CHAIN_MIN_SIGNALS:
                continue
            return str(other["label"])
        return None

    for cand in chains:
        tag = (str(cand["key"]), str(cand.get("variant") or ""))
        verdict = verdicts.get(tag) or {}
        reasons = list(verdict.get("reasons") or [])
        if not reasons:
            continue
        partner = partner_ok(tag)
        if partner is not None and int(verdict.get("strong_found") or 0) >= 1:
            res = cand.get("result") or {}
            res["partner_pattern"] = partner
            res["fingerprint_note"] = (
                f"{reasons[0]}; kept as the partner of {partner} - one sample, both "
                "isotopes, the U-235 side of that uranium")
            notes.append(f"kept as a partner pattern: {cand['label']} "
                         f"({res['fingerprint_note']})")
            continue
        res = dict(cand.get("result") or {})
        for name in ("matched", "in_blob"):
            res[name] = []
        for name in ("claimed_peaks", "claimed_ids", "covered_ids", "covered_peaks"):
            if name in res:
                res[name] = []
        for name in ("strong_matched", "in_blob_strong", "strong_signals", "strong_line_hits",
                     "dominant_hits", "evidence_hits", "solid_covered", "claimed_count",
                     "cover", "cover_weight", "hit_quality", "amp_q", "delta_q", "strong_cov",
                     "strong_cov_weighted", "all_cov", "peak_cov", "mean_dist",
                     "dominant_bonus", "missing_penalty"):
            if name in res:
                res[name] = 0.0
        res["score"] = 0.0
        res["strong_missing"] = int(res.get("strong_total") or 0)
        res["fingerprint_failed"] = True
        res["fingerprint_note"] = "; ".join(reasons)
        cand["result"] = res
        cand["note"] = None      # the shifted look is dropped with the series
        notes.append(f"ruled out: {cand['label']} ({res['fingerprint_note']})")
    return notes


def auto_detect_apply_sample_rules(
    chains: List[Dict[str, object]],
    nuclides: List[Dict[str, object]],
) -> List[str]:
    """V0.16: what the sample itself says about the candidates.

    (1) Variants that describe ONE sample confirm each other. Chemically
        separated uranium is never one isotope - it is U-238 AND U-235, and after
        the separation both series grow their direct daughters back. Where both
        uranium variants stand on their own (each at least AUTO_PAIR_MIN_SCORE,
        each sitting on at least one significant peak) each gets AUTO_PAIR_BONUS:
        the 185,7 keV peak of U-235 and the 1001 keV blob of Pa-234m are one
        piece of uranium, and the two halves of that fingerprint are worth more
        together than each one alone.
    (2) The variant that leads the chains rules nuclides out. The chem-sptd variant
        of the uranium series holds no Ra-226, no Pb-214, no Bi-214 - those
        members were taken away with the separation. A single nuclide that this
        variant excludes cannot beat the chain that says it is not there, so it
        loses AUTO_SERIES_ABSENT_PENALTY and carries the reason in its note
        (the 186,2 keV line of Ra-226 sits 0,5 keV from the 185,7 keV line of
        U-235 - that peak is the U-235 line of this sample).

    Both marks land once on the candidate score, so the peak rows, the offers,
    the score ranking, the PDF pages and auto_detect.csv show one number."""
    notes: List[str] = []
    by_tag: Dict[Tuple[str, str], Dict[str, object]] = {
        (str(c["key"]), str(c.get("variant") or "")): c for c in chains}

    def eff(cand: Dict[str, object]) -> float:
        return float(auto_detect_effective(cand)[0])

    # (1) variants of one sample
    done: set = set()
    for tag, partners in sorted(CHAIN_VARIANT_PARTNERS.items()):
        group = [by_tag[tag]] if tag in by_tag else []
        for pt in partners:
            other = by_tag.get(pt)
            if other is not None:
                group.append(other)
        if len(group) < 2:
            continue
        group_tags = frozenset((str(c["key"]), str(c.get("variant") or "")) for c in group)
        if group_tags in done:
            continue
        if not all(eff(c) >= AUTO_PAIR_MIN_SCORE
                   and int((c.get("result") or {}).get("evidence_hits") or 0) >= 1
                   for c in group):
            continue
        done.add(group_tags)
        labels = [str(c["label"]) for c in group]
        for c in group:
            res = dict(c.get("result") or {})
            res["pair_partners"] = [l for l in labels if l != str(c["label"])]
            res["score"] = float(res.get("score") or 0.0) + AUTO_PAIR_BONUS
            res["pair_bonus"] = AUTO_PAIR_BONUS
            c["result"] = res
        notes.append("confirmed pair: " + " + ".join(labels))

    # (2) nuclides the leading variant of a series rules out - decided per series,
    # because the variants of ONE series describe different samples: a Ra-226
    # sample is the uranium series in secular equilibrium (Ra-226 present, and the
    # sec variant wins there), a chem-sptd separated uranium sample is the same
    # series without Ra-226 (there the chem-sptd variant wins).
    best_variant: Dict[str, Dict[str, object]] = {}
    for c in chains:
        ck = str(c["key"])
        cur = best_variant.get(ck)
        if cur is None or eff(c) > eff(cur):
            best_variant[ck] = c
    for ck, lead in sorted(best_variant.items()):
        if eff(lead) < AUTO_PATTERN_MIN_SCORE:
            continue
        absent = set(chain_variant_absent_keys(ck, str(lead.get("variant") or "")))
        if not absent:
            continue
        reason_chain = str(lead["label"])
        for cand in nuclides:
            nk = str(cand["key"])
            if nk not in absent:
                continue
            res = dict(cand.get("result") or {})
            res["score"] = max(0.0, float(res.get("score") or 0.0)
                               - AUTO_SERIES_ABSENT_PENALTY)
            res["absent_from"] = reason_chain
            res["absent_reason"] = (
                f"no {nuclide_label(nk)} in this sample: the chain "
                f"{reason_chain} rules this nuclide out")
            cand["result"] = res
            notes.append(f"ruled out by {reason_chain}: {nuclide_label(nk)}")
    return notes


def auto_detect_candidates(
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
    *,
    min_half_life_days: float = AUTO_MIN_HALFLIFE_DAYS,
    shield: Optional[Dict[str, object]] = None,
) -> Tuple[List[Dict[str, object]], List[Dict[str, object]], List[Dict[str, object]]]:
    """Score every candidate against the inventory: every decay chain in every
    variant first, then every single nuclide the app knows (the daughters of the
    series are in that list on purpose).

    Every candidate is looked at twice: on the axis as it is, and - when its own
    hits all sit on one side of their lines - with its axis note applied to its
    lines. The second look is stored separately and stays marked."""
    chains: List[Dict[str, object]] = []
    nuclides: List[Dict[str, object]] = []

    def build(kind: str, key: str, variant: str, label: str, arg: str,
              lines: List[Tuple[float, float]]) -> Dict[str, object]:
        # V0.22: only a series is a fingerprint. A single nuclide is judged by its
        # lines and its pattern (V0.15/V0.21 rules, window included) - nothing about
        # it changed here.
        fingerprint = (kind == "chain")
        strong_named = chain_strong_signals(key, variant)
        groups = auto_detect_line_groups(
            lines, model, axis_lo, axis_hi,
            xray_lines=list(NUCLIDE_XRAY_COMPLEMENTS.get(key) or []),
            strong_signals=strong_named)
        res = auto_detect_match_peaks(groups, peaks, model, fingerprint=fingerprint)
        # 18.12. Abschirm-Fluoreszenz (Pb-K-X-Roentgen): liegt im Spektrum der
        # breite Pb-Huegel an, so bekommt ein Kandidat, der sich NUR auf Maxima
        # unter AUTO_XRAY_ENERGY beweist, dort keinen Anspruch. Die Low-Energy-
        # Peaks werden fuer DIESEN Kandidaten herausgefiltert und der bestehende
        # Matcher rechnet alle Score-Felder neu. Ein Anker ueber der X-R-Grenze
        # (etablierte Ketten, Cs-137 662, Lu-176 306 ...) laesst alles unangetastet.
        # score_peaks: dieselbe Filterwirkung fuer Score UND Achsen-Notiz - sonst
        # passt eine Notiz die Linie um ein paarzehn keV und findet den Huegel
        # wieder (K40-Fall 18.12.: Th234 bei -17,7 keV Notiz auf dem Blob).
        score_peaks = peaks
        if shield is not None and _auto_shield_strip_unanchored(res, key, peaks, model):
            hi_peaks = [p for p in peaks
                        if float(p.get("x_centroid") or p.get("x") or 0.0)
                        >= AUTO_XRAY_ENERGY]
            if hi_peaks:
                res = auto_detect_match_peaks(groups, hi_peaks, model,
                                              fingerprint=fingerprint)
                score_peaks = hi_peaks
        res.update(auto_detect_score_candidate(res, score_peaks, model))
        # Nutzer-Regel 12.12.2026 (Korrektur nach Befund): LuX gehoert zum
        # Lu176-Set - waere der X-R-Komplex wirklich das Signal eines Lu176-
        # Zerfalls, muessten auch die starken Lu176-Linien sichtbar sein.
        # Fehlen sie in diesem Spektrum, straft DIESELBE Missing-Line-Logik
        # (AUTO_GROUP_MISSING_PENALTY je fehlender starker Mutter-Linie, Cap
        # AUTO_GROUP_MISSING_CAP) den LuX-Score ab: eine einzelne X-R-Linie ist
        # ohne sichtbare Geschwister-Linien kein eigenstaendiger Beweis. Das
        # ist die seit langem bestehende AutoDetect-Logik, nicht eine neue Decke.
        if str(key) in XRAY_SUPPLEMENT_KEYS:
            parent = next((p for p, s in NUCLIDE_XRAY_SUPPLEMENTS.items()
                           if str(s) == str(key)), None)
            if parent is not None:
                missing_parent = 0
                for pe, pa in (NUCLIDE_RELAMP.get(parent) or []):
                    pe, pa = float(pe), float(pa)
                    if pa < AUTO_STRONG_REL_AMP:
                        continue
                    tol = max(2.0, 0.5 * float(model.fwhm(pe)) if model else 0.0)
                    if not any(abs(float(p.get("x_centroid") or 0.0) - pe) <= tol
                               for p in peaks if not bool(p.get("weak"))):
                        missing_parent += 1
                if missing_parent:
                    res["score"] = max(
                        0.0,
                        float(res.get("score") or 0.0)
                        - min(AUTO_GROUP_MISSING_CAP,
                              AUTO_GROUP_MISSING_PENALTY * missing_parent))
                    res["xray_missing_parent"] = missing_parent
        cand: Dict[str, object] = {
            "kind": kind, "key": key, "variant": variant, "label": label,
            "arg": arg, "result": res, "lines": lines, "note": None,
        }
        note = auto_detect_axis_note_variant(lines, res, score_peaks, model, axis_lo, axis_hi,
                                           strong_signals=strong_named,
                                           fingerprint=fingerprint)
        if note is not None:
            cand["note"] = note
        return cand

    for ck in sorted(DECAY_CHAINS):
        for cv in chain_variants(ck):
            if ck == "u235" and cv == "chemsptd":
                # Nutzer-Regel 13.12.2026 (Auto-Modus): U235 [chem-sptd] ist
                # KEINE eigene Kette, sondern ein Einzelnuklid mit mehreren
                # Linien (wie Lu176). Eine "Kette" heisst chem-sptd nur das
                # gemeinsame U238+U235-Muster; U238 [chem-sptd] bleibt Kette.
                # (Sonst stiehlt die "Kette" im Lu176_10h-Fall den echten
                # Lu176-202-keV-Peak per Zufallstreffer +8.6 keV.)
                continue
            lines = [(float(e), float(a)) for _n, e, a in chain_lines(ck, cv)]
            if not lines:
                continue
            chains.append(build(
                "chain", ck, cv,
                (CHAIN_JOINT_LABEL if ck == CHAIN_JOINT_KEY
                 else f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS_EN.get(cv, cv)}]"),
                f"--chain {ck}:{chain_variant_short(cv)}", lines))

    # V0.16e: separated uranium is one piece of material, so when both halves of the
    # chem-sptd pattern stand on their own they are reported as ONE chain evaluation -
    # one candidate, one score, one conclusion. Where only one half stands (a sample
    # that really is one isotope), the single variant stays as it was.
    if AUTO_JOINT_CHEM_CHAIN:
        joint = next((c for c in chains if str(c["key"]) == CHAIN_JOINT_KEY), None)
        halves = [c for c in chains
                  if (str(c["key"]), str(c.get("variant") or ""))
                  in {("u238", "chemsptd"), ("u235", "chemsptd")}]
        if joint is not None and len(halves) == 2 and all(
                float((c.get("result") or {}).get("score") or 0.0) >= AUTO_PAIR_MIN_SCORE
                and int((c.get("result") or {}).get("evidence_hits") or 0) >= 1
                for c in halves):
            chains = [c for c in chains if c not in halves]
            joint["joint_parts"] = [str(c["label"]) for c in halves]
            joint["joint_part_scores"] = [float((c.get("result") or {}).get("score") or 0.0)
                                          for c in halves]
            joint["joint_note"] = ("one chain, both isotopes of the same sample: "
                                   + " + ".join(str(c["label"]) for c in halves))
        elif joint is not None and halves:
            # the merged pattern is only useful when it actually joins something: if
            # it does not stand as a pair and scores no better than its own halves,
            # it is dropped so the report does not show the same peak as two chains
            best_half = max(float((c.get("result") or {}).get("score") or 0.0) for c in halves)
            if float((joint.get("result") or {}).get("score") or 0.0) <= best_half:
                chains = [c for c in chains if c is not joint]
            res = dict(joint.get("result") or {})
            res["pair_partners"] = [str(c["label"]) for c in halves]
            joint["result"] = res
    for nk in sorted(NUCLIDES, key=str.lower):
        if nk in DECAY_CHAINS and nk != "u235":
            # Nutzer-Regel 13.12.2026: u235 ist ausgenommen - im Auto-Modus
            # tritt es als Einzelnuklid mit mehreren Linien an (185.7 stark),
            # nicht mehr als Kette "chem-sptd".
            continue          # series parents have no gamma lines of their own
        lines = auto_detect_nuclide_lines(nk)
        if not lines:
            continue
        nuclides.append(build("nuclide", nk, "", nuclide_label(nk),
                              f"--nuclide {nk}", lines))
    # V0.16b: a series is a fingerprint - one line that fits is not a series, and
    # the peak that single line reached stays free for the single nuclides.
    auto_detect_chain_fingerprint(chains, peaks, model, axis_lo, axis_hi)
    # V0.16: what the sample says about its candidates - variants of one sample
    # confirm each other, and the leading chain variant rules nuclides out.
    auto_detect_apply_sample_rules(chains, nuclides)
    chains.sort(key=lambda c: (-auto_detect_effective(c)[0], str(c["label"])))
    nuclides.sort(key=lambda c: (-auto_detect_effective(c)[0], str(c["label"])))
    # V0.14: the half-life gate. A nuclide of a few days or hours is gone from a
    # sample that has been lying around - it can only be there if it was made
    # recently (irradiation, a fresh fission product). Leaving those out is the
    # single biggest gain in honesty: Rh-106 (30 s), Zn-63 (38 min), Nd-147
    # (11 d), U-237 (6,7 d), In-111 (2,8 d) or Ga-67 (3,3 d) were the candidates
    # that kept beating Cs-137, Co-60 and Kr-85 in the test spectra. Members of
    # a decay chain are exempt - a short-lived daughter is present as long as
    # its parent is (Bi-214 in a Ra-226 sample, Tl-208 in a Th-232 sample).
    skipped: List[Dict[str, object]] = []
    if min_half_life_days > 0.0:
        chain_members = auto_detect_chain_nuclide_keys()
        keep: List[Dict[str, object]] = []
        for cand in nuclides:
            nk = str(cand["key"])
            days = auto_detect_half_life_days(nk)
            if days is None or nk in chain_members or days >= min_half_life_days:
                keep.append(cand)
            else:
                skipped.append({
                    "key": nk, "label": str(cand["label"]), "half_life_days": days,
                    "half_life": auto_detect_half_life_text(nk),
                    "score": float((cand.get("result") or {}).get("score") or 0.0),
                })
        nuclides = keep
        skipped.sort(key=lambda s: (-float(s["score"]), str(s["label"])))
    return chains, nuclides, skipped


def auto_detect_signal_rows(
    peaks: List[Dict[str, float]],
    chains: List[Dict[str, object]],
    nuclides: List[Dict[str, object]],
    *,
    min_score: float = AUTO_SHOW_MIN_SCORE,
) -> List[Dict[str, object]]:
    """Raw material for the two cross-checks: for every peak of the inventory the
    candidates that reach it, chains and single nuclides apart.

    min_score is still the line: a 40-point chain hit is no chain match, a
    nuclide at 55 points is no identification. What V0.14 adds is what happens
    with the hits below that line: every peak gets its best candidate named -
    marked as being below the score line, and never as a match. A table that
    finds nothing at a peak while the ranking proposes a nuclide for it was the
    confusion this release had to get rid of.

    A nuclide that is a member of an established chain is favoured by
    AUTO_CHAIN_MEMBER_BONUS: when the Th232 series is on the table, Pb212 and
    Tl208 are the first candidates for the peaks the chain has not explained -
    before a Ra223, whose series was never seen in this spectrum."""
    rank_of: Dict[Tuple[str, str, str], int] = {}
    for i, cand in enumerate(chains, start=1):
        rank_of[("chain", str(cand["key"]), str(cand["variant"]))] = i
    for i, cand in enumerate(nuclides, start=1):
        rank_of[("nuclide", str(cand["key"]), "")] = i

    chain_hits: Dict[int, Dict[Tuple[str, str, str, float], Dict[str, object]]] = {}
    nuc_hits: Dict[int, Dict[Tuple[str, str, str, float], Dict[str, object]]] = {}

    def collect(cand: Dict[str, object],
                bucket: Dict[int, Dict[Tuple[str, str, str, float], Dict[str, object]]]) -> None:
        views: List[Tuple[float, Dict[str, object]]] = [(0.0, cand.get("result") or {})]
        note = cand.get("note")
        if isinstance(note, dict):
            views.append((float(note.get("offset") or 0.0), note.get("result") or {}))
        for offset, res in views:
            for hit in list(res.get("matched") or []) + list(res.get("in_blob") or []):
                row = auto_detect_hit_row(cand, hit, res)
                if float(hit.get("x") or 0.0) < AUTO_XRAY_ENERGY:
                    # the K X-ray complexes of shielding, sample and detector sit
                    # under AUTO_XRAY_ENERGY in every spectrum: a candidate that
                    # only proves itself there never leads the list
                    row["score"] = min(float(row["score"]), AUTO_XRAY_SCORE_CAP)
                tag = (str(cand["kind"]), str(cand["key"]), str(cand["variant"]),
                       round(float(hit.get("cen_lit") or 0.0), 2))
                row["rank"] = rank_of.get(
                    (str(cand["kind"]), str(cand["key"]), str(cand["variant"])), 0)
                row["axis_note_kev"] = offset
                if offset:
                    row["candidate_score"] = float(res.get("score") or 0.0)
                row["chain_member"] = ""
                row["series"] = (auto_detect_series_note(str(cand["key"]))
                                 if cand["kind"] == "nuclide" else "")
                row["absent_reason"] = ""
                if cand["kind"] == "nuclide" and (res.get("absent_reason") or cand.get("absent_reason")):
                    # V0.16c: what the sample rules out is ruled out in every table.
                    # A nuclide the leading chain variant of this sample cannot hold
                    # carries the same penalty here that its candidate score carries -
                    # otherwise step 3 and 4b would offer Ra-226 in a spectrum whose
                    # chains say 'a chem-sptd separated sample, no Ra-226 in it'.
                    row["score"] = max(0.0, float(row["score"]) - AUTO_SERIES_ABSENT_PENALTY)
                    row["absent_reason"] = str(res.get("absent_reason") or cand.get("absent_reason") or "")
                row["pattern"] = False
                row["mark"] = ""
                keep = bucket.setdefault(int(hit["peak_idx"]), {})
                old = keep.get(tag)
                if old is None or float(row["score"]) > float(old["score"]):
                    keep[tag] = row

    for cand in chains:
        collect(cand, chain_hits)
    for cand in nuclides:
        collect(cand, nuc_hits)

    for p in peaks:
        pi = int(p["idx"])
        if bool(p.get("weak")):
            for h in list(chain_hits.get(pi, {}).values()) + list(nuc_hits.get(pi, {}).values()):
                h["score"] = min(float(h["score"]), AUTO_WEAK_SCORE_CAP)

    # established chains: this many peaks above the score line, or the chain is
    # only a suggestion and its members get no privilege
    chain_peaks: Dict[Tuple[str, str], set] = {}
    for pi, rows_by_line in chain_hits.items():
        for h in rows_by_line.values():
            if float(h["score"]) > min_score:
                chain_peaks.setdefault((str(h["key"]), str(h["variant"])), set()).add(pi)
    established = {k for k, v in chain_peaks.items() if len(v) >= AUTO_ESTABLISH_PEAKS}
    # V0.16e: same rule as auto_detect_established_chains - a chain whose candidate
    # score stands above the line and whose strong lines are matched on at least
    # AUTO_ESTABLISH_PEAKS separate peaks is established even when the individual
    # signals are weak lines of the series.
    chain_labels: Dict[Tuple[str, str], str] = {
        (str(c["key"]), str(c.get("variant") or "")): str(c["label"]) for c in chains}
    # one reading per series: a series that already stands as one variant (Ra-226 in
    # secular equilibrium) does not also get the chem-sptd separated reading of the
    # same series through the pattern route
    classic_keys = {str(k[0]) for k in established}
    for cand in chains:
        k = (str(cand["key"]), str(cand.get("variant") or ""))
        if k in established or str(k[0]) in classic_keys:
            continue
        res = cand.get("result") or {}
        claimed_peaks = {int(x) for x in list(res.get("claimed_peaks") or [])}
        strong = int(res.get("strong_matched") or 0) + int(res.get("in_blob_strong") or 0)
        if (float(res.get("score") or 0.0) >= min_score and strong >= AUTO_ESTABLISH_PEAKS
                and len(claimed_peaks) >= AUTO_ESTABLISH_PEAKS):
            established.add(k)
    members: Dict[str, str] = {}
    for ck, cv in sorted(established):
        tag = chain_labels.get((ck, cv)) or f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS_EN.get(cv, cv)}]"
        for name, _e, _a in chain_lines(ck, cv):
            nk = normalize_nuclide(str(name))
            if nk:
                members.setdefault(nk, tag)

    # pattern candidates: a nuclide that brings several solid peaks home
    pattern_of: Dict[Tuple[str, str], bool] = {}
    for cand in nuclides:
        eff, _note = auto_detect_effective(cand)
        res = cand.get("result") or {}
        pattern_of[("nuclide", str(cand["key"]))] = bool(
            eff >= AUTO_PATTERN_MIN_SCORE and int(res.get("solid_covered") or 0) >= 2)

    for rows_by_line in nuc_hits.values():
        for h in rows_by_line.values():
            if pattern_of.get(("nuclide", str(h["key"]))):
                h["pattern"] = True
            member = members.get(str(h["key"]))
            if member:
                h["chain_member"] = member
                h["score"] = min(100.0, float(h["score"]) + AUTO_CHAIN_MEMBER_BONUS)

    rows: List[Dict[str, object]] = []
    for p in peaks:
        pi = int(p["idx"])
        weak = bool(p.get("weak"))
        ch_all = list(chain_hits.get(pi, {}).values())
        nu_all = list(nuc_hits.get(pi, {}).values())
        ch = [h for h in ch_all if float(h["score"]) > min_score]
        nu = [h for h in nu_all if float(h["score"]) > min_score]
        # below the line, but named: the established chain reaches this peak too
        near = [h for h in ch_all
                if float(h["score"]) <= min_score
                and (str(h["key"]), str(h["variant"])) in established]
        # below the line, but named: a pattern candidate has another line here
        extra = [h for h in nu_all
                 if float(h["score"]) <= min_score and bool(h.get("pattern"))]
        ch.sort(key=lambda h: (-float(h["score"]), str(h["line"])))
        nu.sort(key=lambda h: (-(AUTO_ROW_BLEND * float(h["candidate_score"])
                                 + (1.0 - AUTO_ROW_BLEND) * float(h["score"])),
                               str(h["line"])))
        near.sort(key=lambda h: (-float(h["score"]), str(h["line"])))
        extra.sort(key=lambda h: (-float(h["candidate_score"]), -float(h["score"])))
        # V0.14: no peak is left without a name. When nothing reaches the score
        # line the strongest candidate is shown anyway, clearly marked as being
        # below the line - a table that says "no candidate" while the report
        # names one somewhere else was the confusion of V0.13.
        ch_below: List[Dict[str, object]] = []
        nu_below: List[Dict[str, object]] = []
        if not ch and AUTO_LIST_BELOW and ch_all:
            ch_below = [max(ch_all, key=lambda h: float(h["score"]))]
        if not nu and AUTO_LIST_BELOW and nu_all:
            nu_below = [max(nu_all, key=lambda h: float(h["score"]))]
        if nu:
            nu[0]["mark"] = "best"
        if ch:
            ch[0]["mark"] = "best"
        for h in ch_below + nu_below:
            h["mark"] = "best below the line"
        rows.append({
            "peak": p,
            "na_id": str(p.get("na_id") or ""),
            "weak": weak,
            "chains": ch[:AUTO_CHAIN_ROWS],
            "nuclides": nu[:AUTO_NUC_ROWS],
            "chains_below": ch_below,
            "nuclides_below": nu_below,
            "chains_near": near[:AUTO_CHAIN_ROWS],
            "patterns": extra[:AUTO_PATTERN_EXTRA_ROWS],
            "chain_hits_total": len(ch),
            "nuclide_hits_total": len(nu),
            "chain_match": bool(ch),
            "established": sorted(established),
            "chain_members": sorted(members),
        })
    return rows


AUTO_NO_CHAIN_TEXT = "no chain match found"


def auto_no_hit_text(min_score: float) -> str:
    """Text used when a peak has no candidate above the score line."""
    return f"no candidate above {float(min_score):.0f} points"


def auto_detect_plan(
    rows: List[Dict[str, object]],
    chains: List[Dict[str, object]],
    nuclides: List[Dict[str, object]],
    *,
    min_score: float = AUTO_SHOW_MIN_SCORE,
) -> Dict[str, object]:
    """The fixed order Auto Detect works in.

    1. every peak is cross-checked against the decay chains. A peak with a chain
       score above the line belongs to that chain; a peak without one is
       reported as 'no chain match found'.
    2. only the peaks the chains did NOT explain are worked through against the
       single nuclides - one peak at a time, NA1 first, then NA2 and so on.
    3. if no chain match was found at all, step 2 runs over every peak."""
    matched = [r for r in rows if r["chains"]]
    # V0.16f (instruction): a signal that was assigned to a decay chain stays with
    # that chain. It is grouped in section 2, marked there, and it never appears in
    # section 3 or 4b as a single nuclide again. Assigned means: the chain hit it
    # above the score line, or an established chain reaches it (chains_near).
    assigned: Dict[str, str] = {}
    chain_groups: Dict[str, Dict[str, Dict[str, object]]] = {}
    for r in rows:
        na = str(r.get("na_id") or "")
        peak = r.get("peak") or {}
        try:
            energy = float(peak.get("x_centroid") or peak.get("x") or 0.0)
        except (TypeError, ValueError):
            energy = 0.0
        for bucket in ("chains", "chains_near"):
            for h in (r.get(bucket) or []):
                label = str(h.get("candidate") or "")
                if not label or not na:
                    continue
                if na not in assigned:
                    assigned[na] = label
                    r["chain_assigned"] = label
                at = chain_groups.setdefault(label, {})
                prev = at.get(na)
                if prev is None or float(h.get("score") or 0.0) > float(prev["score"]):
                    at[na] = {"na": na, "energy": energy, "score": float(h["score"]),
                              "line_kev": float(h.get("line_energy") or 0.0),
                              "member": str(h.get("line_of") or h.get("candidate") or ""),
                              "delta": float(h.get("delta") or 0.0),
                              "above": bool(bucket == "chains")}
    chain_groups_out = {label: sorted(list(at.values()), key=lambda d: (d["na"], -d["score"]))
                        for label, at in chain_groups.items()}
    leftover = [r for r in rows if str(r.get("na_id") or "") not in assigned]
    claimed: Dict[Tuple[str, str], List[Tuple[str, float, float]]] = {}
    for r in matched:
        na = str(r["na_id"])
        for h in list(r["chains"]):
            claimed.setdefault((str(h["key"]), str(h["variant"])), []).append(
                (na, float(h["score"]), float(h["line_energy"])))
    na_of = {int(p["idx"]): str(p.get("na_id") or "") for p in
             [r["peak"] for r in rows]}
    summary: List[Dict[str, object]] = []
    for cand in chains:
        k = (str(cand["key"]), str(cand["variant"]))
        hits = claimed.get(k)
        if not hits:
            continue
        res = cand["result"]
        # Peaks this chain does reach, but not above the score line: they stay
        # in the picture (a chain can claim a peak and still be too far away
        # from it), listed apart so nobody reads them as a match.
        above = {h[0] for h in hits}
        below = [na_of.get(int(pi), "") for pi in list(res.get("claimed_peaks") or [])
                 if na_of.get(int(pi), "") and na_of.get(int(pi), "") not in above]
        summary.append({
            "kind": "chain",
            "key": k[0],
            "variant": k[1],
            "label": str(cand["label"]),
            "arg": str(cand["arg"]),
            "candidate_score": float(res["score"]),
            "peaks": [h[0] for h in hits],
            "peaks_below_line": below,
            "best_peak_score": max(h[1] for h in hits),
            "strong_matched": int(res["strong_matched"]) + int(res["in_blob_strong"]),
            "strong_total": int(res["strong_total"]),
            "claimed_count": int(res["claimed_count"]),
            "peaks_total": int(res["peaks_total"]),
            "mean_dist": float(res["mean_dist"]),
            "amp_q": float(res["amp_q"]),
            "axis_hint": float(res.get("axis_hint") or 0.0),
            "hint_anchors": int(res.get("hint_anchors") or 0),
            "hint_spread": float(res.get("hint_spread") or 0.0),
            "carrier_share": float(res.get("carrier_share") or 0.0),
            "carrier_found": int(res.get("carrier_found") or 0),
            "carrier_count": int(res.get("carrier_count") or 0),
            "carrier_missing": [str(x) for x in list(res.get("carrier_missing") or [])],
            "carrier_out_of_reach": int(res.get("carrier_out_of_reach") or 0),
            "carrier_reach_keV": float(res.get("carrier_reach_keV") or 0.0),
            "partner_pattern": str(res.get("partner_pattern") or ""),
            # V0.22 (report): what the fingerprint admitted without claiming it, and
            # what the diagnostic anchors decided about this series.
            "shown_lines": [{"label": str(s["label"]).strip(), "line": float(s["line_keV"]),
                             "peak": float(s["x"]), "delta": float(s["abs_delta"])}
                            for s in list(res.get("seen_lines") or [])],
            "shown_missing": [str(x) for x in list(res.get("seen_missing") or [])],
            "anchored": bool(cand.get("anchored")),
            "axis_note_keV": float(cand.get("axis_note_keV") or 0.0),
            "anchor_refuted": str(res.get("anchor_refuted") or ""),
        })
    summary.sort(key=lambda c: (-float(c["best_peak_score"]), -float(c["candidate_score"]),
                                str(c["label"])))
    dropped = [{"label": str(c["label"]),
                "note": str((c.get("result") or {}).get("fingerprint_note") or ""),
                "lines": int((c.get("result") or {}).get("strong_total") or 0)}
               for c in chains if (c.get("result") or {}).get("fingerprint_failed")]
    return {
        "rows": rows,
        "matched": matched,
        "leftover": leftover,
        "chain_summary": summary,
        "chain_assigned": assigned,
        "chain_groups": chain_groups_out,
        "chain_found": bool(matched),
        "chain_fingerprints": dropped,
        "all_chains": chains,
        "all_nuclides": nuclides,
    }


def auto_detect_offers(plan: Dict[str, object]) -> List[Dict[str, object]]:
    """What the window gets as an offer A, B, C, D - ranked by candidate strength.

    V0.12 collected the offers peak by peak: the best candidate of NA1 became A,
    the best of NA2 became B and so on, until the list was full. That made the
    ranking depend on which peak happens to come first - a 39 keV X-ray complex
    could fill the whole list while the candidate that describes the spectrum
    (and wins the candidate ranking clearly) never appeared.

    Now the candidates decide the order: chains that matched first, then the
    single nuclides in the order of their candidate score. A candidate only
    becomes an offer when at least one SOLID peak of the inventory sits on one
    of its lines above the score line. Auto Detect applies nothing."""
    offers: List[Dict[str, object]] = []
    seen: set = set()
    limit = max(1, AUTO_SHOW_VARIANTS)

    rows = list(plan.get("rows") or [])
    solid_peaks = {str(r["na_id"]) for r in rows if not bool(r.get("weak"))}
    peaks_of = {int(r["peak"]["idx"]): str(r["na_id"]) for r in rows}

    def peaks_above_line(cand: Dict[str, object]) -> List[str]:
        out: List[str] = []
        for r in rows:
            for h in list(r.get("chains") or []) + list(r.get("nuclides") or []):
                if (str(h["kind"]), str(h["key"]), str(h["variant"])) == (
                        str(cand["kind"]), str(cand["key"]), str(cand["variant"])):
                    na = str(r["na_id"])
                    if na not in out:
                        out.append(na)
        return out

    def add(cand: Dict[str, object], na_list: List[str], score: float,
            why: str = "") -> None:
        key = (str(cand["kind"]), str(cand["key"]), str(cand["variant"]))
        if key in seen or len(offers) >= limit:
            return
        seen.add(key)
        res = cand["result"]
        note = cand.get("note")
        if isinstance(note, dict) and float((note.get("result") or {}).get("score") or 0.0) > float(
                res.get("score") or 0.0):
            res = note["result"]        # show the numbers of the look that won
        if str(cand["kind"]) == "chain":
            chains_out = [(str(cand["key"]), str(cand["variant"] or ""))]
            nuclides_out: List[Tuple[str, str]] = []
        else:
            chains_out = []
            nuclides_out = [(str(cand["key"]), "full")]
        detail = (
            f"covers {', '.join(na_list)}; solid peaks "
            f"{sum(1 for na in na_list if na in solid_peaks)}, strong lines "
            f"{int(res.get('strong_signals') or 0)}/{int(res['strong_total'])} on separate peaks"
            + (f" ({int(res['strong_matched']) + int(res['in_blob_strong'])} lines sit on them)"
               if (int(res.get('strong_signals') or 0)
                   < int(res['strong_matched']) + int(res['in_blob_strong'])) else "")
            + f", {int(res['claimed_count'])}/{int(res['peaks_total'])} peaks of the "
              f"inventory, mean distance {float(res['mean_dist']):.1f} keV, amplitude "
              f"plausibility {float(res['amp_q']):.2f}")
        if why:
            detail += f"; {why}"
        partners = list(res.get("pair_partners") or [])
        if partners:
            detail += ("; confirmed by " + ", ".join(partners)
                       + " - one sample, both isotopes")
        absent_reason = str(res.get("absent_reason") or "")
        if absent_reason:
            detail += f"; {absent_reason}"
        if isinstance(note, dict) and float(note.get("offset") or 0.0):
            detail += f"; axis note {float(note['offset']):+.1f} keV (shown only, not applied)"
        member = auto_detect_series_note(str(cand["key"]))
        if member and str(cand["kind"]) == "nuclide":
            detail += f"; member of the {member}"
        offers.append({
            "letter": chr(ord("A") + len(offers)),
            "score": float(score),
            "kind": str(cand["kind"]),
            "label": str(cand["label"]),
            "chains": chains_out,
            "nuclides": nuclides_out,
            "detail": detail,
            "peaks": list(na_list),
        })

    chain_lookup: Dict[Tuple[str, str], Dict[str, object]] = {
        (str(c["key"]), str(c["variant"])): c for c in list(plan.get("all_chains") or [])}
    members: Dict[str, str] = {}
    # one entry per candidate: [group, score, label, candidate, peaks, why]. Group 0
    # leads the list (an established chain, a candidate that carries one of the
    # most prominent peaks), group 1 competes by score.
    entries: List[List[object]] = []

    for item in list(plan.get("chain_summary") or []):
        cand = chain_lookup.get((str(item["key"]), str(item["variant"])))
        if cand is None:
            continue
        peaks = [str(na) for na in list(item["peaks"])]
        established = len(peaks) >= AUTO_ESTABLISH_PEAKS or (
            (str(item["key"]), str(item["variant"])) in
            {(str(a), str(b)) for a, b in [tuple(x) for x in list(plan.get("established") or [])]})
        if established:
            tag = str(item["label"])
            for name, _e, _a in chain_lines(str(item["key"]), str(item["variant"])):
                nk = normalize_nuclide(str(name))
                if nk:
                    members.setdefault(nk, tag)
        eff, _note = auto_detect_effective(cand)
        entries.append([0 if established else 1, eff, str(item["label"]), cand, peaks, ""])

    # the single nuclides, in the order of their candidate score over the whole
    # inventory - not in the order of the peaks they happen to touch first
    for cand in list(plan.get("all_nuclides") or []):
        eff, _note = auto_detect_effective(cand)
        res = cand.get("result") or {}
        note = cand.get("note") if isinstance(cand.get("note"), dict) else {}
        note_res = note.get("result") or {}
        if int(res.get("solid_covered") or 0) < 1 and int(note_res.get("solid_covered") or 0) < 1:
            continue       # no solid peak of the inventory carries a line of this candidate
        na_list = peaks_above_line(cand)
        why = ""
        if not any(na in solid_peaks for na in na_list):
            # no single signal of this candidate clears the score line, but its
            # lines do sit on solid peaks: then it is the pattern that counts
            best = note_res if int(note_res.get("solid_covered") or 0) > int(
                res.get("solid_covered") or 0) else res
            na_list = [str(peaks_of.get(int(k), "")) for k in
                       list(best.get("claimed_peaks") or []) if peaks_of.get(int(k))]
            why = "no single signal above the line, its pattern is what counts"
        score = eff + (AUTO_CHAIN_MEMBER_BONUS
                       if str(cand["key"]) in members else 0.0)
        # V0.15: the pattern of this nuclide - companions found, strong lines
        # missing - moves the offer too, so the window ranks by the same certainty
        # the tables and auto_detect.csv show.
        grp = dict(plan.get("pattern_groups") or {}).get(str(cand["label"]))
        if grp:
            score += float(grp["adjust"])
            sigs = ", ".join(str(s["na"]) for s in list(grp["signals"])[:AUTO_GROUP_MAX_SIGNALS])
            pattern_txt = (f"pattern {int(grp['found'])}/{int(grp['expected'])} strong lines "
                           f"({sigs}), {float(grp['adjust']):+.0f} points")
            absent = auto_detect_group_absent_text(grp)
            if absent:
                pattern_txt += f"; no signal of its own: {absent}"
            why = (why + "; " if why else "") + pattern_txt
        if _note and bool(cand.get("note_only")):
            # V0.16: the ceiling of a loose axis hint also holds when a pattern
            # bonus is added on top of it - such a candidate is listed as a hint
            # about the axis, never as a match.
            score = min(score, AUTO_NOTE_ONLY_CAP)
            why = (why + "; " if why else "") + \
                "fits only with an axis note - a hint about the axis, not a match"
        entries.append([1, score, str(cand["label"]), cand, na_list, why])

    # the most prominent peaks of the spectrum and the strongest candidates that
    # carry them belong in the offer list: that is where a sample shows itself
    protected: set = set()
    ranked_peaks = sorted(
        (r for r in rows
         if not bool(r.get("weak")) and float(r["peak"].get("x_centroid") or 0.0) >= AUTO_XRAY_ENERGY),
        key=lambda r: -auto_detect_peak_weight(r["peak"]))[:max(1, int(AUTO_PROTECT_PEAKS))]
    for r in ranked_peaks:
        claimants: Dict[Tuple[str, str, str], float] = {}
        for h in (list(r.get("chains") or []) + list(r.get("nuclides") or [])
                  + list(r.get("patterns") or []) + list(r.get("chains_near") or [])):
            tag = (str(h["kind"]), str(h["key"]), str(h["variant"]))
            eff_h = float(h.get("candidate_score") or 0.0) + (
                AUTO_CHAIN_MEMBER_BONUS if str(h["key"]) in members else 0.0)
            claimants[tag] = max(claimants.get(tag, 0.0), eff_h)
        top = sorted(claimants.items(), key=lambda kv: (-kv[1], kv[0]))[
            :max(1, int(AUTO_PROTECT_PER_PEAK))]
        for tag, _best in top:
            protected.add(tag)
    # an established chain leads the list - unless a single nuclide beats it by
    # clear margin: then the list follows the scores and says so
    best_nuclide = max((float(e[1]) for e in entries if int(e[0]) == 1), default=0.0)
    for entry in entries:
        if int(entry[0]) != 0:
            continue
        if float(entry[1]) < best_nuclide - AUTO_CHAIN_LEAD_MARGIN:
            entry[0] = 1
        elif float(entry[1]) < best_nuclide:
            entry[5] = ("established chain, listed first although a single nuclide scores "
                        "higher here - see the score ranking")

    def tag_of(entry: List[object]) -> Tuple[str, str, str]:
        cand = entry[3]
        return (str(cand["kind"]), str(cand["key"]), str(cand["variant"]))

    entries.sort(key=lambda e: (int(e[0]), -float(e[1]), str(e[2])))
    chosen = entries[:limit]

    # Safety net: a candidate that carries one of the most prominent peaks of
    # this spectrum belongs in the offer list even when its overall score
    # ranks it behind the others - the prominent peaks are where a sample
    # shows itself. It takes the place of the weakest offer, never the place
    # of an established chain, and never that of a candidate that scores more
    # than AUTO_PROTECT_MAX_GAP points better than it.
    for entry in entries[limit:]:
        if tag_of(entry) not in protected:
            continue
        weakest = chosen[-1]
        if int(weakest[0]) == 0 or tag_of(weakest) in protected:
            continue
        if float(entry[1]) < AUTO_PROTECT_MIN_SCORE:
            continue
        if float(entry[1]) < float(weakest[1]) - AUTO_PROTECT_MAX_GAP:
            continue
        entry[5] = (f"{entry[5]}; " if entry[5] else "") + \
            "carries one of the most prominent peaks of this spectrum"
        chosen[-1] = entry

    for entry in chosen:
        add(entry[3], list(entry[4]), float(entry[1]), str(entry[5]))
    return offers


def auto_detect_score_explanation() -> str:
    """Short note on how to read the two scores (kept in the log and on the pages)."""
    return (
        "How to read the scores:\n"
        f"  Peak score (0-100, one peak x one candidate - 'is this peak the line of this "
        f"nuclide?'): {AUTO_W_HIT_MATCH * 100:.0f} % how well the peak sits on the line "
        f"(window = {AUTO_MATCH_FWHM_FACTOR:.2f} x measured width), {AUTO_W_HIT_PEAK * 100:.0f} % "
        f"how significant the peak is (its integrated SNR), {AUTO_W_HIT_LINE * 100:.0f} % how "
        f"strong the matched line is, {AUTO_W_HIT_PATTERN * 100:.0f} % the pattern of the "
        f"candidate - present lines add, missing strong lines subtract. A weak maximum "
        f"(SNR < {AUTO_STRONG_PEAK_SNR:.1f}) never scores above {AUTO_WEAK_SCORE_CAP:.0f}, a "
        f"maximum under {AUTO_XRAY_ENERGY:.0f} keV (weighting rule, see below) never "
        f"above {AUTO_XRAY_SCORE_CAP:.0f}.\n"
        f"  Signals that belong together (section 3b): a nuclide with more than one strong "
        f"line in the measured axis is judged with its whole pattern. A second signal of the "
        f"same nuclide confirms the first one and is worth {AUTO_GROUP_BONUS:+.0f} points per "
        f"companion (max {AUTO_GROUP_BONUS_CAP:+.0f}); a strong line of that pattern that "
        f"carries no signal costs {AUTO_GROUP_MISSING_PENALTY:.0f} points per line (max "
        f"{AUTO_GROUP_MISSING_CAP:.0f}). The adjustment lands on the peak score once, so "
        f"section 3, section 3b, section 4b, the PDF pages and auto_detect.csv show one and "
        f"the same number. Only strong lines (relative amplitude at least "
        f"{AUTO_STRONG_REL_AMP:.2f}) take part, a signal a decay chain explains is never a "
        f"companion, and a weak maximum stays under {AUTO_WEAK_SCORE_CAP:.0f} whatever its "
        f"neighbours say.\n"
        f"  Candidate score (0-100, one candidate over the whole inventory - 'how much of "
        f"this spectrum does this nuclide explain?'): {AUTO_W_PATTERN * 100:.0f} % quality of "
        f"its own hits (the line-weighted mean of the peak scores its strong lines reach on "
        f"significant peaks), {AUTO_W_COMPLETE * 100:.0f} % completeness of its own strong "
        f"lines, {AUTO_W_COVER * 100:.0f} % of the significant peak weight it claims (peak "
        f"height x width, maxima under 150 keV weighed {AUTO_XRAY_WEIGHT:.2f}, one peak "
        f"capped), {AUTO_W_AMPLITUDE * 100:.0f} % "
        f"amplitude plausibility, {AUTO_W_DELTA * 100:.0f} % how close the hits sit. On "
        f"top: {AUTO_DOMINANT_BONUS:+.0f} for every one of the three biggest peaks it carries "
        f"(max {AUTO_DOMINANT_CAP:+.0f}), {AUTO_MULTI_PEAK_BONUS:+.0f} per solid peak beyond the "
        f"first (max {AUTO_MULTI_PEAK_CAP:+.0f}), {AUTO_COMPLETE_PATTERN_BONUS:+.0f} for a "
        f"complete strong-line pattern. Off: {AUTO_MISSING_LINE_PENALTY:.0f} per strong line that "
        f"should be there and is not (max {AUTO_MISSING_LINE_CAP:.0f}). Completeness counts "
        f"SIGNALS: one maximum completes at most one strong line of a candidate, so a blob "
        f"that is wider than the resolution cannot 'find' a whole pattern on its own. A "
        f"candidate whose strong lines sit on no significant peak stays under "
        f"{AUTO_NO_LINE_CAP:.0f}, one strong line of several under {AUTO_ONE_LINE_CAP:.0f}, and "
        f"a candidate whose only strong line lies under {AUTO_XRAY_ENERGY:.0f} keV under "
        f"{AUTO_XRAY_SINGLE_CAP:.0f} (one line in the X-ray region is a hint about a peak, not "
        f"a proof of a nuclide). Single nuclides with a "
        f"half-life below {AUTO_MIN_HALFLIFE_DAYS:.0f} days are left out - they are gone from "
        f"a stored sample (members of a decay chain are exempt, --auto-all-half-lives lists "
        f"them).\n"
        f"  A series is a fingerprint: a chain candidate needs {AUTO_CHAIN_MIN_SIGNALS} peaks of "
        f"its own lines in this spectrum, long series and short ones alike. One line that fits "
        f"is one peak near one tabulated energy, not the series - such a chain is dropped with "
        f"score 0 and the peak it reached stays free for the single nuclides of the next step.\n"
        f"  The strongest lines of a series are a presence test, not an intensity debt "
        f"(V0.19). Every chain variant names its must-lines in chain_schemes.py: U-238 in "
        f"secular equilibrium Pb-214 242,0 / Pb-214 295,2 / Bi-214 609,3, the Th-232 series "
        f"Pb-212 238,6 / Tl-208 583,2, separated uranium Th-234 63,3 / 92,4 and U-235 185,7, "
        f"U-235 in secular equilibrium Ra-223 83,8 and U-235 185,7 (a variant that names none "
        f"falls back to its lines of at least {AUTO_CHAIN_MUST_RELAMP:.2f} of its strongest "
        f"line, at or above {AUTO_CHAIN_MUST_MIN_ENERGY:.0f} keV). A must-line is there when "
        f"any maximum of the inventory stands within {AUTO_CHAIN_FLANK_FACTOR:.1f} match "
        f"windows of it - a weak maximum included, a maximum wide enough for the line "
        f"(a multiplet, a Compton shoulder, the low-energy complex of a sample: in a uranium "
        f"glass the 63,3 keV line of Th-234 forms no maximum of its own) included, and this "
        f"candidate's own axis note allowed. If one of these lines is completely missing, the "
        f"variant cannot be that series - score 0. Nothing is computed about counts a line "
        f"would owe: the amplitudes of the tables are relative, and in a NaI or CsI "
        f"spectrometer the counts a line shows fall with its energy, so a 242,0 keV line next "
        f"to a 222-count peak is not a debt the measurement owes. The sum over the carriers of "
        f"a series stayed as the second guard: lines of at least {AUTO_CHAIN_CARRIER_AMP:.2f} "
        f"of the strongest line of the series, counted only on a solid maximum (SNR at least "
        f"{AUTO_CHAIN_CARRIER_MIN_SNR:.1f}) and only up to the reach of the measurement, must "
        f"carry {100.0 * AUTO_CHAIN_MIN_CARRIER_SHARE:.0f} % of what they promise. One exemption: the "
        f"partner variant of the same sample (U-235 chem-sptd next to an established U-238 "
        f"chem-sptd pattern) stays and says which pattern it belongs to. The same exclusion "
        f"lands on the single nuclides: a nuclide the leading chain variant cannot hold carries "
        f"-{AUTO_SERIES_ABSENT_PENALTY:.0f} points in its candidate score AND in the peak score "
        f"of step 3 and 4b, with the reason printed there.\n"
        f"  What the sample says: chain variants that describe ONE sample confirm each other - "
        f"chemically separated uranium is U-238 and U-235 together, so where both chem-sptd "
        f"variants stand on their own (each {AUTO_PAIR_MIN_SCORE:.0f} points or more, each on a "
        f"significant peak) both get {AUTO_PAIR_BONUS:+.0f} points and the offer says 'confirmed "
        f"by ...'. Such partners are also established TOGETHER: {AUTO_ESTABLISH_PEAKS} signals "
        f"of the pair are enough ({AUTO_JOINT_VARIANT_MARGIN:.0f} points may separate a joining "
        f"variant from the version its own chain is read as), so 4a lists the U-235 half of a "
        f"an old uranium sample with its 185,7 and 143,8 keV signals next to the U-238 half and 4b has "
        f"nothing left to claim for them. The leading variant of a series rules nuclides out: "
        f"the chem-sptd variant of "
        f"the uranium series has no Ra-226, no Pb-214, no Bi-214, and a single nuclide it rules "
        f"out loses {AUTO_SERIES_ABSENT_PENALTY:.0f} points ('no Ra-226 in this sample').\n"
        f"  Above {AUTO_SHOW_MIN_SCORE:.0f} points a row is a match. Below that line the best "
        f"candidate of every peak is still named - marked as below the line, so a table and a "
        f"ranking can never disagree. Two weighting rules, no claims about a single peak: a "
        f"maximum under {AUTO_XRAY_ENERGY:.0f} keV counts {AUTO_XRAY_WEIGHT:.2f} of a peak "
        f"({AUTO_XRAY_RULE_TEXT}; {AUTO_XRAY_WEIGHT:.2f} means the rule is off, "
        f"--auto-low-energy-weight 0.35 turns it on), a maximum at 511 keV counts "
        f"{AUTO_ANNIHILATION_WEIGHT:.2f} "
        f"of a peak. A "
        f"Coloured frames in the report pages: a blue frame marks every signal a decay chain "
        f"owns (section 2 and 4a - the signals of one chain all carry the same frame, group A, "
        f"group B, ... in the text) and such a signal is never analysed as a single nuclide "
        f"again; in the peak inventory every signal above SNR {AUTO_FRAME_MIN_SNR:.1f} is framed. "
        f"A "
        f"'>>' marks the strongest candidate at a peak and the top of the score ranking - at "
        f"every peak that has a candidate at all, so it is a lead, not a verdict: a row marked "
        f"'>>' below the score line says 'this is what to look at next', not 'this is there'. "
        f"The marked rows are printed in bold and framed in colour on the PDF pages. An 'axis note' "
        f"names a common distance of the strong lines (up to {AUTO_OFFSET_MAX_KEV:.0f} keV) - "
        f"it is shown, never applied: Auto Detect fits nothing, runs no ROI and shifts no axis. "
        f"A candidate that fits ONLY with such a note is a second-class result: if the note "
        f"makes the fit exact (mean distance and amplitudes as tight as "
        f"{AUTO_NOTE_TIGHT_DELTA:.2f} / {AUTO_NOTE_TIGHT_AMP:.2f} on at least "
        f"{AUTO_NOTE_TIGHT_HITS:.0f} strong lines - Co-60 in the test spectrum sits 36 keV off "
        f"and hits both lines within 0,1 keV) it may lead the list; a loose note fit stays "
        f"under {AUTO_NOTE_ONLY_CAP:.0f} points and is marked 'a hint about the axis, not a "
        f"match', whatever its pattern bonus adds afterwards.")


def auto_detect_candidate_peaks(rows: List[Dict[str, object]],
                                top: int = 3) -> Dict[str, Dict[str, object]]:
    """For every candidate label: the signals it claimed, with the peak score each
    of its lines reached. The ranking without the signals it is based on would be
    a number without a reason, so every ranking row carries its peaks with it."""
    found: Dict[str, List[Tuple[float, str, float]]] = {}
    for row in rows or []:
        peak = row.get("peak") or {}
        na = str(row.get("na_id") or "")
        try:
            energy = float(peak.get("x_centroid") or peak.get("x") or 0.0)
        except (TypeError, ValueError):
            continue
        for bucket in ("chains", "chains_near", "chains_below",
                       "nuclides", "nuclides_below", "patterns"):
            for hit in (row.get(bucket) or []):
                label = str(hit.get("candidate") or "")
                if not label:
                    continue
                found.setdefault(label, []).append(
                    (float(hit.get("score") or 0.0), na, energy))
    out: Dict[str, Dict[str, object]] = {}
    for label, hits in found.items():
        hits.sort(key=lambda t: -t[0])
        out[label] = {"peaks": hits[:max(1, int(top))],
                      "best": float(hits[0][0]) if hits else 0.0,
                      "count": len(hits)}
    return out


def auto_detect_quiet_chains(plan: Dict[str, object],
                             peak_info: Dict[str, Dict[str, object]],
                             named: set, limit: int = 4) -> List[Tuple[float, str, Dict[str, object]]]:
    """Chains whose candidate score is good although no single peak of theirs
    passes the score line. Their score comes from several peaks below the line,
    so they have to be named where the peaks are listed - otherwise a good rank
    in the ranking looks like it came out of nowhere."""
    out: List[Tuple[float, str, Dict[str, object]]] = []
    for cand in list(plan.get("all_chains") or []):
        label = str(cand.get("label") or "")
        if not label or label in set(named or set()):
            continue
        eff, _ = auto_detect_effective(cand)
        info = peak_info.get(label) or {}
        if float(eff) < 50.0 or not int(info.get("count") or 0):
            continue
        out.append((float(eff), label, info))
    out.sort(key=lambda t: -t[0])
    return out[:max(1, int(limit))]


def auto_detect_peak_cells(peak_info: Dict[str, object], shown: int = 2) -> str:
    """'NA11 643.7 (84.0); NA1 43.0 (66.0)' - the signals behind a candidate."""
    items = list(peak_info.get("peaks") or [])[:max(1, int(shown))]
    parts = [f"{na} {keV:.1f} ({score:.1f})" for score, na, keV in items]
    extra = int(peak_info.get("count") or 0) - len(items)
    if extra > 0:
        parts.append(f"+{extra} more")
    return "; ".join(parts)


def auto_detect_chain_claims(rows: List[Dict[str, object]], min_score: float,
                             established: List[str]) -> Dict[str, Dict[str, object]]:
    """Which signals a found decay chain already explains.

    A chain that has been found once collects the signals around its lines: a peak
    that sits on a line of that chain - within the window of the peak, and allowing
    for the distance the chain's axis note stands for - is a chain signal. It stays
    listed with its score, but it is not offered to the single nuclides any more: a
    signal that belongs to a chain which is already present is not evidence for
    somebody else.
    """
    labels = {str(x) for x in (established or [])}
    claims: Dict[str, Dict[str, object]] = {}
    for row in rows or []:
        na = str(row.get("na_id") or "")
        if not na:
            continue
        # V0.16f (instruction): a peak that was assigned to a chain in section 2 is
        # claimed there and may not come back as a single nuclide in 3, 3b or 4b.
        assigned_label = str(row.get("chain_assigned") or "")
        if not labels and not assigned_label:
            continue
        best: Optional[Dict[str, object]] = None
        for bucket in ("chains", "chains_near", "chains_below"):
            for hit in (row.get(bucket) or []):
                label = str(hit.get("candidate") or "")
                if label not in labels and label != assigned_label:
                    continue
                window = float(hit.get("window") or 0.0)
                window += abs(float(hit.get("axis_note_kev") or 0.0))
                if abs(float(hit.get("delta") or 0.0)) > window:
                    continue
                if best is None or float(hit.get("score") or 0.0) > float(best.get("score") or 0.0):
                    best = dict(hit)
        if best is None and assigned_label:
            for bucket in ("chains", "chains_near"):
                for hit in (row.get(bucket) or []):
                    if str(hit.get("candidate") or "") != assigned_label:
                        continue
                    if best is None or float(hit.get("score") or 0.0) > float(best.get("score") or 0.0):
                        best = dict(hit)
        if best is not None:
            claims[na] = best
    return claims


def auto_detect_set_aside(rows: List[Dict[str, object]],
                          claims: Dict[str, Dict[str, object]],
                          min_score: float) -> List[str]:
    """For every signal that a chain collected: the strongest single nuclide that
    would have been named there. Collecting a signal for a chain must not hide the
    competitor - it belongs in the report, below the chain, so the decision can be
    checked instead of trusted."""
    out: List[str] = []
    for row in rows or []:
        na = str(row.get("na_id") or "")
        claim = (claims or {}).get(na)
        if not claim:
            continue
        best: Optional[Dict[str, object]] = None
        for bucket in ("nuclides", "nuclides_below", "patterns"):
            for hit in (row.get(bucket) or []):
                if best is None or float(hit.get("score") or 0.0) > float(best.get("score") or 0.0):
                    best = dict(hit)
        if best is None or float(best.get("score") or 0.0) < min_score:
            continue
        peak = row.get("peak") or {}
        out.append(f"{na} {float(peak.get('x_centroid') or 0.0):.1f} keV: chain "
                   f"{claim.get('candidate')} ({auto_detect_hit_member(claim)} "
                   f"{float(claim['line_energy']):.1f} keV, score {float(claim['score']):.1f}) - "
                   f"strongest single nuclide here: {best.get('candidate')} "
                   f"{float(best['score']):.1f}")
    return out


def auto_detect_chain_signals(rows: List[Dict[str, object]], established: List[str],
                              min_score: float) -> Dict[str, List[Dict[str, object]]]:
    """Every signal that a found decay chain reaches, grouped by chain candidate.

    A signal is attributed to the chain when it lies on one of the chain's lines -
    inside the window of the peak and inside the distance that the chain's axis
    note stands for - whether or not its own peak score passes the score line.
    That is the collection step: the chain takes the signals around it, and each
    of them is named with the chain member whose line it is."""
    labels = {str(x) for x in (established or [])}
    grouped: Dict[str, List[Dict[str, object]]] = {}
    if not labels:
        return grouped
    for row in rows or []:
        na = str(row.get("na_id") or "")
        peak = row.get("peak") or {}
        try:
            energy = float(peak.get("x_centroid") or peak.get("x") or 0.0)
        except (TypeError, ValueError):
            continue
        seen: set = set()
        for bucket in ("chains", "chains_near", "chains_below"):
            for hit in (row.get(bucket) or []):
                label = str(hit.get("candidate") or "")
                if not label or label not in labels:
                    continue
                window = float(hit.get("window") or 0.0)
                window += abs(float(hit.get("axis_note_kev") or 0.0))
                if abs(float(hit.get("delta") or 0.0)) > window:
                    continue
                member = auto_detect_hit_member(hit)
                line_kev = float(hit.get("line_energy") or 0.0)
                score = float(hit.get("score") or 0.0)
                fingerprint = (na, label, member, round(line_kev, 2), round(score, 2))
                if fingerprint in seen:
                    continue
                seen.add(fingerprint)
                grouped.setdefault(label, []).append({
                    "na": na, "energy": energy, "score": score, "member": member,
                    "line_kev": line_kev,
                    "above": bool(score >= min_score),
                    "axis": float(hit.get("axis_note_kev") or 0.0),
                })
    for signals in grouped.values():
        signals.sort(key=lambda d: (d["na"], -float(d["score"])))
    return grouped


def auto_detect_established_chains(plan: Dict[str, object]) -> List[str]:
    """Labels of the decay chains that may claim signals (V0.15 rule).

    A chain is established when AUTO_ESTABLISH_PEAKS of its own signals reach the
    score line. Only an established chain takes signals away from section 3. A
    chain that names one peak above the line is a suggestion: section 2 shows it,
    section 4a does not collect its neighbourhood, and the peaks around it stay in
    the game for the single nuclides - that is what a La-138 sample needed."""
    out: List[str] = []
    summary = [dict(x) for x in list(plan.get("chain_summary") or []) if x]
    by_tag: Dict[Tuple[str, str], Dict[str, object]] = {}
    above: Dict[str, int] = {}
    score: Dict[str, float] = {}
    for item in summary:
        label = str(item.get("label") or "")
        if not label:
            continue
        by_tag[(str(item.get("key")), str(item.get("variant") or ""))] = item
        above[label] = len(list(item.get("peaks") or []))
        score[label] = float(item.get("candidate_score") or 0.0)
        # V0.16e: a pattern is established by the pattern. A chain whose candidate
        # score stands above the line and whose strong lines are matched on at least
        # AUTO_ESTABLISH_PEAKS separate peaks is found, even when the individual
        # signals are weak lines of the series (Pa-234m 43,5 keV at 20 % of the
        # series intensity sits on a big low-energy hill and cannot score 70 on its
        # own). What stays ruled out is a single line: that is the fingerprint test
        # in auto_detect_chain_fingerprint, and it runs before this.
        if above[label] >= AUTO_ESTABLISH_PEAKS:
            out.append(label)
    classic_keys = {str(tag[0]) for tag in by_tag
                    if above.get(str(by_tag[tag].get("label") or ""), 0) >= AUTO_ESTABLISH_PEAKS}
    for item in summary:
        label = str(item.get("label") or "")
        if not label or label in out:
            continue
        reached = above.get(label, 0) + len(list(item.get("peaks_below_line") or []))
        if str(item.get("key")) in classic_keys:
            continue        # this series already stands as another variant
        if (
                score[label] >= AUTO_SHOW_MIN_SCORE
                and int(item.get("strong_matched") or 0) >= AUTO_ESTABLISH_PEAKS
                and reached >= AUTO_ESTABLISH_PEAKS):
            out.append(label)
    # V0.16d: two variants of ONE sample are one pattern. Chemically separated
    # uranium is U-238 AND U-235, and after the separation both series grow their
    # direct daughters back (Th-234 / Pa-234m on the U-238 side, U-235 143,8 and
    # 185,7 on the U-235 side). Where both variants stand on their own - each at
    # least AUTO_PAIR_MIN_SCORE, each carrying at least one signal above the score
    # line, and together AUTO_ESTABLISH_PEAKS signals - they are established
    # together, so the U-235 half of an old uranium sample is not left out of the chain
    # conclusion because its 185,7 keV line happens to be its only strong one.
    joint: List[List[str]] = []
    done: set = set()
    best_of_chain: Dict[str, float] = {}
    for (ck, _cv), item in by_tag.items():
        s = float(item.get("candidate_score") or 0.0)
        best_of_chain[str(ck)] = max(best_of_chain.get(str(ck), 0.0), s)
    for tag, partners in sorted(CHAIN_VARIANT_PARTNERS.items()):
        tags = [t for t in [tag] + [pt for pt in partners if pt in by_tag] if t in by_tag]
        if len(tags) < 2:
            continue
        group: List[str] = []
        ok = True
        for t in tags:
            label = str(by_tag[t].get("label") or "")
            if not label:
                ok = False
                break
            # A variant only joins the pattern of a sample when it is the version
            # this sample is read as: a Ra-226 measurement that reads as U-238 in
            # secular equilibrium (100 points) does not get a chem-sptd uranium pattern
            # from a 60-point variant of the same chain next to it.
            if score.get(label, 0.0) < best_of_chain.get(str(t[0]), 0.0) - AUTO_JOINT_VARIANT_MARGIN:
                ok = False
                break
            if label not in out and (above.get(label, 0) < 1
                                     or score.get(label, 0.0) < AUTO_PAIR_MIN_SCORE):
                ok = False
                break
            group.append(label)
        key = frozenset(group)
        if key in done:
            continue
        done.add(key)
        if not ok or len(group) < 2:
            continue
        if sum(above.get(l, 0) for l in group) < AUTO_ESTABLISH_PEAKS:
            continue
        for label in group:
            if label not in out:
                out.append(label)
        joint.append(sorted(group))
    if joint:
        plan["joint_chain_patterns"] = joint
    return out


def auto_detect_group_member_score(member: Dict[str, object], adjust: float) -> float:
    """The peak score a pattern member carries in the tables after its pattern."""
    score = max(AUTO_GROUP_SCORE_FLOOR, min(100.0, float(member.get("score") or 0.0)
                                            + float(adjust)))
    if bool(member.get("weak")):
        score = min(AUTO_WEAK_SCORE_CAP, score)
    return float(score)


def auto_detect_claims(plan: Dict[str, object], min_score: float) -> Dict[str, Dict[str, object]]:
    """The signals a found decay chain explains (computed once per run, see
    auto_detect_established_chains for who is allowed to claim)."""
    claims = plan.get("chain_claims")
    if isinstance(claims, dict):
        return claims
    return auto_detect_chain_claims(list(plan.get("rows") or []), min_score,
                                    auto_detect_established_chains(plan))


def auto_detect_group_absent_text(group: Dict[str, object]) -> str:
    """Which strong lines of the pattern carry no signal of their own - with the
    best hit that was found there, so a missing line is never a mystery."""
    absent = list(group.get("absent") or [])
    parts: List[str] = []
    for a in absent:
        if str(a.get("na") or ""):
            parts.append(f"{float(a['line_kev']):.1f} keV (best hit "
                         f"{float(a['score']):.0f} at {a['na']}, under "
                         f"{float(a.get('floor') or AUTO_GROUP_COMPANION_MIN_SCORE):.0f} points)")
        else:
            parts.append(f"{float(a['line_kev']):.1f} keV (no peak in its window)")
    out = ", ".join(parts[:6])
    if len(parts) > 6:
        out += " ..."
    return out


def auto_detect_group_verdict(expected: int, found: int, missing: int) -> str:
    """One sentence about the pattern behind a candidate (see auto_detect_pattern_groups)."""
    if found >= 2 and not missing:
        return (f"pattern complete: {found} signals on {expected} strong lines of this "
                "nuclide - they confirm each other")
    if found >= 2:
        return (f"pattern {found}/{expected}: {found} signals on lines of this nuclide, "
                f"{missing} strong line(s) of it are not in the spectrum")
    return (f"one line of a {expected}-line pattern: {missing} strong line(s) of this "
            "nuclide are not in the spectrum")


def auto_detect_group_note(hit: Dict[str, object]) -> str:
    """Short group text for one table row ('pattern 2/4, 2 missing -36.0')."""
    expected = int(hit.get("group_expected") or 0)
    if expected < AUTO_GROUP_MIN_STRONG:
        return ""
    found = int(hit.get("group_found") or 0)
    missing = int(hit.get("group_missing") or 0)
    adjust = float(hit.get("group_adjust") or 0.0)
    head = f"pattern {found}/{expected} of this nuclide"
    if missing:
        head += f", {missing} strong line(s) missing"
    if adjust:
        head += f", {adjust:+.1f} points"
    return head


def auto_detect_pattern_groups(
    plan: Dict[str, object],
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
    chain_claims: Optional[Dict[str, Dict[str, object]]] = None,
    min_score: float = AUTO_SHOW_MIN_SCORE,
) -> Dict[str, Dict[str, object]]:
    """V0.15: the second look of Auto Detect 3 - signals that belong together.

    A single nuclide is more than its strongest line. So once one signal sits on a
    line of a nuclide that has several strong lines inside the measured axis, the
    other signals of the same pattern are looked for:

      1. every strong line of the candidate that already reaches a peak (the first
         pass matched it) is a member of the pattern,
      2. every strong line the first pass left out is asked again: is there a peak
         in its window that no other line of this candidate claimed? If it scores
         at least AUTO_GROUP_COMPANION_MIN_SCORE, it belongs to the pattern.

    Members are signals of one nuclide, not two coincidences: the group gets
    AUTO_GROUP_BONUS per companion (max AUTO_GROUP_BONUS_CAP). The other side is
    just as honest: if a signal names a nuclide whose remaining strong lines are
    nowhere in the spectrum, AUTO_GROUP_MISSING_PENALTY per missing strong line
    (max AUTO_GROUP_MISSING_CAP) comes off that row. Both numbers land on the peak
    score itself, so section 3, section 4b, the CSV and the offers all carry the
    same figure.

    Only strong lines (relative amplitude AUTO_STRONG_REL_AMP) take part: a 2 %
    pups line of Eu-152 never starts a search. Signals a found chain explains are
    out of the pattern - a chain signal is not evidence for somebody else. Nuclides
    with a single strong line in the axis (Cs-137, K-40, Kr-85) have no pattern to
    complete and are untouched."""
    claimed = {str(na) for na in (chain_claims or {})}
    peak_at = {int(p["idx"]): p for p in peaks}
    groups: Dict[str, Dict[str, object]] = {}

    for cand in list(plan.get("all_nuclides") or []):
        label = str(cand.get("label") or "")
        key = str(cand.get("key") or "")
        lines = [(float(e), float(a)) for e, a in list(cand.get("lines") or [])]
        if not label or not lines:
            continue
        _eff, from_note = auto_detect_effective(cand)
        note = cand.get("note") if isinstance(cand.get("note"), dict) else {}
        offset = float(note.get("offset") or 0.0) if from_note else 0.0
        view = dict(note.get("result") or {}) if from_note else dict(cand.get("result") or {})
        if not view:
            continue
        shifted = [(e + offset, a) for e, a in lines] if offset else lines
        strong_groups = [g for g in auto_detect_line_groups(shifted, model, axis_lo, axis_hi)
                         if float(g["wsum"]) >= AUTO_STRONG_REL_AMP]
        expected = len(strong_groups)
        if expected < AUTO_GROUP_MIN_STRONG:
            continue      # one strong line: there is no pattern to complete or to miss
        # V0.19: which of these strong lines is characteristic Roentgen radiation
        # of this very decay (Cs137 -> BaX)? They get the wider search window and
        # the softer missing-line penalty described at NUCLIDE_XRAY_COMPLEMENTS.
        xray_energies = [float(e) for e in (NUCLIDE_XRAY_COMPLEMENTS.get(key)
                                            or NUCLIDE_XRAY_COMPLEMENTS.get(label) or ())]

        def line_key(energy: object) -> float:
            return round(float(energy or 0.0), 2)

        xray_keys = {line_key(g["cen"]) for g in strong_groups
                     if any(abs(float(g["cen"]) - (e + offset)) <= 1.0 for e in xray_energies)}

        def companion_floor(line_energy: object) -> float:
            """What a companion signal must reach on this line. V0.19: an X-ray
            complement of the decay is searched with the wider window and counts
            at the lower floor - it is weaker evidence than a gamma companion,
            but it is the second line of this nuclide."""
            return (AUTO_XRAY_COMPANION_MIN_SCORE
                    if line_key(line_energy) in xray_keys
                    else AUTO_GROUP_COMPANION_MIN_SCORE)

        members: Dict[str, Dict[str, object]] = {}
        line_best: Dict[float, Dict[str, object]] = {}   # per strong line: best signal found at all
        member_lines: set = set()

        def consider(peak: Dict[str, float], hit: Dict[str, object], why: str) -> None:
            """One peak, one hit: keep it as the best signal of that line, and as a
            member of the pattern when it is a signal worth counting."""
            na = str(peak.get("na_id") or "")
            if not na or na in claimed:
                return          # a chain signal is not evidence for a single nuclide
            score = auto_detect_hit_score(hit, view)
            if bool(peak.get("weak")):
                score = min(AUTO_WEAK_SCORE_CAP, score)   # a weak maximum never leads
            entry = {"na": na, "score": float(score),
                     "line_kev": float(hit.get("cen_lit") or 0.0),
                     "strength": float(hit.get("wsum") or 0.0),
                     "energy": float(peak.get("x_centroid") or peak.get("x") or 0.0),
                     "delta": float(hit.get("delta") or 0.0),
                     "weak": bool(peak.get("weak")), "look": why,
                     "in_blob": bool(hit.get("in_blob"))}
            line = line_key(entry["line_kev"])
            old_line = line_best.get(line)
            if old_line is None or float(entry["score"]) > float(old_line["score"]):
                line_best[line] = entry
            if float(entry["score"]) < companion_floor(line):
                return          # a hit this weak is no signal of the pattern
            member_lines.add(line)
            old = members.get(na)
            if old is None or float(entry["score"]) > float(old["score"]):
                members[na] = entry

        # (1) the strong lines the first pass already put on a peak
        for hit in list(view.get("matched") or []) + list(view.get("in_blob") or []):
            if not auto_group_strong(hit.get("group") or {"wsum": hit.get("wsum")}):
                continue      # only a line of real probability starts a pattern search
            peak = peak_at.get(int(hit.get("peak_idx") or -1))
            if peak is not None:
                consider(peak, hit, "line of this pattern")

        # (2) the strong lines that have no signal of their own yet: look for one
        for g in strong_groups:
            if line_key(g["cen"]) in member_lines:
                continue
            line_kev = float(g["cen"])
            is_xray = line_key(g["cen"]) in xray_keys
            best: Optional[Dict[str, object]] = None
            for p in peaks:
                na = str(p.get("na_id") or "")
                if not na or na in claimed or na in members:
                    continue
                if float(p.get("snr") or 0.0) < AUTO_PEAK_MIN_SNR:
                    continue
                window = auto_detect_match_window(p, model)
                if is_xray:
                    # V0.19: a characteristic X-ray line of this decay sits at the
                    # edge of the axis, and the bottom of an axis is its least
                    # reliable part - the pattern search reaches further there. Only
                    # on a maximum that is measurably wide enough to hold the
                    # distance: a razor peak 6 keV away is not this line. The
                    # distance is printed, not hidden (see the row text).
                    window = max(window, min(AUTO_XRAY_COMPANION_WINDOW_KEV,
                                             AUTO_XRAY_COMPANION_WIDTH_FACTOR
                                             * float(p.get("fwhm") or 0.0)))
                delta = float(p["x_centroid"]) - line_kev
                if abs(delta) > window:
                    continue
                hit = {"wsum": float(g["wsum"]), "cen_lit": line_kev,
                       "x": float(p["x_centroid"]), "delta": delta,
                       "abs_delta": abs(delta), "tol": window,
                       "snr": float(p.get("snr") or 0.0), "peak_idx": int(p["idx"]),
                       "in_blob": True, "label": str(g.get("label") or "")}
                score = auto_detect_hit_score(hit, view)
                if bool(p.get("weak")):
                    score = min(AUTO_WEAK_SCORE_CAP, score)
                entry = {"na": na, "score": float(score), "line_kev": line_kev,
                         "strength": float(g["wsum"]),
                         "energy": float(p["x_centroid"]), "delta": delta,
                         "weak": bool(p.get("weak")),
                         "look": "looked for: line the first pass left without a signal",
                         "in_blob": False}
                key = line_key(line_kev)
                old_line = line_best.get(key)
                if old_line is None or float(score) > float(old_line["score"]):
                    line_best[key] = entry
                if float(score) < companion_floor(line_kev):
                    continue
                if best is None or float(score) > float(best["score"]):
                    best = entry
            if best is not None:
                members[str(best["na"])] = best
                member_lines.add(line_key(line_kev))

        # (3) X-ray supplement: characteristic X-rays of this nuclide's decay
        # count as additional pattern signals when the main candidate is missing
        # a strong gamma line but its X-ray complement matched a peak.
        supp_key = NUCLIDE_XRAY_SUPPLEMENTS.get(key) or NUCLIDE_XRAY_SUPPLEMENTS.get(label)
        if supp_key and any(line_key(g["cen"]) not in member_lines for g in strong_groups):
            supp_cand = next(
                (sc for sc in (plan.get("all_nuclides") or [])
                 if str(sc.get("key") or "") == supp_key),
                None,
            )
            if supp_cand is not None:
                _view_sc = dict(
                    (supp_cand.get("note") if isinstance(supp_cand.get("note"), dict) else {})
                    .get("result") or supp_cand.get("result") or {}
                )
                for hit in list(_view_sc.get("matched") or []):
                    peak = peak_at.get(int(hit.get("peak_idx") or -1))
                    if peak is None:
                        continue
                    na = str(peak.get("na_id") or "")
                    if not na or na in claimed or na in members:
                        continue
                    score = auto_detect_hit_score(hit, _view_sc)
                    if bool(peak.get("weak")):
                        score = min(AUTO_WEAK_SCORE_CAP, score)
                    if score < AUTO_GROUP_COMPANION_MIN_SCORE:
                        continue
                    entry = {"na": na, "score": float(score),
                             "line_kev": float(hit.get("cen_lit") or 0.0),
                             "strength": float(hit.get("wsum") or 0.0),
                             "energy": float(peak.get("x_centroid") or peak.get("x") or 0.0),
                             "delta": float(hit.get("delta") or 0.0),
                             "weak": bool(peak.get("weak")),
                             "look": "X-ray complement of this nuclide",
                             "in_blob": bool(hit.get("in_blob"))}
                    members[na] = entry
                    # Mark one missing strong line as covered by the supplement
                    for g in strong_groups:
                        if line_key(g["cen"]) not in member_lines:
                            member_lines.add(line_key(g["cen"]))
                            break
                    break  # one X-ray signal per candidate is enough

        found = len(member_lines)
        absent: List[Dict[str, object]] = []
        for g in strong_groups:
            if line_key(g["cen"]) in member_lines:
                continue
            best_line = line_best.get(line_key(g["cen"])) or {}
            absent.append({"line_kev": float(g["cen"]),
                           "strength": float(g["wsum"]),
                           "na": str(best_line.get("na") or ""),
                           "score": float(best_line.get("score") or 0.0),
                           "floor": companion_floor(g["cen"])})
        anchor = max((float(m["score"]) for m in members.values()), default=0.0)
        if anchor < min_score:
            continue      # no good line match at this candidate - nothing to group
        missing = max(0, expected - found)
        bonus = min(AUTO_GROUP_BONUS_CAP, AUTO_GROUP_BONUS * max(0, len(members) - 1))
        # V0.19: a missing characteristic X-ray line of this decay (BaX at Cs137)
        # costs AUTO_XRAY_MISSING_PENALTY, not the full 18 - a source holder and
        # the low-energy cut of the electronics hide it, and its absence says
        # little about the nuclide. A missing GAMMA line of the pattern still
        # costs the full amount.
        missing_xray = sum(1 for a in absent if line_key(a["line_kev"]) in xray_keys)
        missing_gamma = max(0, missing - missing_xray)
        penalty = min(AUTO_GROUP_MISSING_CAP,
                      AUTO_GROUP_MISSING_PENALTY * missing_gamma
                      + AUTO_XRAY_MISSING_PENALTY * missing_xray)
        adjust = bonus - penalty
        ordered = sorted(members.values(), key=lambda m: -float(m["score"]))
        groups[label] = {
            "label": label, "key": key, "expected": expected, "found": found,
            "signals_count": len(members), "missing": missing, "signals": ordered,
            "absent": sorted(absent, key=lambda a: -float(a["strength"])),
            "adjust": adjust, "bonus": bonus, "penalty": penalty, "anchor": anchor,
            "group_score": min(100.0, anchor + adjust),
            "candidate_score": float(view.get("score") or 0.0),
            "axis_note_kev": offset, "strong_total": int(view.get("strong_total") or 0),
            "verdict": auto_detect_group_verdict(expected, found, missing),
        }
    return groups


def auto_detect_apply_pattern_groups(
    rows: List[Dict[str, object]],
    groups: Dict[str, Dict[str, object]],
    min_score: float = AUTO_SHOW_MIN_SCORE,
) -> int:
    """Write the pattern verdict into the signal rows (V0.15).

    The adjustment lands on the peak score, so the score in section 3, in 4b, in
    auto_detect.csv and in the offers is one and the same number. A row a weak
    maximum carries stays under AUTO_WEAK_SCORE_CAP whatever the pattern says - a
    ripple of the continuum never becomes a match through its neighbours - and the
    buckets of a row are sorted again, because a companion can lift a signal over
    the score line and a missing line can push one under it."""
    if not groups:
        return 0
    touched = 0
    for row in rows or []:
        weak = bool(row.get("weak"))
        # one pass over every hit dict of this row - the same dict can sit in two
        # buckets (a below-line pattern row and the best below-line row), and it
        # must not be adjusted twice
        unique: List[Dict[str, object]] = []
        seen_ids: set = set()
        for bucket in ("nuclides", "patterns", "nuclides_below"):
            for h in list(row.get(bucket) or []):
                if id(h) in seen_ids:
                    continue
                seen_ids.add(id(h))
                unique.append(h)
        collected: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
        for h in unique:
            if str(h.get("kind") or "") == "nuclide":
                grp = groups.get(str(h.get("candidate") or ""))
                if grp and float(h.get("score") or 0.0) >= AUTO_GROUP_COMPANION_MIN_SCORE:
                    moved = auto_detect_group_member_score(
                        {"score": float(h["score"]), "weak": weak}, float(grp["adjust"]))
                    h["group_expected"] = int(grp["expected"])
                    h["group_found"] = int(grp["found"])
                    h["group_missing"] = int(grp["missing"])
                    h["group_adjust"] = float(grp["adjust"])
                    h["group_signals"] = ", ".join(str(s["na"]) for s in
                                                   list(grp["signals"])[:AUTO_GROUP_MAX_SIGNALS])
                    h["score"] = moved
                    h["pattern"] = True
                    touched += 1
            tag = (str(h.get("kind")), str(h.get("key")), str(h.get("variant")),
                   str(h.get("line") or ""))
            old = collected.get(tag)
            if old is None or float(h["score"]) > float(old["score"]):
                collected[tag] = h
        if not collected:
            continue
        hits = list(collected.values())
        above = [h for h in hits if float(h["score"]) > min_score]
        below = [h for h in hits if float(h["score"]) <= min_score]
        above.sort(key=lambda h: (-(AUTO_ROW_BLEND * float(h.get("candidate_score") or 0.0)
                                    + (1.0 - AUTO_ROW_BLEND) * float(h["score"])),
                                  str(h.get("line") or "")))
        below.sort(key=lambda h: (-float(h.get("candidate_score") or 0.0),
                                  -float(h["score"])))
        pattern_rows = [h for h in below if bool(h.get("pattern"))]
        best_below: List[Dict[str, object]] = []
        if not above and below and AUTO_LIST_BELOW:
            best_below = [max(below, key=lambda h: float(h["score"]))]
        for h in hits:
            h["mark"] = ""
        if above:
            above[0]["mark"] = "best"
        for h in best_below:
            h["mark"] = "best below the line"
        row["nuclides"] = above[:AUTO_NUC_ROWS]
        row["nuclide_hits_total"] = len(above)
        row["patterns"] = pattern_rows[:AUTO_PATTERN_EXTRA_ROWS]
        row["nuclides_below"] = best_below
    return touched


def auto_detect_chain_totals(plan: Dict[str, object]) -> Dict[str, Dict[str, object]]:
    """Total score of a chain candidate over the whole inventory, with the number of
    its strong lines that are missing."""
    out: Dict[str, Dict[str, object]] = {}
    for cand in list(plan.get("all_chains") or []):
        label = str(cand.get("label") or "")
        if not label:
            continue
        eff, _ = auto_detect_effective(cand)
        res = cand.get("result") or {}
        note = cand.get("note") if isinstance(cand.get("note"), dict) else {}
        out[label] = {"score": float(eff),
                      "missing": max(0, int(res.get("strong_total") or 0)
                                     - int(res.get("strong_matched") or 0)
                                     - int(res.get("in_blob_strong") or 0)
                                     - len(res.get("seen_lines") or [])),
                      "shown": len(res.get("seen_lines") or []),
                      "axis": float(note.get("offset") or 0.0)}
    return out


def auto_detect_conclusion(data: Dict[str, object]) -> Dict[str, object]:
    """Auto Detect's verdict: one owner per signal of the inventory (V0.19).

    This is the single answer Auto Detect gives. Section 4, the conclusion rows of
    auto_detect.csv, the coloured marks on the spectrum page and the box on that page
    all read this one structure - they are the same list, so a report and a plot can
    no longer disagree about who owns NA9.

    Who owns a signal
      1. An established decay chain owns the signals its lines reach (the group view
         of section 2). Chains are taken strongest total first.
      2. Everything a chain does not explain is asked as a single nuclide. A pattern
         (section 3b) owns its signals together; a signal without a pattern goes to
         the candidate that reaches it above the score line.
      3. When several candidates reach one signal, the higher candidate score wins -
         not the higher peak score. The peak score is the strength of one signal at
         one candidate (sections 2, 3, 3b); the candidate score is what the whole
         candidate carries over the whole inventory: several lines of it, its chain,
         the amplitudes, and the lines that are completely missing. Auto Detect 4 and
         the plot page show the candidate score; the peak scores stay where they are
         computed.

    Each owner: label, kind ('chain' or 'nuclide'), candidate score, colour, its
    signals (NA number, energy, quality, chain member and line for a chain, peak
    score), the pattern verdict, the axis note and the missing lines. Each signal
    also carries its next candidate and that candidate's score, so the runner-up is
    printed and never invented at the last moment."""
    cached = data.get("conclusion")
    if isinstance(cached, dict) and cached.get("owners") is not None:
        return cached
    plan = data.get("plan") or {}
    rows = list(plan.get("rows") or [])
    min_score = float(data.get("min_score") or AUTO_SHOW_MIN_SCORE)
    established = list(plan.get("established_chains") or [])
    chain_groups = auto_detect_chain_signals(rows, established, min_score)
    chain_totals = auto_detect_chain_totals(plan)
    claims = auto_detect_claims(plan, min_score)
    pattern_groups: Dict[str, Dict[str, object]] = dict(plan.get("pattern_groups") or {})

    def candidate_score(kind: str, label: str, fallback: float) -> float:
        """The score of a candidate over the whole inventory (its Gesamt-Note)."""
        pool = (plan.get("all_chains") if kind == "chain" else plan.get("all_nuclides")) or []
        for cand in pool:
            if str(cand.get("label") or "") == str(label):
                eff, _ = auto_detect_effective(cand)
                return float(eff)
        return float(fallback)

    owners: List[Dict[str, object]] = []
    na_owner: Dict[str, Dict[str, object]] = {}
    na_next: Dict[str, Tuple[str, float]] = {}
    peak_of: Dict[str, Dict[str, float]] = {}
    for row in rows:
        na = str(row.get("na_id") or "")
        peak = row.get("peak") or {}
        if not na:
            continue
        peak_of[na] = {"energy": float(peak.get("x_centroid") or peak.get("x") or 0.0),
                       "weak": bool(row.get("weak")),
                       "snr": float(peak.get("snr") or 0.0)}

    # 1) the chains, strongest total first
    chain_hits: Dict[str, List[Tuple[str, float]]] = {}
    for row in rows:
        na = str(row.get("na_id") or "")
        if not na:
            continue
        for h in (list(row.get("chains") or []) + list(row.get("chains_near") or [])):
            label = str(h.get("candidate") or "")
            if label:
                chain_hits.setdefault(na, []).append((label, float(h.get("score") or 0.0)))
    ordered_chains = sorted(chain_groups.items(),
                            key=lambda kv: (-float((chain_totals.get(kv[0]) or {}).get("score")
                                                   or 0.0), str(kv[0])))
    chain_index = 0
    for label, sigs in ordered_chains:
        info = chain_totals.get(label) or {}
        total = float(info.get("score") or 0.0)
        if total <= 0.0:
            continue      # a chain that was ruled out owns nothing
        best_at: Dict[str, Dict[str, object]] = {}
        for sig in sigs:
            na = str(sig.get("na") or "")
            if not na:
                continue
            if na in na_owner:
                # V0.19: one signal, one owner. Chains are read strongest total
                # first, so a line that two series of this sample could both claim
                # belongs to the stronger series - and the frame on the spectrum and
                # the row in section 4 say the same thing.
                continue
            cur = best_at.get(na)
            if cur is None or float(sig["score"]) > float(cur["score"]):
                best_at[na] = sig
        signals: List[Dict[str, object]] = []
        for na in sorted(best_at, key=lambda n: (len(n), n)):
            sig = best_at[na]
            here = peak_of.get(na) or {}
            signals.append({"na": na, "energy": float(here.get("energy") or 0.0),
                            "weak": bool(here.get("weak")), "snr": float(here.get("snr") or 0.0),
                            "peak_score": float(sig["score"]),
                            "member": str(sig.get("member") or ""),
                            "line_kev": float(sig.get("line_kev") or 0.0),
                            "above": bool(sig.get("above")),
                            "axis": float(sig.get("axis") or 0.0)})
            na_next[na] = max(((lbl, candidate_score("chain", lbl, 0.0))
                               for lbl, _s in chain_hits.get(na, []) if lbl != label),
                              key=lambda t: -float(t[1]), default=("", 0.0))
        if not signals:
            continue      # every line of this variant is already owned by a stronger one
        key, variant = "", ""
        for cand in list(plan.get("all_chains") or []):
            if str(cand.get("label") or "") == label:
                key = str(cand.get("key") or "")
                variant = str(cand.get("variant") or "")
                break
        colour = chain_color(key, chain_index) if key else ""
        if not colour or colour == AUTO_MARK_DEFAULT_COLOR:
            colour = AUTO_CHAIN_FALLBACK_COLORS[chain_index % len(AUTO_CHAIN_FALLBACK_COLORS)]
        chain_index += 1
        owner = {"kind": "chain", "label": label, "key": key, "variant": variant,
                  "score": total,
                 "colour": colour, "signals": signals,
                 "missing": int(info.get("missing") or 0),
                 "shown": int(info.get("shown") or 0),
                 "axis": float(info.get("axis") or 0.0),
                 "verdict": (f"{len(signals)} signals on the lines of this chain"
                             + (f", {int(info.get('missing') or 0)} strong line(s) missing"
                                if int(info.get("missing") or 0) else "")
                             + (f", {int(info.get('shown') or 0)} strong line(s) shown by the"
                                " fingerprint window" if int(info.get("shown") or 0) else ""))}
        owners.append(owner)
        for entry in signals:
            na_owner[str(entry["na"])] = owner

    # 2) the patterns of section 3b own their signals together
    nuclide_index = 0
    nuc_owners: Dict[str, Dict[str, object]] = {}
    ordered_patterns = sorted(pattern_groups.items(),
                              key=lambda kv: (-float(kv[1].get("candidate_score") or 0.0),
                                              str(kv[0])))
    for label, grp in ordered_patterns:
        c_score = float(grp.get("candidate_score") or 0.0)
        if c_score < min_score:
            continue      # below the line as a whole: it is a lead, not a match
        owner = nuc_owners.get(label)
        if owner is None:
            owner = {"kind": "nuclide", "label": label, "key": str(grp.get("key") or ""),
                     "score": c_score, "colour": "", "signals": [],
                     "missing": int(grp.get("missing") or 0),
                     "axis": float(grp.get("axis_note_kev") or 0.0),
                     "verdict": str(grp.get("verdict") or "")}
            nuc_owners[label] = owner
        own_sigs: List[Dict[str, object]] = []
        shared_sigs: List[Dict[str, object]] = []
        for sig in list(grp.get("signals") or []):
            na = str(sig.get("na") or "")
            if not na:
                continue
            if na in na_owner:
                prev = na_owner.get(na) or {}
                if str(prev.get("kind") or "") == "nuclide":
                    # Nutzer-Regel 12.12.2026: Ein staerkeres Nuklid-Muster
                    # (frueher verarbeitet - hoeherer Candidate-Score, "Ober
                    # sticht Unter") besitzt dieses Signal bereits. Die
                    # AUSWERTUNG bleibt vollstaendig: das Signal bleibt als
                    # Linie dieses Musters sichtbar (Auto Detect 4,
                    # auto_detect.csv und die PDF-Tabellen zeigen alle Linien
                    # eines Kandidaten mit vollem Candidate-Score). Der
                    # Score-Abzug fuer verlorene Signale vom 11.12. war falsch
                    # und ist entfernt - er veraenderte die Auswertungsseiten.
                    # Besitzer bleibt das staerkere Nuklid (na_owner
                    # unveraendert); NUR Seite 1 (auto_page1_owners) schliesst
                    # ein Muster aus, wenn ein hoeher scorendes Nuklid bereits
                    # zwei oder mehr seiner Linien beansprucht. Kettenbesitz
                    # zaehlt nicht mit (Ketten sind etabliert, kein Wettbewerb).
                    here = peak_of.get(na) or {}
                    shared_sigs.append({
                        "na": na,
                        "energy": float(here.get("energy") or 0.0),
                        "weak": bool(here.get("weak")),
                        "snr": float(here.get("snr") or 0.0),
                        "peak_score": float(sig.get("score") or 0.0),
                        "member": "", "line_kev": float(sig.get("line_kev") or 0.0),
                        "above": bool(float(sig.get("score") or 0.0) >= min_score),
                        "axis": float(grp.get("axis_note_kev") or 0.0),
                        "shared_with": str(prev.get("label") or "")})
                continue      # ein fremdes / ketten-fixes Signal ist settled
            here = peak_of.get(na) or {}
            own_sigs.append({"na": na, "energy": float(here.get("energy") or 0.0),
                             "weak": bool(here.get("weak")),
                             "snr": float(here.get("snr") or 0.0),
                             "peak_score": float(sig.get("score") or 0.0),
                             "member": "", "line_kev": float(sig.get("line_kev") or 0.0),
                             "above": bool(float(sig.get("score") or 0.0) >= min_score),
                             "axis": float(grp.get("axis_note_kev") or 0.0)})
            na_owner[na] = owner
            na_next[na] = ("", 0.0)
        if not own_sigs:
            # Kein eigenes Signal in diesem Spektrum: das Muster bleibt ganz
            # aus der Auswertung aussen (wie vor der Regel vom 12.12.) - auch
            # wenn staerkere Nuklide Signale auf seinen Linien tragen.
            continue
        owner["signals"].extend(own_sigs)
        if shared_sigs:
            owner["signals"].extend(shared_sigs)
            owner["shared"] = [(str(s["na"]), str(s["shared_with"]))
                               for s in shared_sigs]
        if not owner["colour"]:
            owner["colour"] = NUCLIDE_MARK_COLORS[nuclide_index % len(NUCLIDE_MARK_COLORS)]
            nuclide_index += 1

    # 3) signals with no pattern: the candidate that reaches them above the line,
    #    highest candidate score first
    for row in rows:
        na = str(row.get("na_id") or "")
        if not na or na in na_owner:
            continue
        here = peak_of.get(na) or {}
        hits: List[Dict[str, object]] = []
        for bucket in ("nuclides", "patterns"):
            for h in (row.get(bucket) or []):
                peak_score = float(h.get("score") or 0.0)
                if peak_score < min_score:
                    continue
                label = str(h.get("candidate") or "")
                if not label:
                    continue
                hits.append({"label": label, "key": str(h.get("key") or ""),
                             "peak_score": peak_score,
                             "cand_score": candidate_score("nuclide", label, peak_score),
                             "line_kev": float(h.get("line_energy") or 0.0),
                             "axis": float(h.get("axis_note_kev") or 0.0),
                             "absent": str(h.get("absent_reason") or "")})
        if not hits:
            continue
        hits.sort(key=lambda d: (-float(d["cand_score"]), -float(d["peak_score"]), str(d["label"])))
        best = hits[0]
        if len(hits) > 1:
            na_next[na] = (str(hits[1]["label"]), float(hits[1]["cand_score"]))
        else:
            na_next[na] = ("", 0.0)
        owner = nuc_owners.get(str(best["label"]))
        if owner is None:
            owner = {"kind": "nuclide", "label": str(best["label"]), "key": str(best["key"]),
                     "score": float(best["cand_score"]), "colour": "", "signals": [],
                     "missing": 0, "axis": float(best["axis"] or 0.0),
                     "verdict": "one line of this nuclide in this spectrum"}
            nuc_owners[str(best["label"])] = owner
        owner["signals"].append({"na": na, "energy": float(here.get("energy") or 0.0),
                                 "weak": bool(here.get("weak")),
                                 "snr": float(here.get("snr") or 0.0),
                                 "peak_score": float(best["peak_score"]),
                                 "member": "", "line_kev": float(best["line_kev"]),
                                 "above": True, "axis": float(best["axis"] or 0.0),
                                 "absent": str(best["absent"] or "")})
        na_owner[na] = owner

    for owner in nuc_owners.values():
        if not list(owner.get("signals") or []):
            continue
        if not owner.get("colour"):
            owner["colour"] = NUCLIDE_MARK_COLORS[nuclide_index % len(NUCLIDE_MARK_COLORS)]
            nuclide_index += 1
        owner["signals"].sort(key=lambda s: (len(str(s["na"])), str(s["na"])))
        owners.append(owner)

    owners.sort(key=lambda o: (0 if o["kind"] == "chain" else 1,
                               -float(o["score"]), str(o["label"])))
    # 15.12. Fingerprint-Regel (Nutzer): hat der Augen-Layer ein promootes
    # Verdikt (auto_suggest_spectrum setzt data["eye_promoted"] nach dem
    # harten Guard: Drift-Hypothese, >=70 % Linien, <=15 keV Abweichung),
    # wird dieses Nuklid zum TOPP-Eigentümer und uebernimmt seine gematchten
    # Signale - das klassische Verdikt tritt zurueck, nichts wird ueberlagert.
    _prom = data.get("eye_promoted")
    if isinstance(_prom, dict) and str(_prom.get("label") or ""):
        _eye_signals: List[Dict[str, object]] = []
        _stolen: set = set()
        for _t in list(data.get("auto_eye_matches") or []):
            try:
                _fe, _le = float(_t[0]), float(_t[1])
            except (TypeError, ValueError, IndexError):
                continue
            _best_na, _best_d = "", 1e9
            for _na, _info in peak_of.items():
                _d = abs(float(_info.get("energy") or 0.0) - _fe)
                if _d < _best_d:
                    _best_na, _best_d = _na, _d
            if _best_na and _best_d <= 20.0 and _best_na not in _stolen:
                _stolen.add(_best_na)
                _here = peak_of.get(_best_na) or {}
                _eye_signals.append({"na": _best_na,
                                     "energy": float(_here.get("energy") or 0.0),
                                     "weak": bool(_here.get("weak")),
                                     "snr": float(_here.get("snr") or 0.0),
                                     "peak_score": 70.0, "member": "",
                                     "line_kev": _le, "above": True, "axis": 0.0})
        if _eye_signals:
            for _ow in owners:
                _ow["signals"] = [s for s in list(_ow.get("signals") or [])
                                  if str(s.get("na")) not in _stolen]
            _eye_signals.sort(key=lambda s: (len(str(s["na"])), str(s["na"])))
            # 15.12. (Nutzer-Hinweis + Nutzer-Wunsch): grau ist "nicht
            # identifiziert" - das Augen-Verdikt ist identifiziert und bekommt
            # eine echte Markierungsfarbe: die aus NUCLIDE_MARK_COLORS, die im
            # Lab-Raum am weitesten von allen auf der Seite bereits vergebenen
            # Farben entfernt ist (max-min-Distanz - damit sich die Farben auf
            # Seite 1 maximal unterscheiden; das fruehere Braun #8c564b war dem
            # Uran-Orange #ff7f0e auf kleinen Boxen zu aehnlich).
            _used_colours = [str(o.get("colour") or "") for o in owners]
            _eye_colour = _auto_max_contrast_colour(_used_colours,
                                                    NUCLIDE_MARK_COLORS)
            _eye_owner: Dict[str, object] = {
                "kind": "nuclide", "label": str(_prom["label"]),
                "key": normalize_nuclide(str(_prom["label"])),
                "variant": "", "score": 96.0, "colour": _eye_colour,
                "signals": _eye_signals, "missing": 0,
                "shown": len(_eye_signals), "axis": 0.0,
                "verdict": ("Eye layer: drift-tolerant chain assignment ("
                            + str(_prom.get("matched") or "?") + "/"
                            + str(_prom.get("total") or "?") + " lines)")}
            owners = [_eye_owner] + [o for o in owners
                                     if list(o.get("signals") or [])]
            for _na in _stolen:
                na_owner[_na] = _eye_owner
    unexplained: List[str] = []
    for na in sorted(peak_of, key=lambda n: (len(n), n)):
        if na not in na_owner:
            here = peak_of[na]
            unexplained.append(f"{na} {float(here.get('energy') or 0.0):.1f} keV"
                               + (" (weak)" if here.get("weak") else ""))
    out: Dict[str, object] = {"owners": owners, "na_owner": na_owner,
                              "na_next": na_next, "unexplained": unexplained,
                              "min_score": min_score, "chain_totals": chain_totals,
                              "established": established,
                              "peak_of": peak_of,
                              "colours": {str(na): str((owner or {}).get("colour")
                                                        or AUTO_UNASSIGNED_COLOR)
                                          for na, owner in na_owner.items()}}
    data["conclusion"] = out
    return out


def auto_detect_conclusion_cells(concl: Dict[str, object]) -> List[Dict[str, object]]:
    """One table row per signal of the verdict (section 4, the CSV and the PDF).

    A chain row names the chain once with its total, then one row per signal it owns
    with the chain member whose line the signal is. A nuclide row names the nuclide
    with its candidate score, then one row per signal."""
    cells: List[Dict[str, object]] = []
    for owner in list(concl.get("owners") or []):
        signals = list(owner.get("signals") or [])
        for j, sig in enumerate(signals):
            if str(owner.get("kind") or "") == "chain":
                what = "chain signal" + ("" if sig.get("above") else ", below the score line")
                if sig.get("axis"):
                    what += f", axis note {float(sig['axis']):+.1f} keV"
            else:
                what = "signal of this nuclide"
                if float(sig.get("axis") or 0.0):
                    what += f", axis note {float(sig['axis']):+.1f} keV"
                if sig.get("absent"):
                    what += f" - ruled out: {sig['absent']}"
            cells.append({"owner": str(owner.get("label") or ""),
                          "kind": str(owner.get("kind") or ""),
                          "key": str(owner.get("key") or ""),
                          "variant": str(owner.get("variant") or ""),
                          "score": float(owner.get("score") or 0.0),
                          "first": j == 0,
                          "na": str(sig["na"]), "energy": float(sig["energy"]),
                          "weak": bool(sig.get("weak")), "snr": float(sig.get("snr") or 0.0),
                          "member": str(sig.get("member") or ""),
                          "line_kev": float(sig.get("line_kev") or 0.0),
                          "peak_score": float(sig.get("peak_score") or 0.0),
                          "above": bool(sig.get("above")),
                          "verdict": (str(owner.get("verdict") or "") if j == 0 else what),
                          "colour": str(owner.get("colour") or AUTO_UNASSIGNED_COLOR),
                          "absent": str(sig.get("absent") or ""),
                          "missing": int(owner.get("missing") or 0),
                           "shown": int(owner.get("shown") or 0),
                          "axis": float(owner.get("axis") or 0.0)})
    return cells

def auto_detect_hit_member(hit: Dict[str, object]) -> str:
    """Which member of the chain a matched chain line belongs to.

    The line label in the per-signal table carries energies only (' 46.5', or a
    multiplet as '143.8+154.2+163.4'), so the member is looked up in the line list
    of that chain variant: the member whose line lies closest to the matched
    energy. In a multiplet every member whose line lies in it is named."""
    member = str(hit.get("chain_member") or "").strip()
    if member:
        return member
    key = str(hit.get("key") or "")
    variant = str(hit.get("variant") or "")
    lines = list(chain_lines(key, variant)) if key else []
    if not lines:
        return auto_detect_line_member(str(hit.get("line") or ""))

    def nearest(energy: float) -> str:
        best, best_delta = "", 1.0e9
        for entry in lines:
            try:
                name = str(entry[0])
                line_energy = float(entry[1])
            except (TypeError, ValueError, IndexError):
                continue
            delta = abs(line_energy - float(energy))
            if delta < best_delta:
                best_delta, best = delta, name
        return best

    energies: List[float] = []
    for token in re.findall(r"\d+(?:[.,]\d+)?", str(hit.get("line") or "")):
        try:
            energies.append(float(token.replace(",", ".")))
        except ValueError:
            continue
    if not energies:
        energies = [float(hit.get("line_energy") or 0.0)]
    found: List[str] = []
    for energy in energies:
        name = nearest(energy)
        if name and name not in found:
            found.append(name)
    if not found:
        found = [nearest(float(hit.get("line_energy") or 0.0))]
    found = [name for name in found if name]
    if not found:
        return ""
    if len(found) > 3:
        return "/".join(found[:3]) + f" +{len(found) - 3}"
    return "/".join(found)


def auto_detect_line_member(label: str) -> str:
    """'Th234 92.4' -> 'Th234': which member of the chain a matched line belongs to."""
    match = re.match(r"^\s*([A-Za-z][A-Za-z0-9]*)", str(label or ""))
    return match.group(1) if match else ""


def auto_detect_signal_summary(rows: List[Dict[str, object]], min_score: float,
                               limit: int = AUTO_LEADERBOARD_ROWS,
                               chain_claims: Optional[Dict[str, Dict[str, object]]] = None
                               ) -> List[Dict[str, object]]:
    """Auto Detect's answer, built only from the signals: every candidate that has
    at least one signal above the score line, with those signals and their peak
    scores. There is no second score here on purpose - a signal is judged by
    itself, so the number in this summary is exactly the number in the signal
    tables and can never disagree with it."""
    grouped: Dict[str, Dict[str, object]] = {}
    for row in rows or []:
        peak = row.get("peak") or {}
        na = str(row.get("na_id") or "")
        try:
            energy = float(peak.get("x_centroid") or peak.get("x") or 0.0)
        except (TypeError, ValueError):
            continue
        claimed = na in (chain_claims or {})
        for bucket in ("chains", "nuclides", "patterns"):
            for hit in (row.get(bucket) or []):
                score = float(hit.get("score") or 0.0)
                if score < min_score:
                    continue
                # a signal that a found chain already explains is not put forward
                # for a single nuclide - it belongs to the chain
                if claimed and str(hit.get("kind") or "") != "chain":
                    continue
                label = str(hit.get("candidate") or "")
                if not label:
                    continue
                item = grouped.setdefault(label, {"label": label, "signals": [],
                                                  "kind": str(hit.get("kind") or "nuclide"),
                                                  "key": str(hit.get("key") or "")})
                item["signals"].append((na, energy, score,
                                        float(hit.get("axis_note_kev") or 0.0)))
    out: List[Dict[str, object]] = []
    for item in grouped.values():
        signals = sorted(item["signals"], key=lambda t: -t[2])
        out.append({"label": item["label"], "kind": item["kind"], "key": item["key"],
                    "signals": signals, "best": float(signals[0][2]),
                    "count": len(signals)})
    out.sort(key=lambda e: (-float(e["best"]), str(e["label"])))
    return out[:max(1, int(limit))]


def auto_detect_leaderboard(plan: Dict[str, object], limit: int = AUTO_LEADERBOARD_ROWS,
                           rows: Optional[List[Dict[str, object]]] = None,
                           min_score: float = AUTO_SHOW_MIN_SCORE) -> List[Dict[str, object]]:
    """The candidates in the order of their candidate scores, chains and single
    nuclides together. This is the "what is most probable" list: it is not a
    decision, it is the ranking Auto Detect reached over the whole inventory."""
    entries: List[Dict[str, object]] = []
    for kind, key_coll in (("chain", list(plan.get("all_chains") or [])),
                           ("nuclide", list(plan.get("all_nuclides") or []))):
        for cand in key_coll:
            eff, from_note = auto_detect_effective(cand)
            res = cand.get("result") or {}
            note = cand.get("note") if isinstance(cand.get("note"), dict) else {}
            shown = note.get("result") if from_note and isinstance(note.get("result"), dict) else res
            entries.append({
                "kind": kind,
                "key": str(cand.get("key") or ""),
                "variant": str(cand.get("variant") or ""),
                "label": str(cand.get("label") or ""),
                "score": eff,
                "plain": float(res.get("score") or 0.0),
                "solid_covered": int(shown.get("solid_covered") or 0),
                "strong_matched": int(shown.get("strong_matched") or 0) + int(shown.get("in_blob_strong") or 0),
                "strong_total": int(shown.get("strong_total") or 0),
                "complete": bool(shown.get("complete_pattern")),
                "axis_note": float(note.get("offset") or 0.0),
                "series": auto_detect_series_note(str(cand.get("key") or "")) if kind == "nuclide" else "",
            })
    peak_map = auto_detect_candidate_peaks(rows or [])
    for e in entries:
        info = peak_map.get(str(e["label"]), {})
        e["peaks"] = info.get("peaks") or []
        e["peak_count"] = int(info.get("count") or 0)
        e["best_peak"] = float(info.get("best") or 0.0)
    entries.sort(key=lambda e: (-float(e["score"]), str(e["label"])))
    keep = entries[:max(1, int(limit))]
    held = {str(e["label"]) for e in keep}
    # a peak score above the line is evidence on its own: such a candidate is
    # listed even when its candidate score is too low for the top of the board
    extra = [e for e in entries
             if str(e["label"]) not in held and float(e["best_peak"]) >= min_score]
    extra.sort(key=lambda e: (-float(e["best_peak"]), str(e["label"])))
    for e in extra:
        e["peak_found"] = True
    keep.extend(extra)
    return keep


def auto_detect_console_report(data: Dict[str, object], smooth_window: int) -> None:
    """The Auto Detect blocks in the log, always in the same order:
    inventory -> decay chains -> the peaks the chains did not explain."""
    peaks = list(data.get("peaks") or [])
    plan = data.get("plan") or {}
    rows = list(plan.get("rows") or [])
    min_score = float(data.get("min_score") or AUTO_SHOW_MIN_SCORE)
    line_txt = f"{min_score:.0f}"

    print("\n--- Auto Detect 1: peak inventory "
          f"(net counts smoothed with {smooth_window} bins) ---")
    if not peaks:
        print("No local maximum above the noise - Auto Detect has nothing to score.")
        return
    # 15.12. (Nutzer-Regel): die NA-Liste zeigt zugeordnete Signale - Peaks, die
    # eine Kette, ein Einzelnuklid oder ein Muster fuer sich beansprucht (oder die
    # die ketten-gefuehrte Suche auto_detect_guided_lines gefunden hat). Alles
    # andere kommt in einen kompakten Schwanz: echte Maxima, die kein Kandidat
    # fuer sich beansprucht (Shield-Linien, Unbekanntes, Rausch) - keine Signale,
    # aber auch nicht versteckt (vollstaendige Daten stehen in auto_detect.csv).
    sig_rows: List[Dict[str, object]] = []
    tail_rows: List[Dict[str, object]] = []
    for row in rows:
        p = row["peak"]
        if (row.get("chains") or row.get("nuclides") or row.get("chains_near")
                or row.get("patterns") or p.get("guided")):
            sig_rows.append(row)
        else:
            tail_rows.append(row)
    print(f"  {len(peaks)} local maxima, {len(sig_rows)} assigned "
          f"(signals in energy order):")
    for row in sig_rows:
        p = row["peak"]
        weak = " (weak signal)" if row["weak"] else ""
        guided = f"  [guided: {p.get('guided')}]" if p.get("guided") else ""
        print(f"  {str(row['na_id']):>4}  {float(p['x_centroid']):8.1f} keV  "
              f"max {float(p['x']):8.1f}  net {float(p['height']):7.1f}  "
              f"FWHM {float(p['fwhm']):6.1f}  SNR {float(p['snr']):7.1f}"
              f"{weak}{guided}")
    if tail_rows:
        t_txt = ", ".join(f"{float(r['peak']['x_centroid']):.0f}"
                          for r in tail_rows)
        print(f"  Unassigned ({len(tail_rows)} maxima without a candidate "
              f"match - shield lines, unknown, or noise - not signals): "
              f"{t_txt} keV")

    print(f"\n--- Auto Detect 2: cross-check with the decay chains "
          f"(peak score above {line_txt}) ---")
    # V0.16f (instruction): every signal that is assigned to a chain is collected
    # here as one pattern and framed in colour on the report pages; it is not
    # analysed as a single nuclide anywhere below this point.
    chain_groups = {str(k): [dict(x) for x in list(v)]
                    for k, v in dict(plan.get("chain_groups") or {}).items()}
    group_ids: Dict[str, str] = {}
    ordered_groups: List[Tuple[str, str, List[Dict[str, object]]]] = []
    for idx, (label, sigs) in enumerate(sorted(chain_groups.items(),
                                               key=lambda kv: (-len(kv[1]), str(kv[0])))):
        if idx >= 26:
            break
        gid = chr(ord("A") + idx)
        group_ids[str(label)] = gid
        ordered_groups.append((gid, str(label), sigs))
    assigned_gid: Dict[str, str] = {}
    for na, label in dict(plan.get("chain_assigned") or {}).items():
        gid = group_ids.get(str(label))
        if gid:
            assigned_gid[str(na)] = gid
    for row in rows:
        p = row["peak"]
        na = str(row["na_id"])
        hits = list(row.get("chains") or [])
        near = list(row.get("chains_near") or [])
        if not hits:
            if near:
                print(f"  {na:>4}  {float(p['x_centroid']):8.1f} keV  -> {AUTO_NO_CHAIN_TEXT}, "
                      f"but an established chain reaches it too:")
            else:
                print(f"  {na:>4}  {float(p['x_centroid']):8.1f} keV  -> {AUTO_NO_CHAIN_TEXT}")
        first = True
        for h in hits:
            head = (f"  {na:>4}  {float(p['x_centroid']):8.1f} keV" if first
                    else "  " + " " * (len(na) + 11))
            first = False
            blob = " (inside a multiplet)" if h["in_blob"] else ""
            blob += " (weak maximum)" if row["weak"] else ""
            # V0.16e: the mark is given the same way everywhere - '>>' is the
            # strongest candidate at this peak, whether or not it reaches the line.
            star = ">> " if str(h.get("mark") or "").startswith("best") else "   "
            gid = ""
            print(f"{head} {star}-> {str(h['candidate']):<34} peak score {float(h['score']):5.1f}"
                  f"  line {float(h['line_energy']):8.1f} keV"
                  f"  {float(h['delta']):+6.1f} keV  strength {float(h['strength']):.3f}{blob}{gid}")
        for h in near:
            head = (f"  {na:>4}  {float(p['x_centroid']):8.1f} keV" if first
                    else "  " + " " * (len(na) + 11))
            first = False
            gid = ""
            print(f"{head}    -> {str(h['candidate']):<34}"
                  f" line {float(h['line_energy']):8.1f} keV"
                  f"  {float(h['delta']):+6.1f} keV  peak score {float(h['score']):5.1f}"
                  f"  (below {line_txt}, named because this chain is established){gid}")
    if ordered_groups:
        print("\n  Signals assigned to a decay chain - together as one pattern, framed in "
              "colour on the Auto Detect pages (blue frame, group letter in brackets):")
        for gid, label, sigs in ordered_groups:
            txt = ", ".join(f"{str(s['na'])} {float(s['energy']):.1f}" for s in sigs[:14])
            more = " ..." if len(sigs) > 14 else ""
            print(f"    group {gid}  {label:<44} {len(sigs)} signal(s): {txt}{more}")
            print(f"      group [{gid}]: these signals are settled for this chain - they are "
                  "not analysed as single nuclides in section 3, 3b or 4b")
    summary = list(plan.get("chain_summary") or [])
    est_tags = {(str(a), str(b)) for a, b in [tuple(x) for x in list(plan.get("established") or [])]}
    est_labels = {str(x) for x in auto_detect_established_chains(plan)}
    if summary:
        print("\n  Chain match found:")
        for item in summary:
            peaks_txt = ", ".join(str(x) for x in list(item["peaks"])[:10])
            if len(list(item["peaks"])) > 10:
                peaks_txt += " ..."
            claim = ("" if (len(list(item["peaks"])) >= AUTO_ESTABLISH_PEAKS
                           or (str(item["key"]), str(item["variant"])) in est_tags
                           or str(item["label"]) in est_labels) else
                     f"  <- suggestion only: {AUTO_ESTABLISH_PEAKS} peaks above "
                     f"{min_score:.0f} (or the pattern: this many strong lines matched on "
                     f"separate peaks with the candidate score above {min_score:.0f}) "
                     f"needed to claim signals")
            print(f"    {str(item['label']):<34} candidate score {float(item['candidate_score']):5.1f}"
                  f"  strong lines {int(item['strong_matched'])}/{int(item['strong_total'])}"
                  f"  peaks reached {int(item['claimed_count'])}/{int(item['peaks_total'])}"
                  f"  (above {min_score:.0f}: {len(list(item['peaks']))}){claim}")
            print(f"      covers: {peaks_txt}")
            # V0.22 (report clarity): the fingerprint window admits a line without
            # claiming the maximum that stands there. The report has to say which
            # lines are shown that way - the completeness of the series counts them,
            # the peak list and the peak scores do not.
            shown = list(item.get("shown_lines") or [])
            if shown:
                txt = ", ".join(f"{float(s['line']):.1f} keV (maximum {float(s['peak']):.1f} keV, "
                                f"{float(s['delta']):.1f} keV off)" for s in shown[:8])
                more = " ..." if len(shown) > 8 else ""
                print(f"      shown by the fingerprint, not claimed as a peak: {txt}{more}")
            still = [str(x) for x in (item.get("shown_missing") or [])]
            if still:
                print(f"      no maximum anywhere at these strong lines: {', '.join(still[:8])}"
                      + (" ..." if len(still) > 8 else ""))
            refuted_txt = str(item.get("anchor_refuted") or "")
            if refuted_txt:
                print(f"      not a second series in this spectrum: {refuted_txt}"
                      f" - candidate score held at {float(item['candidate_score']):.1f}")
            note_kev = float(item.get("axis_note_keV") or 0.0)
            if item.get("anchored") and abs(note_kev) >= 0.5:
                print(f"      this series is anchored on its diagnostic peak and its lines run "
                      f"{note_kev:+.1f} keV off the axis as it is measured - a shift of the whole "
                      "axis, worth a calibration check")
            carriers_n = int(item.get("carrier_count") or 0)
            if carriers_n:
                miss = [str(x) for x in list(item.get("carrier_missing") or [])]
                print(f"      its strong lines carry "
                      f"{100.0 * float(item.get('carrier_share') or 0.0):.0f} % of the intensity "
                      f"they promise ({int(item.get('carrier_found') or 0)}/{carriers_n} carriers "
                      + (f"there, missing: {', '.join(miss[:6])}" if miss else "all of them there)") + ")")
                if int(item.get("carrier_out_of_reach") or 0):
                    print(f"      ({int(item['carrier_out_of_reach'])} carrier line(s) lie above "
                          f"{float(item.get('carrier_reach_keV') or 0.0):.0f} keV, where this "
                          "measurement shows no solid maximum - they are not counted)")
            partner = str(item.get("partner_pattern") or "")
            if partner:
                print(f"      looked at as the partner of {partner} - one sample, both isotopes")
            below = [str(x) for x in list(item.get("peaks_below_line") or [])]
            if below:
                txt = ", ".join(below[:10]) + (" ..." if len(below) > 10 else "")
                print(f"      on these peaks too, but below {min_score:.0f} points "
                      f"(too far from the line): {txt}")
            note = auto_detect_axis_hint_note(item)
            if note:
                print(f"      {note}")
    else:
        print(f"\n  {AUTO_NO_CHAIN_TEXT} - no decay chain reaches a peak score above "
              f"{line_txt}. Every peak of the inventory is worked through against the "
              "single nuclides.")

    dropped = list(plan.get("chain_fingerprints") or [])
    if dropped:
        print(f"\n  A series is its lines: {len(dropped)} chain"
              f" variant{' is' if len(dropped) == 1 else 's are'} ruled out in this spectrum -"
              " score 0, because a series must show more than one of its lines and none of"
              " its must-lines (chain_schemes.py: variant_must) may be completely missing."
              " The peaks these variants reached stay in the census and are worked through"
              " against the single nuclides:")
        for item in dropped[:8]:
            print(f"    {str(item['label']):<34} {str(item['note'])}")
        if len(dropped) > 8:
            print(f"    ... ({len(dropped)} in all)")

    leftover = list(plan.get("leftover") or [])
    if leftover:
        print(f"\n--- Auto Detect 3: peaks without a chain match, one by one "
              f"(score above {line_txt}) ---")
        for row in leftover:
            p = row["peak"]
            na = str(row["na_id"])
            weak = "  (weak signal)" if row["weak"] else ""
            print(f"  {na}  {float(p['x_centroid']):8.1f} keV  net {float(p['height']):7.1f}"
                  f"  SNR {float(p['snr']):7.1f}{weak}")
            hits = list(row.get("nuclides") or [])
            if not hits:
                print(f"      {auto_no_hit_text(min_score)}")
            for h in hits:
                blob = " (inside a multiplet)" if h["in_blob"] else ""
                member = f"  (member of the {h['series']})" if h.get("series") else ""
                if h.get("absent_reason"):
                    member += f"  (ruled out: {h['absent_reason']})"
                group = auto_detect_group_note(h)
                group = f"  [{group}]" if group else ""
                star = ">> " if str(h.get("mark") or "").startswith("best") else "   "
                print(f"      {star}-> {str(h['candidate']):<34} peak score {float(h['score']):5.1f}"
                      f"  line {float(h['line_energy']):8.1f} keV"
                      f"  {float(h['delta']):+6.1f} keV  strength {float(h['strength']):.3f}{blob}{member}{group}")
            for h in list(row.get("patterns") or []):
                group = auto_detect_group_note(h)
                group = f"  [{group}]" if group else ""
                print(f"         also {str(h['candidate']):<34} line {float(h['line_energy']):8.1f} keV"
                      f"  {float(h['delta']):+6.1f} keV  peak score {float(h['score']):5.1f}"
                      f"  (below {line_txt}: this candidate is a pattern, its other lines){group}")
            extra = int(row.get("nuclide_hits_total") or 0) - len(hits)
            if extra > 0:
                print(f"      ... and {extra} more candidate(s) above {line_txt}")
    else:
        print("\n--- Auto Detect 3: peaks without a chain match, one by one ---")
        print("  Nothing left to analyse: every peak of the inventory is covered by a "
              "chain match.")

    # --- V0.15: section 3b - the signals that belong to one pattern ---------
    print("\n--- Auto Detect 3b: signals that belong together (pattern of one nuclide) ---")
    print("  A signal that sits on a line of a nuclide with several strong lines in the axis")
    print("  is looked at together with the rest of that pattern: the other signals of the")
    print(f"  same nuclide are searched for, a companion is worth +{AUTO_GROUP_BONUS:.0f} points")
    print(f"  (max +{AUTO_GROUP_BONUS_CAP:.0f}), a strong line of the pattern that no signal carries costs")
    print(f"  -{AUTO_GROUP_MISSING_PENALTY:.0f} points (max -{AUTO_GROUP_MISSING_CAP:.0f}). Only strong lines (relative amplitude at")
    print(f"  least {AUTO_STRONG_REL_AMP:.2f}) take part - a 2 %-line never starts a search. The numbers are")
    print("  the peak scores of section 3, adjusted once, nothing new invented.")
    pattern_groups = sorted((dict(plan.get("pattern_groups") or {})).values(),
                            key=lambda g: (-float(g["group_score"]), str(g["label"])))
    if pattern_groups:
        for g in pattern_groups[:AUTO_LEADERBOARD_ROWS]:
            mark = ">> " if int(g["found"]) >= 2 and not int(g["missing"]) else "   "
            axis = (f"   axis note {float(g['axis_note_kev']):+.1f} keV (not applied)"
                    if float(g.get("axis_note_kev") or 0.0) else "")
            print(f"  {mark}{str(g['label']):<34} pattern {int(g['found'])}/{int(g['expected'])}"
                  f" strong lines  candidate score {float(g['candidate_score']):5.1f}"
                  f"  {float(g['adjust']):+6.1f} points on these signals{axis}")
            for s in list(g["signals"])[:AUTO_GROUP_MAX_SIGNALS]:
                weak = "  (weak maximum)" if s["weak"] else ""
                second = "  [looked for: no signal in the first pass]" \
                    if not str(s["look"]).startswith("line") else ""
                blob = "  (inside a multiplet)" if s.get("in_blob") else ""
                shown = auto_detect_group_member_score(s, float(g["adjust"]))
                score_txt = (f"{float(s['score']):5.1f} -> {shown:5.1f}"
                             if abs(float(g["adjust"])) > 1e-9 else f"{shown:5.1f}")
                print(f"      {str(s['na']):<5} {float(s['energy']):8.1f} keV   line "
                      f"{float(s['line_kev']):8.1f} keV  {float(s['delta']):+6.1f} keV  "
                      f"strength {float(s['strength']):.3f}  peak score "
                      f"{score_txt}{weak}{blob}{second}")
            absent = auto_detect_group_absent_text(g)
            if absent:
                print(f"      no signal of its own: {absent}")
            print(f"      {g['verdict']}")
        extra_groups = len(pattern_groups) - AUTO_LEADERBOARD_ROWS
        if extra_groups > 0:
            print(f"      ... and {extra_groups} more candidate(s) with a pattern of their own")
    else:
        print("  No candidate above the score line has a pattern of more than one strong "
              "line to complete in this spectrum.")

    established = list(plan.get("established_chains") or [])
    if not established:
        established = auto_detect_established_chains(plan)
    claims = auto_detect_claims(plan, min_score)
    chain_groups = auto_detect_chain_signals(rows, established, min_score)
    chain_totals = auto_detect_chain_totals(plan)
    quiet = auto_detect_quiet_chains(
        plan, auto_detect_candidate_peaks(rows),
        {str(item["label"]) for item in list(plan.get("chain_summary") or [])})
    if quiet:
        print("\nDecay chains that score well although no single peak passes the line "
              "(their score comes from several peaks that are each below the line):")
        for eff, label, info in quiet:
            print(f"  {str(label):<48} candidate score {eff:5.1f}  signals "
                  f"{auto_detect_peak_cells(info, 3)}")

    concl = auto_detect_conclusion(data)
    cells = auto_detect_conclusion_cells(concl)
    na_next = dict(concl.get("na_next") or {})
    set_aside = auto_detect_set_aside(rows, claims, min_score)
    per_owner: Dict[str, int] = {}
    for cell in cells:
        per_owner[str(cell["owner"])] = per_owner.get(str(cell["owner"]), 0) + 1
    print("\n--- Auto Detect 4: Conclusion on best matches - one row per signal, its best match ---")
    print("  overall = the score of that candidate over the whole inventory: how many of")
    print("  its lines are there, whether it stands as a chain or as a pattern, the")
    print("  amplitudes of those lines, and a strong line of it that is completely")
    print("  missing. signal = how well one signal sits on one candidate - the peak score")
    print("  of sections 2, 3 and 3b. It is printed at the signal because a trace nuclide")
    print("  (K-40 or I-129 in a big sample) can be a clean line and a small part of the")
    print("  spectrum at the same time. What decides who owns a signal is overall.")
    print(f"  Above {line_txt} points a row is a match. Nothing is applied: no ROI, no")
    print("  calibration, no selection. This list and the box on the spectrum page are the")
    print("  same verdict, in the same order.")
    if not cells:
        print(f"  nothing above {line_txt}: no decay chain and no single nuclide owns a"
              " signal of this spectrum. The peaks and the candidates under the line are"
              " in sections 1 to 3.")
    cur = ""
    for cell in cells:
        owner = str(cell["owner"])
        if owner != cur:
            kind = "chain" if str(cell["kind"]) == "chain" else "nuclide"
            extra = ""
            if int(cell["missing"] or 0):
                extra += f"   {int(cell['missing'])} strong line(s) of the chain missing"
            if int(cell.get("shown") or 0):
                extra += (f"   {int(cell['shown'])} strong line(s) shown by the fingerprint"
                          " window, not on a peak of their own")
            if float(cell["axis"] or 0.0):
                extra += f"   axis note {float(cell['axis']):+.1f} keV (not applied)"
            print(f"  {kind:<7} {owner:<44} overall {float(cell['score']):5.1f}"
                  f"   {per_owner.get(owner, 0)} signal(s){extra}")
            if str(cell["verdict"] or ""):
                print(f"          {cell['verdict']}")
            cur = owner
        quality = "weak" if cell["weak"] else "solid"
        if str(cell["member"] or ""):
            where = f"line of {str(cell['member']):<12} {float(cell['line_kev']):8.1f} keV"
        else:
            where = f"line {float(cell['line_kev']):8.1f} keV"
        nxt_label, nxt_score = na_next.get(str(cell["na"]), ("", 0.0))
        nxt = (f"next candidate {nxt_label} {float(nxt_score):.1f}" if nxt_label
               else "no other candidate here")
        state = ""
        if str(cell["kind"]) == "chain" and not cell["above"]:
            state = f" (below {line_txt})"
        print(f"    {str(cell['na']):<5} {float(cell['energy']):8.1f} keV {quality:<6} {where}"
              f"   signal {float(cell['peak_score']):5.1f}{state}   {nxt}")
    unexplained = list(concl.get("unexplained") or [])
    if unexplained:
        print(f"  signals with no candidate above {line_txt}: "
              + ", ".join(unexplained[:14]) + (" ..." if len(unexplained) > 14 else ""))
    if set_aside:
        print("\n  Signals collected by a chain, with the strongest single nuclide that "
              "would have been named there:")
        for line in set_aside[:12]:
            print(f"    {line}")

    print()
    print(auto_detect_score_explanation())



# --- V0.24 "Augen-Layer" (Nutzer-Regel 13.12.) -------------------------------
# Was das Auge unter Smooth 30 sieht und wie es zuordnet - als ZUSATZ-Block
# zum Inventar, bewusst NICHT als Gate: das Inventar bleibt vollstaendig
# (Nutzer-Befund: die U238_weak-Kaskade 78-340 keV sind fuer das Auge
# Signale; ein lokales Bild-Gate kann sie nicht von Co60-Huegelwellen
# trennen, weil beide lokal isomorph sind - gleiches Verhaeltnis zum
# Kontinuum, gleiche Taltiefe). Das Auge trennt sie mit VORWISSEN: die
# Kaskaden-Bumps liegen auf Nuklid-Linien (78.7~Pb212 77.1, 131~Ac228
# 129, 341~Ac228 338, 599~Tl208 583 - auf driftender Achse), die Co60-
# Wellen liegen auf einem Compton-Plateau. Deshalb zaehlen hier nur die
# Merkmale, die eine Nuklid-Hypothese MIT Achsen-Drift erklaert.
AUTO_EYE_GAIN_MIN = 0.90
AUTO_EYE_GAIN_MAX = 1.10
AUTO_EYE_B_MAX = 45.0
AUTO_EYE_TOL_KEV = 2.5
AUTO_EYE_TOL_FRAC = 0.02
AUTO_EYE_AMP_SPREAD_MAX = 6.0
AUTO_EYE_WEAK_AMP = 0.20
AUTO_EYE_CONT_WINDOW = 1200
AUTO_EYE_H_FLOOR = 5.0
AUTO_EYE_H_SIGMA = 2.5


def auto_eye_half_width(y: List[float], i: int) -> int:
    n = len(y)
    half = y[i] / 2.0
    l = i
    while l > 0 and y[l] > half:
        l -= 1
    r = i
    while r < n - 1 and y[r] > half:
        r += 1
    return max(4, (r - l) // 2)


def auto_eye_features(energies: List[float], ys: List[float],
                      smooth_window: int = AUTO_DETECT_SMOOTH
                      ) -> List[Tuple[float, float, float]]:
    """Tier-1-Merkmale der Smooth-30-Kurve: lokale Maxima + Tal-Merge.
    Lockeres Gate (nur Hoehe ueber Rauschen); die Sichtbarkeit entscheidet
    spaeter die Zuordnung. Gibt (energie, hoehe, ueberhang) zurueck."""
    ys_s = smooth_counts(list(ys), max(1, int(smooth_window)))
    n = len(ys_s)
    if n < 20:
        return []
    base = _rolling_median(ys_s, min(401, max(21, n // 4)))
    resid = [ys_s[i] - base[i] for i in range(n)]
    sigma = max(_mad_sigma(resid), 1e-9)
    cont = _rolling_median(ys_s, AUTO_EYE_CONT_WINDOW)
    h_gate = max(AUTO_EYE_H_SIGMA * sigma, AUTO_EYE_H_FLOOR)
    passed: List[Tuple[int, float]] = []
    for i in range(2, n - 2):
        v = ys_s[i]
        if v <= 0:
            continue
        if not (v > ys_s[i - 1] and v >= ys_s[i + 1]
                and v > ys_s[i - 2] and v > ys_s[i + 2]):
            continue
        h = v - cont[i]
        if h < h_gate:
            continue
        passed.append((i, h))
    passed.sort()
    merged: List[Tuple[int, float]] = []
    for i, h in passed:
        if merged:
            j0, h0 = merged[-1]
            if (i - j0) <= 2.0 * max(auto_eye_half_width(ys_s, j0),
                                     auto_eye_half_width(ys_s, i), 8):
                valley = min(ys_s[j0:i + 1])
                if valley >= 0.5 * min(ys_s[j0], ys_s[i]):
                    if h > h0:
                        merged[-1] = (i, h)
                    continue
        merged.append((i, h))
    return [(energies[i], ys_s[i], h) for i, h in merged]


def auto_eye_candidates(min_half_life_days: float
                        ) -> List[Tuple[str, List[Tuple[float, float]]]]:
    """Einzelnuklid-Kandidaten mit Halbwertszeit-Gate und X-Raeumen am
    Eltern-Nuklid (lux an lu176, Ba-X an cs137) - wie das Auge sie sieht."""
    cands: Dict[str, List[Tuple[float, float]]] = {}
    for nk in sorted(NUCLIDES, key=str.lower):
        lines = auto_detect_nuclide_lines(nk)
        if not lines:
            continue
        days = auto_detect_half_life_days(nk)
        if days is not None and days < min_half_life_days:
            continue
        cands[str(nk)] = list(lines)
    for key in list(cands):
        if key in NUCLIDE_XRAY_COMPLEMENTS:
            have = {round(e, 2) for e, _a in cands[key]}
            for xe in NUCLIDE_XRAY_COMPLEMENTS[key]:
                if round(float(xe), 2) not in have:
                    cands[key].append((float(xe), 1.0))
        if key == "lux" and "lu176" in cands:
            cands["lu176"].extend(cands.pop("lux"))
    return [(nuclide_label(k), v) for k, v in cands.items()]


def _auto_eye_tol(e: float) -> float:
    return max(AUTO_EYE_TOL_KEV, AUTO_EYE_TOL_FRAC * abs(e))


def _auto_eye_eval_map(a: float, b: float, feats, lines, max_feat_h):
    matched = []
    used = set()
    for c, (fe, fy, _fh) in enumerate(feats):
        for le, amp in lines:
            if le in used:
                continue
            if abs(fe - (a * le + b)) <= _auto_eye_tol(le):
                if fy >= 0.5 * max_feat_h and amp < AUTO_EYE_WEAK_AMP:
                    continue
                matched.append((c, le, amp))
                used.add(le)
                break
    if len(matched) >= 2:
        ratios = [feats[c][1] / max(amp, 1e-9) for c, _le, amp in matched]
        if max(ratios) / min(ratios) > AUTO_EYE_AMP_SPREAD_MAX:
            return 0, 0.0, []
    dev = sum(abs(feats[c][0] - (a * le + b)) for c, le, _a in matched)
    dev /= max(1, len(matched))
    return len(matched), dev, matched


def auto_eye_assign(feats, candidates):
    """Drift-tolerante Zuordnung: lineare Achsenabbildung (Modus A) oder
    Offset pro Linie (Modus B); Amplituden-Konsistenz gegen Zufaelle."""
    results = []
    max_feat_h = max((f[1] for f in feats), default=1.0)
    for label, lines in candidates:
        if not lines:
            continue
        strong = [(e, a) for e, a in lines if a >= 0.15] or lines
        strong_e = [e for e, _a in strong]
        best = None
        nf_max = min(3, len(feats), len(strong_e))
        for nf in range(1, nf_max + 1):
            for combo in itertools.combinations(range(len(feats)), nf):
                for lcombo in itertools.combinations(strong_e, nf):
                    pairings = [list(zip(lcombo, combo))]
                    if nf == 2:
                        pairings.append([(lcombo[0], combo[1]),
                                         (lcombo[1], combo[0])])
                    for pairing in pairings:
                        if nf == 1:
                            (le, c) = pairing[0]
                            a, b = 1.0, feats[c][0] - le
                        else:
                            (e1, c1), (e2, c2) = pairing[0], pairing[1]
                            o1, o2 = feats[c1][0], feats[c2][0]
                            a = (o2 - o1) / (e2 - e1)
                            b = o1 - a * e1
                        if not (AUTO_EYE_GAIN_MIN <= a <= AUTO_EYE_GAIN_MAX
                                or abs(b) > AUTO_EYE_B_MAX):
                            continue
                        if abs(b) > AUTO_EYE_B_MAX:
                            continue
                        nm, dev, matched = _auto_eye_eval_map(a, b, feats,
                                                              lines, max_feat_h)
                        amps = [m for _c, _le, m in matched]
                        offs = [feats[c][0] - (a * le + b)
                                for c, le, _m in matched]
                        spread = (max(offs) - min(offs)) if len(offs) > 1 else 0.0
                        score = (nm, 1, -spread, -abs(b), -dev, sum(amps),
                                 nm == len(feats))
                        if best is None or score > best[0]:
                            best = (score, a, b, matched, nm, len(feats))
        matchedB, usedB = [], set()
        for c, (fe, fy, _fh) in enumerate(feats):
            cand_le, cand_amp, cand_d = None, 0.0, AUTO_EYE_B_MAX + 1.0
            for le, amp in lines:
                if le in usedB:
                    continue
                if fy >= 0.5 * max_feat_h and amp < AUTO_EYE_WEAK_AMP:
                    continue
                d = abs(fe - le)
                if d <= AUTO_EYE_B_MAX and d < cand_d:
                    cand_le, cand_amp, cand_d = le, amp, d
            if cand_le is not None:
                matchedB.append((c, cand_le, cand_amp))
                usedB.add(cand_le)
        if matchedB:
            ratios = [feats[c][1] / max(amp, 1e-9) for c, _le, amp in matchedB]
            if max(ratios) / min(ratios) <= AUTO_EYE_AMP_SPREAD_MAX:
                nm = len(matchedB)
                dev = sum(abs(feats[c][0] - le) for c, le, _a in matchedB) / nm
                amps = [amp for _c, _le, amp in matchedB]
                offs = [feats[c][0] - le for c, le, _a in matchedB]
                spread = (max(offs) - min(offs)) if len(offs) > 1 else 0.0
                score = (nm, 0, -spread, -dev, -dev, sum(amps),
                         nm == len(feats))
                if best is None or score > best[0]:
                    best = (score, 1.0, 0.0, matchedB, nm, len(feats))
        if best is not None and best[4] >= 1:
            results.append((best, label))
    results.sort(key=lambda r: r[0], reverse=True)
    return results


def auto_eye_block(energies: List[float], ys: List[float], smooth_window: int,
                   min_half_life: float, verdict_header: bool = False,
                   data: Optional[Dict[str, object]] = None) -> None:
    """Konsole-Block 'Augen-Layer' - Zusatz, kein Gate. (Nutzer-Regel 15.12.:
    App-Ausgabe ist English-only - die Strings unten sind englisch.)"""
    feats = auto_eye_features(energies, ys, smooth_window)
    if not feats:
        print("\n--- Eye Layer ---")
        print("  No features above the noise.")
        return
    cands = auto_eye_candidates(min_half_life)
    res = auto_eye_assign(feats, cands)
    if verdict_header and res:
        # Vorschlag nur, wenn eine Hypothese das GROESSTE Merkmal mit einer
        # starken Linie erklaert (oder >=2 Linien erklart) - sonst wuerden
        # Zufallstreffer auf Nebenhaegeln als Verdikt auftauchen (K40-Fall:
        # Ho166m auf der 80-keV-Flanke statt K40 auf 1482).
        _hi = [c for c in range(len(feats)) if feats[c][0] >= 150.0]
        if not _hi:
            return
        i_max = max(_hi, key=lambda c: feats[c][1])
        pick = None
        for cand_res in res:
            (_s, _a, _b, m, nm, nt), label = cand_res
            if any(c == i_max and am >= 0.5 for c, _le, am in m):
                pick = cand_res
                break
        if pick is not None:
            (_s, _a, _b, _m, nm, nt), label = pick
            # V0.24: das Auge-Verdikt auch auf Seite 1 (Summary-Box uebers
            # Spektrum) - Nutzer-Wunsch 13.12.: "Seite 1, kein Log lesen".
            if data is not None:
                _offs = [feats[c][0] - le for c, le, _am in _m]
                _dev = sum(_offs) / max(1, len(_offs))
                # 15.12.: auch die MITTLERE ABWEICHUNG (betraeglich) - der
                # vorzeichenbehaftete Mittelwert kann grosse Einzel-Abweichungen
                # verstecken (Co60-Fall 15.12.: Th232-Match mit 27 keV Mitte
                # sah wie -7 keV aus).
                _mabs = sum(abs(o) for o in _offs) / max(1, len(_offs))
                data["auto_eye_verdict"] = (label, nm, nt, _a, _dev, _mabs)
                # 15.12.: die gematchten Merkmale (Position, Literatur-Linie,
                # Amplitude) mit speichern - die Conclusion hebt das promoote
                # Verdikt auf diese Signale.
                data["auto_eye_matches"] = [(float(feats[c][0]), float(le),
                                             float(_am)) for c, le, _am in _m]
            print("\n================ VERDICT SUGGESTION (eye layer) "
                  "================")
            print(f"  What the eye sees and assigns:  {label}  "
                  f"({nm}/{nt} lines, drift-tolerant)")
            print("  (Classic verdict above; this block is the eye "
                  "assignment with axis-drift tolerance.)")
    print("\n--- Eye Layer "
          f"(Smooth {smooth_window}, {len(feats)} visible features) ---")
    print("  Features: " + ", ".join(f"{x:.0f}" for x, _y, _h in feats))
    for (score, a, b, matched, nm, nt), label in res[:3]:
        ms = ", ".join(f"{feats[c][0]:.0f}->{le:.0f}" for c, le, _a in matched)
        print(f"  {label:14s} {nm}/{nt}  gain={a:.3f} off={b:+.1f}  [{ms}]")
    explained = {c for (_s, _a, _b, m, _n, _t), _l in res[:3]
                 for c, _le, _am in m}
    unknown = [f"{x:.0f}" for c, (x, _y, _h) in enumerate(feats)
               if c not in explained]
    if unknown:
        print("  unexplained: " + ", ".join(unknown))


def auto_suggest_spectrum(
    energies: List[float],
    ys: List[float],
    resolution: ResolutionModel,
    args: argparse.Namespace,
) -> Optional[Dict[str, object]]:
    """Auto Detect entry point: inventory (NA1, NA2, ...), chains, then nuclides.

    Returns the whole result (inventory, candidates, plan, offers). Nothing is
    applied here - the caller decides whether to adopt an offer."""
    smooth_window = max(1, int(getattr(args, "auto_smooth", AUTO_DETECT_SMOOTH)))
    min_score = float(getattr(args, "auto_min_score", AUTO_SHOW_MIN_SCORE))
    peaks, sigma = auto_detect_peak_inventory(energies, ys, smooth_window=smooth_window)
    axis_lo, axis_hi = float(energies[0]), float(energies[-1])
    if not peaks:
        print("\n--- Auto Detect 1: peak inventory "
              f"(net counts smoothed with {smooth_window} bins) ---")
        print("No local maximum above the noise - Auto Detect has nothing to score.")
        return None
    # NA-Nummerierung: die Peaks des Inventars bekommen ihre feste Kennung
    # (NA1, NA2, ... in Energieordnung) - dieselben Kennungen stehen im Plot,
    # in der Konsole, in den Tabellen-Seiten und in auto_detect.csv.
    for i, p in enumerate(peaks, start=1):
        p["na_id"] = f"NA{i}"
    model = auto_detect_resolution_model(peaks, args)
    # 18.12. Abschirm-Fluoreszenz (Pb-K-X-Roentgen): der breite Huegel im unteren
    # X-R-Bereich. Liegt er an, bekommt ein Kandidat, der sich nur mit Maxima
    # unter AUTO_XRAY_ENERGY beweist, dort keinen Anspruch (auto_detect_candidates).
    shield = auto_detect_shield_fluorescence(energies, ys)
    low_energy_weight = auto_apply_low_energy_weight(
        float(getattr(args, "auto_low_energy_weight", AUTO_XRAY_WEIGHT)))
    min_half_life = float(getattr(args, "auto_min_half_life", AUTO_MIN_HALFLIFE_DAYS))
    if bool(getattr(args, "auto_all_half_lives", False)):
        min_half_life = 0.0
    chains, nuclides, skipped_half_life = auto_detect_candidates(
        peaks, model, axis_lo, axis_hi, min_half_life_days=min_half_life,
        shield=shield)
    # V0.17: diagnostic anchors – mark chains whose unique line is on a solid
    # peak; cap unanchored competitors that rely on those same peaks.
    auto_detect_apply_diagnostic_anchors(chains, peaks, model, axis_lo, axis_hi)
    chains.sort(key=lambda c: (-auto_detect_effective(c)[0], str(c["label"])))
    # 15.12. Fingerprint-Routine (Nutzer): schwache echte Linien der bereits
    # gestuetzten Reihen/Nuklide gezielt nachsuchen (auto_detect_guided_lines).
    # Die gefuehrten Linien haängen am Inventar und bekommen im Report ueber ihr
    # "guided"-Kennzeichen ihren eigenen Signalstatus - die Kandidaten rechnen
    # NICHT mit ihnen nach: sonst wuerde eine Rausch-Ueberschuss-Linie an einer
    # vorhergesagten Position dem Kandidaten Punkte einbringen und das Verdikt
    # verfaelschen (Test 15.12.: Co60 wurde durch guided-Linien zu Th232).
    _guided = auto_detect_guided_lines(peaks, chains, nuclides, energies, ys,
                                       smooth_window=smooth_window)
    if _guided:
        peaks = peaks + _guided
        for i, p in enumerate(peaks, start=1):
            p["na_id"] = f"NA{i}"
            p["idx"] = float(i - 1)
    rows = auto_detect_signal_rows(peaks, chains, nuclides, min_score=min_score)
    plan = auto_detect_plan(rows, chains, nuclides, min_score=min_score)
    # V0.15: who may claim a signal, which signals are one pattern - and only then
    # the offers, so the offers see exactly the numbers the tables and the CSV show.
    established = auto_detect_established_chains(plan)
    plan["established_chains"] = established
    plan["chain_claims"] = auto_detect_chain_claims(rows, min_score, established)
    groups = auto_detect_pattern_groups(plan, peaks, model, axis_lo, axis_hi,
                                        plan["chain_claims"], min_score=min_score)
    plan["pattern_groups"] = groups
    auto_detect_apply_pattern_groups(rows, groups, min_score=min_score)
    offers = auto_detect_offers(plan)
    data: Dict[str, object] = {
        "peaks": peaks,
        "sigma": sigma,
        "model": model,
        "chains": chains,
        "nuclides": nuclides,
        "rows": rows,
        "plan": plan,
        "offers": offers,
        "smooth": smooth_window,
        "min_score": min_score,
        "min_half_life_days": min_half_life,
        "skipped_half_life": skipped_half_life,
        "axis_lo": axis_lo,
        "axis_hi": axis_hi,
        "shield": shield,
    }
    if skipped_half_life:
        names = ", ".join(f"{s['label']} ({s['half_life']})" for s in skipped_half_life[:8])
        more = f" ... ({len(skipped_half_life)} in all)" if len(skipped_half_life) > 8 else ""
        print(f"\nSingle nuclides left out (half-life below {min_half_life:.0f} days - not "
              f"expected in a sample that has been stored): {names}{more}. Members of a decay "
              "chain are exempt, and --auto-all-half-lives lists every candidate.")
    if shield:
        print(f"\nShield fluorescence check: broad Pb K X-ray hump detected in the lower "
              f"X-ray region ({shield['detail']}). A maximum below {AUTO_XRAY_ENERGY:.0f} keV "
              f"gets no nuclide or chain claim from this region alone - a candidate needs a "
              f"solid maximum above {AUTO_XRAY_ENERGY:.0f} keV, or an established chain, to "
              f"claim a peak there. Unclaimed maxima of the hump stay in the inventory but "
              f"are reported as unassigned (shield lines), never as signals of a nuclide.")
    if abs(low_energy_weight - 0.35) > 1e-9:
        print(f"\nLow-energy weighting of Auto Detect changed for this run: a maximum under "
              f"{AUTO_XRAY_ENERGY:.0f} keV counts {low_energy_weight:.2f} of a peak "
              f"(usual value 0.35). The candidate scores of this run are therefore not "
              "comparable with the scores of a normal run.")
    # V0.24 Augen-Layer (Nutzer-Regel 13.12.) - 15.12. VOR den Report gezogen:
    # Auto Detect 4, die CSV und die Plot-Seiten lesen dieselbe (ggf. promote)
    # Verdikt, das Log und Tabelle nicht mehr auseinanderlaufen.
    # (Test 13.12.: App zeigte fuer Lu176_10h Uran; der Augen-Layer nennt Lu176.)
    try:
        auto_eye_block(energies, ys, smooth_window, min_half_life,
                       verdict_header=True, data=data)
    except Exception:
        pass
    # 15.12. Fingerprint-Regel (Nutzer 15.12.): der Augen-Layer ordnet mit
    # Achsen-Drift-Toleranz zu (Fall Lu176_10h 13.12.: klassisch Th234 auf
    # gedraeckter Achse, Augen-Layer: Lu176 3/4 bei Gain 0.957). Steht das
    # Augen-Verdikt fest, wird es als Top-Verdikt in die Conclusion gehoben
    # (data["eye_promoted"]) - Auto Detect 4, CSV und Plot-Seite zeigen es dann.
    # Guard (Co60-/U238_weak-Fall): der Augen-Layer kann auch auf Naehe-Treffer
    # matchen (Th232 bei gain 1.000, off 0.0 - keine Drift-Hypothese, nur
    # zufaellige Positionsnähe). Promot nur bei EINE ACHSEN-DRIFT-HYPOTHESE
    # (gain ausserhalb 1.0 +/- 0.02 - der Fall Lu176_10h: gain 0.957),
    # >= 70 % der Linien getroffen, <= 15 keV mittlere Abweichung, und das
    # klassische Top gehoert zu einer ANDEREN Zuordnung.
    _eye = data.get("auto_eye_verdict")
    if _eye and offers:
        _elabel, _enm, _ent, _egain, _edev, _emabs = _eye
        _top = str(offers[0].get("label") or "")
        if (_enm >= 3 and _ent >= 4 and float(_enm) / float(_ent) >= 0.7
                and abs(float(_egain) - 1.0) >= 0.02
                and float(_emabs) <= 15.0 and abs(float(_edev)) <= 30.0
                and str(_elabel).strip().lower() not in _top.strip().lower()):
            data["eye_promoted"] = {"label": str(_elabel), "matched": int(_enm),
                                    "total": int(_ent)}
    auto_detect_console_report(data, smooth_window)
    matched = list(plan.get("matched") or [])
    leftover = list(plan.get("leftover") or [])
    chain_txt = (list(plan.get("chain_summary") or [{}])[0].get("label")
                 if plan.get("chain_found") else AUTO_NO_CHAIN_TEXT)
    print(f"AUTODETECT\t{len(peaks)}\t{smooth_window}\t{sigma:.2f}\t"
          f"{len(matched)}\t{len(leftover)}\t{chain_txt}")
    if data.get("eye_promoted"):
        _elabel, _enm, _ent, _egain, _edev, _emabs = _eye
        print("AUTOVAR\tE\t" + f"{min(100, 20 * int(_enm)):.0f}" + "\t"
              + str(_elabel) + "\t-\t-\t"
              + "(Eye layer: " + f"{_enm}/{_ent} lines, "
                + f"Gain {_egain:.3f}, deviation {_edev:+.1f} keV, "
                + "drift-tolerant chain assignment)")
    for off in offers:
        print("AUTOVAR\t" + str(off["letter"]) + "\t" + f"{float(off['score']):.0f}" + "\t"
              + str(off["label"]) + "\t"
              + (";".join(f"{ck}:{chain_variant_short(cv)}" for ck, cv in off["chains"]) or "-") + "\t"
              + (";".join(f"{nk}:{role}" for nk, role in off["nuclides"]) or "-") + "\t"
              + str(off["detail"]))
    if not offers:
        print(f"Nothing to offer: no chain match and no single nuclide above "
              f"{min_score:.0f} points - Auto Detect lists the peak inventory only.")
    return data


AUTO_PAGE_WIDTH_PT = 800.0


# --- Auto Detect report pages: table layout --------------------------------
# V0.14: the Auto Detect pages are real tables. Every column keeps its own x
# position, so a bold row can no longer shift the columns of the rows under it
# (that is what the old monospace pages did as soon as one line was printed in
# bold). The font is bigger, a framed row marks what Auto Detect holds most
# probable, and the four sections always come in the same order.
AUTO_PAGE_MARGIN = 0.034        # left and right margin, fraction of the page width
AUTO_TITLE_FONT = 12.5
AUTO_LEGEND_FONT = 8.2
AUTO_HEAD_FONT = 9.2
AUTO_TABLE_FONT = 9.0
AUTO_NOTE_FONT = 8.0
AUTO_ROW_PITCH = 16.5          # distance between table rows, points (9 pt text)
AUTO_ROW_GAP_PT = 4.5          # space left between two neighbouring frames
AUTO_FRAME_PAD_PT = 7.0        # how far a frame reaches past the table width
# The page mark of the app sits at the top left of every page (9.5 % of the page
# height, PDF_LOGO_FRACTION in the window). It stays exactly there, so the report
# starts below that band: title, legend, header and rows all sit clear of it.
AUTO_LOGO_CLEAR_X = 0.104      # width of the page mark, fraction of the page width
AUTO_LOGO_CLEAR_Y = 0.118      # height of the page mark, fraction of the page height
AUTO_TITLE_DROP = 0.030        # title baseline, measured from the top of the page
AUTO_TITLE_GAP = 0.016         # space below the title
AUTO_LEGEND_GAP = 0.026        # space below the legend line
AUTO_HEAD_GAP = 0.014          # header text to its rule
AUTO_RULE_GAP = 0.010          # rule to the first row
AUTO_BOTTOM_FRAC = 0.045       # last line that may still carry text
AUTO_FRAME_MIN_SNR = 9.0       # every signal above this SNR is framed in the inventory
AUTO_BOX_LINE = 1.5            # line width of a framed row
AUTO_BOX_LINE_HINT = 0.9       # the soft frame of a row that is only a hint
AUTO_BOX_DASH = (0, (4, 3))    # framed row that is only a hint (below the score line)
# light-mode colours; plot_color() mirrors them for the dark output
AUTO_BOX_COLORS: Dict[str, str] = {
    "best": "#b3541e",     # the most probable candidate at this peak
    "top": "#1d6b3a",      # the top candidates of the score ranking
    "lead": "#8a6100",     # ranks 2..3 of the ranking
    "chain": "#1f5f9e",    # a signal that a decay chain owns - one colour per group
    "hint": "#8f8f8f",     # below the score line, or only with an axis note
}
AUTO_BOX_FILLS: Dict[str, str] = {
    "best": "#f7e3d0", "top": "#dcecdf", "lead": "#f2ead2", "chain": "#dbe7f3", "hint": "none",
}
AUTO_BAND_COLOR = "#f4f4f4"    # faint band on every second row
# dark counterparts: a light band or a light fill on a black page would look
# like a stripe of paper stuck into the report, so the report has its own dark
# palette instead of letting plot_color() guess (it only knows the plot colours)
AUTO_BOX_COLORS_DARK: Dict[str, str] = {
    "best": "#ff9a5a", "top": "#7fd6a0", "lead": "#e8c56a", "chain": "#8fc2ff", "hint": "#b4b4b4",
}
AUTO_BOX_FILLS_DARK: Dict[str, str] = {
    "best": "#3a2113", "top": "#16281d", "lead": "#2b2413", "chain": "#14283c", "hint": "none",
}
AUTO_BAND_COLOR_DARK = "#171717"
AUTO_PAGE_FG_DARK = "#f2f2f2"
AUTO_PAGE_FAINT_DARK = "#b8b8b8"
AUTO_PAGE_RULE_DARK = "#7c7c7c"
AUTO_CELL_PAD_PT = 9.0          # breathing room between two columns, points


def _auto_page_colors() -> Dict[str, object]:
    """Colours of the report pages in the current output mood (light or dark)."""
    if PLOT_MODE == "dark":
        return {
            "fg": AUTO_PAGE_FG_DARK, "head": AUTO_PAGE_FG_DARK,
            "faint": AUTO_PAGE_FAINT_DARK, "rule": AUTO_PAGE_RULE_DARK,
            "band": AUTO_BAND_COLOR_DARK,
            "boxes": dict(AUTO_BOX_COLORS_DARK), "fills": dict(AUTO_BOX_FILLS_DARK),
        }
    return {
        "fg": plot_color("#111111"),
        "head": plot_color("#111111"),
        "faint": plot_color("#555555"),
        "rule": plot_color("#8a8a8a"),
        "band": plot_color(AUTO_BAND_COLOR),
        "boxes": {k: plot_color(v) for k, v in AUTO_BOX_COLORS.items()},
        "fills": {k: plot_color(v) for k, v in AUTO_BOX_FILLS.items()},
    }


def _auto_column_x(columns: List[Dict[str, object]]) -> List[Tuple[float, float, Dict[str, object]]]:
    """Left and right edge of every column, in page fractions.

    A right-aligned column is drawn at its RIGHT edge - drawing it at its left
    edge with ha='right' is what made the headings of two columns run into each
    other ('centroid keV' over 'peak')."""
    usable = 1.0 - 2.0 * AUTO_PAGE_MARGIN
    total = sum(float(c["w"]) for c in columns) or 1.0
    out: List[Tuple[float, float, Dict[str, object]]] = []
    x = AUTO_PAGE_MARGIN
    for col in columns:
        width = usable * (float(col["w"]) / total)
        out.append((x, x + width, col))
        x += width
    return out


def _auto_cell_text(text: object, col: Dict[str, object], fontsize: float) -> str:
    """Cell text, shortened to what fits its column (never into the neighbour)."""
    raw = str(text if text is not None else "")
    if not raw:
        return ""
    width_pt = (1.0 - 2.0 * AUTO_PAGE_MARGIN) * float(col["w"]) * AUTO_PAGE_WIDTH_PT
    room = max(4, int((width_pt - AUTO_CELL_PAD_PT) / (0.62 * fontsize)))
    if len(raw) <= room:
        return raw
    return raw[:max(1, room - 1)].rstrip() + "\u2026"


def _auto_table_pages(
    pdf_pages: object,
    title: str,
    columns: List[Dict[str, object]],
    rows: List[Dict[str, object]],
    notes: List[str],
    width: int,
    height: int,
    dpi: int,
    legend: str = "",
) -> int:
    """Write one section of the Auto Detect report as fixed-layout table pages.

    Every column has its own x position; a row is bold, framed or banded without
    moving anything else. Long sections continue on the next page with the same
    header, and the notes (and the score explanation) sit on the last page."""
    if pdf_pages is None or not HAS_MATPLOTLIB:
        return 0
    from matplotlib.patches import FancyBboxPatch

    global AUTO_PAGE_WIDTH_PT
    fig_w_in = width / 100.0
    fig_h_in = height / 100.0
    AUTO_PAGE_WIDTH_PT = fig_w_in * 72.0 * (1.0 - 2.0 * AUTO_PAGE_MARGIN)
    page_h_pt = fig_h_in * 72.0
    colors = _auto_page_colors()
    cols = _auto_column_x(columns)
    page_w_pt = fig_w_in * 72.0
    row_step = AUTO_ROW_PITCH / page_h_pt          # one row, top to top
    frame_h = (AUTO_ROW_PITCH - AUTO_ROW_GAP_PT) / page_h_pt   # the frame itself
    band_h = (AUTO_ROW_PITCH - 1.0) / page_h_pt                # the faint band
    pad_x = AUTO_FRAME_PAD_PT / page_w_pt
    bottom = AUTO_BOTTOM_FRAC
    # where the first row starts - computed from the same values the page is drawn
    # with, so the page never fills up into the title or into the page mark
    # the header line of the table may not reach into the band of the page mark,
    # so it gets its own lowest possible position and the rows follow from there
    legend_lines: List[str] = []
    if legend:
        legend_room = max(40, int(((1.0 - AUTO_PAGE_MARGIN) - AUTO_LOGO_CLEAR_X) * page_w_pt
                                  / (0.58 * AUTO_LEGEND_FONT)))
        legend_lines = textwrap.wrap(str(legend), legend_room) or [""]
    head_line = (1.0 - AUTO_TITLE_DROP - AUTO_TITLE_GAP
                 - (AUTO_LEGEND_GAP * len(legend_lines) if legend_lines else 0.0))
    head_line = min(head_line, 1.0 - AUTO_LOGO_CLEAR_Y - 0.006)
    rows_top = head_line - AUTO_HEAD_GAP - AUTO_RULE_GAP
    notes_lines: List[str] = []
    for note in notes:
        # 0.62 em per character at the note font size, so a wrapped note really
        # stops at the right margin instead of running into it
        notes_lines.extend(textwrap.wrap(str(note),
                                         max(40, int(AUTO_PAGE_WIDTH_PT / (0.62 * AUTO_NOTE_FONT))))
                            or [""])
    note_block = (len(notes_lines) + 1) * (AUTO_NOTE_FONT * 1.25) / page_h_pt
    per_page = max(6, int((rows_top - bottom - (note_block if notes_lines else 0.0)) / row_step))
    chunks = [rows[i:i + per_page] for i in range(0, max(1, len(rows)), per_page)] or [[]]
    pages = len(chunks)
    written = 0
    for index, chunk in enumerate(chunks, start=1):
        fig = plt.figure(figsize=(fig_w_in, fig_h_in))
        ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 1.0)
        ax.set_axis_off()
        # the section title as an axis title: the window reads the name of a
        # page from the figure's title (page_label), and a title drawn with
        # ax.text would leave the page list of the app without a name
        # The page mark stays exactly where the app puts it - top left. Title and
        # legend of a report page begin to the right of it, on the same line, so the
        # mark covers nothing and the table still gets the whole page height.
        title_y = 1.0 - AUTO_TITLE_DROP
        head_x = AUTO_LOGO_CLEAR_X
        room = int(((1.0 - AUTO_PAGE_MARGIN) - head_x) * page_w_pt / (0.68 * AUTO_TITLE_FONT))
        shown_title = title if len(title) <= room else title[:max(8, room - 1)] + "…"
        ax.set_title(shown_title, loc="left", x=head_x, y=title_y, pad=0.0,
                     fontsize=AUTO_TITLE_FONT, fontweight="bold", color=colors["fg"])
        page_note = f"page {index} of {pages}" if pages > 1 else ""
        if page_note:
            ax.text(1.0 - AUTO_PAGE_MARGIN, title_y, page_note, fontsize=AUTO_HEAD_FONT,
                    va="top", ha="right", color=colors["faint"])
        y = title_y - AUTO_TITLE_GAP
        for line_text in legend_lines:
            ax.text(head_x, y, line_text, fontsize=AUTO_LEGEND_FONT, va="top",
                    ha="left", color=colors["faint"])
            y -= AUTO_LEGEND_GAP
        y = head_line
        # header: its own line, then the rule, then the rows
        for left, right, col in cols:
            right_aligned = col.get("align") == "r"
            ax.text((right - 0.005) if right_aligned else (left + 0.004), y, str(col["head"]),
                    fontsize=AUTO_HEAD_FONT, fontweight="bold", va="center",
                    ha=("right" if right_aligned else "left"), color=colors["head"])
        y_head = y - AUTO_HEAD_GAP
        ax.plot([AUTO_PAGE_MARGIN, 1.0 - AUTO_PAGE_MARGIN], [y_head, y_head],
                color=colors["rule"], linewidth=1.0)
        y = y_head - AUTO_RULE_GAP
        # A row is the strip from its centre line up to half a pitch and down to
        # half a pitch: text, band and frame all share that centre, so a frame can
        # never reach into the row above or below.
        for number, row in enumerate(chunk):
            yc = y - row_step / 2.0
            box = str(row.get("box") or "")
            if box in colors["boxes"]:
                ax.add_patch(FancyBboxPatch(
                    (AUTO_PAGE_MARGIN - pad_x, yc - frame_h / 2.0),
                    (1.0 - 2.0 * AUTO_PAGE_MARGIN) + 2.0 * pad_x, frame_h,
                    boxstyle="round,pad=0,rounding_size=0.004",
                    linewidth=(AUTO_BOX_LINE_HINT if box == "hint" else AUTO_BOX_LINE),
                    linestyle=(AUTO_BOX_DASH if box == "hint" else "-"),
                    edgecolor=colors["boxes"][box],
                    facecolor=(colors["fills"][box] if colors["fills"][box] != "none"
                              else "none"), zorder=1))
            elif number % 2 == 1:
                ax.add_patch(Rectangle((AUTO_PAGE_MARGIN - pad_x, yc - band_h / 2.0),
                                           (1.0 - 2.0 * AUTO_PAGE_MARGIN) + 2.0 * pad_x, band_h,
                                           linewidth=0.0, facecolor=colors["band"], zorder=0))
            weight = "bold" if row.get("bold") else "normal"
            cells = list(row.get("cells") or [])
            for position, (left, right, col) in enumerate(cols):
                cell = _auto_cell_text(cells[position] if position < len(cells) else "",
                                       col, AUTO_TABLE_FONT)
                right_aligned = col.get("align") == "r"
                ax.text((right - 0.005) if right_aligned else (left + 0.004), yc, cell,
                        fontsize=AUTO_TABLE_FONT, va="center",
                        ha=("right" if right_aligned else "left"),
                        fontweight=weight, color=colors["fg"], zorder=2)
            y -= row_step
        if notes_lines and index == pages:
            y_note = max(AUTO_BOTTOM_FRAC, y - 0.012)
            ax.plot([AUTO_PAGE_MARGIN, 1.0 - AUTO_PAGE_MARGIN],
                    [y_note + 0.010, y_note + 0.010], color=colors["rule"], linewidth=0.8)
            for note in notes_lines:
                ax.text(AUTO_PAGE_MARGIN, y_note, note, fontsize=AUTO_NOTE_FONT, va="top",
                        ha="left", color=colors["faint"])
                y_note -= (AUTO_NOTE_FONT * 1.25) / page_h_pt
                if y_note < AUTO_BOTTOM_FRAC - 0.02:
                    break
        # no dpi argument: the page size in points comes from the figure size, and
        # the app renders every page at its own print resolution. Its PdfPages
        # wrapper takes savefig(fig), like everywhere else in this program.
        pdf_pages.savefig(fig)
        plt.close(fig)
        written += 1
    return written


def _auto_table_lines(
    headers: List[str], rows: List[List[str]], aligns: Optional[List[str]] = None
) -> List[str]:
    """Fixed-width monospace table (the report pages are text pages)."""
    n = len(headers)
    widths = [len(str(h)) for h in headers]
    for r in rows:
        for i in range(min(n, len(r))):
            widths[i] = max(widths[i], len(str(r[i])))

    def line(vals: List[str]) -> str:
        cells: List[str] = []
        for i in range(n):
            text = str(vals[i]) if i < len(vals) else ""
            if aligns and i < len(aligns) and aligns[i] == "r":
                cells.append(text.rjust(widths[i]))
            else:
                cells.append(text.ljust(widths[i]))
        return "  ".join(cells).rstrip()

    out = [line(headers), "  ".join("-" * w for w in widths)]
    out.extend(line(r) for r in rows)
    return out


def _auto_text_pages(
    pdf_pages: object,
    blocks: List[Tuple[str, List[str]]],
    width: int,
    height: int,
    dpi: int,
) -> int:
    """Write text blocks as PDF pages (monospace, wrapped, continued pages)."""
    if pdf_pages is None or not HAS_MATPLOTLIB or not blocks:
        return 0
    font = 6.4
    head_font = 7.4
    fig_w_in = width / 100.0
    fig_h_in = height / 100.0
    fig_w_pt = fig_w_in * 72.0
    fig_h_pt = fig_h_in * 72.0
    line_pt = font * 1.2 * 1.30
    chars = max(60, int((fig_w_pt * 0.975) / (0.6 * font)))
    top_pt = 0.905 * fig_h_pt
    bottom_pt = 0.045 * fig_h_pt
    per_page = max(8, int((top_pt - bottom_pt) / line_pt))
    n_pages = 0
    for title, lines in blocks:
        wrapped: List[str] = []
        for ln in lines:
            text = str(ln)
            if not text.strip():
                if wrapped and wrapped[-1].strip():
                    wrapped.append("")
                continue
            if len(text) <= chars:
                wrapped.append(text)
            else:
                pad = len(text) - len(text.lstrip())
                for piece in textwrap.wrap(text, width=chars):
                    wrapped.append((" " * pad) + piece if pad else piece)
        while wrapped and not wrapped[-1].strip():
            wrapped.pop()
        if not wrapped:
            continue
        pages = [wrapped[i:i + per_page] for i in range(0, len(wrapped), per_page)]
        for pi, chunk in enumerate(pages, start=1):
            fig, ax = plt.subplots(figsize=(fig_w_in, fig_h_in), dpi=dpi)
            ax.set_axis_off()
            ax.set_title(
                title + (f"   (page {pi}/{len(pages)})" if len(pages) > 1 else ""),
                fontsize=9.5, family="monospace", loc="left", pad=10,
                color=plot_color("#111111"), fontweight="bold")
            y = top_pt / fig_h_pt
            for ln in chunk:
                if not ln:
                    y -= line_pt * 0.55 / fig_h_pt
                    continue
                strong = bool(re.match(r"^\s*(>>|\* |signal |Auto Detect|Chain|Nuclide)", ln))
                ax.text(0.012, y, ln,
                        fontsize=head_font if strong else font,
                        family="monospace", va="top", linespacing=1.30,
                        fontweight="bold" if strong else "normal",
                        color=plot_color("#111111"))
                y -= line_pt / fig_h_pt
            if pi < len(pages):
                ax.text(0.012, 0.028, f"... continued on page {pi + 1} of {len(pages)}",
                        fontsize=7.0, family="monospace", va="top",
                        color=plot_color("#555555"))
            pdf_pages.savefig(fig)
            plt.close(fig)
            n_pages += 1
    return n_pages


def _auto_half_life_cell(key: object) -> str:
    """Half-life of a candidate as a short table cell ('30 y', '27 d', '1.3e9 y')."""
    days = auto_detect_half_life_days(str(key or ""))
    if days is None:
        text = str(auto_detect_half_life_text(str(key or "")) or "").replace(",", ".").strip()
        return text if text else "?"
    if days < 1.0 / 60.0:
        return f"{days * 86400.0:.0f} s"
    if days < 1.0:
        return f"{days * 24.0:.1f} h"
    if days < 365.25:
        return f"{days:.0f} d" if days >= 10.0 else f"{days:.1f} d"
    years = days / 365.25
    if years < 100.0:
        return f"{years:.1f} y"
    if years < 10000.0:
        return f"{years:.0f} y"
    mant, exp = f"{years:.1e}".split("e")
    return f"{mant}e{int(exp)} y"


def save_auto_detect_pages(
    pdf_pages: Optional[object],
    data: Dict[str, object],
    width: int = 1200,
    height: int = 650,
    dpi: int = 160,
) -> int:
    """The Auto Detect report pages - always the same sections, in this order:

    page  1   the peak inventory (NA1, NA2, ... in energy order)
    page  2   cross-check with the decay chains, peak by peak, plus the chain summary
    page  3   the peaks a chain did not explain, against the single nuclides
    page  3b  the signals that belong to one pattern, with their adjustment (V0.15)
    page  4a  the decay chain that was found, with every signal it claims
    page  4b  the signals no chain explains, best isotope first

    A section that has nothing to say still gets its page - the report never
    changes its shape between two runs, and a reader never has to search for a
    table that is 'sometimes there'. Solid signals are printed in bold, the most
    probable candidate at a peak and the top of the score ranking are framed in
    colour, a blue frame marks every signal that a decay chain owns (same colour for
    every signal of one chain), in the peak inventory a frame marks every signal whose
    integrated SNR is above the framing threshold, and a dashed frame in the ranking
    means 'this candidate only fits with an axis note'. Rows below the score line are
    named without a frame."""
    if pdf_pages is None or not HAS_MATPLOTLIB:
        return 0
    peaks = list(data.get("peaks") or [])
    plan = data.get("plan") or {}
    rows = list(plan.get("rows") or [])
    peak_info = auto_detect_candidate_peaks(rows)
    smooth = int(data.get("smooth") or AUTO_DETECT_SMOOTH)
    min_score = float(data.get("min_score") or AUTO_SHOW_MIN_SCORE)
    established_chains = auto_detect_established_chains(plan)
    chain_claims = auto_detect_claims(plan, min_score)
    pattern_groups = sorted((dict(plan.get("pattern_groups") or {})).values(),
                            key=lambda g: (-float(g["group_score"]), str(g["label"])))
    set_aside = auto_detect_set_aside(rows, chain_claims, min_score)
    line_txt = f"{min_score:.0f}"
    evidence = auto_detect_evidence_peaks(peaks)
    big_ids = {int(p["idx"]) for p in sorted(
        (p for p in peaks if not bool(p.get("weak"))
         and float(p.get("x_centroid") or 0.0) >= AUTO_XRAY_ENERGY),
        key=lambda p: -auto_detect_peak_weight(p))[:max(1, int(AUTO_DOMINANT_PEAKS))]}
    written = 0

    # --- section 1: the peak inventory -------------------------------------
    cols1 = [{"head": "peak", "w": 0.08}, {"head": "signal", "w": 0.09},
             {"head": "max keV", "w": 0.10, "align": "r"},
             {"head": "centroid keV", "w": 0.12, "align": "r"},
             {"head": "net counts", "w": 0.11, "align": "r"},
             {"head": "FWHM keV", "w": 0.11, "align": "r"},
             {"head": "SNR", "w": 0.09, "align": "r"}, {"head": "what this peak is", "w": 0.31}]
    body1: List[Dict[str, object]] = []
    unassigned1: List[str] = []
    for row in rows:
        p = row["peak"]
        # 15.12. (Nutzer-Regel): die Tabelle zeigt wie CSV/Konsole nur
        # zugeordnete Signale. Nicht zugeordnete Maxima (Shield-Linien,
        # Unbekanntes, Rausch) stehen in der Notiz - als Signale gefuehrt
        # werden sie nicht mehr (K40-Fall 15.12.: Nutzer zaehlt 3 Signale,
        # die Tabelle zeigte 10).
        if not (row.get("chains") or row.get("nuclides")
                or row.get("chains_near") or row.get("patterns")
                or p.get("guided")):
            unassigned1.append(f"{float(p['x_centroid']):.0f}")
            continue
        solid = not bool(row["weak"])
        idx = int(p["idx"])
        notes: List[str] = []
        if not solid:
            notes.append(f"weak maximum (SNR under {AUTO_STRONG_PEAK_SNR:.0f})")
        if idx in big_ids:
            notes.append("one of the three biggest peaks")
        if float(p.get("from_complex") or 0.0):
            notes.append("resolved out of the complex around "
                         f"{float(p['from_complex']):.1f} keV")
        elif abs(float(p["x_centroid"]) - AUTO_ANNIHILATION_KEV) <= AUTO_ANNIHILATION_TOL:
            notes.append("511 keV annihilation radiation (pair production)")
        elif idx in evidence:
            notes.append("solid peak, counts as evidence")
        body1.append({
            "cells": [str(row["na_id"]), "solid" if solid else "weak",
                      f"{float(p['x']):.1f}", f"{float(p['x_centroid']):.1f}",
                      f"{float(p['height']):.1f}", f"{float(p['fwhm']):.1f}",
                      f"{float(p['snr']):.1f}", "; ".join(notes)],
            "bold": solid,
            "box": "top" if float(p.get("snr") or 0.0) > AUTO_FRAME_MIN_SNR else None,
        })
    notes1: List[str] = [
        "Bold row = solid signal (integrated SNR at or above "
        f"{AUTO_STRONG_PEAK_SNR:.1f}); a weak maximum can never score above "
        f"{AUTO_WEAK_SCORE_CAP:.0f} points and its candidates are printed in normal weight.",
        f"Framed rows are all signals of this inventory: every maximum whose integrated SNR "
        f"is above {AUTO_FRAME_MIN_SNR:.1f}. Two weighting rules are applied to every peak, "
        f"without any claim about what a peak is: a maximum under {AUTO_XRAY_ENERGY:.0f} keV "
        f"counts {AUTO_XRAY_WEIGHT:.2f} of a peak, a maximum at 511 keV counts "
        f"{AUTO_ANNIHILATION_WEIGHT:.2f} of a peak. --auto-low-energy-weight 0.35 turns the "
        "first rule on (it is off by default)."]
    if unassigned1:
        # 15.12. (Nutzer-Regel): nicht zugeordnete Maxima sind keine Signale.
        notes1.append(f"Unassigned ({len(unassigned1)} maxima without a "
                      f"candidate match - shield lines, unknown, or noise - "
                      f"not signals): {', '.join(unassigned1)} keV")
    written += _auto_table_pages(
        pdf_pages,
        "Auto Detect 1 - peak inventory",
        cols1, body1,
        notes1,
        width, height, dpi,
        legend=(f"{len(peaks)} local maxima of the net counts, smoothed with {smooth} bins, "
                f"noise sigma {float(data.get('sigma') or 0.0):.1f} counts - listed are the "
                f"{len(body1)} assigned signals in energy order; the NA numbers are the marks "
                "in the spectrum plots and in auto_detect.csv"))

    def candidate_rows(
        hits: List[Dict[str, object]], below: List[Dict[str, object]],
        near: List[Dict[str, object]], extras: List[Dict[str, object]],
        solid: bool, base: List[str], kind: str, min_score: float,
    ) -> List[Dict[str, object]]:
        out: List[Dict[str, object]] = []
        # V0.16f: on the chain page every signal that a chain owns is framed in the
        # same colour, so the signals of one chain are recognisable at a glance -
        # whether the chain reached the peak above the line, with an established
        # chain, or with its best candidate below the line.
        na_here = str(base[0]) if base else ""
        own_label = str(assigned_labels.get(na_here) or "")
        grouped = bool(kind == "chain" and bool(own_label))

        def own(h: Dict[str, object]) -> bool:
            return grouped and str(h.get("candidate") or "") == own_label
        def cells(h: Dict[str, object], status: str = "") -> List[str]:
            name = str(h["candidate"])
            if str(h.get("mark") or "") == "best":
                name = ">> " + name
            member = str(h["chain_member"]) if h.get("chain_member") else ""
            marks: List[str] = []
            if h.get("in_blob"):
                marks.append("in a multiplet")
            if member:
                marks.append(f"member of the {member}")
            if float(h.get("axis_note_kev") or 0.0):
                marks.append(f"axis note {float(h['axis_note_kev']):+.1f} keV")
            group_note = auto_detect_group_note(h)
            if group_note:
                marks.append(group_note)
            if status:
                marks.insert(0, status)
            # the half-life column exists only where a single nuclide is named -
            # a chain variant has no half-life of its own, and an empty cell there
            # used to push the last column of the row past the last column of the
            # table (the status text was simply never drawn)
            row_cells: List[str] = [name]
            if kind == "nuclide":
                row_cells.append(_auto_half_life_cell(h.get("key")))
            else:
                row_cells.append(auto_detect_hit_member(h))
            row_cells.extend([f"{float(h['score']):.1f}", f"{float(h['line_energy']):.1f}",
                              f"{float(h['delta']):+.1f}", f"{float(h['strength']):.3f}",
                              ", ".join(marks)])
            return row_cells
        shown: set = set()

        def tag(h: Dict[str, object]) -> Tuple[str, str]:
            return (str(h.get("kind") or ""), str(h.get("key") or ""))

        for h in hits:
            best = str(h.get("mark") or "") == "best" and solid
            # a row below the score line says so in its own column - a 66-point
            # candidate must not look like a match
            status = "" if float(h["score"]) >= min_score else f"below {line_txt}"
            out.append({"cells": base + cells(h, status), "bold": solid,
                        "box": ("chain" if own(h) else ("best" if best else None))})
            shown.add(tag(h))
        # below the score line, but named: only where a solid peak is involved -
        # a candidate on a weak ripple of the continuum would only fill the page
        def close_enough(h: Dict[str, object]) -> bool:
            # named below the score line only when the peak really sits near the
            # line (allowing for the distance an axis note stands for) - the
            # nearest line of a candidate 46 keV away is not information, it is noise
            window = float(h.get("window") or 0.0)
            note = abs(float(h.get("axis_note_kev") or 0.0))
            return abs(float(h.get("delta") or 0.0)) <= window + note

        if solid:
            named = 0
            for h in sorted(below, key=lambda x: -float(x["score"])):
                if tag(h) in shown or not close_enough(h):
                    continue
                out.append({"cells": base + cells(h, f"best, below {line_txt}"),
                            "bold": False, "box": ("chain" if own(h) else None)})
                shown.add(tag(h))
                named += 1
            if not named and below:
                # a peak is never left empty: its best candidate is named with the
                # distance, even when that distance is too large to be a match
                h = max(below, key=lambda x: float(x["score"]))
                out.append({"cells": base + cells(h, f"nearest, below {line_txt}"),
                            "bold": False, "box": ("chain" if own(h) else None)})
                shown.add(tag(h))
        for h in near:
            if tag(h) in shown:
                continue
            out.append({"cells": base + cells(h, "established chain"),
                        "bold": False, "box": ("chain" if own(h) else None)})
            shown.add(tag(h))
        for h in extras:
            if tag(h) in shown:
                continue
            out.append({"cells": base + cells(h, "pattern of it"),
                        "bold": False, "box": None})
            shown.add(tag(h))
        return out

    # --- section 2: the decay chain cross-check ----------------------------
    cols2 = [{"head": "peak", "w": 0.08}, {"head": "centroid keV", "w": 0.11, "align": "r"},
             {"head": "net counts", "w": 0.10, "align": "r"}, {"head": "SNR", "w": 0.08, "align": "r"},
             {"head": "decay chain (candidate)", "w": 0.19}, {"head": "line of", "w": 0.09},
             {"head": "score", "w": 0.07, "align": "r"},
             {"head": "line keV", "w": 0.09, "align": "r"},
             {"head": "delta", "w": 0.07, "align": "r"},
             {"head": "strength", "w": 0.07, "align": "r"},
             {"head": "what this row is", "w": 0.14}]
    body2: List[Dict[str, object]] = []
    assigned_labels = {str(k): str(v) for k, v in dict(plan.get("chain_assigned") or {}).items()}
    assigned_nas = set(assigned_labels)
    pdf_groups = {str(k): list(v) for k, v in dict(plan.get("chain_groups") or {}).items()}
    for row in rows:
        p = row["peak"]
        solid = not bool(row["weak"])
        na_txt = str(row["na_id"])
        base = [na_txt, f"{float(p['x_centroid']):.1f}",
                f"{float(p['height']):.1f}", f"{float(p['snr']):.1f}"]
        hits = list(row.get("chains") or [])
        near = list(row.get("chains_near") or [])
        below = list(row.get("chains_below") or [])
        if not hits and not near and not below:
            body2.append({"cells": base + [AUTO_NO_CHAIN_TEXT, "", "-", "-", "-", "-", ""],
                          "bold": solid, "box": None})
            continue
        body2.extend(candidate_rows(hits, below, near, [], solid, base, "chain", min_score))
    notes2: List[str] = [
        "Signals that a decay chain owns are grouped here and framed in blue - the signals of "
        "one chain all carry the same frame, so they are recognisable at a glance. They stay "
        "with their chain and are not analysed as single nuclides in section 3, 3b or 4b.",
        f"Listed are peak scores above {line_txt}. A blue frame marks a signal that belongs to "
        "a chain; an orange frame marks the most probable chain candidate at a peak that no "
        "chain owns yet. A row below the score line is named in normal weight, marked "
        "'best, below 70' - no frame, so the framed rows stay the ones that matter.",
        "An 'axis note' is a common distance of a candidate's strong lines - it is shown, "
        "never applied: Auto Detect runs no calibration and shifts no axis."]
    if pdf_groups:
        notes2.append("The signals of each chain, together (the same signals that carry the "
                      "blue frame):")
        for label, sigs in sorted(pdf_groups.items(), key=lambda kv: (-len(kv[1]), str(kv[0]))):
            txt = ", ".join(f"{str(s['na'])} {float(s['energy']):.1f}" for s in sigs[:16])
            notes2.append(f"  {label}: {len(sigs)} signal(s) - {txt}"
                          + (" ..." if len(sigs) > 16 else ""))
    summary = list(plan.get("chain_summary") or [])
    est_pdf_tags = {(str(a), str(b)) for a, b in
                    [tuple(x) for x in list(plan.get("established") or [])]}
    est_pdf_labels = {str(x) for x in auto_detect_established_chains(plan)}
    if summary:
        notes2.append("Chain cross-check of the whole inventory:")
        for item in summary:
            notes2.append(
                f"  {str(item['label'])}: candidate score {float(item['candidate_score']):.0f}, "
                f"{int(item['strong_matched'])}/{int(item['strong_total'])} strong lines on peaks, "
                f"{int(item['claimed_count'])}/{int(item['peaks_total'])} peaks reached, mean "
                f"distance {float(item['mean_dist']):.1f} keV, above the line: "
                + (", ".join(str(x) for x in list(item["peaks"])[:8]) or "none")
                + ("" if (len(list(item["peaks"])) >= AUTO_ESTABLISH_PEAKS
                         or (str(item["key"]), str(item["variant"])) in est_pdf_tags
                         or str(item["label"]) in est_pdf_labels) else
                   f"  - suggestion only: {AUTO_ESTABLISH_PEAKS} peaks above the line (or the "
                   f"pattern: {AUTO_ESTABLISH_PEAKS} strong lines matched on separate peaks with "
                   "the candidate score above the line) are needed before a chain claims a signal"))
        named_chains = {str(item["label"]) for item in summary}
    else:
        named_chains = set()
    quiet = auto_detect_quiet_chains(plan, peak_info, named_chains)
    if quiet:
        notes2.append("Decay chains that score well although no single peak passes the line "
                      "(their score comes from several peaks that are each below the line):")
        for eff, label, info in quiet[:4]:
            notes2.append(f"  {label}: candidate score {eff:.0f}, signals "
                          f"{auto_detect_peak_cells(info, 3)}")
    if summary:
        for item in summary:
            note = auto_detect_axis_hint_note(item)
            if note:
                notes2.append(f"  {str(item['label'])}: {note}")
    else:
        notes2.append(f"{AUTO_NO_CHAIN_TEXT}: no decay chain reaches a peak score above "
                      f"{line_txt}, so every peak of the inventory is analysed against the "
                      "single nuclides (section 3).")
    written += _auto_table_pages(
        pdf_pages,
        "Auto Detect 2 - cross-check with the decay chains",
        cols2, body2, notes2, width, height, dpi,
        legend=(f"every peak of the inventory against the line pattern of every chain variant, "
                f"peak score above {line_txt} is a chain match - a series is a fingerprint, so "
                "this cross-check always comes first"))

    # --- section 3: the single nuclides at the peaks ------------------------
    cols3 = [{"head": "peak", "w": 0.07}, {"head": "centroid keV", "w": 0.10, "align": "r"},
             {"head": "net counts", "w": 0.09, "align": "r"}, {"head": "SNR", "w": 0.07, "align": "r"},
             {"head": "single nuclide (candidate)", "w": 0.20}, {"head": "half-life", "w": 0.09},
             {"head": "score", "w": 0.07, "align": "r"},
             {"head": "line keV", "w": 0.08, "align": "r"},
             {"head": "delta", "w": 0.07, "align": "r"},
             {"head": "strength", "w": 0.07, "align": "r"},
             {"head": "what this row is", "w": 0.13}]
    leftover = list(plan.get("leftover") or [])
    body3: List[Dict[str, object]] = []
    collected: List[str] = []
    for row in leftover:
        p = row["peak"]
        solid = not bool(row["weak"])
        na = str(row["na_id"])
        claim = chain_claims.get(na)
        if claim:
            member = auto_detect_hit_member(claim)
            body3.append({"cells": [na, f"{float(p['x_centroid']):.1f}",
                                    f"{float(p['height']):.1f}", f"{float(p['snr']):.1f}",
                                    str(claim.get("candidate") or ""), "",
                                    f"{float(claim['score']):.1f}",
                                    f"{float(claim['line_energy']):.1f}",
                                    f"{float(claim['delta']):+.1f}",
                                    f"{float(claim['strength']):.3f}",
                                    f"signal of this chain ({member})" if member
                                    else "signal of this chain"],
                          "bold": solid, "box": None})
            collected.append(na)
            continue
        base = [str(row["na_id"]), f"{float(p['x_centroid']):.1f}",
                f"{float(p['height']):.1f}", f"{float(p['snr']):.1f}"]
        hits = list(row.get("nuclides") or [])
        extras = list(row.get("patterns") or [])
        below = list(row.get("nuclides_below") or [])
        if not hits and not extras and not below:
            body3.append({"cells": base + [auto_no_hit_text(min_score), "-", "-", "-", "-", "-", ""],
                          "bold": solid, "box": None})
            continue
        body3.extend(candidate_rows(hits, below, [], extras, solid, base, "nuclide", min_score))
    notes3: List[str] = []
    if summary:
        notes3.append("These peaks are not explained by a decay chain - they are analysed one "
                      "by one against the single nuclides the app knows.")
    else:
        notes3.append("No chain match found - every peak of the inventory is analysed against "
                      "the single nuclides.")
    notes3.append(f"Peak scores above {line_txt} are matches; the best candidate of every "
                  "peak is named anyway, marked as being below the line, so this table and the "
                  "score ranking can never disagree.")
    # V0.16f: section 3 analyses single nuclides only. It says that a chain has
    # already taken some signals, but it does not name a chain here and it names no
    # chain candidate here - the chains are sections 2 and 4a.
    notes3.append("No decay chain is analysed or named on this page. Signals that an "
                  "established chain already explains are not tested here at all; they "
                  "are listed with their chain in section 4a, together with the isotope "
                  "that would have been named on them.")
    skipped = list(data.get("skipped_half_life") or [])
    if skipped:
        names = ", ".join(f"{s['label']} ({_auto_half_life_cell(s.get('key'))})"
                          for s in skipped[:10])
        more = f" ... ({len(skipped)} in all)" if len(skipped) > 10 else ""
        notes3.append(f"Not listed as single nuclides: {names}{more} - half-life under "
                      f"{float(data.get('min_half_life_days') or 0.0):.0f} days, so not to be "
                      "expected in a sample that has been stored. Members of a decay chain are "
                      "exempt; --auto-all-half-lives lists them all.")
    written += _auto_table_pages(
        pdf_pages,
        "Auto Detect 3 - peaks without a chain match, against the single nuclides",
        cols3, body3, notes3, width, height, dpi,
        legend=(f"peak score above {line_txt} is a match; it answers: is this peak the line of "
                "this nuclide - distance, peak significance, line strength and the pattern of "
                "the candidate"))

    # --- section 3b: the signals that belong to one pattern (V0.15) ---------
    cols3b = [{"head": "", "w": 0.04}, {"head": "single nuclide (pattern)", "w": 0.18},
              {"head": "candidate score", "w": 0.09, "align": "r"},
              {"head": "signal", "w": 0.06}, {"head": "keV", "w": 0.06, "align": "r"},
              {"head": "line keV", "w": 0.07, "align": "r"}, {"head": "delta", "w": 0.06, "align": "r"},
              {"head": "strength", "w": 0.07, "align": "r"},
              {"head": "peak score", "w": 0.08, "align": "r"},
              {"head": "about this pattern", "w": 0.25}]
    body3b: List[Dict[str, object]] = []
    notes3b: List[str] = [
        f"A nuclide with more than one strong line in the measured axis is judged with its whole "
        f"pattern. A companion signal of the same nuclide is worth {AUTO_GROUP_BONUS:+.0f} points "
        f"(max {AUTO_GROUP_BONUS_CAP:+.0f}), a strong line of the pattern that carries no signal "
        f"costs {AUTO_GROUP_MISSING_PENALTY:.0f} points (max {AUTO_GROUP_MISSING_CAP:.0f}). The "
        f"score in this table is the peak score of section 3 with that adjustment, so the two "
        f"tables cannot disagree.",
        f"Only strong lines (relative amplitude at least {AUTO_STRONG_REL_AMP:.2f}) take part, a "
        f"signal a decay chain explains is never a companion, and a weak maximum stays under "
        f"{AUTO_WEAK_SCORE_CAP:.0f} points whatever its neighbours say. A framed group is a "
        "pattern whose strong lines are all carried by a signal of their own.",
    ]
    for g in pattern_groups[:AUTO_LEADERBOARD_ROWS]:
        adjust = float(g["adjust"])
        complete = int(g["found"]) >= 2 and not int(g["missing"])
        about = (f"pattern {int(g['found'])}/{int(g['expected'])} strong lines, {adjust:+.1f} points; "
                 f"{g['verdict']}")
        axis = (f" axis note {float(g['axis_note_kev']):+.1f} keV (shown only)"
                if float(g.get("axis_note_kev") or 0.0) else "")
        about += axis
        signals = list(g["signals"])[:AUTO_GROUP_MAX_SIGNALS]
        for j, s in enumerate(signals):
            shown = auto_detect_group_member_score(s, adjust)
            score_txt = (f"{float(s['score']):.1f} -> {shown:.1f}"
                         if abs(adjust) > 1e-9 else f"{shown:.1f}")
            body3b.append({
                "cells": [">>" if (complete and j == 0) else "",
                          str(g["label"]) if j == 0 else "",
                          f"{float(g['candidate_score']):.1f}" if j == 0 else "",
                          str(s["na"]), f"{float(s['energy']):.1f}", f"{float(s['line_kev']):.1f}",
                          f"{float(s['delta']):+.1f}", f"{float(s['strength']):.3f}", score_txt,
                          about if j == 0 else ""],
                "bold": not bool(s["weak"]), "box": "best" if (complete and j == 0) else None,
            })
        absent = auto_detect_group_absent_text(g)
        if absent:
            notes3b.append(f"  {g['label']}: no signal of its own - {absent}")
        if len(list(g["signals"])) > AUTO_GROUP_MAX_SIGNALS:
            notes3b.append(f"  {g['label']}: {len(list(g['signals']))} signals carry this pattern, "
                           f"the first {AUTO_GROUP_MAX_SIGNALS} are listed")
    if not body3b:
        notes3b.append("No candidate above the score line has a pattern of more than one strong "
                       "line to complete in this spectrum: every candidate that reached the line "
                       "here is a single line of its nuclide (Cs-137, K-40, Kr-85 and the like), "
                       "and a single line is judged by itself.")
    written += _auto_table_pages(
        pdf_pages,
        "Auto Detect 3b - signals that belong together (pattern of one nuclide)",
        cols3b, body3b, notes3b, width, height, dpi,
        legend=("one row per signal of a pattern: the peak score of section 3, then the same score "
                f"after the pattern ({AUTO_GROUP_BONUS:+.0f} per companion, "
                f"{AUTO_GROUP_MISSING_PENALTY:.0f} per strong line without a signal)"))

    # --- section 4: the verdict, one row per signal of the inventory -------
    concl = auto_detect_conclusion(data)
    cells = auto_detect_conclusion_cells(concl)
    na_next = dict(concl.get("na_next") or {})
    per_owner: Dict[str, int] = {}
    for cell in cells:
        per_owner[str(cell["owner"])] = per_owner.get(str(cell["owner"]), 0) + 1
    top_owner = max((float(cell["score"]) for cell in cells), default=0.0)
    # V0.19 (cosmetic): the two score columns are named by what they are - "overall
    # score" (the candidate over the whole inventory) and "signal score" (the peak
    # score at this signal). The column that names the signal (NA number) keeps its
    # plain "signal". The wider headings need a little more room, and the headers of
    # a table are drawn without shortening, so the room comes from the NA column:
    # it only ever holds a label like "NA12".
    # 11.12.2026 (Kosmetik, Nutzer-Screenshot): "signal quality" beruehrte
    # "line of" - die Zeile bekommt ihre Breite aus "about this row", dessen
    # langer Text ohnehin mit "..." gekuerzt wird.
    cols4 = [{"head": "", "w": 0.035}, {"head": "best match", "w": 0.20},
             {"head": "overall score", "w": 0.070, "align": "r"},
             {"head": "signal", "w": 0.047}, {"head": "keV", "w": 0.06, "align": "r"},
             {"head": "signal quality", "w": 0.115},
             {"head": "line of", "w": 0.085}, {"head": "line keV", "w": 0.065, "align": "r"},
             {"head": "signal score", "w": 0.078, "align": "r"},
             {"head": "about this row", "w": 0.20}]
    body4: List[Dict[str, object]] = []
    for cell in cells:
        wins = bool(cell["first"])
        nxt_label, nxt_score = na_next.get(str(cell["na"]), ("", 0.0))
        about = str(cell["verdict"] or "")
        if not wins and nxt_label:
            about += f"; next candidate {nxt_label} ({float(nxt_score):.1f})"
        if not wins and str(cell["kind"]) == "chain" and not cell["above"]:
            about += f" ({line_txt} points needed at the signal itself)"
        if str(cell["kind"]) != "chain" and cell.get("absent"):
            about += f" - ruled out: {cell['absent']}"
        box: Optional[str] = None
        if str(cell["kind"]) == "chain":
            box = "chain"
        elif wins:
            box = "top" if abs(float(cell["score"]) - top_owner) < 1e-9 else "best"
        body4.append({"cells": [">>" if wins else "",
                                str(cell["owner"]) if wins else "",
                                f"{float(cell['score']):.1f}" if wins else "",
                                str(cell["na"]), f"{float(cell['energy']):.1f}",
                                ("weak maximum" if cell["weak"] else "solid"),
                                str(cell["member"] or ""), f"{float(cell['line_kev']):.1f}",
                                f"{float(cell['peak_score']):.1f}", about],
                      "bold": bool(not cell["weak"]), "box": box})
    if not body4:
        body4.append({"cells": ["", "-", "-", "-", "-", "-", "", "", "",
                                f"nothing above {line_txt} points: no decay chain and no "
                                "single nuclide owns a signal of this spectrum"],
                      "bold": False, "box": None})
    notes4: List[str] = [
        "The verdict of Auto Detect: one row per signal of the inventory and the "
        "candidate that owns it. overall score is the score of that candidate over the "
        "whole inventory - how many of its lines are there, whether it stands as a chain "
        "or as a pattern, the amplitudes of those lines, and a strong line of it that is "
        "completely missing - it decides who owns a signal. signal score is the peak score of "
        "sections 2, 3 and 3b at that signal (how well it sits on that line) and is "
        "printed because a trace nuclide can be a clean line and a small part of the "
        "spectrum at the same time. A signal whose own peak reaches the score line stays "
        "named even when its candidate explains little of the spectrum.",
        "The coloured marks and the summary box on the spectrum page carry this same "
        "list: the same owner per signal, the same score, the same colour. A report and "
        "a plot cannot disagree here, because there is only one verdict computed.",
        "A decay chain owns the signals its lines reach (inside the window of the peak "
        "and inside the distance its axis note stands for); those signals are named "
        "with the chain member whose line they are and are never offered to a single "
        "nuclide. A chain that was ruled out (one line only, or one of its strongest "
        "lines completely missing) owns nothing.",
        "Half-life, energy and line energy are table values. Auto Detect indicates: no "
        "fit, no ROI, no calibration, no selection - a 'best match' is a lead to "
        "confirm, not a finished analysis.",
    ]
    unexplained = list(concl.get("unexplained") or [])
    if unexplained:
        notes4.append("Signals that no candidate explains above " + line_txt + ": "
                      + ", ".join(unexplained[:14]) + (" ..." if len(unexplained) > 14 else ""))
    if set_aside:
        notes4.append("Signals collected by a chain, with the strongest single nuclide that "
                      "would have been named there:")
        for line in set_aside[:10]:
            notes4.append(f"  {line}")
    if collected:
        notes4.append("Signals that a decay chain already explains are collected by that chain "
                      "and are not tested against the single nuclides: "
                      + ", ".join(collected[:14]) + (" ..." if len(collected) > 14 else "")
                      + ". A signal that belongs to a chain which is present is not evidence "
                      "for another nuclide, and it is not listed in the verdict as one either.")
    if not list(concl.get("owners") or []):
        notes4.insert(0, "No decay chain was found in this spectrum, so every signal was "
                         "asked as a single nuclide - and none of them reached the score line.")
    written += _auto_table_pages(
        pdf_pages,
        "Auto Detect 4 - Conclusion on best matches: every signal and its best match",
        cols4, body4, notes4, width, height, dpi,
        legend="one row per signal: NA number, energy, signal quality, chain member and line "
               "energy, peak score at the signal (signal score column), next candidate - nothing "
               "applied")
    return written

def auto_detect_axis_hint_note(item: Dict[str, object]) -> str:
    """The axis note of one chain (a hint, never applied by Auto Detect)."""
    try:
        hint = float(item.get("axis_hint") or 0.0)
        anchors = int(item.get("hint_anchors") or 0)
        spread = float(item.get("hint_spread") or 0.0)
    except (TypeError, ValueError):
        return ""
    if anchors < 3 or abs(hint) < 1.0:
        return ""
    return (f"axis note from {anchors} strong lines: {hint:+.1f} keV (spread {spread:.1f} keV), "
            "shown only - not applied")


# --- V0.17: per-peak colour map for the Auto Detect plot marks ---------------
# Colour mapping: chain members get the chain colour (u238 orange, u235 cyan,
# th232 green, fallback from OVERLAY_COLOR_CYCLE); single-nuclide hits get a
# distinct colour from NUCLIDE_MARK_COLORS; unmatched peaks keep the default
# violet. This lets the spectrum plot on page 1 show at a glance which peaks
# belong to a chain and which are single-nuclide candidates.
# Every colour here needs a dark-mode partner in PLOT_DARK_COLORS: the spectrum
# mark and the summary box on page 1 must show the SAME colour (a colour that is
# not in that table came out differently in the two places - that was the Cs137
# case, where #1f77b4 stands for the spectrum line and turns light green in dark
# output). #1f77b4 is therefore not a mark colour.
NUCLIDE_MARK_COLORS: List[str] = [
    "#d62728", "#e377c2", "#8c564b", "#bcbd22",
    "#1a4a8a", "#9467bd", "#17becf", "#ff6f00",
    "#00897b", "#c2185b",
]
AUTO_CHAIN_FALLBACK_COLORS: List[str] = ["#ff7f0e", "#17becf", "#2ca02c", "#d62728"]
AUTO_MARK_DEFAULT_COLOR = "#9467bd"  # violet for unmatched peaks
AUTO_CHAIN_GREEN = "#2ca02c"  # default chain colour in summary
AUTO_UNASSIGNED_COLOR = "#888888"  # grey for peaks with no assignment


def _hex_to_lab(hex_color: str) -> Tuple[float, float, float]:
    """sRGB-Hex -> CIE L*a*b* (D65-Weisstraum) fuer perceptuelle Farbdistanz.

    15.12. (Nutzer-Wunsch): die Farben auf Seite 1 sollen sich maximal
    unterscheiden - RGB-Distanz reicht dafuer nicht (grau/braun/orange wirken
    auf kleinen Boxen-aehnlich), Lab ist perceptuell uniform."""
    h = str(hex_color or "").lstrip("#")
    if len(h) != 6:
        return (0.0, 0.0, 0.0)
    try:
        r, g, b = (int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4))
    except ValueError:
        return (0.0, 0.0, 0.0)

    def lin(c: float) -> float:
        return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4

    r, g, b = lin(r), lin(g), lin(b)
    x = r * 0.4124564 + g * 0.3575761 + b * 0.1804375
    y = r * 0.2126729 + g * 0.7151522 + b * 0.0721750
    z = r * 0.0193339 + g * 0.1191920 + b * 0.9503041
    x /= 0.95047
    z /= 1.08883

    def f(t: float) -> float:
        return t ** (1.0 / 3.0) if t > 0.008856 else 7.787 * t + 16.0 / 116.0

    fx, fy, fz = f(x), f(y), f(z)
    return (116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz))


def _auto_max_contrast_colour(used: List[str], pool: List[str]) -> str:
    """Die Farbe aus pool, die im Lab-Raum am weitesten von ALLEN gebrauchten
    Farben entfernt ist (max-min-Distanz) - fuer Seiten, auf denen sich die
    Markierungen maximal unterscheiden sollen (Nutzer-Wunsch 15.12.)."""
    used_labs = [_hex_to_lab(c) for c in used if c]
    if not used_labs:
        return pool[0]
    best, best_d = pool[0], -1.0
    for c in pool:
        lc = _hex_to_lab(c)
        d = min(math.sqrt(sum((a - b) ** 2 for a, b in zip(lc, lu)))
                for lu in used_labs)
        if d > best_d:
            best, best_d = c, d
    return best


def auto_page1_owners(data: Dict[str, object]) -> List[Dict[str, object]]:
    """The owners the spectrum page shows: overall score at or above the score line.

    V0.19 (instruction): the spectrum page - the NA marks, their frame colours and the
    summary box - names only those candidates whose overall score (the candidate score)
    reaches the score line of this Auto Detect run (AUTO_SHOW_MIN_SCORE, 70 in the
    report). A candidate below that line keeps its signal everywhere else: Auto Detect 4,
    the console section and the conclusion rows of auto_detect.csv are untouched, so the
    reader can still see the weak assignment there and read why it is weak. This is a
    filter on what the plot page presents, not a second verdict - who owns a signal is
    still decided once, in auto_detect_conclusion.

    Nutzer-Regel 12.12.2026 (gilt AUF DIESER SEITE): ein Nuklid-Muster bleibt
    hier draussen, wenn ein hoeher scorendes Nuklid-Muster bereits zwei oder
    mehr seiner Linien beansprucht (Lu176-Spektrum: Lu176 90.3 beansprucht
    NA2+NA4 von Pa231 83.5 - Pa231 wird auf dieser Seite nicht markiert). Die
    Auswertung ueberall sonst bleibt vollstaendig: Auto Detect 4, das Konsolen-
    Log und auto_detect.csv zeigen Pa231 mit vollem Score und allen seinen
    Linien als Zweitplatzierten."""
    concl = auto_detect_conclusion(data)
    # the score line of this run, the same one auto_detect_conclusion judged by
    line = float(concl.get("min_score") or data.get("min_score") or AUTO_SHOW_MIN_SCORE)
    all_owners = list(concl.get("owners") or [])
    kept: List[Dict[str, object]] = []
    for owner in all_owners:
        if float(owner.get("score") or 0.0) < line:
            continue
        # Nutzer-Regel 12.12.2026 - nur diese Seite: zwei oder mehr Linien,
        # die ein hoeher scorendes Nuklid besitzt -> kein Auftritt hier.
        # Kettenbesitz zaehlt nicht mit (Ketten sind etabliert, kein Wettbewerb).
        if str(owner.get("kind") or "") == "nuclide" and owner.get("shared"):
            score = float(owner.get("score") or 0.0)
            stronger = 0
            for _na, lab in list(owner.get("shared") or []):
                for other in all_owners:
                    if (str(other.get("label") or "") == lab
                            and str(other.get("kind") or "") == "nuclide"
                            and float(other.get("score") or 0.0) > score):
                        stronger += 1
                        break
            if stronger >= 2:
                continue
        kept.append(owner)
    return kept


def auto_detect_peak_colours(data: Dict[str, object]) -> Dict[str, str]:
    """Map each NA peak id to the colour of its Auto Detect assignment.

    Returns {na_id: hex_colour}; a peak no candidate owns gets AUTO_UNASSIGNED_COLOR.
    V0.19: the colours come from the verdict (auto_detect_conclusion), the same list
    section 4 and the box on this page show - one signal, one owner, one colour, no
    second decision anywhere. On the spectrum page colours only apply to the owners of
    auto_page1_owners: a signal whose owner stays under the score line stays grey there,
    like a signal nobody owns."""
    plan = data.get("plan") or {}
    colours: Dict[str, str] = {}
    for owner in auto_page1_owners(data):
        colour = str(owner.get("colour") or "")
        if not colour:
            continue
        for sig in list(owner.get("signals") or []):
            if sig.get("shared_with"):
                continue  # gehoert dem staerkeren Traeger - der zeigt es hier
            na = str(sig.get("na") or "")
            if na:
                colours[na] = colour
    for row in list(plan.get("rows") or []):
        na = str(row.get("na_id") or "")
        if na and na not in colours:
            colours[na] = AUTO_UNASSIGNED_COLOR
    return colours


def auto_detect_plot_marks(
    data: Dict[str, object],
    energies: List[float],
    ys: List[float],
) -> List[Dict[str, object]]:
    """Plot marks for the Auto Detect inventory: NA1, NA2, NA3 ...

    Each mark carries the colour of its Auto Detect assignment and, in `match_owner`,
    the label of the candidate that owns it - both read from the verdict of
    Auto Detect 4, so the mark on the spectrum and the row in the report are decided
    by the same numbers. On this page only the owners of auto_page1_owners appear with
    their colour and label (overall score at or above the score line); a signal whose
    owner sits below the line is marked like an unassigned one.

    The label names the peak and, when the verdict has a nuclid for it, that nuclid
    in brackets - 'NA1 - 83 keV (Pb212)'. For a chain signal the suggestion is the
    member whose line it sits on; for a single-nuclid owner the owner itself is the
    nuclid. A peak nobody owns (or whose owner stays below the score line) keeps the
    plain label, like its grey colour - no second verdict anywhere."""
    marks: List[Dict[str, object]] = []
    if not energies:
        return marks
    peak_colours = auto_detect_peak_colours(data)
    peak_owner: Dict[str, str] = {}
    peak_sug: Dict[str, str] = {}
    for owner in auto_page1_owners(data):
        label = str(owner.get("label") or "")
        if not label:
            continue
        kind = str(owner.get("kind") or "")
        for sig in list(owner.get("signals") or []):
            if sig.get("shared_with"):
                continue  # gehoert dem staerkeren Traeger - dessen Marke steht hier
            na = str(sig.get("na") or "")
            if na:
                peak_owner[na] = label
                sug = str(sig.get("member") or "")
                if not sug and kind == "nuclide":
                    sug = label          # hier ist der Owner selbst das Nuclid
                if sug:
                    peak_sug[na] = sug
    for p in list(data.get("peaks") or []):
        try:
            e = float(p.get("x_centroid") or p.get("x") or 0.0)
        except (TypeError, ValueError):
            continue
        i = bisect.bisect_left(energies, e)
        if i >= len(energies):
            i = len(energies) - 1
        if i > 0 and abs(energies[i - 1] - e) < abs(energies[i] - e):
            i -= 1
        na = str(p.get("na_id") or "NA")
        lbl = f"{na} - {e:.0f} keV"
        sug = peak_sug.get(na, "")
        if sug:
            lbl += f" ({sug})"
        col = peak_colours.get(na, AUTO_UNASSIGNED_COLOR)
        owner = peak_owner.get(na, "")
        if not owner:
            # 15.12. (Nutzer-Wunsch): ein Peak ohne Owner ist auf Seite 1 kein
            # "Signal" - keine Marke, KEINE Linie (die grauen Linien verwirrt
            # haben). Seine Energie steht nur als graue Fussnote in der
            # Summary-Box; die volle Liste bleibt in Tabelle/CSV/Konsole.
            continue
        marks.append(make_annotation(
            x=e, y=float(ys[i]),
            detected=True, mark_only=True, foreign=True, auto_mark=True,
            color=col, label=lbl, peak_text=lbl,
            match_owner=owner,
        ))
    return marks


def _auto_plot_summary_lines(
    data: Dict[str, object],
) -> List[Tuple[str, str]]:
    """Build (text, colour_hex) lines for the Auto Detect summary box on page 1.

    V0.19 (instruction): the box names the owners of auto_page1_owners - one line per
    owner (a decay chain that was found, a single nuclide or a pattern), the NA numbers
    it owns, and ONE number:

      overall  the candidate score (auto_detect_score_candidate): its lines that are
               there, its chain or pattern, the amplitudes, what is missing. This is the
               score that decides who owns a signal and in which order the lines sit, so
               it is the only score this box prints.

    Candidates whose overall score stays under the score line of the run are not named
    on this page and their signals stay grey on the spectrum - the peak score of such a
    weak assignment, and the assignment itself, are on the Auto Detect 4 page and in the
    conclusion rows of auto_detect.csv, where the reader can see both numbers and the
    reason. Auto Detect 4 itself lists every owner unchanged."""
    lines: List[Tuple[str, str]] = []
    for owner in auto_page1_owners(data):
        label = str(owner.get("label") or "")
        if not label:
            continue
        signals = list(owner.get("signals") or [])
        nas = sorted({str(s.get("na") or "") for s in signals if str(s.get("na") or "")},
                     key=lambda n: (len(n), n))
        if not nas:
            continue
        score = float(owner.get("score") or 0.0)
        colour = str(owner.get("colour") or AUTO_UNASSIGNED_COLOR)
        if str(owner.get("kind") or "") == "chain":
            text = (f"{', '.join(nas)}: {chain_label_compact(label)} chain, "
                    f"overall {score:.0f}")
        else:
            text = f"{', '.join(nas)}: {label}, overall {score:.0f}"
        lines.append((text, colour))
    # 15.12. (Nutzer-Wunsch): die Fusszeile "unbenannte Peaks" ist ENTFERNT -
    # unbenannte Peaks tauchen auf Seite 1 ueberhaupt nicht mehr auf (keine
    # Marke, keine Linie, keine Box). Die volle Liste steht in der
    # Auto-Detect-1-Tabelle, in auto_detect.csv und im Konsolen-Log.
    return lines

def write_auto_detect_csv(path: str, data: Dict[str, object]) -> None:
    """The Auto Detect table as CSV (same rows as the PDF pages, machine-readable).

    'step' says which part of the analysis produced the row: 'inventory' for the
    peak itself, 'chain' for a decay-chain cross-check, 'nuclide' for a peak
    without chain match checked against a single nuclide. A step with 'below the
    line' is the best candidate a peak points to although it stays under the
    score line - named on purpose, so the CSV and the PDF pages cannot disagree.
    'half_life' is the half-life of the candidate ('?' when no table names it).
    'pattern_lines', 'pattern_signals' and 'pattern_adjust' are the view of section
    3b: how many strong lines of this candidate a signal of the spectrum carries,
    which signals those are, and how far the pattern moved the peak score (V0.15).
    The peak_score in this file is the adjusted one - the same number the pages show."""
    plan = data.get("plan") or {}
    rows = list(plan.get("rows") or [])
    header = ["peak", "signal_quality", "centroid_keV", "max_keV", "net_counts", "fwhm_keV",
              "snr", "chain_match", "step", "candidate", "variant", "half_life", "line_keV",
              "delta_keV", "window_keV", "line_strength", "in_blob", "peak_score",
              "candidate_score", "rank", "mark", "chain_member", "pattern", "axis_note_keV",
              "pattern_lines", "pattern_signals", "pattern_adjust"]
    out: List[List[str]] = [header]

    def emit(step: str, h: Dict[str, object]) -> List[str]:
        expected = int(h.get("group_expected") or 0)
        adjust = float(h.get("group_adjust") or 0.0)
        return [step, h["candidate"], chain_variant_short(h["variant"]),
                _auto_half_life_cell(h.get("key")),
                f"{float(h['line_energy']):.2f}", f"{float(h['delta']):+.2f}",
                f"{float(h['window']):.2f}", f"{float(h['strength']):.3f}",
                "yes" if h["in_blob"] else "no", f"{float(h['score']):.1f}",
                f"{float(h['candidate_score']):.1f}",
                str(int(h.get("rank") or 0)),
                str(h.get("mark") or ""),
                str(h.get("chain_member") or ""),
                "yes" if h.get("pattern") else "no",
                f"{float(h.get('axis_note_kev') or 0.0):+.2f}",
                (f"{int(h.get('group_found') or 0)}/{expected}" if expected else ""),
                str(h.get("group_signals") or ""),
                f"{adjust:+.1f}" if expected else ""]

    for row in rows:
        p = row["peak"]
        # 15.12. (Nutzer-Regel): die Tabelle zeigt dieselben Signale wie die
        # Konsole - nur zugeordnete Peaks (Kette/Nuklid/Muster/gefuehrt).
        # Nicht zugeordnete Maxima (Shield-Linien, Unbekanntes, Rausch) stehen
        # in der Konsole in der Zeile "Nicht zugeordnet"; hier tauchen sie
        # nicht als Signale auf. peak_by_na unten liest ALLE Zeilen weiter.
        if not (row.get("chains") or row.get("nuclides")
                or row.get("chains_near") or row.get("patterns")
                or p.get("guided")):
            continue
        base = [str(row["na_id"]), "weak" if bool(row["weak"]) else "solid",
                f"{float(p['x_centroid']):.2f}", f"{float(p['x']):.2f}",
                f"{float(p['height']):.1f}", f"{float(p['fwhm']):.2f}", f"{float(p['snr']):.1f}"]
        chain_match = "yes" if row.get("chain_match") else "no"
        out.append(base + [chain_match, "inventory", "", "", "", "", "", "", "", "",
                           "", "", "", "", "", "", "", "", "", ""])
        for h in list(row.get("chains") or []):
            out.append(base + [chain_match] + emit("chain", h))
        for h in list(row.get("chains_near") or []):
            out.append(base + [chain_match] + emit("chain below the line", h))
        for h in list(row.get("chains_below") or []):
            out.append(base + [chain_match] + emit("chain best below the line", h))
        if not str(row.get("chain_assigned") or ""):
            for h in list(row.get("nuclides") or []):
                out.append(base + [chain_match] + emit("nuclide", h))
            for h in list(row.get("patterns") or []):
                out.append(base + [chain_match] + emit("nuclide below the line", h))
            for h in list(row.get("nuclides_below") or []):
                out.append(base + [chain_match] + emit("nuclide best below the line", h))
    # V0.19: the verdict of Auto Detect 4 as rows of its own. Same owners, same
    # signals, same scores as the console section, the PDF page and the box on the
    # spectrum page - a reader who sorts this file by step="conclusion" sees exactly
    # what the plot page shows. "peak_score" is the strength of this one signal at
    # this candidate, "candidate_score" is the score that decided the verdict.
    peak_by_na: Dict[str, Dict[str, object]] = {}
    for row in rows:
        na = str(row.get("na_id") or "")
        if na:
            peak_by_na[na] = row.get("peak") or {}
    for cell in auto_detect_conclusion_cells(auto_detect_conclusion(data)):
        p_cell = peak_by_na.get(str(cell["na"])) or {}
        try:
            centroid = float(p_cell.get("x_centroid") or 0.0)
            row_base = [str(cell["na"]), "weak" if bool(cell["weak"]) else "solid",
                        f"{centroid:.2f}", f"{float(p_cell.get('x') or 0.0):.2f}",
                        f"{float(p_cell.get('height') or 0.0):.1f}",
                        f"{float(p_cell.get('fwhm') or 0.0):.2f}",
                        f"{float(p_cell.get('snr') or 0.0):.1f}"]
        except (TypeError, ValueError):
            continue
        is_chain = str(cell["kind"]) == "chain"
        mark = "chain signal" if is_chain else "best match"
        if not cell["above"]:
            mark += " below the line"
        out.append(row_base + ["yes" if is_chain else "no", "conclusion",
                                str(cell["owner"]),
                                chain_variant_short(str(cell["variant"])) if is_chain else "",
                                _auto_half_life_cell(cell["key"]),
                                f"{float(cell['line_kev']):.2f}",
                                f"{centroid - float(cell['line_kev']):+.2f}",
                                "", "", "",
                                f"{float(cell['peak_score']):.1f}",
                                f"{float(cell['score']):.1f}",
                                "", mark, str(cell["member"] or ""), "no",
                                f"{float(cell['axis'] or 0.0):+.2f}", "", "", ""])
    try:
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerows(out)
    except Exception as exc:
        print(f"Auto Detect table could not be written ({path}): {exc}", file=sys.stderr)


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Background subtraction with peak search, foot integration, FWHM in % and ROI CSV output. Decay chains as pure overlay marking, with variants.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("sample", nargs="?", default=None,
                        help="sample file, e.g. INPUT/sample.csv. If not given: the INPUT folder is read automatically (its file with the higher total counts).")
    parser.add_argument("background", nargs="?", default=None,
                        help="background file, e.g. INPUT/background.csv. If not given: the INPUT folder is read automatically (its file with the lower total counts).")
    parser.add_argument("-o", "--output", default="net.csv",
                        help="output file for the net counts (written to OUTPUT/).")
    parser.add_argument("--scale", type=float, default=1.0,
                        help="scaling of the background: net = sample - scale * background.")
    parser.add_argument("--max-rows", type=int, default=8192,
                        help="maximum number of lines read per file. 0 = all lines.")
    parser.add_argument("--allow-mismatch", action="store_true",
                        help="allow different line counts in sample/background.")
    parser.add_argument("--energy-source", choices=["sample", "background", "index"],
                        default="sample",
                        help="source of the x axis: sample, background or line index.")
    parser.add_argument("--clip", choices=["none", "negative"], default="negative",
                        help="clamp negative net counts to 0?")
    parser.add_argument("--smooth", type=float, default=None,
                        help="moving average over the net counts, e.g. 3 or 30. Applied exactly once; the internal extra smoothing is then skipped.")
    parser.add_argument("--nuclide", default=None,
                        help="radionuclide given directly, e.g. Cs137, K40, Co60, Kr85, La138, Lu176, Tl208. Several separated by commas: --nuclide K40,Cs137. Role per nuclide with a colon: K40:full (peak search + ROI + calibration anchor, default without a decay chain), Cs137:roi (peak search + ROI, but no calibration anchor), K40:anchor (calibration anchor only - peak search feeds the axis fit, but no ROI/FWHM evaluation), Bi214:overlay (marking only, without peak search, ROI or anchor; default when a decay chain is selected).")
    parser.add_argument("--chain", action="append", default=None,
                        help="decay chain given directly, can be repeated. Variant optional with a colon, e.g. --chain U238:chem-sptd or --chain U238:sec. Chain lines are marked as overlay, without peak search/ROI/calibration.")
    parser.add_argument("--no-prompt", action="store_true",
                        help="do not ask for the radionuclide interactively.")
    parser.add_argument("--no-annotation", action="store_true",
                        help="disable peak annotations.")
    parser.add_argument("--no-peak-search", action="store_true",
                        help="disable the peak search completely.")
    parser.add_argument("--search-energy", type=float, action="append", default=None,
                        help="extra energy in keV for a manual peak search. Can be given more than once.")
    parser.add_argument("--peak-relative-window", type=float, default=0.1,
                        help="base search window relative to the expected energy. 0.1 = +/-10 %%. For broad peaks it is widened automatically to the expected FWHM.")
    parser.add_argument("--peak-threshold", type=float, default=5.0,
                        help="a peak must exceed at least baseline + threshold * sigma.")
    parser.add_argument("--peak-min-height", type=float, default=0.0,
                        help="minimum peak height in net counts.")
    parser.add_argument("--peak-integrated-snr", type=float, default=PEAK_INTEGRAL_MIN_SNR,
                        help="second detection rail: excess counts over the expected peak width (FWHM), divided by the noise of exactly that width (unsmoothed net counts). From this significance a line counts as found even when its smoothed tip misses the --peak-threshold hurdle. 0 = second rail off.")
    parser.add_argument("--peak-smooth", type=int, default=3,
                        help="extra smoothing for the peak search only (only without --smooth).")
    parser.add_argument("--weak-counts", type=float, default=450000.0,
                        help="from this total net-count number the peak search may switch to the unsmoothed series when smoothing is strong (default 450000; weaker spectra stay on the smoothed curve).")
    parser.add_argument("--peak-neighbor-bins", type=int, default=3,
                        help="minimum number of neighbouring bins for the local-maximum check; enlarged automatically for broad peaks.")
    parser.add_argument("--fwhm-at", type=float, default=DEFAULT_FWHM_AT_REF,
                        help="expected FWHM in keV at --fwhm-ref (starting value of the model).")
    parser.add_argument("--fwhm-ref", type=float, default=DEFAULT_E_REF,
                        help="reference energy for --fwhm-at.")
    parser.add_argument("--fwhm-exponent", type=float, default=DEFAULT_FWHM_EXPONENT,
                        help="exponent p in the model FWHM(E)~E^p. 0.5 = statistics-limited.")
    parser.add_argument("--no-adaptive-resolution", action="store_true",
                        help="disable refining the resolution model from measured peaks.")
    parser.add_argument("--peak-diag", action="store_true",
                        help="print diagnostics (baseline/sigma/threshold/model FWHM) for peaks.")
    parser.add_argument("--no-relamp-bars", action="store_true",
                        help="do not draw amplitude bars at the peak foot.")
    parser.add_argument("--relamp-bar-height", type=float, default=RELAMP_BAR_FRAC,
                        help="bar height for a relative amplitude of 1.0, as a share of the axis height.")
    parser.add_argument("--roi-factor", type=float, default=1.0,
                        help="fallback when no foot is found: ROI = factor * FWHM.")
    parser.add_argument("--roi-min-width", type=float, default=0.0,
                        help="minimum total ROI width in x units.")
    parser.add_argument("--roi-min-bins", type=float, default=3.0,
                        help="minimum total ROI width in bin spacings. 3.0 = at least 3 bins.")
    parser.add_argument("--integration-method", choices=["sum", "trapezoid"], default="sum",
                        help="sum = add the counts inside the ROI; trapezoid = area under the curve.")
    parser.add_argument("--roi-output", default=None,
                        help="ROI CSV file. Default: roi.csv next to the net file.")
    parser.add_argument("--no-roi-output", action="store_true",
                        help="do not write the ROI CSV file.")
    parser.add_argument("--foot-fraction", type=float, default=0.02,
                        help="foot threshold relative to the peak height above the baseline. 0.02 = 2 %%.")
    parser.add_argument("--foot-sigma", type=float, default=1.0,
                        help="foot threshold additionally in sigma of the baseline. 1.0 = 1 sigma.")
    parser.add_argument("--foot-max-fwhm", type=float, default=5.0,
                        help="maximum distance to search for the foot, in FWHM.")
    parser.add_argument("--foot-smoothing", type=int, default=5,
                        help="extra smoothing for the foot search only (only without --smooth).")
    parser.add_argument("--foot-confirm", type=int, default=3,
                        help="number of consecutive bins below the threshold that confirm the foot.")
    parser.add_argument("--calib-max-offset", type=float, default=50.0,
                        help="maximum acceptable calibration offset in keV. 0 = calibration off.")
    parser.add_argument("--calib-max-fraction", type=float, default=0.10,
                        help="maximum acceptable offset relative to the reference energy. 0.10 = 10 %%.")
    parser.add_argument("--no-manual-multi-calib", dest="manual_multi_calib",
                        action="store_false", default=True,
                        help=("manual mode: keep the V0.19 behaviour, where only the lines of ONE chosen nuclide may bend the axis. By default a curve over the whole selection is allowed when it explains every chosen line (see --calib-max-degree)."))
    parser.add_argument("--no-manual-line-calib", dest="no_manual_line_calib",
                        action="store_true",
                        help="manual mode: do not fit the axis linearly over the lines of "
                             "the chosen nuclide (two anchors of one nuclide may otherwise "
                             "correct a gain error)")
    parser.add_argument("--calib-max-degree", type=int, default=2,
                        help="highest polynomial degree of the single-nuclide calibration. 0 = constant offset only (old behaviour), 2 = a curve from three accepted anchors. Decay chains use --chain-calib-max-degree.")
    parser.add_argument("--no-calibration", action="store_true",
                        help="disable the automatic offset calibration.")
    parser.add_argument("--chain-calibrate", dest="chain_calibrate",
                        action="store_true", default=True,
                        help="calibrate the decay-chain overlay with polynomial RANSAC (degree 0-3) and print a quality score. Default: active as soon as a decay chain is selected. Uses the smoothed net series (--smooth) and a peak list with integrated significance.")
    parser.add_argument("--no-chain-calibrate", dest="chain_calibrate",
                        action="store_false",
                        help="chain calibration off: the overlay stays on the literature energies and only the 'unfitted' plot is made.")
    parser.add_argument("--chain-calib-max-degree", type=int, default=3,
                        help="maximum polynomial degree of the chain calibration (0-3).")
    parser.add_argument("--chain-calib-min-lines", type=int, default=5,
                        help="minimum number of matched strong lines (relAmp>=0.15).")
    parser.add_argument("--chain-calib-min-score", type=float, default=70.0,
                        help="minimum matching score (0-100) from which the chain calibration is adopted. 55 points = only half of the strong lines found, 100 = all strong lines + a perfect residual.")
    parser.add_argument("--chain-calib-warn-score", type=float, default=45.0,
                        help="lower edge of the warning zone: with a matching score between this value and --chain-calib-min-score the chain calibration is adopted WITH A WARNING in the plot (the chain overlay may not fit). Below it it is rejected. Default 45.")
    parser.add_argument("--calib-grid", action="append", default=None, metavar="LINES",
                        help="manually curated calibration grid: only the named chain lines of the selected chain(s) act as fit anchors, while all chain lines stay visible as overlay. Comma separated, 'nuclide energy' or just 'energy' in keV, e.g. --calib-grid 'Pb212 77.11, 238.6, Ac228 338.3, Tl208 583.2, Tl208 2614.5'. If a peak for a grid line is missing it is searched for deliberately near that line (--calib-grid-min-snr).")
    parser.add_argument("--calib-grid-min-snr", type=float, default=1.5,
                        help="minimum integrated SNR for deliberately searched grid anchors (independent of --chain-calib-min-snr; they count with half weight and are only accepted when they fit the model). Default 1.5.")
    parser.add_argument("--no-auto-grid", action="store_true",
                        help="disable the auto-grid fallback: curated default anchor grids are not tried automatically when the general chain fit only yields warn/reject.")
    parser.add_argument("--ghost-margin", type=float, default=10.0,
                        help="ghost guard: distance (matching score points) between the selected chain and the best alternative chain below which the chain assignment counts as ambiguous (ghost suspicion). The guard checks every known, unselected chain against the same peak list.")
    parser.add_argument("--no-ghost-guard", action="store_true",
                        help="disable the ghost guard (discrimination against other decay chains).")
    parser.add_argument("--nuclide-anchors", action="store_true",
                        help="old behaviour: include single nuclides as extra anchors in the chain calibration. Default: when a decay chain is selected single nuclides are only marked (where they would sit in the calibration), without ROI and without influence on the fit.")
    parser.add_argument("--foreign-min-snr", type=float, default=8.0,
                        help="minimum integrated SNR for an unassigned peak to be reported as a foreign peak and marked in the plot as 'NA1 - <E> keV' (numbered in a row, ascending in energy).")
    parser.add_argument("--peak-max-drift-fwhm", type=float, default=PEAK_MAX_DRIFT_FWHM,
                        help="how far a peak found at an expected line may deviate from that line, in units of the expected peak width (FWHM). 1.0 = one peak-width tolerance; above it the line counts as 'not at the line' instead of found. 0 = unlimited (old behaviour).")
    parser.add_argument("--no-compton-owns-foreign", dest="compton_owns_foreign",
                        action="store_false", default=True,
                        help=("keep a separate 'NA' mark for a clear peak that sits on the found Compton edge or backscatter bump. By default the Compton mark names that peak alone."))
    parser.add_argument("--no-compton-pattern", action="store_true",
                        help=("disable the Compton pattern (continuum/edge/backscatter) completely"))
    parser.add_argument("--compton-force", action="store_true",
                        help=("investigate the Compton pattern even when several nuclides or a decay chain are selected. The strongest line of the selection from 350 keV then counts as the Compton line."))
    parser.add_argument("--compton-min-peak-snr", type=float, default=10.0,
                        help="only run the Compton analysis when the nuclide's own line reaches this SNR (peak height above the local continuum, divided by the noise of one bin). 10.0 = in noisy spectra (e.g. a weak Kr85) no Compton pattern is searched for at all; 0 = always.")
    parser.add_argument("--compton-min-snr", type=float, default=4.0,
                        help="noise guard of the Compton edge: the step height must reach this multiple of the local noise. 4.0 = only what lies clearly above the noise; 0 switches the guard off.")
    parser.add_argument("--compton-backscatter-min-snr", type=float, default=3.0,
                        help="noise guard of the backscatter bump (prominence against its flanks). 3.0 = reserved, because real bumps are small.")
    parser.add_argument("--compton-edge-min-bin-sigma", type=float, default=1.0,
                        help="extra hurdle for the Compton edge: the step height must reach at least this multiple of the noise of a single bin inside the edge window (1.0 = as large as one raw noise bin). Prevents edges that only appear through the smoothing.")
    parser.add_argument("--no-compton-noise-guard", action="store_true",
                        help="disable the noise guards of the Compton analysis (like earlier versions: only absolute count hurdles).")
    parser.add_argument("--no-foreign-report", action="store_true",
                        help="disable the foreign-peak report (peaks without a chain assignment).")
    parser.add_argument("--chain-calib-max-missing-strong", type=float, default=0.35,
                        help="maximum share of missing STRONG groups (relAmp>=0.15). 0.35 = at most 35 %% of the chain's strong lines may be missing (at least 2). Discriminates e.g. Th232 on a Ra226 spectrum.")
    parser.add_argument("--chain-calib-max-tol", type=float, default=15.0,
                        help="upper limit of the match tolerance in keV (default 0.5*FWHM, capped).")
    parser.add_argument("--chain-calib-min-snr", type=float, default=8.0,
                        help="minimum integrated SNR a peak needs to count as a match.")
    parser.add_argument("--chain-calib-max-rms-fwhm", type=float, default=1.0,
                        help="maximum core RMS in units of the mean FWHM for 'FITS'.")
    parser.add_argument("--chain-calib-min-strong-frac", type=float, default=0.5,
                        help="minimum share of the strong chain lines that must be found (line-poor chains such as chem-sptd uranium otherwise need too many lines).")
    parser.add_argument("--no-multiplet-anchors", action="store_true",
                        help="no fallback to unresolved line complexes as a shared anchor (intensity-weighted centroid).")
    parser.add_argument("--no-chain-offset-fallback", action="store_true",
                        help="disable the offset fallback: when a selected chain provides too few anchorable lines (chem-sptd U235: 143.8 and 185.7 keV) the program otherwise only sets a constant axis offset - no gain, no bending, with a warning. Without this flag the axis stays untouched in that case.")
    parser.add_argument("--no-calib-plot", action="store_true",
                        help="with a successful chain calibration, suppress the extra plot without calibration.")
    parser.add_argument("--plot-range", action="append", default=None,
                        help="extra plot for this energy range only, format 'lo-hi', can be repeated, e.g. --plot-range 30-700 --plot-range 900-1300.")
    parser.add_argument("--no-range-prompt", action="store_true",
                        help="do not ask interactively for plot energy ranges.")
    parser.add_argument("--log-plot", "--log-scale", dest="log_plot", action="store_true",
                        help="extra views with a logarithmic y axis (symlog: zero and negative counts stay visible). One page per view: the main spectrum plus one page per configured plot range (zoom) - directly after the linear spectrum pages in the PDF, as its own file '_log' for PNG/SVG. The linear pages stay unchanged. In the window: the 'Log-scale views' box in section 5.")
    parser.add_argument("--no-plot", action="store_true",
                        help="do not create a plot.")
    parser.add_argument("--no-table", action="store_true",
                        help="do not draw the table under the plot.")
    parser.add_argument("--plot-format", choices=["png", "svg", "pdf"], default="pdf",
                        help="plot format (default: PDF). PDF produces ONE multi-page PDF file with all plots (unfitted, calibrated, zooms, line overview sheet) as pages. PNG/SVG as before (PNG only with matplotlib).")
    parser.add_argument("--matrix", action="store_true",
                        help="matrix mode in the output: black pages, glowing "
                             "green text and grid (the terminal look); the "
                             "functional colours stay as in dark mode.")
    parser.add_argument("--dark", action="store_true",
                        help=("dark output: black background, white text, light green spectrum curve (PDF pages, PNG plots, line overview sheet, report pages)"))
    parser.add_argument("--no-lines-sheet", action="store_true",
                        help="do not produce the line overview sheet (net_lines.png) with all lines of the decay chains and reference nuclides.")
    parser.add_argument("--no-chain-scheme", action="store_true",
                        help="no scheme page for the selected decay chain. The scheme page shows the dominant chain (also nuclides without own gamma lines) directly after the spectrum pages; the nuclides with gamma lines of this variant are outlined brightly, and for 'chem-sptd' the missing chain members are only indicated in grey.")
    parser.add_argument("--no-nuclide-scheme", action="store_true",
                        help="no scheme pages for the selected single nuclides. The reduced decay scheme page shows the nuclide with its decay branches (beta / EC / alpha), the levels of the daughter nuclides and the gamma transitions directly after the spectrum pages; the gamma lines used in the evaluation are highlighted in gold.")
    parser.add_argument("--plot-width", type=int, default=1200,
                        help="plot width in pixels / page units.")
    parser.add_argument("--plot-height", type=int, default=650,
                        help="plot height in pixels / page units.")
    parser.add_argument("--open", action="store_true",
                        help="open the plot or the output file at the end.")
    parser.add_argument("--auto-suggest", action="store_true",
                        help="Auto Detect: three steps and nothing else. (1) the peak inventory of the net spectrum - every local maximum of the net counts smoothed with --auto-smooth bins, listed complete in energy order; (2) the inventory against the line pattern of every decay chain variant (a series is a fingerprint, so it comes first); (3) every signal the chains did not claim against the gamma line list of every known single nuclide. Every candidate gets a score from 0 to 100, only the high scores are listed. No calibration, no axis shift, no ROI, no FWHM evaluation, no fit: Auto Detect indicates. Result in the log, as table pages in the result PDF and as OUTPUT/auto_detect.csv. In the window: the 'Auto Detect' button.")
    parser.add_argument("--auto-apply", action="store_true",
                        help="go one step further than the indication: adopt the best Auto Detect offer and run a normal evaluation with it (roles, calibration, ROI, overlay). Default without this flag: nothing is applied.")
    parser.add_argument("--no-auto-apply", action="store_true",
                        help="(kept for compatibility) Auto Detect stays an indication only - that is the default already, so this flag changes nothing.")
    parser.add_argument("--auto-variants", type=int, default=AUTO_SHOW_VARIANTS,
                        help="how many Auto Detect offers the window lists (A, B, C ...).")
    parser.add_argument("--interactive", type=str, default=None, metavar="SPEC.json",
                        help="interactive mode (V0.23): build the report PDF from a mouse-marked "
                             "session. The JSON spec carries the two spectra, the smoothing and the "
                             "plot ranges of the window, and every mark the user set (position, "
                             "assigned nuclide or line, calibration anchors). No peak search, no "
                             "chain/nuclide prompt: the user's marks drive the report.")
    parser.add_argument("--auto-smooth", type=int, default=AUTO_DETECT_SMOOTH,
                        help="smoothing window of the Auto Detect peak inventory, in bins (30 = the 'Smooth 30' of the window). Independent of --smooth, which plot, ROI and CSV use.")
    parser.add_argument("--auto-min-half-life", type=float, default=AUTO_MIN_HALFLIFE_DAYS,
                        help="single nuclides with a shorter half-life than this (days) are "
                             "left out of Auto Detect - they are not expected in a stored "
                             "sample. Decay-chain members are exempt. 0 turns the gate off "
                             "(default: %(default)s).")
    parser.add_argument("--auto-all-half-lives", action="store_true",
                        help="turn the Auto Detect half-life gate off (fresh samples: freshly "
                             "irradiated material, reactor coolant and the like).")
    parser.add_argument("--auto-low-energy-weight", type=float, default=AUTO_XRAY_WEIGHT,
                        metavar="FRACTION",
                        help="how much a maximum under 150 keV counts in the Auto Detect "
                             "scores (default: %(default)s). 1.0 switches the rule off - use "
                             "it when the nuclide of interest shows itself only below "
                             "150 keV, for example Am-241 (59.5 keV) or Eu-152 (121.8 keV).")
    parser.add_argument("--auto-min-score", type=float, default=AUTO_SHOW_MIN_SCORE,
                        help="score line of Auto Detect: a peak score of this value or less is reported as 'no chain match found' / 'no candidate above this score' and is not listed.")
    parser.add_argument("--list-nuclides", action="store_true",
                        help="list the known radionuclides and decay chains, then exit.")
    return parser.parse_args(argv)


def script_dir() -> str:
    """Ordner, in dem hard_subtract.py liegt (INPUT/OUTPUT gehören dazu)."""
    try:
        return os.path.dirname(os.path.realpath(__file__)) or os.getcwd()
    except Exception:
        return os.getcwd()


def ensure_input_dir(announce: bool = True) -> str:
    # INPUT wird zuerst im aktuellen Ordner gesucht; liegt dort keiner, aber
    # einer neben dem Skript, wird dieser verwendet. Sonst landet man beim
    # Start aus einem anderen Ordner in einem leeren, neu angelegten INPUT.
    cwd_input = os.path.abspath("INPUT")
    side_input = os.path.join(script_dir(), "INPUT")
    if not (os.path.isdir(cwd_input) and not os.path.islink(cwd_input)) and os.path.isdir(side_input):
        if announce:
            print(f"Using the INPUT folder next to the script: {side_input}")
        input_dir = side_input
    else:
        input_dir = cwd_input
    if os.path.islink(input_dir) or os.path.exists(input_dir):
        if os.path.isdir(input_dir):
            return input_dir
        fail("INPUT exists already, but not as a folder.")
    try:
        os.makedirs(input_dir, exist_ok=True)
    except Exception as exc:
        fail(f"Could not create the INPUT folder: {exc}")
    return input_dir


def _ci_lookup(path: str) -> Optional[str]:
    """Gleichen Pfad mit beliebiger Gross-/Kleinschreibung im Ordner finden
    (Background.csv statt background.csv)."""
    d = os.path.dirname(path) or "."
    want = os.path.basename(path).lower()
    try:
        entries = os.listdir(d)
    except OSError:
        return None
    for entry in entries:
        cand = os.path.join(d, entry)
        if entry.lower() == want and os.path.isfile(cand):
            return cand
    return None


def _is_output_name(name: str) -> bool:
    """Dateinamen, die die Engine selbst schreibt - nicht als Eingabe gemeint."""
    base = os.path.basename(str(name or "")).lower()
    return base in ("net.csv", "roi.csv", "net_counts.csv", "roi_counts.csv")


def input_candidates(input_dir: str) -> List[str]:
    """CSV-Dateien im INPUT-Ordner, die als Spektren gemeint sein koennen."""
    out: List[str] = []
    try:
        entries = os.listdir(input_dir)
    except OSError:
        return out
    for entry in sorted(entries, key=str.lower):
        if _is_output_name(entry) or not entry.lower().endswith(".csv"):
            continue
        cand = os.path.join(input_dir, entry)
        if os.path.isfile(cand):
            out.append(cand)
    return out


def spectrum_total(path: str) -> float:
    """Summe aller Counts einer Zwei-Spalten-Datei (fuer die Rollen-Erkennung)."""
    rows = load_two_columns(path, 0)
    if not rows:
        fail(f"No number pairs read: {path}")
    return sum(float(y) for _x, y in rows)


def auto_pair_input_files(
    input_dir: str,
    named_sample: Optional[str] = None,
    named_background: Optional[str] = None,
) -> Optional[Tuple[str, str]]:
    """Rollen zuordnen, ohne dass die Dateien sample.csv/background.csv heissen:
    liegen genau zwei brauchbare CSV-Dateien im INPUT-Ordner, ist das Spektrum
    mit den hoeheren Gesamtcounts das Sample, das andere der Background.
    Datein, die schon sample.csv / background.csv heissen, behalten ihre Rolle."""
    fixed_sample = named_sample
    fixed_background = named_background
    rest = [
        p for p in input_candidates(input_dir)
        if os.path.realpath(p) not in {
            os.path.realpath(p) for p in (fixed_sample, fixed_background) if p
        }
    ]
    if fixed_sample and fixed_background:
        return fixed_sample, fixed_background
    if fixed_sample or fixed_background:
        if len(rest) != 1:
            return None
        other = rest[0]
        return (fixed_sample, other) if fixed_sample else (other, fixed_background)
    if len(rest) != 2:
        return None
    first, second = rest
    total_first = spectrum_total(first)
    total_second = spectrum_total(second)
    sample, background = (first, second) if total_first >= total_second else (second, first)
    print(
        "No sample.csv/background.csv - the roles are detected from the total counts:"
    )
    print(
        f"  sample     : {_input_label(sample, input_dir)}   Gesamtcounts {spectrum_total(sample):.0f}"
    )
    print(
        f"  background : {_input_label(background, input_dir)}   total counts {spectrum_total(background):.0f}"
    )
    low = min(total_first, total_second)
    high = max(total_first, total_second)
    if low > 0 and high < 1.1 * low:
        print(
            "  WARNING: both spectra have nearly the same number of counts - "
            "the role assignment is uncertain."
        )
    print(
        "  If that assignment is wrong: name the files sample.csv / background.csv "
        "or give both paths as arguments (sample background)."
    )
    return sample, background


def resolve_input_path(name: str, input_dir: str) -> Optional[str]:
    """Dateinamen so auflösen, wie sie typischerweise gestartet werden:
    'sample.csv' (nackt, aus dem Startskript), 'INPUT/sample.csv', ein Pfad
    oder ein absoluter Pfad. Gesucht wird erst aktuell, dann im INPUT-Ordner,
    dann neben dem Skript - Gross-/Kleinschreibung egal."""
    raw = str(name or "").strip()
    if not raw:
        return None
    base = os.path.basename(raw)
    cands: List[str] = [os.path.abspath(raw)]
    if os.sep not in raw:
        cands += [
            os.path.join(input_dir, base),
            os.path.join(script_dir(), base),
            os.path.join(script_dir(), "INPUT", base),
        ]
    for cand in cands:
        if os.path.isfile(cand):
            return cand
    for cand in cands:
        found = _ci_lookup(cand)
        if found:
            return found
    return None


def _input_label(path: Optional[str], input_dir: str) -> str:
    """Kurze Anzeige: INPUT/sample.csv statt des vollen Pfades."""
    if not path:
        return "?"
    real_dir = os.path.realpath(input_dir)
    real_path = os.path.realpath(path)
    if _is_under(real_path, real_dir):
        return "INPUT/" + os.path.relpath(real_path, real_dir)
    return path


def confirm_input_files(
    sample_path: Optional[str],
    background_path: Optional[str],
    input_dir: str,
    auto: bool = False,
) -> None:
    """Die gewohnte Benutzerabfrage: liegen die Spektren schon im INPUT-Ordner?
    Sie wird auch dann gestellt, wenn (noch) nichts gefunden wurde - dann weiss
    der Benutzer zumindest, wohin die Dateien gehoeren."""
    if not sys.stdin.isatty():
        return
    both = "both spectra (roles detected automatically)" if auto else "sample.csv and background.csv"
    if sample_path and background_path:
        question = f"Are {both} in the INPUT folder? [Y/N] "
    else:
        missing = []
        if sample_path is None:
            missing.append("sample.csv")
        if background_path is None:
            missing.append("background.csv")
        question = (
            f"Are {both} in the INPUT folder? [Y/N] "
            f"(missing: {', '.join(missing)}) "
        )
    if not _ask_yes_no(question):
        fail(
            f"Aborted: sample/background are not in the INPUT folder {input_dir}. "
            "Please put both files there (upper/lower case does not matter)."
        )


def prepare_input_files(input_dir: str) -> Tuple[str, str]:
    named_sample = _ci_lookup(os.path.join(input_dir, "sample.csv"))
    named_background = _ci_lookup(os.path.join(input_dir, "background.csv"))
    sample_path = named_sample
    background_path = named_background
    auto_used = False
    if sample_path is None or background_path is None:
        # Neu: die Dateien muessen nicht mehr sample.csv / background.csv heissen.
        # Liegen genau zwei brauchbare CSV-Dateien im INPUT-Ordner, entscheidet
        # die Gesamtcount-Zahl (mehr Counts = sample, weniger = background).
        pair = auto_pair_input_files(
            input_dir, named_sample=named_sample, named_background=named_background
        )
        if pair is None:
            cand = input_candidates(input_dir)
            hint = (
                "The INPUT folder holds: " + ", ".join(_input_label(p, input_dir) for p in cand)
                if cand else "The INPUT folder holds no .csv file at all"
            )
            fail(
                f"In the INPUT folder {input_dir} neither sample.csv nor background.csv "
                f"(upper/lower case does not matter) was found. {hint}. "
                "Please put exactly two spectra there (the roles are then detected "
                "automatically) or name the files sample.csv / background.csv."
            )
        sample_path, background_path = pair
        auto_used = True
    confirm_input_files(sample_path, background_path, input_dir, auto=auto_used)
    if not auto_used:
        print(
            f"Using INPUT: {_input_label(background_path, input_dir)} and "
            f"{_input_label(sample_path, input_dir)}"
        )
    return sample_path, background_path


def save_console_report_pages(
    pdf_pages: Optional[object],
    console_lines: List[str],
    width: int = 1200,
    height: int = 650,
    dpi: int = 160,
) -> int:
    """Appends the console summary (calibration, foreign peaks, Compton
    pattern, auto grid, GHOST) as text page(s) to the end of the PDF. The
    console writes English already, so the lines are used as they are.
    Returns the number of report pages."""
    if pdf_pages is None or not HAS_MATPLOTLIB or not console_lines:
        return 0
    keep_re = re.compile(
        r"---|Calibration|GHOST|Auto-grid|Compton|Backscatter"
        r"|Foreign peak|suggestion|Overview|core RMS|MatchingScore"
        r"|Offset applied|Requirements|Peak mark"
        r"|axis correction|strongest anchor|anchor without|anchors that do not"
        r"|Offset supported by")
    report: List[str] = []
    in_sec = False
    for ln in console_lines:
        if keep_re.search(ln):
            report.append(ln)
            in_sec = True
        elif in_sec and (ln.startswith("  ") or ln.startswith("\t")) and ln.strip():
            report.append(ln)
        elif in_sec and not ln.strip():
            report.append("")
        elif ln.strip():
            in_sec = False
    while report and not report[-1].strip():
        report.pop()
    out_lines: List[str] = []
    for ln in report:
        if ln.strip() or (out_lines and out_lines[-1].strip()):
            out_lines.append(ln)         # too wide lines are wrapped, not cut
    if not out_lines:
        return 0
    # Quellenangabe am Ende des Berichts: die Zahlen des Berichts stammen aus
    # den Referenztabellen, die Nennung ist Teil ihrer Lizenzbedingungen.
    out_lines.append("")
    out_lines.append("--- Sources")
    out_lines.append("  Nuclide data: BIPM - Table of Radionuclides (Monographie BIPM-5, volumes 1-8)")
    out_lines.append("  and ICRP publications; see DATA_SOURCES.txt. No BIPM endorsement implied.")
    # Zeile fuer Zeile mit festem, ausgerechnetem Vorschub: was nicht auf die
    # Seite passt, wird umgebrochen (nicht abgeschnitten) und auf der naechsten
    # Seite weitergeschrieben. Zu breite Zeilen liefen frueher ueber den
    # Blattrand hinaus, zu viele Zeilen ueber den unteren Rand.
    fs = 6.8
    line_spacing = 1.35
    fig_w_pt = (width / float(dpi)) * 72.0
    fig_h_pt = (height / float(dpi)) * 72.0
    line_pt = fs * 1.2 * line_spacing                 # wirklicher Zeilenabstand
    chars = max(40, int((fig_w_pt * 0.965) / (0.6 * fs)))
    wrapped: List[str] = []
    for ln in out_lines:
        if not ln.strip():
            if wrapped and wrapped[-1].strip():
                wrapped.append("")
            continue
        wrapped.extend(textwrap.wrap(ln, width=chars) or [ln])
    if not wrapped:
        return 0
    top_pt = 0.925 * fig_h_pt        # erste Textzeile
    bottom_pt = 0.055 * fig_h_pt     # unterster erlaubter Zeilenanfang
    note_pt = 3.0 * line_pt          # Platz fuer Kopf-/Fusszeile pro Seite
    per_page = max(6, int((top_pt - bottom_pt - note_pt) / line_pt))
    chunks = [wrapped[i:i + per_page] for i in range(0, len(wrapped), per_page)]
    n_pages = 0
    for pi, chunk in enumerate(chunks, start=1):
        fig, ax = plt.subplots(figsize=(width / 100.0, height / 100.0), dpi=dpi)
        ax.set_axis_off()
        head = ("Console report: calibration / foreign peaks / Compton pattern"
                + (f"  (page {pi}/{len(chunks)})" if len(chunks) > 1 else ""))
        ax.text(0.015, 0.972, head, fontsize=9, family="monospace",
                va="top", fontweight="bold")
        y = top_pt / fig_h_pt
        for ln in chunk:
            if ln:
                ax.text(0.015, y, ln, fontsize=fs, family="monospace",
                        va="top", linespacing=line_spacing)
            y -= line_pt / fig_h_pt
        if len(chunks) > 1 and pi < len(chunks):
            ax.text(0.015, 0.035, f"... continued on page {pi + 1} of {len(chunks)}",
                    fontsize=7, family="monospace", va="top", color="#555555")
        pdf_pages.savefig(fig)
        plt.close(fig)
        n_pages += 1
    return n_pages


def chain_scheme_highlights(
    chain_key: str,
    variant: str,
) -> Tuple[Dict[str, bool], Dict[str, Tuple[float, float]]]:
    """Fuer die Schema-Seite: welche Nuklide der Variante hat Linien in der
    Auswertung, und welche davon ist ihre staerkste Linie (keV, Relativamp.)."""
    fitted: Dict[str, bool] = {}
    strong: Dict[str, Tuple[float, float]] = {}
    for name, energy, amp in chain_lines(chain_key, variant):
        key = str(name).lower()
        fitted[key] = True
        if key not in strong or float(amp) > strong[key][1]:
            strong[key] = (float(energy), float(amp))
    return fitted, strong


def append_chain_scheme_pages(
    chain_specs: Optional[List[Tuple[str, str]]],
    pdf_pages: Optional[object],
    plot_dir: str,
    plot_stem: str,
    fmt: str,
    width: int,
    height: int,
    identified: Optional[List[str]] = None,
) -> int:
    """Eine Schema-Seite pro gewaehlter Zerfallsreihe, direkt nach den
    Spektrum-Seiten: dominante Kette inkl. Nuklide ohne Gamma-Linien, die
    Gamma-Nuklide dieser Variante leuchtend markiert (chain_schemes.py).

    identified (V0.26, Nutzer-Wunsch fuer den interaktiven Report): Liste
    von Nuklid-Keys, die im Spektrum WIRKLICH annotiert (markiert) wurden.
    Ist sie uebergeben, werden nur diese Nuklide golden umrandet (leere
    Liste = keine Umrandung); ohne den Parameter gilt der bisherige Modus
    (alle Gamma-Nuklide der Auswertung dieser Variante leuchten)."""
    if not chain_specs:
        return 0
    if CHAIN_SCHEMES_MODULE is None:
        print("Chain scheme page skipped: chain_schemes.py is missing in the project folder.",
              file=sys.stderr)
        return 0
    if not HAS_MATPLOTLIB:
        print("Chain scheme page skipped: it needs matplotlib.",
              file=sys.stderr)
        return 0
    count = 0
    for ck, cv in chain_specs:
        key = str(ck or "").strip().lower()
        if not CHAIN_SCHEMES_MODULE.has_scheme(key):
            print(f"Chain scheme page skipped: no scheme is stored yet for {nuclide_label(key)}.")
            continue
        if identified is None:
            fitted, strong = chain_scheme_highlights(key, cv)
        else:
            # V0.26: nur die im Spektrum annotierten Nuklide golden umranden.
            fitted = {str(k).strip().lower(): True for k in identified if str(k).strip()}
            strong = {}
        series = (CHAIN_DISPLAY_NAMES_EN.get(key)
                  or CHAIN_SCHEMES_MODULE.scheme_series_label(key))
        variant_en = CHAIN_VARIANT_LABELS_EN.get(cv, cv or "")
        out_path = None
        if pdf_pages is None:
            out_path = os.path.join(plot_dir, f"{plot_stem}_chain_{key}.{fmt}")
        try:
            written = CHAIN_SCHEMES_MODULE.save_chain_scheme_page(
                key, cv,
                pdf_pages=pdf_pages, out_path=out_path,
                width=int(width), height=int(height), dpi=160,
                dark=(PLOT_MODE == "dark"),
                highlight=fitted, strongest_lines=strong,
                series_label=series, variant_label=variant_en,
            )
        except Exception as exc:
            print(f"Chain scheme page failed ({key}): {exc}",
                  file=sys.stderr)
            continue
        if written:
            count += 1
            if pdf_pages is not None:
                if identified is None:
                    what = (f"{len(fitted)} nuclides marked with "
                            f"gamma lines")
                else:
                    what = (f"{len(fitted)} nuclides identified in the "
                            f"spectrum marked")
                print(f"Chain scheme page added: {series} "
                      f"[{variant_en}] - {what}")
            else:
                print(f"Chain scheme written: {out_path}")
    return count


def append_nuclide_scheme_pages(
    nuclide_keys: List[str],
    pdf_pages: Optional[object],
    plot_dir: str,
    plot_stem: str,
    fmt: str,
    width: int,
    height: int,
) -> int:
    """Reduced Decay-Scheme pro gewaehltem Einzelnuklid, direkt nach den
    Spektrum-Seiten (nuclide_schemes.py). Immer ein Schema pro Seite - ein
    Nuklid, eine Seite (zwei Schemata nebeneinander ueberdecken ihre
    Beschriftungen)."""
    keys = [str(k or "").strip().lower() for k in (nuclide_keys or [])]
    keys = [k for k in keys if k]
    if not keys:
        return 0
    if NUCLIDE_SCHEMES_MODULE is None:
        print("Nuclide scheme skipped: nuclide_schemes.py is missing from the "
              "project folder.", file=sys.stderr)
        return 0
    if not HAS_MATPLOTLIB:
        print("Nuclide scheme skipped: matplotlib is required for it.",
              file=sys.stderr)
        return 0
    drawable = [k for k in keys if NUCLIDE_SCHEMES_MODULE.has_nuclide_scheme(k)]
    for k in keys:
        if k not in drawable:
            why = NUCLIDE_SCHEMES_MODULE.nuclide_scheme_note(k)
            print(f"Nuclide scheme skipped: {nuclide_label(k)}"
                  + (f" - {why}" if why else " - no scheme stored."))
    if not drawable:
        return 0
    engine_lines = {k: list(NUCLIDES.get(k, [])) for k in drawable}
    out_path = None
    if pdf_pages is None:
        out_path = os.path.join(plot_dir, f"{plot_stem}_scheme.{fmt}")
    try:
        pages = NUCLIDE_SCHEMES_MODULE.save_nuclide_scheme_pages(
            drawable,
            pdf_pages=pdf_pages, out_path=out_path,
            width=int(width), height=int(height), dpi=160,
            dark=(PLOT_MODE == "dark"),
            engine_lines=engine_lines,
        )
    except Exception as exc:
        print(f"Nuclide scheme page failed: {exc}", file=sys.stderr)
        return 0
    if pages:
        approx = sum(1 for k in drawable
                     if NUCLIDE_SCHEMES_MODULE.nuclide_is_reviewed(k))
        print(f"Nuclide scheme page(s) added ({pages}) for "
              f"{', '.join(nuclide_label(k) for k in drawable)}"
              + (f"  [{approx} scheme(s) with approximate levels]" if approx else ""))
    return int(pages or 0)


COMPTON_MIN_LINE_KEV: float = 350.0

# V0.21: ein deutlicher Peak, der auf der nachgewiesenen Compton-Kante oder dem
# Backscatter-Buckel sitzt, ist damit schon benannt - er bekommt keine zweite
# 'NA'-Markierung. Dieselbe Weite wie 'von einer gewaehlten Linie erklaert'
# (0,75 Peakbreiten), mit einem Sockel, damit eine schmale Kante nicht gleich
# jeden Nachbarn schluckt (--no-compton-owns-foreign stellt die alte doppelte
# Markierung wieder her).
COMPTON_OWN_NA_MIN_KEV: float = 8.0
COMPTON_OWN_NA_FWHM: float = 0.75


def _compton_line_candidates(
    nuclide_keys: List[str],
    chain_specs: Optional[List[Tuple[str, str]]],
    args: argparse.Namespace,
) -> List[Tuple[str, float, float]]:
    """Kandidaten fuer die Compton-Analyse: (Nuklid, Linie in keV, Relativintensitaet).

    Standard: genau ein gewaehltes Nuklid mit genau einer Gamma-Linie ueber
    COMPTON_MIN_LINE_KEV (Cs137, K40, Kr85 - Cs137 trotz seiner BaX-Linie).
    Mit --compton-force (GUI-Haerkchen 'Compton analysis') werden auch
    bei mehrfacher Nuklidauswahl oder gewaehlter Zerfallsreihe Kandidaten
    zugelassen - welche Linie schliesslich ausgewertet wird, entscheidet das
    Spektrum selbst (Peak-SNR, siehe main), nicht die Reihenfolge der Auswahl.
    """
    if not nuclide_keys and not chain_specs:
        return []
    if not bool(getattr(args, "compton_force", False)):
        if chain_specs or len(nuclide_keys) != 1:
            return []
        key0 = str(nuclide_keys[0])
        # Compton-Analyse braucht die Gamma-Linie des Nuklids. Roentgenlinien des
        # Zerfalls (Cs137: BaX bei 37 keV) sind keine Compton-Kandidaten - eine
        # einzelne Cs137-Wahl behaelt ihre Compton-Analyse auf 661,7 keV, auch mit
        # der zweiten Linie.
        gamma_lines = [float(e) for e in (NUCLIDES.get(key0) or [])
                       if float(e) >= COMPTON_MIN_LINE_KEV]
        if len(gamma_lines) != 1:
            return []
        return [(key0, gamma_lines[0], 1.0)]

    out: List[Tuple[str, float, float]] = []
    for key in nuclide_keys:
        amps = NUCLIDE_RELAMP.get(key)
        pairs = ([(float(e), float(a)) for e, a in amps] if amps
                 else [(float(e), 1.0) for e in NUCLIDES.get(key, [])])
        for e, a in pairs:
            if e >= COMPTON_MIN_LINE_KEV:
                out.append((str(key), e, a))
    for ck, cv in (chain_specs or []):
        for name, e, a in chain_lines(ck, cv):
            if float(e) >= COMPTON_MIN_LINE_KEV:
                out.append((str(name).lower(), float(e), float(a)))
    out.sort(key=lambda c: (-c[2], -c[1]))
    return out


# --- Name of the result PDF -------------------------------------------------

PDF_NAME_DATE_FORMAT = "%Y-%m-%d"   # sortable: the newest run sorts last
PDF_NAME_MAX_NUCLIDES = 6           # more nuclides -> "...+7" instead of a long name
PDF_NAME_MAX_LEN = 120              # upper limit for the whole file name


def build_result_pdf_stem(
    nuclide_keys: List[str],
    chain_specs: List[Tuple[str, str]],
    auto_mode: bool = False,
    when: Optional[datetime.datetime] = None,
) -> str:
    """File name for the result PDF: date, mode, then - only for manual/auto -
    the selected nuclides and the chain.

    2026-12-11_manual.pdf                     (plain peak search, nothing chosen)
    2026-12-11_manual_K40_U238-sec.pdf        (manual overlay with a selection)
    2026-12-11_auto.pdf                       (AutomaticDetect, indication only)
    The mode names how the run was driven: "manual" (Manual overlay - nuclides and
    chains chosen in the window) or "auto" (AutomaticDetect). Interactive mode names
    its PDF separately ("<date>_interactive") and is not built here. The chain part
    names the series and - when it is not the standard variant - the variant too
    (U238-chem-sptd). Characters that bother file systems or a shell are replaced by
    a dash, and a very long selection is shortened.
    """
    stamp = (when or datetime.datetime.now()).strftime(PDF_NAME_DATE_FORMAT)

    keys: List[str] = []
    for k in (nuclide_keys or []):
        text = str(k or "").strip().lower()
        if text and text not in keys:
            keys.append(text)
    nuclides = ""
    if keys:
        shown = [nuclide_label(k) or k for k in keys[:PDF_NAME_MAX_NUCLIDES]]
        rest = len(keys) - len(shown)
        if rest > 0:
            shown.append(f"{rest}more")   # keep the name short but honest
        nuclides = "+".join(shown)

    chains: List[str] = []
    for ck, cv in (chain_specs or []):
        label = nuclide_label(str(ck or "").strip()) or str(ck or "").strip()
        variant = str(cv or "default").strip()
        if variant and variant != "default":
            label = f"{label}-{chain_variant_short(variant)}"
        if label and label not in chains:
            chains.append(label)
    chain = "+".join(chains)

    parts = [stamp, "auto" if auto_mode else "manual"]
    if nuclides:
        parts.append(nuclides)
    if chain:
        parts.append(chain)
    stem = "_".join(parts)
    stem = re.sub(r"[^A-Za-z0-9._+-]+", "-", stem).strip("._-")
    if len(stem) > PDF_NAME_MAX_LEN:
        stem = stem[:PDF_NAME_MAX_LEN].strip("._-+")
    return stem or stamp


# ---------------------------------------------------------------------------
# V0.23 - Interactive mode: the user reads the spectrum with the mouse.
#
# The window (gui/hard_subtract_gui.py, class InteractiveModeWindow) lets the
# user hover the net spectrum, mark signals with the left mouse button
# ("NA1", "NA2", ...), assign a nuclide from the integrated database - or type
# one in as an override - and calibrate the axis on the assigned lines
# (crowbar method: one anchor = offset, two = linear, three+ = polynomial).
# Everything the engine needs for the report is packed in one JSON spec by the
# window; --interactive <spec> turns this file into the PDF.
# ---------------------------------------------------------------------------

INTERACTIVE_SMOOTH_WINDOW = AUTO_DETECT_SMOOTH   # census smoothing of the hover window
INTERACTIVE_CALIB_MAX_DEGREE = CALIB_MANUAL_MULTI_MAX_DEGREE


def interactive_line_index() -> List[Tuple[float, str, float, str]]:
    """(line energy, nuclide key, relative strength 0..1, label override) of
    every known single nuclide, sorted by energy - built once, the hover
    lookup is a bisect. Chain members are in the list on purpose (a chain
    line can be the answer); the chains themselves are answered by
    interactive_chain_hints. The label override names the X-ray lines the way
    the manual pages name them: the 37.3 keV line of cs137 is Barium K
    radiation, shown as "Ba-X" (NUCLIDE_XRAY_LINE_NAMES) - the key stays
    cs137 so selection and calibration stay on the real nuclide."""
    cache = getattr(interactive_line_index, "_cache", None)
    if cache is None:
        rows: List[Tuple[float, str, float, str]] = []
        for key in sorted(NUCLIDES.keys(), key=str.lower):
            if key in DECAY_CHAINS:
                continue
            try:
                lines = auto_detect_nuclide_lines(key)
            except Exception:
                lines = []
            xrays = tuple(NUCLIDE_XRAY_COMPLEMENTS.get(key) or ())
            xname = str(NUCLIDE_XRAY_LINE_NAMES.get(key) or "")
            for e, a in lines:
                ef = float(e)
                lbl = ""
                if xname and any(abs(ef - float(x)) <= 1.0 for x in xrays):
                    lbl = xname
                rows.append((ef, key, float(a), lbl))
        rows.sort(key=lambda t: t[0])
        cache = (rows, [r[0] for r in rows])
        interactive_line_index._cache = cache
    return cache  # type: ignore[return-value]


def interactive_window_keV(energy: float, model: Optional[ResolutionModel]) -> float:
    """Match window for one hovered energy, same recipe as the Auto Detect
    window (auto_detect_match_window) but without a measured peak: the
    resolution model at this energy, bounded like the engine does."""
    e = max(float(energy), 1.0)
    f_model = (model.fwhm(e) if model is not None else None) or 0.0
    f = f_model or 4.0
    floor = AUTO_TOLERANCE_SPAN * e
    if f_model > 0.0:
        floor = max(floor, AUTO_MATCH_MIN_WIDTH_SHARE * f)
    return max(2.0, min(AUTO_MATCH_FWHM_FACTOR * f, AUTO_TOLERANCE_MAX, floor))


def interactive_candidates_at(energy: float, model: Optional[ResolutionModel],
                              limit: int = 6) -> List[Dict[str, object]]:
    """What one signal could be, best first, score 0..100.

    Score from the two ingredients the Auto Detect match uses - the match
    window (resolution model at this energy) and the relative line strength:
    55 x position quality inside the window + 45 x strength. Position leads:
    the hovered energy is what we ask about; a strong line 15 keV away must
    not bury the weak line that sits exactly on the signal (Ac228 338.3 in a
    Th232 spectrum). A light single-peak variant (no fingerprint, no
    completeness): the hover box only offers, the user decides."""
    e = float(energy)
    if e <= 0.0:
        return []
    w = interactive_window_keV(e, model)
    rows, xs = interactive_line_index()
    i = bisect.bisect_left(xs, e - w)
    best: Dict[str, Dict[str, object]] = {}
    for j in range(i, len(rows)):
        le, key, amp, lbl_over = rows[j]
        d = le - e
        if d > w:
            break
        if abs(d) <= w:
            # per nuclide the NEAREST line in the window wins - a nuclide with
            # two lines inside one match window must not be judged by the
            # farther one (wrong line, wrong delta, wrong score)
            old = best.get(key)
            if old is None or abs(d) < abs(float(old["delta"])):
                pos = max(0.0, 1.0 - abs(d) / w)
                best[key] = {
                    "nuclide": key,
                    "label": lbl_over or nuclide_label(key), "line": le,
                    "amp": amp, "delta": d, "score": 55.0 * pos + 45.0 * amp,
                    "chain": interactive_chain_labels(key),
                }
    out = sorted(best.values(), key=lambda c: (-float(c["score"]), float(c["delta"])))
    return out[:max(1, int(limit))]


def interactive_nuclide_lines(key: str) -> List[Tuple[float, float]]:
    """Line list for the override preview of one nuclide (window side)."""
    try:
        return auto_detect_nuclide_lines(key)
    except Exception:
        return []


def interactive_chain_labels(key: str, limit: int = 2) -> str:
    """Compact names of the decay chain(s) a nuclide belongs to ('Th232'),
    '' when it is no chain member. Read from the chain line lists via
    auto_detect_chain_member_of - the membership table the Auto Detect uses.
    The interactive window names chain members as such in its candidate
    lists (e.g. Pb212 in a Th232 spectrum)."""
    try:
        table = auto_detect_chain_member_of()
    except Exception:
        return ""
    out: List[str] = []
    for ck, _cv in table.get(str(key), []):
        lbl = CHAIN_DISPLAY_NAMES_EN.get(str(ck), str(ck))
        if lbl not in out:
            out.append(lbl)
        if len(out) >= max(1, int(limit)):
            break
    return ", ".join(out)


def interactive_fit_calibration(
    anchors: List[Tuple[float, float]],
) -> Optional[Dict[str, object]]:
    """Axis fit from the user's calibration anchors (measured x, line keV).

    Crowbar rule of V0.23: one anchor -> constant offset, two -> straight
    line, three or more -> polynomial (degree capped by the engine's manual
    limit). Unlike the automatic anchors there is NO plausibility rejection:
    the user knows the sample, the guard is the degree cap alone."""
    pts = sorted((float(a), float(b)) for a, b in anchors)
    n = len(pts)
    if n == 0:
        return None
    if n == 1:
        return {"degree": 0, "coef": [pts[0][1] - pts[0][0]],
                "model": "interactive: constant offset", "anchors": pts}
    deg = 1 if n == 2 else min(2, int(INTERACTIVE_CALIB_MAX_DEGREE))
    coef = _polyfit_wls([(x, e, 1.0) for x, e in pts], deg)
    if coef is None:
        return None
    name = ("interactive: linear (gain + offset)" if deg == 1
            else f"interactive: polynomial degree {deg}")
    # the anchor span: the polynomial is only trusted INSIDE it; outside the
    # axis continues linearly with the local slope (see interactive_apply_fit)
    # - a quadratic fitted over a few hundred keV runs wild when extrapolated
    # to the axis edges and bends the whole spectrum there
    return {"degree": deg, "coef": coef, "model": name, "anchors": pts,
            "x_lo": pts[0][0], "x_hi": pts[-1][0]}


def _poly_deriv(coef: List[float], x: float) -> float:
    # d/dx of sum c_k x^k = sum k*c_k x^(k-1): the coefficients shift DOWN
    # one power (no leading zero - that would shift the powers up)
    dcoef = [i * c for i, c in enumerate(coef)][1:]
    return _poly_eval(dcoef, x) if dcoef else 0.0


def interactive_apply_fit(fit: Optional[Dict[str, object]], x: float) -> float:
    """Corrected energy on the current axis (raw energy -> calibrated).

    Polynomial fits stay inside the anchor span; outside it the curve is
    continued linearly with the local slope at the span edge - a quadratic
    from a few anchors would otherwise bend the spectrum at the axis edges
    (the 'umgebogen' bug, 10.12.2026)."""
    if not fit:
        return float(x)
    coef = fit.get("coef") or [0.0]
    deg = int(fit.get("degree", 0))
    if deg == 0:
        return float(x) + float(coef[0])
    x = float(x)
    x_lo = fit.get("x_lo")
    x_hi = fit.get("x_hi")
    if x_lo is not None and x_hi is not None:
        x_lo = float(x_lo)
        x_hi = float(x_hi)
        if x < x_lo:
            return (_poly_eval(coef, x_lo)
                    + _poly_deriv(coef, x_lo) * (x - x_lo))
        if x > x_hi:
            return (_poly_eval(coef, x_hi)
                    + _poly_deriv(coef, x_hi) * (x - x_hi))
    return _poly_eval(coef, x)


def interactive_invert_fit(fit: Optional[Dict[str, object]], corrected: float,
                           lo: float, hi: float) -> float:
    """Raw energy belonging to a corrected one (the click lands on the
    calibrated axis; the mark stores the raw position)."""
    if not fit:
        return float(corrected)
    if int(fit.get("degree", 0)) == 0:
        return float(corrected) - float((fit.get("coef") or [0.0])[0])
    lo_f, hi_f = float(lo), float(hi)
    for _ in range(60):
        mid = 0.5 * (lo_f + hi_f)
        if interactive_apply_fit(fit, mid) < corrected:
            lo_f = mid
        else:
            hi_f = mid
    return 0.5 * (lo_f + hi_f)


def interactive_chain_hints(
    peaks: List[Dict[str, float]],
    model: Optional[ResolutionModel],
    axis_lo: float,
    axis_hi: float,
) -> Dict[int, List[Tuple[str, float, List[str]]]]:
    """peak index -> [(chain label, score, [NA ids of the matched peaks])].

    The Auto Detect fingerprint machinery, answered per peak: the inventory's
    chains are matched once, then every matched peak carries the hint of the
    series it belongs to. Used by the hover box of the interactive window."""
    for i, p in enumerate(peaks, start=1):
        p.setdefault("na_id", f"NA{i}")
    hints: Dict[int, List[Tuple[str, float, List[str]]]] = {}
    try:
        chains, _nucl, _skip = auto_detect_candidates(peaks, model, axis_lo, axis_hi)
    except Exception:
        chains = []
    for cand in chains:
        key = str(cand.get("key") or "")
        var = str(cand.get("variant") or "")
        try:
            score = float(auto_detect_effective(cand)[0])
        except Exception:
            score = 0.0
        # The candidates' own "matched" list is the greedy-owner-filtered one
        # (auto_detect_score_candidate rewrites it: a single nuclide can claim
        # a peak away from the series), so the hint recomputes the RAW match
        # of the chain - what the fingerprint actually reaches here.
        try:
            lines2 = [(float(e), float(a)) for _n, e, a in chain_lines(key, var)]
            groups = auto_detect_line_groups(
                lines2, model, axis_lo, axis_hi,
                xray_lines=list(NUCLIDE_XRAY_COMPLEMENTS.get(key) or []),
                strong_signals=chain_strong_signals(key, var))
            res_raw = auto_detect_match_peaks(groups, peaks, model,
                                              fingerprint=True)
        except Exception:
            continue
        hits = (list(res_raw.get("matched") or [])
                + list(res_raw.get("in_blob") or []))
        if not hits:
            continue
        if score <= 0.0 and groups:
            # the fingerprint view can zero a candidate on odd spectra; for
            # the hover hint fall back to the share of the chain's strong
            # lines that stand on a peak - same question, plainer measure
            strong_ids = {id(g) for g in groups if auto_group_strong(g)}
            hit_ids = {id(h["group"]) for h in hits
                       if auto_group_strong(h["group"])}
            if strong_ids:
                score = 100.0 * len(hit_ids & strong_ids) / len(strong_ids)
        ids: List[str] = []
        for h in hits:
            pi = int(h["peak_idx"])
            if 0 <= pi < len(peaks):
                nid = str(peaks[pi].get("na_id") or "")
                if nid and nid not in ids:
                    ids.append(nid)
        label = str(cand.get("label") or cand.get("key") or "chain")
        # every line of the series with the NA it stands on: a peak within
        # the match window of the line marks it - the "the chain reaches it
        # too" view of the auto report. The claimed-match list alone was too
        # strict for U238_weak: NA4 (280.7) sits 14.5 keV off Pb214 295.2 and
        # is settled for the chain there, so it must show as a chain signal.
        lines_status: List[Tuple[float, str]] = []
        all_ids: List[str] = list(ids)
        for _nm, le, _amp in chain_lines(key, var):
            le_f = float(le)
            w = interactive_window_keV(le_f, model)
            na = ""
            for i, p in enumerate(peaks):
                pc = float(p.get("x_centroid") or p.get("x") or 0.0)
                nid = str(p.get("na_id") or "")
                if nid and abs(pc - le_f) <= w:
                    na = nid
                    if nid not in all_ids:
                        all_ids.append(nid)
                    break
            lines_status.append((le_f, na))
        # position quality of the strong hits (mean |delta| / window): at NaI
        # resolution two series can score equal (Th232 583.2 sits inside the
        # window of a Bi214 609.3 peak) - the nearer series then wins
        strong_hits = [h for h in hits if auto_group_strong(h["group"])]
        pos_q = 0.0
        if strong_hits:
            pos_q = sum(
                float(h.get("abs_delta", 0.0))
                / max(float(h.get("tol", 1.0)), 1e-9)
                for h in strong_hits) / len(strong_hits)
        for h in hits:
            pi = int(h["peak_idx"])
            if 0 <= pi < len(peaks):
                hints.setdefault(pi, []).append(
                    (label, score, all_ids, pos_q, lines_status))
    # per peak: the series with the HIGHEST score first, no evidence (score
    # 0) left out. A Th232 line that happens to land in the window of a Bi214
    # peak (583.2 vs 609.3) scores low and must never be shown as the match
    # of an U-238 sample - the hover box names the best one, first.
    for pi in list(hints.keys()):
        kept = [t for t in hints[pi] if float(t[1]) > 0.0]
        kept.sort(key=lambda t: (-float(t[1]), float(t[3]) if len(t) > 3 else 0.0))
        if kept:
            hints[pi] = kept
        else:
            del hints[pi]
    return hints


def _interactive_local_stats(
    energies: List[float], ys: List[float], lo: float, hi: float,
) -> Tuple[float, float]:
    """(baseline, sigma) around the window [lo, hi]: the median of the side
    bands next to the signal - the same idea as the baseline estimate of the
    peak search (the bins just left and right of the peak window).

    V0.28 (Nutzer-Bug): the interactive FWHM/ROI evaluation ignored the
    continuum under a signal - a peak sitting on ~39 counts read too narrow.
    """
    n = min(len(energies), len(ys))
    if n < 4:
        return 0.0, 0.0
    energies, ys = energies[:n], ys[:n]
    spacing = median_bin_spacing(energies)
    band = max(hi - lo, 4.0 * spacing)
    left = [ys[i] for i in range(n) if lo - band <= energies[i] < lo]
    right = [ys[i] for i in range(n) if hi < energies[i] <= hi + band]
    side = list(left) + list(right)
    if len(side) < 4:
        side = [ys[i] for i in range(n) if not (lo <= energies[i] <= hi)]
    if len(side) < 4:
        side = list(ys)
    base = median(side)
    sigma = robust_std(side, base)
    return float(base), float(sigma)


def interactive_peak_stats(
    energies: List[float], ys: List[float], x_center: float, radius_keV: float,
    baseline: Optional[float] = None,
) -> Optional[Tuple[float, float, float]]:
    """(centroid, FWHM, ROI counts) of one marked signal around x_center on
    the given series. Parabolic centroid, half-maximum width, ROI = +-1.5 x
    FWHM - the numbers the table of the report prints.

    V0.28: the half-maximum walk subtracts a local baseline (median of the
    side bands around the signal), like the manual/overlay evaluation does -
    before, half was taken of the raw tip and a peak on a continuum read too
    narrow. `baseline` can be handed in (the report computes it once per
    mark); without it, it is estimated here."""
    n = len(energies)
    if n < 3:
        return None
    lo_i = bisect.bisect_left(energies, x_center - radius_keV)
    hi_i = bisect.bisect_right(energies, x_center + radius_keV)
    if hi_i - lo_i < 3:
        return None
    k = max(range(lo_i, hi_i), key=lambda i: ys[i])
    yk = float(ys[k])
    if yk <= 0.0:
        return None
    frac = 0.0
    if 0 < k < n - 1:
        y0, y2 = float(ys[k - 1]), float(ys[k + 1])
        den = y0 - 2.0 * yk + y2
        if abs(den) > 1e-12:
            frac = 0.5 * (y0 - y2) / den
    centroid = energies[k]
    if 0 < k < n - 1:
        centroid = energies[k] + frac * (energies[k + 1] - energies[k])
    if baseline is None:
        base, _sigma = _interactive_local_stats(
            energies, ys, x_center - radius_keV, x_center + radius_keV)
    else:
        base = float(baseline)
    if yk > base:
        half = base + 0.5 * (yk - base)
    else:
        half = 0.5 * yk
    l = k
    while l > 0 and float(ys[l]) > half:
        l -= 1
    r = k
    while r < n - 1 and float(ys[r]) > half:
        r += 1
    fwhm = max(0.0, energies[r] - energies[l])
    span = max(fwhm, 1.0) * 1.5
    roi = sum(float(ys[i]) for i in range(n) if abs(energies[i] - centroid) <= span)
    return centroid, fwhm, roi


def overlay_color_pool(count: int, fixed_colors: List[str],
                       bright: bool = False) -> List[str]:
    """25.12.2026 (Nutzer-Wunsch): Farbpool fuer Overlay-Kurven - 'count'
    Hex-Farben, die KEINE der fixed_colors (Netto/Sample/Hintergrund) wieder-
    holen und die sich untereinander sowie zu den Fixfarben moeglichst weit
    im Farbtonraum auseinanderliegen (greedy max-min-Abstand auf einem 2-
    Grad-Raster). So kommt nie eine Spektrum-Kurve mit einer anderen in
    dieselbe Farbe (Nutzer-Bug: Hintergrund == historisches Spektrum)."""
    import colorsys

    def hue_of(col: str) -> float:
        try:
            r = int(str(col)[1:3], 16) / 255.0
            g = int(str(col)[3:5], 16) / 255.0
            b = int(str(col)[5:7], 16) / 255.0
        except (ValueError, IndexError):
            return -1.0
        h, _s, _v = colorsys.rgb_to_hsv(r, g, b)
        return h * 360.0

    def hue_dist(a: float, b: float) -> float:
        d = abs(a - b) % 360.0
        return min(d, 360.0 - d)

    fixed_h = [hue_of(c) for c in (fixed_colors or [])]
    fixed_h = [h for h in fixed_h if h >= 0.0]
    sat, val = (0.55, 1.0) if bright else (0.85, 0.72)
    cands = list(range(0, 360, 2))

    def fix_score(h: float) -> float:
        if not fixed_h:
            return 180.0
        return min(hue_dist(h, f) for f in fixed_h)

    picked: List[float] = []
    if count > 0:
        # erster Treffer: der Fixfarben am weitesten entfernteste Ton
        picked.append(max(cands, key=lambda h: (fix_score(h), -h)))
        while len(picked) < int(count):
            best = None
            for h in cands:
                if h in picked:
                    continue
                s = min(fix_score(h), min(hue_dist(h, p) for p in picked))
                if best is None or s > best[0]:
                    best = (s, h)
            picked.append(best[1])
    out: List[str] = []
    for h in picked:
        r, g, b = colorsys.hsv_to_rgb((h % 360.0) / 360.0, sat, val)
        out.append("#%02x%02x%02x"
                   % (round(r * 255), round(g * 255), round(b * 255)))
    return out


def overlay_series_color(idx: int, count: int = 30,
                         bright: bool = False) -> str:
    """25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): eigene Farbe pro
    Overlay-Kurve - HSV-Zyklus (gleicher Slot => stabile Farbe, unabhaengig
    davon, wie viele Kurven insgesamt geladen sind). bright=True liefert
    helle Toene fuer dunkle Canvas-/PDF-Hintergruende, bright=False
    saettigte Toene fuer weisse Flaechen. (Fuer den GUI-Pool siehe
    overlay_color_pool - dort werden die Fixfarben gemieden.)"""
    import colorsys
    n = max(1, int(count))
    h = (float(idx) / float(n)) % 1.0
    sat, val = (0.55, 1.0) if bright else (0.85, 0.72)
    r, g, b = colorsys.hsv_to_rgb(h, sat, val)
    return "#%02x%02x%02x" % (round(r * 255), round(g * 255), round(b * 255))


def interactive_report(
    args: argparse.Namespace,
    spec: Dict[str, object],
    console_lines: List[str],
) -> None:
    """The interactive PDF from a mouse session (spec written by the window)."""
    print("\n--- Interactive mode: the user's marked signals ---")
    try:
        s_rows = load_two_columns(str(spec.get("sample") or ""), 0)
        b_rows = load_two_columns(str(spec.get("background") or ""), 0)
    except Exception as exc:
        print(f"Interactive mode: spectra not readable: {exc}", file=sys.stderr)
        return
    n = min(len(s_rows), len(b_rows))
    if n < 8:
        print("Interactive mode: the spectra are too short for a report.",
              file=sys.stderr)
        return
    scale = float(spec.get("scale", 1.0) or 1.0)
    clip_neg = bool(spec.get("clip", True))
    energies: List[float] = []
    nets: List[float] = []
    for i in range(n):
        energies.append(float(s_rows[i][0]))
        # the window's clip checkbox drives this spec: negative net counts
        # clamped to 0 (as in the other modes) or kept, as chosen
        net_v = float(s_rows[i][1]) - scale * float(b_rows[i][1])
        if clip_neg:
            net_v = max(0.0, net_v)
        nets.append(net_v)
    energies, nets = _sorted_series(energies, nets)
    marks = [m for m in (spec.get("marks") or []) if isinstance(m, dict)]

    # OUTPUT: created, never wiped (the spec file lives there as well).
    base_dir = os.path.dirname(os.path.abspath(__file__))
    output_dir = os.path.join(base_dir, "OUTPUT")
    try:
        os.makedirs(output_dir, exist_ok=True)
    except Exception as exc:
        print(f"Interactive mode: OUTPUT not writable: {exc}", file=sys.stderr)
        return
    net_path = os.path.join(output_dir, "net.csv")
    write_csv(net_path, list(zip(energies, nets)))
    print(f"Writing {len(nets)} rows to {net_path}")

    smooth_win = int(float(spec.get("smooth", 0) or 0))
    disp_ys = smooth_counts(nets, smooth_win) if smooth_win > 1 else list(nets)

    anchors = [(float(m.get("x", 0.0)), float(m["line"]))
               for m in marks if m.get("calibrate") and m.get("line") is not None]
    fit = interactive_fit_calibration(anchors)
    corrected = ([interactive_apply_fit(fit, e) for e in energies] if fit
                 else list(energies))
    if fit:
        print(f"Calibration: {fit['model']} "
              f"({len(anchors)} anchor(s): "
              + ", ".join(f"{a[0]:.1f}->{a[1]:.1f} keV" for a in anchors) + ")")
    else:
        print("Calibration: none - the axis is the raw one.")

    model = ResolutionModel(float(args.fwhm_at), float(args.fwhm_ref),
                            float(args.fwhm_exponent))

    annotations: List[Dict[str, object]] = []
    table_rows: List[List[str]] = []
    deg = int(fit.get("degree", 0)) if fit else -1
    calib_short = {0: "offset", 1: "linear"}.get(deg, "raw" if deg < 0 else f"poly{deg}")
    # 22.12. (Nutzer-Wunsch): die Spalte "Best candidates" erscheint nur,
    # wenn Markierungen ohne Nuklid-Auswahl existieren - bei vollstaengiger
    # Auswahl ist sie ueberfluessig.
    has_unassigned = any(not m.get("nuclide") for m in marks)
    for m in sorted(marks, key=lambda d: float(d.get("x", 0.0))):
        na = str(m.get("na") or "NA?")
        cx_raw = float(m.get("x", 0.0))
        cx = interactive_apply_fit(fit, cx_raw)
        radius = max(8.0, 1.5 * (model.fwhm(cx) or 8.0))
        # V0.28: local baseline + sigma around the signal (side bands), used
        # for the baseline-corrected FWHM and for the foot search below.
        base, sigma = _interactive_local_stats(corrected, disp_ys,
                                               cx - radius, cx + radius)
        stats = interactive_peak_stats(corrected, disp_ys, cx, radius,
                                       baseline=base)
        line = m.get("line")
        key = m.get("nuclide") or None
        # V0.23.1: the mark sits exactly at the clicked position (no snap);
        # the stats only supply FWHM and ROI counts around it.
        centroid = cx
        if stats is None:
            fwhm, roi = 0.0, 0.0
        else:
            fwhm, roi = float(stats[1]), float(stats[2])
        delta = (float(line) - centroid) if line is not None else None
        selected = line is not None and key
        lbl = nuclide_label(str(key)) if selected else na
        if selected and line is not None:
            # the Barium K X-ray of Cs-137 is named after the shell that
            # radiates (as on the manual pages): the marker says "Ba-X",
            # not "Cs137" - the nuclide key stays cs137
            xr = tuple(NUCLIDE_XRAY_COMPLEMENTS.get(str(key)) or ())
            xnm = str(NUCLIDE_XRAY_LINE_NAMES.get(str(key)) or "")
            if xnm and any(abs(float(line) - float(x)) <= 1.0 for x in xr):
                lbl = xnm
        if bool(m.get("roi_mode")) and fwhm > 0.0:
            # V0.23: ROI + FWHM representation like the manual overlay mode -
            # the red area (fill_between), the FWHM line and the triangle at
            # the tip come from these annotation fields.
            # V0.28 (Nutzer-Bug): the ROI integrates to the signal FEET with
            # the same estimate_peak_foot the manual/overlay evaluation uses.
            # Before, the ROI was a fixed +-1xFWHM window around the centroid
            # - on a continuum it broke off long before the feet (Cs137 test:
            # 89.9 % of the foot-ROI counts, edges still ~85 counts above the
            # baseline of ~39). The +-FWHM window stays as the fallback for
            # peaks without a findable foot.
            foot_smoothing_eff = (1 if smooth_win > 1
                                  else max(1, int(args.foot_smoothing)))
            li = bisect.bisect_left(corrected, cx - radius)
            hi_i = bisect.bisect_right(corrected, cx + radius)
            peak_i = (max(range(li, hi_i), key=lambda i: disp_ys[i])
                      if hi_i > li else None)
            foot_left, foot_right = (None, None)
            if peak_i is not None:
                foot_left, foot_right = estimate_peak_foot(
                    corrected, disp_ys, peak_i, baseline=base, sigma=sigma,
                    peak_y=float(disp_ys[peak_i]), fwhm=fwhm,
                    foot_fraction=args.foot_fraction,
                    foot_sigma=args.foot_sigma,
                    max_fwhm=args.foot_max_fwhm, confirm=args.foot_confirm,
                    smoothing=foot_smoothing_eff,
                    min_height=args.peak_min_height)
            if (foot_left is not None and foot_right is not None
                    and foot_right > foot_left):
                roi_lo, roi_hi, roi_basis = (float(foot_left),
                                             float(foot_right), "foot")
            else:
                width_roi = max(2.0 * fwhm, 4.0)
                roi_lo = centroid - 0.5 * width_roi
                roi_hi = centroid + 0.5 * width_roi
                roi_basis = "fwhm"
            roi = integrate_roi(corrected, nets, roi_lo, roi_hi)
            peak_y = max([float(v) for i, v in enumerate(nets)
                          if roi_lo <= corrected[i] <= roi_hi] or [0.0])
            annotations.append(make_annotation(
                x=centroid, y=peak_y, detected=True, label=lbl,
                expected_energy=(float(line) if line is not None else None),
                fwhm=fwhm,
                fwhm_left=centroid - 0.5 * fwhm,
                fwhm_right=centroid + 0.5 * fwhm,
                fwhm_half_y=0.5 * peak_y,
                roi_lo=roi_lo, roi_hi=roi_hi, roi_width=roi_hi - roi_lo,
                roi_basis=roi_basis, nuclide_key=(str(key) if key else None)))
            fwhm_txt, roi_txt = f"{fwhm:.1f}", f"{roi:.0f}"
        else:
            # V0.23: simple annotation like Auto Detect - dashed vertical line
            # with the label at its top (foreign + mark_only, the proven
            # Auto Detect combination).
            annotations.append(make_annotation(
                x=centroid, detected=True, mark_only=True, foreign=True,
                label=lbl,
                expected_energy=(float(line) if line is not None else None),
                nuclide_key=(str(key) if key else None)))
            fwhm_txt, roi_txt = "-", "-"
        lit_txt = f"{float(line):.1f}" if line is not None else "-"
        # 22.12. (Nutzer-Wunsch): die NA-Spalte entfaellt (Redundanz) -
        # nicht ausgewaehlte Markierungen stehen in der Signal-Spalte unter
        # ihrem NA-Namen (lbl faellt auf na zurueck), die NA-Information
        # bleibt fuer den Nutzer sichtbar.
        row = [lbl + (" (cal)" if m.get("calibrate") else ""),
               lit_txt,
               f"{centroid:.1f}",
               f"{delta:+.1f}" if delta is not None else "-",
               calib_short, fwhm_txt, roi_txt]
        if has_unassigned:
            if selected:
                row.append("")
            else:
                cands = interactive_candidates_at(centroid, model, limit=3)
                row.append("; ".join(
                    f"{c['label']} {float(c['line']):.1f} ({float(c['score']):.0f}, "
                    f"{float(c['delta']):+.1f})" for c in cands) or "-")
        table_rows.append(row)
    table_cols = ["Signal", "Literatur [keV]", "Centroid [keV]", "Delta [keV]", "Calib",
                  "FWHM [keV]", "ROI counts"]
    if has_unassigned:
        table_cols.append("Best candidates (score, delta keV)")
    table_title = ("Interactive signals   (delta = literature line - centroid; "
                   "Calib = offset / linear / poly; FWHM and ROI only for the "
                   "ROI+FWHM display mode"
                   + ("; an NA without a selection lists its best candidates "
                      "with score" if has_unassigned else "")
                   + ")")
    for m in marks:
        nm = (nuclide_label(str(m["nuclide"])) if m.get("nuclide")
              else "no selection")
        if m.get("nuclide") and m.get("line") is not None:
            xr = tuple(NUCLIDE_XRAY_COMPLEMENTS.get(str(m["nuclide"])) or ())
            xnm = str(NUCLIDE_XRAY_LINE_NAMES.get(str(m["nuclide"])) or "")
            if xnm and any(abs(float(m["line"]) - float(x)) <= 1.0 for x in xr):
                nm = xnm      # the Barium K X-ray reads "Ba-X", not "Cs137"
        print(f"  {m.get('na')}: {nm}"
              f" @ raw {float(m.get('x', 0.0)):.1f} keV"
              + (f", line {float(m['line']):.1f} keV" if m.get("line") is not None else "")
              + (" [calibration anchor]" if m.get("calibrate") else ""))

    if not HAS_MATPLOTLIB:
        print("Interactive mode: matplotlib is missing - no pages, only net.csv.",
              file=sys.stderr)
        return

    stamp = datetime.datetime.now().strftime("%Y-%m-%d")
    stem = f"{stamp}_interactive"
    pdf_path = os.path.join(output_dir, f"{stem}.pdf")
    width = int(args.plot_width)
    height = int(args.plot_height)
    pdf_pages = PdfPages(pdf_path)
    base_title = "Net spectrum - interactive mode"

    def _page(pe, pn, fa, t_cols, t_rows, t_title, suffix, badge,
              y_log=False, overlays=None):
        title = base_title + (suffix or "")
        save_matplotlib_plot(
            pdf_path, pe, pn, fa,
            xlabel="Energy [keV]",
            ylabel=("Net counts (log)" if y_log else "Net counts"),
            width=width, height=height,
            title=title, table_title=t_title, table_cols=t_cols,
            table_rows=t_rows,
            badge=badge, pdf_pages=pdf_pages,
            relamp_bar_frac=0.0, show_relamp=False,
            y_log=y_log, overlays=overlays)

    # 25.12.2026 (Nutzer-Wunsch): die Ueberlagerungen (Checkbox "Sample +
    # background" bzw. "Include loaded historic" in den PDF-preferences)
    # kommen AUF ALLEN Spektrum-Seiten vor (Hauptseite, Ranges, Log-Views) -
    # die frueheren Extra-Seiten dafuer gibt es nicht mehr.
    def _filter_overlays(ovs, lo, hi):
        out = []
        for oe, oy, oc, ol in ovs:
            pairs = [(e, v) for e, v in zip(oe, oy) if lo <= e <= hi]
            if len(pairs) < 2:
                continue
            out.append(([p[0] for p in pairs], [p[1] for p in pairs],
                        oc, ol))
        return out

    # 25.12.2026 (Nutzer-Wunsch): die historischen Spektren ZUERST, weil ihre
    # Farben (aus dem Spec / Fallback-Pool) vor den Sample/Background-
    # Farben feststehen muessen: diese kommen aus einem Pool, der die NET-
    # Farbe und ALLE History-Farben meidet - so teilen sich auf der Seite
    # NIEMALS zwei Spektren dieselbe Linienfarbe.
    ov_hist: List[Tuple[List[float], List[float], str, str]] = []
    hist_used: List[str] = []
    hist_specs = [h for h in (spec.get("hist_spectra") or [])
                  if isinstance(h, dict) and h.get("path")]
    if bool(spec.get("overlay_hist")) and hist_specs:
        for h in hist_specs:
            hp = str(h.get("path") or "")
            hn = str(h.get("name") or os.path.basename(hp))
            try:
                rows = load_two_columns(hp, 0)
            except Exception as exc:
                print(f"Historic spectrum {hn}: not readable: {exc}",
                      file=sys.stderr)
                continue
            he = [float(r[0]) for r in rows]
            hy = [float(r[1]) for r in rows]
            if smooth_win > 1:
                hy = smooth_counts(hy, smooth_win)
            # 25.12.2026 (Nutzer-Wunsch): JEWEILS eigene Kalibrierung dieses
            # Spektrums (spec hist_spectra[].fit), soweit im interaktiven
            # Fenster durchgefuehrt - nicht die Kalibrierung des aktiven
            # Spektrums. Ohne Kalibrierung bleibt die Roh-Achse.
            _hfit = h.get("fit")
            if _hfit:
                he = [interactive_apply_fit(_hfit, e) for e in he]
            _col = str(h.get("color") or "") or overlay_series_color(
                len(ov_hist), max(len(hist_specs), 1),
                bright=(PLOT_MODE == "dark"))
            hist_used.append(_col)
            ov_hist.append((he, hy, _col, hn))

    ov_raw: List[Tuple[List[float], List[float], str, str]] = []
    if bool(spec.get("overlay_raw")):
        m_ = min(len(s_rows), len(b_rows))
        rt_ = sorted(
            ((float(s_rows[i][0]), float(s_rows[i][1]),
              float(b_rows[i][1]))
             for i in range(m_) if math.isfinite(float(s_rows[i][0]))),
            key=lambda t: t[0])
        re_ = [t[0] for t in rt_]
        rs_ = [t[1] for t in rt_]
        rb_ = [t[2] for t in rt_]
        if re_:
            # 25.12.2026 (Nutzer-Wunsch): die Rohspektren gehoeren zur INPUT-
            # Sitzung - sie liegen auf deren JEWEILS eigener Kalibrierung
            # (spec "raw_fit"), soweit im interaktiven Fenster durchgefuehrt;
            # ohne Kalibrierung bleibt die Roh-Achse.
            _raw_fit = spec.get("raw_fit")
            if _raw_fit:
                re_ = [interactive_apply_fit(_raw_fit, e) for e in re_]
            if smooth_win > 1:
                rs_ = smooth_counts(rs_, smooth_win)
                rb_ = smooth_counts(rb_, smooth_win)
            # 25.12.2026 (Nutzer-Bug): Sample/Background durfen NICHT die
            # Farbe der Netto-Kurve (plot_color("#1f77b4")) und keiner der
            # History-Farben haben - Pool meidet beides.
            _net_col = plot_color("#1f77b4")
            _pool = overlay_color_pool(
                2, [_net_col] + hist_used, bright=(PLOT_MODE == "dark"))
            ov_raw.append((re_, rs_, _pool[0],
                           "Sample: " + os.path.basename(
                               str(spec.get("sample") or "sample"))))
            ov_raw.append((re_, rb_, _pool[1],
                           "Background: " + os.path.basename(
                               str(spec.get("background") or "background"))))

    all_overlays = ov_raw + ov_hist

    # 29.12. (Nutzer-Wunsch): Compton-Linien aus dem interaktiven Fenster -
    # Backscatter-Peak (links) + Compton-Kante (rechts) als gestrichelte
    # Senkrechte, dazwischen die Flaeche schraffiert = "Compton Continuum".
    # Gleicher Stil wie im manuellen Overlay (compton_marker / compton_band),
    # dadurch gezeichnet auf der Hauptseite und auf allen Zoom-Seiten, die
    # diese Energien enthalten.
    _cp = spec.get("compton")
    if isinstance(_cp, dict) and _cp.get("x0") is not None \
            and _cp.get("x1") is not None:
        _cx0, _cx1 = float(_cp["x0"]), float(_cp["x1"])
        if _cx1 < _cx0:
            _cx0, _cx1 = _cx1, _cx0

        def _curve_y_at(e_x: float) -> float:
            """Hoehe der (geglaetteten) Kurve bei e_x - nur fuer das y-Feld
            der Annotation (die Senkrechte selbst laeuft ueber die volle
            Hoehe, das Hatch folgt der echten Kurve)."""
            if not corrected or not disp_ys:
                return 0.0
            if e_x <= corrected[0]:
                return float(disp_ys[0])
            if e_x >= corrected[-1]:
                return float(disp_ys[-1])
            import bisect as _bs
            _i = _bs.bisect_left(corrected, e_x)
            if _i <= 0:
                return float(disp_ys[0])
            _xa, _xb = corrected[_i - 1], corrected[_i]
            _t = (e_x - _xa) / (_xb - _xa) if _xb != _xa else 0.0
            return float(disp_ys[_i - 1]) * (1.0 - _t) + float(disp_ys[_i]) * _t

        _ccol = plot_color("#17becf")
        annotations.append(make_annotation(
            x=_cx1, y=_curve_y_at(_cx1), detected=True, mark_only=True,
            color=_ccol, label="Compton Edge %.0f keV" % _cx1,
            compton_band=(_cx0, _cx1), compton_band_owner=True,
            compton_marker=True, compton_band_label="Compton Continuum"))
        annotations.append(make_annotation(
            x=_cx0, y=_curve_y_at(_cx0), detected=True, mark_only=True,
            color=_ccol, label="Backscatter Peak %.0f keV" % _cx0,
            compton_marker=True))

    anns_main = annotations
    _page(corrected, disp_ys, anns_main, table_cols, table_rows, table_title,
          "", "interactive", overlays=all_overlays or None)

    for lo_hi in (spec.get("ranges") or []):
        try:
            lo, hi = float(lo_hi[0]), float(lo_hi[1])
        except Exception:
            continue
        fr = _filter_series_to_range(corrected, disp_ys, anns_main, lo, hi)
        if fr is None:
            print(f"Plot range {lo:g}-{hi:g} keV: no data, skipped.")
            continue
        fe, fn, fa = fr
        _page(fe, fn, fa, [], [], None,
              f"  [Zoom {lo:g}-{hi:g} keV]", "interactive",
              overlays=_filter_overlays(all_overlays, lo, hi) or None)

    # V0.23: the section-5 log checkbox also drives the interactive report -
    # every linear page (main + each zoom) gets its logarithmic twin right
    # after the linear ones, exactly like the manual/auto mode (--log-plot)
    if bool(spec.get("log_plot")):
        _page(corrected, disp_ys, anns_main, [], [], None,
              "  (log view)", "interactive + log", y_log=True,
              overlays=all_overlays or None)
        for lo_hi in (spec.get("ranges") or []):
            try:
                lo, hi = float(lo_hi[0]), float(lo_hi[1])
            except Exception:
                continue
            fr = _filter_series_to_range(corrected, disp_ys, anns_main, lo, hi)
            if fr is None:
                continue
            fe, fn, fa = fr
            _page(fe, fn, fa, [], [], None,
                  f"  [Zoom {lo:g}-{hi:g} keV]  (log view)",
                  "interactive + log", y_log=True,
                  overlays=_filter_overlays(all_overlays, lo, hi) or None)
        print("Log views as extra plot pages (spec log_plot).")

    # 22.12. (Nutzer-Wunsch): Zerfallsschemata im interaktiven Report werden
    # NUR durch die manuelle Auswahl im PDF-preferences-Panel-added (spec
    # scheme_nuclides / scheme_chains) - die automatische Ableitung aus den
    # Markierungen (Nuklide + ihre Ketten, V0.23) ist entfernt. Die Ketten-
    # Variante folgt der spec chain_variants-Wahl, sonst der ersten Variante.
    sel_nuc = [str(k) for k in (spec.get("scheme_nuclides") or [])]
    if sel_nuc:
        try:
            n_nuc = append_nuclide_scheme_pages(
                sel_nuc, pdf_pages, output_dir, stem, "pdf", width, height)
            if n_nuc:
                print(f"Nuclide scheme page(s) in the PDF: {pdf_path}")
        except Exception as exc:
            print(f"Nuclide scheme page failed: {exc}", file=sys.stderr)
    chain_specs: List[Tuple[str, str]] = []
    cv_pref = spec.get("chain_variants") or {}
    for _item in (spec.get("scheme_chains") or []):
        try:
            _ck = str(_item[0])
            _cv = str(_item[1])
        except Exception:
            continue
        if not _ck or any(ck == _ck for ck, _cv2 in chain_specs):
            continue
        variants = chain_variants(_ck)
        pref = str(cv_pref.get(_ck) or "")
        if pref in variants:
            _cv = pref
        elif variants and _cv not in variants:
            _cv = str(variants[0])
        chain_specs.append((_ck, _cv))
    # V0.26 (Nutzer-Wunsch): bei den Ketten-Schemes des interaktiven Reports
    # werden nur die Nuklide golden umrandet, die in DIESEM Spektrum wirklich
    # annotiert (markiert) wurden - nicht alle Gamma-Nuklide der Auswertung
    # der Reihe (das bleibt der Modus von Manual/Auto).
    identified = sorted({str(m.get("nuclide") or "").strip().lower()
                         for m in (spec.get("marks") or [])
                         if isinstance(m, dict) and m.get("nuclide")})
    if chain_specs:
        try:
            n_chain = append_chain_scheme_pages(
                chain_specs, pdf_pages, output_dir, stem, "pdf", width, height,
                identified=identified)
            if n_chain:
                print(f"Chain scheme page(s) added ({n_chain}): {pdf_path}")
        except Exception as exc:
            print(f"Chain scheme page failed: {exc}", file=sys.stderr)
    try:
        save_lines_overview(pdf_path, "pdf", width, height, pdf_pages=pdf_pages)
        print(f"Overview sheet as PDF page(s) added ({pdf_path})")
    except Exception as exc:
        print(f"Overview sheet failed: {exc}", file=sys.stderr)
    print("\nInteractive report: every mark of the window is in the table on page 1, "
          "the chains and reference nuclides as always on their overview page, the "
          "console block below as the last pages.")
    save_console_report_pages(pdf_pages, console_lines, width, height)
    pdf_pages.close()
    print(f"PDF with all plot pages written: {pdf_path}")


def main() -> None:
    args = parse_args()
    if getattr(args, "matrix", False):
        apply_matrix_plot_mode()
    elif getattr(args, "dark", False):
        apply_dark_plot_mode()
    else:
        apply_light_plot_mode()   # GUI laeuft mehrfach im selben Prozess
    # print-Tee: alle Konsolenzeihen fuer den PDF-Konsolen-Report abgreifen.
    console_lines: List[str] = []
    _real_print = builtins.print

    def _tee_print(*pa, **pkw):
        _real_print(*pa, **pkw)
        if pkw.get("file") is sys.stderr:
            return
        if pkw.get("end", "\n") != "\n":
            return
        text = pkw.get("sep", " ").join(str(v) for v in pa)
        for part in text.split("\n"):
            console_lines.append(part)

    builtins.print = _tee_print
    if args.list_nuclides:
        print("Known radionuclides:")
        for key in sorted(NUCLIDES.keys(), key=str.lower):
            amps = NUCLIDE_RELAMP.get(key)
            txt = ", ".join(f"{e:.1f} ({a:.3f})" for e, a in amps) if amps else str(NUCLIDES[key])
            print(f"  {nuclide_label(key):12s} {txt}")
        print("\nKnown decay chains (overlay marking):")
        for key in sorted(manual_chain_keys(), key=str.lower):
            for var in chain_variants(key):
                label = CHAIN_VARIANT_LABELS.get(var, var)
                lines = chain_lines(key, var)
                print(f"  {nuclide_label(key):12s} {var:8s} {label}")
                txt = ", ".join(f"{nuc} {e:.1f} ({a:.3f})" for nuc, e, a in lines)
                print(f"  {'':12s} {'':8s} {txt}")
        return

    if getattr(args, "interactive", None):
        # V0.23: the window packs a mouse session into a JSON spec; the report
        # is built from the user's marks alone - no prompts, no peak search.
        try:
            with open(str(args.interactive), "r", encoding="utf-8") as fh:
                ispec = json.load(fh)
        except Exception as exc:
            fail(f"Interactive spec not readable: {exc}")
            return
        interactive_report(args, ispec, console_lines)
        return

    input_dir = ensure_input_dir(
        announce=not (args.sample and args.background)
    )
    if args.sample and args.background:
        # Explizit angegebene Pfade verwenden (ein Unterordner mit sample.csv
        # und background.csv, oder die nackten Namen aus dem Startskript).
        resolved: List[str] = []
        for name in (args.sample, args.background):
            path = resolve_input_path(str(name), input_dir)
            if path is None:
                fail(
                    f"File not found: {name} "
                    f"(searched in the current folder, in {input_dir} and next to the script)."
                )
            resolved.append(path)
        args.sample, args.background = resolved
        # Fuehren die angegebenen (z. B. nackten) Namen in den INPUT-Ordner,
        # gilt derselbe Fall wie ohne Argumente - inklusive Benutzerabfrage.
        in_input = all(_is_under(p, os.path.realpath(input_dir)) for p in (args.sample, args.background))
        if in_input:
            confirm_input_files(args.sample, args.background, input_dir)
            print(
                f"Input: {_input_label(args.background, input_dir)} and "
                f"{_input_label(args.sample, input_dir)}"
            )
        else:
            print(f"Input: {args.sample} / {args.background}")
    elif args.sample or args.background:
        fail(
            "Please give both paths (sample background) or none "
            "- then INPUT/sample.csv and INPUT/background.csv are read."
        )
    else:
        args.sample, args.background = prepare_input_files(input_dir)
    # OUTPUT liegt im selben Basisordner wie der verwendete INPUT-Ordner
    # (also neben dem Skript, wenn von dort gelesen wird).
    output_dir = os.path.join(os.path.dirname(os.path.abspath(input_dir)), "OUTPUT")
    output_dir = os.path.abspath(output_dir)
    output_dir_real = os.path.realpath(output_dir)
    if any(_is_under(p, output_dir_real) for p in (args.sample, args.background)):
        fail(
            "A sample or background file sits inside the OUTPUT folder. "
            "Please keep the inputs outside OUTPUT, because OUTPUT is recreated on every run."
        )
    try:
        if os.path.islink(output_dir) or os.path.exists(output_dir):
            if os.path.islink(output_dir) or not os.path.isdir(output_dir):
                os.remove(output_dir)
            else:
                shutil.rmtree(output_dir)
        os.makedirs(output_dir, exist_ok=True)
        # OUTPUT is recreated on every run. Its marker file stays, so the folder
        # remains part of the repository even when it holds no results.
        keep_marker = os.path.join(output_dir, ".gitkeep")
        if not os.path.exists(keep_marker):
            with open(keep_marker, "a", encoding="utf-8"):
                pass
    except Exception as exc:
        fail(f"Could not recreate the OUTPUT folder: {exc}")
    out_name = os.path.basename(args.output)
    if not out_name or os.path.isdir(args.output):
        out_name = "net.csv"
    args.output = os.path.join(output_dir, out_name)
    if args.roi_output is not None:
        roi_name = os.path.basename(args.roi_output)
        if not roi_name or os.path.isdir(args.roi_output):
            roi_name = "roi.csv"
        args.roi_output = os.path.join(output_dir, roi_name)

    max_rows = max(0, int(args.max_rows))
    do_annotation = not (args.no_annotation or args.no_peak_search)

    # --- Abfrage: Zerfallsreihe(n) + Variante als Overlay? ---
    # Im Auto-Modus fragt nichts: das Spektrum entscheidet (siehe auto_suggest_spectrum).
    if args.auto_suggest:
        chain_specs = []
        nuclide = "none"
    else:
        chain_specs = ask_decay_chain(args, do_annotation)
        nuclide = ask_nuclide(args, do_annotation, chain_specs)
    plot_ranges = ask_plot_ranges(args)

    sample = load_two_columns(args.sample, max_rows)
    background = load_two_columns(args.background, max_rows)
    if len(sample) != len(background):
        if not args.allow_mismatch:
            fail(
                f"The row counts differ: "
                f"sample={len(sample)}, background={len(background)}. "
                "Continue with --allow-mismatch or adjust --max-rows."
            )
        n = min(len(sample), len(background))
        sample, background = sample[:n], background[:n]
    n = len(sample)
    if n == 0:
        fail("No valid data sets were found.")

    energies: List[float] = []
    nets: List[float] = []
    for i, ((x_s, c_s), (x_b, c_b)) in enumerate(zip(sample, background)):
        net = c_s - args.scale * c_b
        if args.energy_source == "background":
            energy = x_b
        elif args.energy_source == "index":
            energy = float(i)
        else:
            energy = x_s
        if args.clip == "negative":
            net = max(0.0, net)
        energies.append(energy)
        nets.append(net)
    energies, nets = _sorted_series(energies, nets)

    # --- Glättung: genau EIN Durchgang, vorgegeben durch --smooth ---
    # Die Gesamt-Counts braucht auch die Ketten-Kalibrierung (schwaches
    # Spektrum -> kuratiertes Grid), und die laeuft auch ohne --smooth:
    # deshalb hier setzen und nicht nur innerhalb des Glaettungsblocks.
    total_net = sum(y for y in nets if y > 0)
    use_global_smooth = args.smooth is not None and float(args.smooth) > 1
    search_peak_smooth = 1
    if use_global_smooth:
        smooth_win = int(float(args.smooth))
        counts = smooth_counts(nets, smooth_win)
        analysis_ys = display_ys = counts
        foot_smoothing_eff = 1
        # Starke Glaettung verschmilzt benachbarte Peaks (Fenster > ~12 Bins
        # entspricht mehreren keV - bei einer alten Uranprobe collabiert der 43/63/92-keV-
        # Blob-Cluster zu EINEM Maximum, die Ketten-Kalibrierung findet keine
        # Anker mehr). Plot/CSV/ROI/Fuss bleiben auf der stark geglaetteten
        # Serie; Peak-Suche und Kalibrierung laufen dann auf einer schwach
        # geglaetteten Kopie, damit die Peak-Positionen erhalten bleiben.
        peak_smooth_cap = 12
        # Guardrail nach Gesamt-Count-Zahl: Nur zaehlstarke Spektren
        # (alte Uranprobe, Th232, Ra226: >600k Netto-Counts) vertragen die
        # Entkopplung - ihre Feinstruktur bleibt auch auf ungeglaetteten
        # Netto-Counts zuverlaessig. Schwache Spektren (Th232 schwach ~300k,
        # U238 schwach ~180k, Kr85 ~170k: unter --weak-counts) WERDEN auf der
        # stark geglaetteten Serie gesucht: dort verschmelzen zwar benachbarte
        # Peaks, aber die echten Signale (Tl208 583, Ac228 338) heben sich
        # erst durch die Glaettung zuverlaessig aus dem Rauschen. Plot,
        # Tabelle, Fuss und Suche sehen dann dieselbe Kurve.
        if smooth_win > peak_smooth_cap and total_net >= args.weak_counts:
            search_ys = list(nets)
            search_smooth = max(1, int(args.peak_smooth))
            search_peak_smooth = 5
            print(
                f"Smoothing the net counts once with window {smooth_win} "
                "(baseline, ROI, plot and CSV use this series). NOTE: at "
                f"{smooth_win} bins neighbouring peaks merge - peak search "
                "and chain calibration therefore run on a lightly smoothed "
                f"series (internal window {search_peak_smooth})."
            )
        elif smooth_win > peak_smooth_cap:
            search_ys = counts
            search_smooth = 1
            print(
                f"Smoothing the net counts once with window {smooth_win} "
                "(peak search, baseline, ROI, plot and CSV use this series). "
                f"Weak spectrum ({total_net:.0f} net counts < "
                f"{args.weak_counts:.0f}): the search stays on the smoothed "
                "curve, so weak signals are not lost in the noise."
            )
        else:
            search_ys = counts
            search_smooth = 1
            print(
                f"Smoothing the net counts once with window {smooth_win} "
                "(peak search, baseline, ROI, plot and CSV use this series)."
            )
    else:
        counts = list(nets)
        analysis_ys = smooth_counts(counts, max(1, int(args.peak_smooth)))
        display_ys = search_ys = counts
        search_smooth = max(1, int(args.peak_smooth))
        foot_smoothing_eff = max(1, int(args.foot_smoothing))

    x_unit = "Index" if args.energy_source == "index" else "keV"
    annotations: List[Dict[str, object]] = []
    # Mehrere Einzelnuklide erlaubt (z. B. "K40, Cs137" oder --nuclide K40,Cs137).
    nuclide_keys: List[str] = []
    nuclide_roles: Dict[str, Optional[str]] = {}
    unknown_nuclides: List[str] = []
    for term in re.split(r"[,;]+", str(nuclide or "")):
        if not term.strip():
            continue
        base, role = split_nuclide_role(term)
        k = known_nuclide_key(base)
        if k is not None:
            if k not in nuclide_keys:
                nuclide_keys.append(k)
                nuclide_roles[k] = role
            elif role is not None and nuclide_roles.get(k) is None:
                nuclide_roles[k] = role
        elif term.strip().lower() not in {t.lower() for t in NONE_TERMS}:
            unknown_nuclides.append(term.strip())
    key = nuclide_keys[0] if nuclide_keys else None

    def role_of(nk: str) -> str:
        """Wirksame Rolle eines gewaehlten Einzelnuklids (full / roi / anchor /
        overlay)."""
        return nuclide_role(nk, nuclide_roles, bool(chain_specs))

    def nuclide_role_groups() -> Dict[str, List[str]]:
        groups: Dict[str, List[str]] = {}
        for nk in nuclide_keys:
            groups.setdefault(role_of(nk), []).append(nuclide_label(nk))
        return groups

    # --- Auflösungsmodell: CsI-Startwert, lernt aus gemessenen Peaks ---
    resolution = ResolutionModel(
        float(args.fwhm_at), float(args.fwhm_ref), float(args.fwhm_exponent)
    )

    # --- Auto Detect: Peak-Inventar, dann Reihen, dann Einzelnuklide --------
    # Laeuft nach dem Aufbau der Netto-Serie und vor jeder eigenen Peak-Suche.
    # Auto Detect wertet NICHT aus: kein Fit, keine Kalibrierung, keine ROI,
    # keine FWHM-Integration. Es zeigt, welche Peaks das geglaettete Netto-
    # Spektrum hat und welche Kandidaten diese Peaks nahelegen - als Log-Block,
    # als Tabellen-Seiten im PDF und als OUTPUT/auto_detect.csv.
    auto_info: Optional[Dict[str, object]] = None
    if args.auto_suggest:
        if not do_annotation:
            print("Auto Detect: without peak search (--no-annotation / --no-peak-search) "
                  "there is nothing to score.")
        elif x_unit != "keV":
            print("Auto Detect: without a keV axis (energy taken from the index) "
                  "literature lines cannot be scored - Auto Detect stays off.")
        else:
            global AUTO_SHOW_VARIANTS
            AUTO_SHOW_VARIANTS = max(1, min(26, int(args.auto_variants)))
            # Die Peak-Zaehlung nimmt die Netto-Counts und ihr eigenes
            # Glaettungsfenster (AUTO_DETECT_SMOOTH = 30 Bins = "Smooth 30"),
            # unabhaengig davon, welche Glaettung Plot und ROI benutzen.
            auto_info = auto_suggest_spectrum(energies, nets, resolution, args)
            if auto_info is not None and getattr(args, "auto_apply", False):
                offers = list(auto_info.get("offers") or [])
                if offers:
                    top = offers[0]
                    chain_specs = [tuple(cs) for cs in (top.get("chains") or [])]
                    nuclide_specs = [tuple(ns) for ns in (top.get("nuclides") or [])]
                    nuclide_keys[:] = [nk for nk, _role in nuclide_specs]
                    nuclide_roles.clear()
                    nuclide_roles.update({nk: role for nk, role in nuclide_specs})
                    print(f"Auto Detect offer adopted (--auto-apply): {top['label']} "
                          f"({float(top['score']):.0f} points) - from here on a normal "
                          "evaluation runs (roles, calibration, ROI, overlay).")
            elif auto_info is not None:
                print("Auto Detect indication only (default): nothing is applied - no chain, "
                      "no nuclide, no calibration, no ROI run. Use --auto-apply to adopt the "
                      "best offer, or set the suggestion in the window with 'use'.")

    if do_annotation:
        # Zerfallsreihen: reine Overlay-Markierung (Nuklid + keV + rel. Amplitude),
        # KEINE Peak-Suche, KEINE ROI-Integration, KEINE Kalibrierung.
        for ci, (ck, cv) in enumerate(chain_specs):
            col = chain_color(ck, ci)
            lines = chain_lines(ck, cv)
            for nuc, e, amp in lines:
                annotations.append(
                    make_chain_overlay_annotation(
                        float(e), f"{nuc} {float(e):.1f} keV", ck, col,
                        rel_amp=amp, variant=cv,
                    )
                )
            print(
                f"Decay chain {nuclide_label(ck)} [{CHAIN_VARIANT_LABELS.get(cv, cv)}]: "
                f"{len(lines)} gamma lines marked as overlay "
                f"(colour {col}), without peak search, ROI or calibration."
            )

        # Suchlinien: Einzelnuklide gemaess ihrer Rolle (volle Auswertung, nur
        # ROI oder reines Overlay), dann manuelle Energien.
        expected: List[Tuple[float, str, Optional[str], Optional[str]]] = []
        for nk in nuclide_keys:
            nk_role = role_of(nk)
            expected.extend(
                (float(e), nuclide_line_label(nk, e), nk, nk_role)
                for e in NUCLIDES[nk]
            )
            # Roentgen-Beigabe (NUCLIDE_XRAY_SUPPLEMENTS): zu einem gewaehlten
            # Nuklid gehoert seine charakteristische Roentgenstrahlung. Die
            # Linien eines Rontgen-Komplexes sind im Detektor nicht aufloesbar -
            # es wird EIN Signal gesucht, naamlich die staerkste Linie des
            # Komplexes (bei Lu176 die 56,0-keV-K-Linie). Nutzer-Vereinbarung
            # 11.12.2026: nur EIN Roentgen-Signal bei ca. 56 keV, nicht die
            # vier Einzel-Linien (das ergab zuvor drei ueberlagerte Marker).
            supp = NUCLIDE_XRAY_SUPPLEMENTS.get(nk)
            if supp and supp in NUCLIDES:
                supp_role = role_of(nk)
                base_energies = [float(e) for e in NUCLIDES[nk]]

                def _free(e: float) -> bool:
                    return not any(abs(float(e) - be) < 0.5 for be in base_energies)

                relamp = NUCLIDE_RELAMP.get(supp) or []
                cand = [(float(e), float(a)) for e, a in relamp if _free(e)]
                if not cand:
                    cand = [(float(e), 0.0) for e in NUCLIDES[supp] if _free(e)]
                if cand:
                    # Das EIN Signal = die staerkste Linie des Komplexes (bei
                    # Lu176 die 55,96-keV-K-Linie, "ca. 56 keV" - Nutzer-
                    # Vereinbarung 11.12.2026). Unter der ueblichen GUI-Gueltung
                    # (Glaettung 45) findet die Mehrfach-Suche den Komplex-Bueffel
                    # an dieser Linie; fruehere vier Einzel-Marker waren zu viel.
                    e_one = max(cand, key=lambda t: t[1])[0]
                    expected.append(
                        (e_one, nuclide_line_label(supp, e_one), supp, supp_role)
                    )
        if args.search_energy:
            expected.extend(
                (float(e), f"manuell {float(e):.1f} keV", None, None)
                for e in args.search_energy
            )

        unique_expected: List[Tuple[float, str, Optional[str], Optional[str]]] = []
        line_at: Dict[float, int] = {}
        for e, label, nk, line_role in expected:
            if not math.isfinite(e):
                continue
            if e in line_at:
                pos = line_at[e]
                old = unique_expected[pos]
                # Dieselbe Linie von zwei Nukliden: die faehigere Rolle gewinnt.
                new_rank = NUCLIDE_ROLE_RANK.get(line_role or NUCLIDE_ROLE_FULL, 3)
                old_rank = NUCLIDE_ROLE_RANK.get(old[3] or NUCLIDE_ROLE_FULL, 3)
                if new_rank > old_rank:
                    unique_expected[pos] = (e, old[1], old[2], line_role)
                continue
            line_at[e] = len(unique_expected)
            unique_expected.append((e, label, nk, line_role))

        if unique_expected:
            print(
                f"Start-Aufloesungsmodell: FWHM({args.fwhm_ref:.1f} keV) = "
                f"{resolution.fwhm_ref:.1f} keV, E^{resolution.exponent:.2f}"
            )
            # Rollen der Einzelnuklide: 'full' sucht den Peak, integriert ROI und
            # stuetzt die Kalibrierung; 'roi' sucht und integriert, darf die Achse
            # aber nicht verbiegen; 'overlay' markiert die Linie nur. Ohne
            # Rollenangabe: volle Auswertung, bei gewaehlter Zerfallsreihe Overlay.
            if nuclide_keys:
                groups = nuclide_role_groups()
                print(
                    "Roles of the single nuclides: "
                    + ";  ".join(
                        f"{', '.join(groups[r])} = {NUCLIDE_ROLE_LABELS[r]}"
                        for r in NUCLIDE_ROLES if r in groups
                    )
                )
                if not chain_specs and not any(
                    role_of(nk) in (NUCLIDE_ROLE_FULL, NUCLIDE_ROLE_ANCHOR)
                    for nk in nuclide_keys
                ):
                    print(
                        "No calibration was chosen from the single nuclides: the "
                        "energy axis stays unchanged (scoring and overlay on the raw axis)."
                    )
                if chain_specs and not any(
                    role_of(nk) in (NUCLIDE_ROLE_FULL, NUCLIDE_ROLE_ANCHOR)
                    for nk in nuclide_keys
                ):
                    print(
                        "Single nuclides with a chosen decay chain: no fit anchor "
                        "for the chain calibration (extra anchors: roles 'full'/'anchor')."
                    )
            for e, label, nk, line_role in unique_expected:
                if nk is not None and line_role == NUCLIDE_ROLE_OVERLAY:
                    result = make_annotation(
                        x=e, label=label, peak_text=label, expected_energy=e,
                        rel_amp=rel_amp_for(nk, e), nuclide_mark=True,
                        no_calib=True, nuclide_key=nk,
                    )
                    annotations.append(result)
                    continue
                result = find_local_peak_scaled(
                    energies, search_ys, e, args, search_smooth,
                    resolution, multi_scale=True, raw_ys=nets,
                    max_drift_fwhm=(XRAY_COMPLEX_MAX_DRIFT_FWHM
                                    if nk in XRAY_SUPPLEMENT_KEYS else None),
                )
                if result is None:
                    result = make_annotation(x=e, label=label, nuclide_key=nk)
                else:
                    result["label"] = label
                result["expected_energy"] = e
                result["nuclide_key"] = nk
                result["rel_amp"] = rel_amp_for(nk, e)
                if nk is not None and line_role not in (NUCLIDE_ROLE_FULL,
                                                        NUCLIDE_ROLE_ANCHOR):
                    result["no_calib"] = True
                if nk in XRAY_SUPPLEMENT_KEYS:
                    # Nutzer-Vereinbarung 12.12.2026: der X-R-Komplex-Zentroid ist
                    # BELEG, kein Achsen-Bezug - die Kalibrierung bleibt von ihm
                    # unberuehrt (er schiebt auch nicht den Anker-Cluster).
                    result["no_calib"] = True
                if nk is not None and line_role == NUCLIDE_ROLE_ANCHOR:
                    # Nur-Achsenanker: keine ROI/FWHM-Auswertung (roi.csv,
                    # ROI-Tabelle und Peak-Protokoll lassen diese Linien aus).
                    result["calib_only"] = True
                annotations.append(result)
        elif not annotations:
            # Auto Detect did its own peak census (its NA marks are added further
            # down), so this message would be wrong in an Auto Detect run.
            if auto_info is None:
                print("No peak search: unknown radionuclide/decay chain and "
                      "no --search-energy given.")
            if not nuclide_keys and nuclide not in NONE_TERMS:
                print(f"Unknown radionuclide: {nuclide}")
                print("See the known nuclides with: --list-nuclides")
        if unknown_nuclides:
            print("Unknown radionuclide (skipped): " + ", ".join(unknown_nuclides))
            print("See the known nuclides with: --list-nuclides")

        # --- Modell automatisch aus gemessenen Peak-Breiten nachschärfen ---
        # Bei gewaehlter Zerfallsreihe unterbleibt das Nachschaerfen hier:
        # die Kettenkalibrierung baut ihr Modell selbst aus der Ketten-
        # Peakliste. Ein durch die Nuklid-Abfrage verbreitertes Modell wuerde
        # deren Peakliste zu grob machen (Blob-Komplexe statt Einzellinien).
        if not args.no_adaptive_resolution and annotations and not chain_specs:
            # Messpunkte fuellen: Breite immer an der Stelle, an der sie wirklich
            # gemessen wurde (Peakort), plus Peak-SNR als Vertrauenswert. Zwei
            # Linien, die auf denselben Gipfel treffen (Am241 33.2 und 43.4 keV
            # sitzen auf dem Roentgen-Komplex), zaehlen denselben Peak doppelt -
            # nur die bessere der beiden Messungen kommt in die Anpassung.
            measured: List[Tuple[float, float]] = []
            snrs: List[float] = []
            flatnesses: List[float] = []
            slot_am_peak: Dict[float, int] = {}
            for a in annotations:
                if not (a.get("detected") and a.get("fwhm")):
                    continue
                if a.get("expected_energy") is None:
                    continue
                try:
                    measured_fwhm = float(a["fwhm"])
                except (TypeError, ValueError):
                    continue
                if measured_fwhm <= 0:
                    continue
                try:
                    measured_e = float(a["x"]) if a.get("x") is not None else float(a["expected_energy"])
                except (TypeError, ValueError):
                    measured_e = float(a["expected_energy"])
                if not math.isfinite(measured_e) or measured_e <= 0:
                    measured_e = float(a["expected_energy"])
                snr = annotation_peak_snr(a)
                flatness = annotation_peak_flatness(energies, search_ys, a)
                peak_key = round(measured_e, 1)
                if peak_key in slot_am_peak:
                    j = slot_am_peak[peak_key]
                    if snrs[j] >= snr:
                        continue
                    measured[j] = (measured_e, measured_fwhm)
                    snrs[j] = snr
                    flatnesses[j] = flatness
                    continue
                slot_am_peak[peak_key] = len(measured)
                measured.append((measured_e, measured_fwhm))
                snrs.append(snr)
                flatnesses.append(flatness)
            if measured and resolution.update_from_measurements(
                measured, snrs=snrs, flatnesses=flatnesses
            ):
                narrow = getattr(resolution, "narrow_pts", None) or []
                wide = getattr(resolution, "complex_pts", None) or []
                note = ""
                if narrow:
                    note += (
                        f" ({len(narrow)} measurement(s) too narrow, not used: "
                        + ", ".join(f"{e:.0f} keV" for e, _f in narrow) + ")"
                    )
                if wide:
                    note += (
                        f" ({len(wide)} wider peak(s) treated as a line complex "
                        + ", ".join(f"{e:.0f} keV" for e, _f in wide) + ")"
                    )
                print(
                    f"Resolution model refined from {len(resolution.measured)} peak width(s): "
                    f"FWHM({args.fwhm_ref:.1f} keV) = {resolution.fwhm_ref:.1f} keV, "
                    f"E^{resolution.exponent:.2f}{note}"
                )
                annotations = [
                    re_search_annotation(a, energies, search_ys, args, key, search_smooth,
                                         resolution, multi_scale=True, raw_ys=nets)
                    for a in annotations
                ]

    # Nutzer-Regel 12.12.2026: Vorkalibrierte Achse/Annotationen fuer die
    # ungefittete Seite - fuer Einzelnuklide wie fuer Ketten.
    pre_calib_energies: Optional[List[float]] = None
    pre_calib_annotations: Optional[List[Dict[str, object]]] = None
    manual_axis_applied = False

    # --- KALIBRIERUNG (Offset oder Achsenkurve) ---
    calibration_offset = 0.0
    calibration_source: Optional[str] = None
    calibration_model_note: Optional[str] = None
    calib_enabled = (
        not args.no_calibration
        and x_unit == "keV"
        and float(args.calib_max_offset) > 0.0
    )
    # Bei gewaehlter Zerfallsreihe uebernimmt die Kettenkalibrierung die
    # Achsenkorrektur. Eine Offset-Kalibrierung aus einem einzelnen
    # Referenz-Peak der Nuklid-Abfrage wuerde ihr ins Feld fahren (und die
    # Ketten-Peakliste auf eine verschobene Achse bauen).
    calib: Optional[Dict[str, object]] = None
    if calib_enabled and annotations and not (
        chain_specs and args.chain_calibrate and not args.no_calibration
    ):
        # Unabhaengige Peakliste (dieselbe, die auch die Kettenkalibrierung und
        # die "Fremde Peaks"-Liste nutzt): jede gewaehlte Linie darf ihre
        # naechsten Peaks vorschlagen, der Fit entscheidet ueber die Achse.
        calib_peaks = spectrum_peak_list(
            energies, search_ys, resolution,
            smooth_window=(search_peak_smooth if use_global_smooth else 5),
        )
        calib_votes = build_calibration_votes(
            annotations, calib_peaks, resolution,
            max_offset_keV=float(args.calib_max_offset),
        )
        calib = determine_calibration_curve(
            annotations,
            max_offset_keV=float(args.calib_max_offset),
            max_offset_fraction=float(args.calib_max_fraction),
            max_degree=int(getattr(args, "calib_max_degree", 2)),
            axis_lo=min(energies), axis_hi=max(energies),
            votes=calib_votes, resolution=resolution,
        )
        if (nuclide_keys and not chain_specs
                and calib.get("coef") is None
                and int(getattr(args, "calib_max_degree", 2)) >= 1
                and not bool(getattr(args, "no_manual_line_calib", False))):
            manual_calib = manual_line_calibration(
                annotations, resolution,
                max_offset_keV=float(args.calib_max_offset),
                axis_lo=min(energies), axis_hi=max(energies),
                max_degree=int(getattr(args, "calib_max_degree", 2)),
                allow_multi=bool(getattr(args, "manual_multi_calib", True)),
            )
            # Der Fit darf nicht bloss rechnerisch besser sein: er muss an der
            # Achse mehr Linien der Auswahl treffen als der konstante Offset.
            # Gemessen an einer Cs137-Probe: der Offset (+3,2 keV) findet
            # 37,3 und 661,7 keV, die Gerade (gain 1,018) verliert die BaX-Linie
            # an einen Nachbargipfel - sie wird verworfen, es bleibt der Offset.
            if manual_calib is not None:
                def _axis_hits(axis: List[float]) -> int:
                    hits = 0
                    for a in annotations:
                        if a.get("mark_only") or a.get("overlay") or a.get("no_calib"):
                            continue
                        if a.get("expected_energy") is None:
                            continue
                        again = re_search_annotation(
                            a, axis, search_ys, args, None, search_smooth, resolution,
                            multi_scale=True, raw_ys=nets)
                        if again is not None and again.get("detected"):
                            hits += 1
                    return hits

                offset_axis = [e + float(calib["offset"]) for e in energies]
                line_axis = [_poly_eval([float(c) for c in manual_calib["coef"]], e)
                             for e in energies]
                if _axis_hits(line_axis) > _axis_hits(offset_axis):
                    calib = manual_calib
        calibration_offset = float(calib["offset"])
        calibration_source = str(calib["label"]) if calib.get("label") else None
        if int(calib["degree"]) >= 1 and calibration_source:
            calibration_model_note = str(calib["model"])

    if (calibration_offset and calibration_source) or calibration_model_note:
        assert calib is not None
        coef = calib["coef"]
        ref_ann = next(
            (a for a in annotations
             if a.get("label") == calibration_source and a.get("expected_energy") is not None),
            None,
        )
        found_x = ref_ann.get("x") if ref_ann else None
        exp_e = ref_ann.get("expected_energy") if ref_ann else None

        print("\n--- Calibration ---")
        if coef is not None:
            print(f"Calibration: {calibration_model_note}, "
                  f"residual {float(calib['rms']):.1f} keV")
            print(f"Axis correction: {_calib_curve_text(coef)}")
            if found_x is not None:
                print(f"strongest anchor: {calibration_source} at {float(found_x):.2f} keV "
                      f"(correction {calibration_offset:+.2f} keV)")
        elif calib.get("support"):
            # Kein einzelner Peak an einer Linie, aber mehrere Linien sind sich
            # ueber denselben Achsenversatz einig.
            print(f"Offset applied: {calibration_offset:+.2f} keV")
            print("Offset supported by: " + ", ".join(
                f"{lab} ({off:+.1f} keV to peak at {x:.1f} keV)"
                for lab, x, off in calib["support"]
            ))
        else:
            print(f"Reference peak: {calibration_source}")
            if found_x is not None:
                print(f"Found energy: {float(found_x):.2f} keV")
            if exp_e is not None:
                print(f"Expected energy: {float(exp_e):.2f} keV")
            print(f"Offset applied: {calibration_offset:+.2f} keV")
        if calib.get("dropped"):
            head = (
                "anchors that do not follow the axis correction: "
                if calib.get("coef") is not None
                else "anchors that do not match the chosen offset: "
            )
            print(head + ", ".join(
                f"{lab} ({off:+.1f} keV beside the peak at {x:.1f} keV)"
                for lab, x, off in calib["dropped"]
            ))
        far_off = [
            (lab, x, off) for lab, x, off in (calib.get("rejected") or [])
            if abs(off) >= 15.0
        ]
        if far_off:
            print("suggestions rejected as implausible: " + ", ".join(
                f"{lab} ({off:+.1f} keV next to peak at {x:.1f} keV)"
                for lab, x, off in far_off
            ))

        # Nutzer-Regel 12.12.2026: die ungefittete Seite zeigt die Achse VOR
        # dieser Korrektur (wie bei den Ketten) - Literatur-Linien gestrichelt
        # an ihrer Position, Signalamarking am gemessenen Peak.
        manual_axis_applied = True
        pre_calib_energies = list(energies)
        pre_calib_annotations = [dict(a) for a in annotations]
        # Energieachse korrigieren; Counts bleiben unverändert. Eine Kurve
        # aendert die Reihenfolge nicht, es wird NICHT erneut geglaettet.
        if coef is not None:
            energies = [_poly_eval(coef, e) for e in energies]
        else:
            energies = [e + calibration_offset for e in energies]
        annotations = [
            re_search_annotation(a, energies, search_ys, args, key, search_smooth,
                                 resolution,
                                 multi_scale=bool(nuclide_keys) and not chain_specs,
                                 raw_ys=nets)
            for a in annotations
        ]
    else:
        calibration_offset = 0.0
        calibration_source = None
        calibration_model_note = None
        # Keine Achsenkorrektur: Overlay-Markierungen der Einzelnuklide bekommen
        # die Auskunft, ob auf der (unveraenderten) Achse dort ein Peak sitzt.
        if do_annotation and any(a.get("nuclide_mark") for a in annotations):
            annotations = [
                re_search_annotation(a, energies, search_ys, args, key, search_smooth,
                                     resolution,
                                     multi_scale=bool(nuclide_keys) and not chain_specs,
                                     raw_ys=nets)
                if a.get("nuclide_mark") else a
                for a in annotations
            ]

    # --- Ketten-Kalibrierung (Polynom-RANSAC + Qualitaets-Score) ---
    # Nutzt dieselbe (geglaettete) Netto-Serie wie Peak-Suche/Plot: search_ys.
    chain_calib: Optional[Dict[str, object]] = None
    calib_warning: Optional[str] = None
    foreign_peaks: List[Dict[str, object]] = []
    # V0.21: die Meldung der fremden Peaks wird zurueckgehalten und erst nach dem
    # Compton-Muster gemacht (see report_foreign_peaks_* below).
    foreign_report = None
    if (
        args.chain_calibrate and do_annotation and chain_specs
        and x_unit == "keV" and not args.no_calibration
    ):
        # Zustand VOR der Kettenkalibrierung sichern: liefert den "unfitted"-Plot
        # - auch dann, wenn die Kalibrierung am Ende NICHT besteht.
        pre_calib_energies = list(energies)
        pre_calib_annotations = [dict(a) for a in annotations]
        max_deg = max(0, min(3, int(args.chain_calib_max_degree)))
        min_lines = max(2, int(args.chain_calib_min_lines))
        max_rms_fwhm = max(0.0, float(args.chain_calib_max_rms_fwhm))
        peak_list = spectrum_peak_list(
            energies, search_ys, resolution,
            smooth_window=(search_peak_smooth if use_global_smooth else 5),
        )
        # Aufloesungsmodell aus gemessenen Peak-Breiten nachschaerfen
        # (noetig fuer Toleranzen und Gruppenfusion, auch ohne Nuklid-Peaks).
        # Nur signifikante Peaks verwenden (Noise-Rippen wuerden das Modell zu
        # schmal ziehen). Deutlich zu breite Peaks werden in
        # update_from_measurements als nicht aufloesbare Linien-Komplexe
        # aussortiert - sonst lernt das Modell die Breite eines Multipletts.
        res_min_snr = max(8.0, float(args.chain_calib_min_snr))
        res_pts = [
            (p["x_centroid"], p["fwhm"]) for p in peak_list
            if p["fwhm"] > 0 and p["snr"] >= res_min_snr
        ]
        if res_pts and resolution.update_from_measurements(res_pts):
            extra = ""
            complex_pts = getattr(resolution, "complex_pts", None) or []
            if complex_pts:
                extra = (
                    f" ({len(complex_pts)} wider peak(s) treated as a line "
                    "complex: " + ", ".join(f"{e:.0f} keV" for e, _f in complex_pts) + ")"
                )
            print(
                f"Resolution model from {len(resolution.measured)} peak widths of the chain peak list: "
                f"FWHM({args.fwhm_ref:.1f} keV) = {resolution.fwhm_ref:.1f} keV, "
                f"E^{resolution.exponent:.2f}{extra}"
            )
        print(f"\n--- Chain calibration (RANSAC, polynomial degree 0..{max_deg}) ---")
        print(f"Peak list: {len(peak_list)} significant maxima (integrated SNR >= 5).")

        # Kuratiertes Grid: nur vorgegebene Kettenlinien als Anker; fehlende
        # Peaks werden gezielt in der Naehe der Grid-Linie nachgesucht.
        def apply_grid(grid_energies: List[float], label: str = "calibration grid") -> None:
            chain_line_all = [
                float(e) for ck, cv in chain_specs for _n, e, _a in chain_lines(ck, cv)
            ]
            hits = sum(
                1 for ge in grid_energies if any(abs(ce - ge) <= 0.6 for ce in chain_line_all)
            )
            print(
                f"{label}: {len(grid_energies)} lines given, "
                f"{hits} hits in the chosen chains (only these are used as anchors)."
            )
            unmatched = [
                ge for ge in grid_energies if not any(abs(ce - ge) <= 0.6 for ce in chain_line_all)
            ]
            if unmatched:
                print(
                    "  Note: grid energies without a chain line (cannot be used as anchors): "
                    + ", ".join(f"{ge:.2f}" for ge in unmatched)
                )
            grid_floor = max(1.5, float(args.calib_grid_min_snr))
            for ge in grid_energies:
                win_g = min(max(25.0, 0.10 * ge), 60.0)
                if any(abs(p["x_centroid"] - ge) <= win_g for p in peak_list):
                    continue  # Peak in der Naehe bereits vorhanden
                cands = [
                    p for p in grid_bump_candidates(energies, search_ys, ge, win_g, grid_floor)
                    if not any(abs(p["x_centroid"] - q["x_centroid"]) < 2.0 for q in peak_list)
                ]
                if not cands:
                    print(
                        f"  Grid {ge:.2f} keV: no bump >= SNR {grid_floor:.1f} "
                        f"in +/-{win_g:.0f} keV found."
                    )
                    continue
                p = dict(max(cands, key=lambda pp: pp["snr"]))
                p["grid"] = True
                peak_list.append(p)
                peak_list.sort(key=lambda pp: pp["x_centroid"])
                print(
                    f"  Grid anchor searched for: {ge:.2f} keV -> peak "
                    f"{p['x_centroid']:.1f} keV (SNR {p['snr']:.1f}, "
                    f"FWHM {p['fwhm']:.1f}, soft weight)"
                )

        def inject_grid_bumps(glist: List[float]) -> None:
            # Stille Peak-Injektion wie apply_grid (ohne Report-Zeilen) -
            # fuer den Ghost-Kreuzcheck des Auto-Grid-Fallbacks.
            grid_floor = max(1.5, float(args.calib_grid_min_snr))
            for ge in glist:
                win_g = min(max(25.0, 0.10 * ge), 60.0)
                if any(abs(p["x_centroid"] - ge) <= win_g for p in peak_list):
                    continue
                cands = [
                    p for p in grid_bump_candidates(energies, search_ys, ge, win_g, grid_floor)
                    if not any(abs(p["x_centroid"] - q["x_centroid"]) < 2.0 for q in peak_list)
                ]
                if not cands:
                    continue
                pbump = dict(max(cands, key=lambda pp: pp["snr"]))
                pbump["grid"] = True
                peak_list.append(pbump)
                peak_list.sort(key=lambda pp: pp["x_centroid"])

        grid_energies = parse_calib_grid(args.calib_grid) or None
        if grid_energies:
            apply_grid(grid_energies)

        # Zusatzanker (nur mit --nuclide-anchors): die gewaehlten Einzelnuklide
        # (--nuclide, mehrfach) und manuelle --search-energy-Linien stuetzen den
        # Polynom-Fit. Sie zaehlen nicht als Kettenlinien, der MatchingScore
        # bleibt also eine reine Aussage ueber die Zerfallsreihe.
        # Standard ist das NUR-Markierungs-Verhalten: Einzelnuklide duerfen den
        # Ketten-Fit nicht mehr zu Positionen zwingen, die im Spektrum nicht da
        # sind - die Kette kalibriert, die Nuklide werden danach nur markiert.
        chain_line_energies: List[float] = [
            float(e) for ck, cv in chain_specs for _, e, _a in chain_lines(ck, cv)
        ]
        aux_lines: List[Tuple[str, float, float]] = []
        aux_nuclide_keys = (
            list(nuclide_keys) if args.nuclide_anchors
            else [nk for nk in nuclide_keys
                  if role_of(nk) in (NUCLIDE_ROLE_FULL, NUCLIDE_ROLE_ANCHOR)]
        )
        if aux_nuclide_keys:
            for nk in aux_nuclide_keys:
                for e in NUCLIDES[nk]:
                    ee = float(e)
                    if any(abs(ee - ce) <= 0.5 for ce in chain_line_energies):
                        continue  # bereits Kettenlinie -> kein Doppel-Anker
                    aux_lines.append((nuclide_label(nk), ee, float(rel_amp_for(nk, ee) or 0.15)))
            for e in (args.search_energy or []):
                ee = float(e)
                if any(abs(ee - ce) <= 0.5 for ce in chain_line_energies):
                    continue
                aux_lines.append(("manuell", ee, 0.15))
        aux_groups = (
            merge_unresolved_groups(fuse_chain_groups(aux_lines, resolution), peak_list, resolution)
            if aux_lines else []
        )
        if aux_groups:
            print(
                f"Extra anchors from nuclides/search energies (--nuclide-anchors): "
                f"{len(aux_groups)} groups ("
                + ", ".join(str(g["label"]) for g in aux_groups[:10]) + ")"
            )
        elif nuclide_keys or args.search_energy:
            print(
                "Single nuclides and search energies are not extra anchors for the "
                "chain calibration (marking only). Old behaviour: --nuclide-anchors."
            )

        # Mehrere Ketten: beide Varianten werden gerechnet und der bessere
        # gewinnt. Gemeinsame Kalibrierung ist der Sonderfall Uran (U235 +
        # U238 in derselben Probe, beide aus dem Gleichgewicht, z. B. 20 Jahre
        # alte Probe) -- dort hat keine Einzelkette genug Linien. Eine Mischung
        # Thorium + Uran wird dagegen praktisch nie beobachtet, die
        # Einzel-Ketten-Kalibrierung bleibt dort die realistische Variante.
        def grid_filtered(ck: str, cv: str):
            lines = chain_lines(ck, cv)
            if not grid_energies:
                # Kalibrier-Teilmenge (chem-sptd-Mini-Ketten): nur kuratierte Anker
                # fitten; Overlay/Annotation bleibt vollstaendig.
                subset = CHAIN_CALIB_LINES.get((ck, cv))
                if subset:
                    lines = [
                        t for t in lines
                        if any(abs(float(t[1]) - float(s)) <= 0.5 for s in subset)
                    ]
                return lines
            # Grid-Linien PLUS ihre Multiplet-Partner (Kettenlinien in
            # 1.2*FWHM-Naehe): ein Blob zeigt den Centroid des ganzen
            # Komplexes, z. B. Ac228 209.2 + Pb212 238.6 bei ~227 keV.
            kept: List[Tuple[str, float, float]] = []
            for n, e, a in lines:
                e = float(e)
                for ge in grid_energies:
                    mid = (e + ge) / 2.0
                    f = (resolution.fwhm(mid) if resolution is not None else None) or 0.06 * max(mid, 1.0)
                    if abs(e - ge) <= 0.6 or abs(e - ge) <= 1.2 * float(f):
                        kept.append((n, e, a))
                        break
            return kept

        def groups_of(ck: str, cv: str, merge_multiplets: bool) -> List[Dict[str, object]]:
            g = fuse_chain_groups(
                grid_filtered(ck, cv), resolution,
                fuse_factor=(1.2 if grid_energies else 0.8),
            )
            if grid_energies:
                # Multiplet-Verdacht: liegt eine weitere Kettenlinie nahe am
                # Grid-Anker, ist der gemessene Blob-Centroid unzuverlaessig
                # (Multiplet + Compton-Schulter). Anker bleibt sichtbar, aber
                # bekommt im Fit nur noch 40% Gewicht.
                all_lines = chain_lines(ck, cv)
                for gg in g:
                    cen_g = float(gg["cen"])
                    own = {round(float(le), 3) for le, _la in (gg.get("lines") or [])}
                    for _n2, e2, a2 in all_lines:
                        e2 = float(e2)
                        if round(e2, 3) in own or float(a2) < 0.04:
                            continue
                        mid = (e2 + cen_g) / 2.0
                        f = (resolution.fwhm(mid) if resolution is not None else None) or 0.06 * max(mid, 1.0)
                        if abs(e2 - cen_g) <= 1.6 * float(f):
                            gg["multi"] = True
                            break
            return merge_unresolved_groups(g, peak_list, resolution) if merge_multiplets else g

        def build_candidates(merge_multiplets: bool) -> List[Tuple[str, List[Dict[str, object]], bool]]:

            cands: List[Tuple[str, List[Dict[str, object]], bool]] = []
            for ck, cv in chain_specs:
                cands.append((
                    f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS.get(cv, cv)}]",
                    groups_of(ck, cv, merge_multiplets),
                    False,
                ))
            if len(chain_specs) > 1:
                pooled: List[Dict[str, object]] = []
                for ck, cv in chain_specs:
                    for g in fuse_chain_groups(
                        grid_filtered(ck, cv), resolution,
                        fuse_factor=(1.2 if grid_energies else 0.8),
                    ):
                        g["chain"] = ck
                        pooled.append(g)
                if merge_multiplets:
                    pooled = merge_unresolved_groups(pooled, peak_list, resolution)
                variants = {cv for _ck, cv in chain_specs}
                if len(variants) == 1:
                    joint_label = (
                        "+".join(nuclide_label(ck) for ck, _cv in chain_specs)
                        + f" [{CHAIN_VARIANT_LABELS.get(chain_specs[0][1], chain_specs[0][1])}]"
                    )
                else:
                    joint_label = " + ".join(
                        f"{nuclide_label(ck)} {CHAIN_VARIANT_LABELS.get(cv, cv)}"
                        for ck, cv in chain_specs
                    )
                cands.append((joint_label, pooled, True))
                print(
                    f"Also a joint calibration over {len(chain_specs)} chains: "
                    f"{joint_label} ({len(pooled)} groups)"
                )
            return cands

        eval_extra: Dict[str, object] = {"others": []}
        diagnosed: set = set()

        def evaluate(
            cands: List[Tuple[str, List[Dict[str, object]], bool]],
            quiet: bool = False,
            record_others: bool = False,
            allow_pw: bool = True,
        ) -> Optional[Dict[str, object]]:
            # quiet=True: fuer den Ghost-Kreuzcheck des Auto-Grids - gleiche
            # Rechnung, aber ohne Report-Ausgabe.
            # record_others=True: die uebrigen PASSENDEN Kandidaten (z. B. die
            # gemeinsame Zwei-Ketten-Kalibrierung) werden gemerkt, damit ihre
            # bestaetigten Anker die stueckweise Kalibrierung ergaenzen koennen.
            best_local: Optional[Dict[str, object]] = None
            accepted: List[Dict[str, object]] = []
            for label, groups, joint in cands:
                result = chain_calibrate(
                    groups, peak_list, resolution,
                    energies[0], energies[-1],
                    max_degree=max_deg, min_lines=min_lines, max_rms_fwhm=max_rms_fwhm,
                    max_tol=float(args.chain_calib_max_tol),
                    tol_fwhm_frac=(0.75 if grid_energies else 0.5),
                    allow_pw=allow_pw,
                    min_snr_match=float(args.chain_calib_min_snr),
                    max_missing_strong_frac=float(args.chain_calib_max_missing_strong),
                    min_score=float(args.chain_calib_min_score),
                    warn_score=float(args.chain_calib_warn_score),
                    aux_groups=aux_groups,
                    min_strong_frac=float(args.chain_calib_min_strong_frac),
                )
                if result is None:
                    if not quiet:
                        print(f"  {label}: no valid consensus.")
                        # Diagnose statt Ratespiel: welche Ketten-Linien haben
                        # ueberhaupt signifikante Peak-Kandidaten in Reichweite?
                        probe_hits: List[str] = []
                        probe_missing: List[str] = []
                        for g in groups:
                            cen_g = float(g["cen"])
                            win_g = max(15.0, 0.10 * cen_g)
                            hit = any(
                                abs(float(p["x_centroid"]) - cen_g) <= win_g
                                or abs(float(p["x"]) - cen_g) <= win_g
                                for p in peak_list
                                if float(p["snr"]) >= float(args.chain_calib_min_snr)
                            )
                            lab_g = _compact_line_label(str(g.get("label") or f"{cen_g:.1f} keV"))
                            (probe_hits if hit else probe_missing).append(lab_g)
                        if len(probe_hits) < 3 and label not in diagnosed:
                            diagnosed.add(label)
                            print(
                                f"    Diagnosis: only {len(probe_hits)} of {len(groups)} "
                                f"chain lines have significant peaks in reach"
                                + (f" (no peak: " + ", ".join(probe_missing) + ")"
                                   if probe_missing else "")
                                + ". A calibration needs at least 3 anchored "
                                "lines - this chain cannot support the energy axis on its "
                                "own. Recommended: evaluate it together with a chain that "
                                "has many peaks (for example --chain U238:chem-sptd --chain U235:chem-sptd)."
                            )
                    continue
                result["calib_label"] = label
                result["joint"] = bool(joint)
                result["chain"], result["variant"] = label, ("joint" if joint else chain_specs[0][1])
                if not quiet:
                    print(
                        f"  {label}: {_calib_model_name(result)}, "
                        f"{result['chain_matched']}"
                        f"/{result['groups_total']} chain groups matched "
                        f"(weak {result['weak_matched']} - strong {result['strong_matched']}/"
                        f"{result['strong_total']}), "
                        f"core RMS {result['rms_core']:.2f} keV, "
                        f"MatchingScore = {result['matching_score']:.0f}/100 "
                        f"({_verdict_tag(result)})"
                    )
                    if result.get("verdict_reasons"):
                        print("      Grund: " + "; ".join(result["verdict_reasons"]))
                    print(
                        f"      Score build-up: strong lines {result['strong_cov'] * 100:.0f} % "
                        f"(max 55 points), all lines {result['all_cov'] * 100:.0f} % (max 15 points), "
                        f"{'axis plausibility (deviation from 1)' if result.get('pw') else 'residual x tolerance'} "
                        f"{result['rms_tol']:.2f} -> {result['resid_q'] * 30:.1f} points (max 30), "
                        f"requirement {result['min_strong_required']} strong lines"
                    )
                    if result.get("aux_total"):
                        print(
                            f"      Extra anchors (nuclide/search energy) hit: "
                            f"{result['aux_matched']}/{result['aux_total']}"
                        )
                    if joint:
                        for ck, cv in chain_specs:
                            ch_g = [g for g in groups if ck in str(g.get("chain") or "")]
                            ch_m = [
                                m for m in result["matched"]
                                if ck in str(m.get("chain") or "") and not m["aux"]
                            ]
                            ch_s = sum(1 for g in ch_g if float(g["wsum"]) >= 0.15)
                            ch_sm = sum(1 for m in ch_m if m["wsum"] >= 0.15)
                            print(
                                f"      share {nuclide_label(ck)}: {len(ch_m)}/{len(ch_g)} groups "
                                f"(strong {ch_sm}/{ch_s})"
                            )
                    if result.get("unmatched_strong"):
                        print(
                            f"      missing STRONG lines ({result['strong_missing']} of "
                            f"{result['strong_total']}): " + ", ".join(result["unmatched_strong"])
                        )
                    for s in result.get("ladder", []):
                        print(
                            f"      fit ladder "
                            f"{('pw (' + str(int(s['degree']) + 1) + ' anchors)') if s.get('pw') else ('degree ' + str(s['degree']))}: "
                            f"{s['matched']} groups "
                            f"(weak {s['weak_matched']} - strong {s['strong_matched']}/"
                            f"{s['strong_total']}), core RMS {s['rms_core']:.2f} keV, "
                            f"MatchingScore {s['matching_score']:.0f}/100, "
                            f"{_verdict_tag(s)}"
                        )
                if result.get("verdict"):
                    accepted.append(result)
                rank = (_verdict_rank(result), float(result["matching_score"]),
                        -float(result["chi2_red"]))
                best_rank = (
                    (_verdict_rank(best_local), float(best_local["matching_score"]),
                     -float(best_local["chi2_red"]))
                    if best_local else (-1, 0.0, 0.0)
                )
                if best_local is None or rank > best_rank:
                    best_local = result
            if record_others:
                eval_extra["others"] = [r for r in accepted if r is not best_local]
            return best_local

        best = evaluate(build_candidates(False), record_others=True)
        if not args.no_multiplet_anchors:
            # Linien, die das Spektrum nicht trennen kann, als einen
            # gemeinsamen Anker behandeln (intensitaetsgewichteter Centroid des
            # ganzen Komplexes). Diese Variante wird IMMER mitgerechnet und
            # uebernimmt, wenn sie klar besser verankert (schwache U-238-Probe: der
            # verschmolzene Komplex 46.5/63.3/77.1/92.4 wird korrekt bei
            # Pb214 77.11 geankert statt fehlinterpretiert bei Th234 92.4).
            merged_best = evaluate(build_candidates(True), record_others=False)
            if merged_best is not None and (
                best is None
                or _verdict_rank(merged_best) > _verdict_rank(best)
                or (_verdict_rank(merged_best) == _verdict_rank(best)
                    and merged_best["matching_score"] > best["matching_score"] + 5.0)
            ):
                if best is not None:
                    print(
                        "\n  Line complexes that cannot be resolved anchor better "
                        f"({merged_best['matching_score']:.0f} vs. "
                        f"{best['matching_score']:.0f}/100) -> fusion adopted:"
                    )
                else:
                    print(
                        "\n  The run without line fusion is not enough -> "
                        "second attempt with the unresolvable line complexes "
                        "as one anchor:"
                    )
                best = merged_best
        weak_counts_try = (
            best is not None and _verdict_rank(best) >= 2
            and total_net < args.weak_counts
        )
        if (
            grid_energies is None and not args.no_auto_grid
            and (best is None or _verdict_rank(best) < 2 or weak_counts_try)
        ):
            # Auto-Grid-Fallback: kuratierte, gut trennbare Standard-Anker je
            # Kette (CHAIN_GRIDS) statt aller Kettenlinien - ohne Start-Parameter.
            # Bei schwachen Spektren (Gesamt-Counts < --weak-counts) wird das
            # kuratierte Grid auch dann gegengeprueft, wenn der generelle Fit
            # schon steht: schwache Spektren haben unloesbare Linien-Komplexe,
            # und das kuratierte Grid verankert sie an ihren hellsten Linien
            # (schwache U-238-Probe: Blob bei roh 80 -> Pb214 77.11). Uebernommen
            # wird es nur bei klarem Vorsprung (> +10 Score).
            for ck, cv in chain_specs:
                if (ck, cv) not in CHAIN_GRIDS:
                    continue
                label = f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS.get(cv, cv)}]"
                _why = (
                    "weak spectrum -> auto-grid counter-test"
                    if weak_counts_try else "general chain fit weak -> auto-grid fallback"
                )
                print(
                    f"\n  {_why} for "
                    f"{label}: {len(CHAIN_GRIDS[(ck, cv)])} curated anchor lines"
                )
                peak_snapshot = [dict(p) for p in peak_list]
                grid_energies = list(CHAIN_GRIDS[(ck, cv)])
                apply_grid(grid_energies, label="Auto-Grid")
                grid_best = evaluate([(label, groups_of(ck, cv, False), False)])
                grid_energies = None
                grid_state = [dict(p) for p in peak_list]
                if grid_best is not None and not grid_best.get("verdict"):
                    grid_best = None
                # Ghost-Kreuzcheck (GHOST_CHECK_AGAINST): konkurrierendes
                # kuratiertes Grid still auf der Vor-Grid-Peakliste testen.
                # Erklaert es dieselben Peaks besser, ist das eigene Grid ein
                # Gespenster-Fit (Granit-Fall: U238-sec-Grid matcht auf
                # Th232-Blobs 338/583) und wird verworfen.
                if grid_best is not None:
                    for gck, gcv in GHOST_CHECK_AGAINST.get((ck, cv), []):
                        if (gck, gcv) not in CHAIN_GRIDS:
                            continue
                        peak_list[:] = [dict(p) for p in peak_snapshot]
                        grid_energies = list(CHAIN_GRIDS[(gck, gcv)])
                        inject_grid_bumps(grid_energies)
                        alt_label = f"{nuclide_label(gck)} [{CHAIN_VARIANT_LABELS.get(gcv, gcv)}]"
                        alt_best = evaluate(
                            [(alt_label, groups_of(gck, gcv, False), False)],
                            quiet=True, allow_pw=False
                        )
                        grid_energies = None
                        if (
                            alt_best is not None and alt_best.get("verdict")
                            and float(alt_best["matching_score"])
                            > float(grid_best["matching_score"])
                        ):
                            print(
                                f"  Auto-grid {label} dropped: the {alt_label} grid explains "
                                f"the same peaks better ({alt_best['matching_score']:.0f}/100 "
                                f"vs. {grid_best['matching_score']:.0f}/100) - the grid anchors "
                                "are taken by foreign peaks (ghost fit suspected)."
                            )
                            grid_best = None
                            break
                if grid_best is None:
                    peak_list[:] = peak_snapshot
                    continue
                peak_list[:] = grid_state
                grid_best["calib_label"] = f"{label} (Auto-Grid)"
                grid_best["chain"] = grid_best["calib_label"]
                grid_best["variant"] = cv
                if best is None or _verdict_rank(best) == 0 or (
                    float(grid_best["matching_score"])
                    > float(best["matching_score"]) + 10.0
                ):
                    best = grid_best
        ghost_info: Optional[Dict[str, object]] = None
        if (
            best is not None and best["verdict"]
            and not args.no_ghost_guard and float(args.ghost_margin) > 0.0
        ):
            # Ghost-Guard: Discriminierung der Kettenzuordnung. Jede bekannte,
            # nicht gewaehlte Kette wird gegen dieselbe Peakliste gefittet
            # (mit eigenem kuratierten Grid, falls vorhanden). Erklaert eine
            # Alternativkette dieselben Peaks fast gleich gut, ist die Zuordnung
            # nicht belegt: typischer Fall ist die U238-Kette auf einem
            # Th232-dominierten Spektrum (Granit), deren Anker auf Th232-Blobs
            # (338/583/1082 keV) aufsetzen.
            margin = float(args.ghost_margin)
            best_score = float(best["matching_score"])
            best_label = str(best.get("calib_label") or "selected chain")
            sel_keys = {ck for ck, _cv in chain_specs}
            print("\n--- Ghost guard: discrimination against other decay chains ---")
            alts: List[Tuple[str, Dict[str, object]]] = []
            for ck in sorted(manual_chain_keys()):
                if ck in sel_keys:
                    continue
                variants = chain_variants(ck)
                cv = "sec" if "sec" in variants else (variants[0] if variants else "default")
                alt_label = f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS.get(cv, cv)}]"
                user_grid = grid_energies
                alt_grid = list(CHAIN_GRIDS.get((ck, cv)) or []) or None
                if (ck, cv) in GHOST_CHECK_AGAINST:
                    # Ghost-gefaehrdetes Grid (U238-sec): als Alternativ-Grid
                    # ungeeignet - seine Anker sitzen gezielt auf Th232-Blobs
                    # und wuerden die Alternativkette unfaehr aufblaesen.
                    alt_grid = None
                try:
                    grid_energies = alt_grid
                    if alt_grid:
                        # stille Peak-Injektion wie apply_grid, aber ohne die
                        # (hier irrefuehrende) Ketten-Treffermeldung
                        grid_floor = max(1.5, float(args.calib_grid_min_snr))
                        for ge in alt_grid:
                            win_g = min(max(25.0, 0.10 * ge), 60.0)
                            if any(abs(p["x_centroid"] - ge) <= win_g for p in peak_list):
                                continue
                            cands = [
                                p for p in grid_bump_candidates(
                                    energies, search_ys, ge, win_g, grid_floor)
                                if not any(
                                    abs(p["x_centroid"] - q["x_centroid"]) < 2.0
                                    for q in peak_list)
                            ]
                            if not cands:
                                continue
                            pbump = dict(max(cands, key=lambda pp: pp["snr"]))
                            pbump["grid"] = True
                            peak_list.append(pbump)
                            peak_list.sort(key=lambda pp: pp["x_centroid"])
                    groups = groups_of(ck, cv, False)
                    res = chain_calibrate(
                        groups, peak_list, resolution,
                        energies[0], energies[-1],
                        max_degree=max_deg, min_lines=min_lines,
                        max_rms_fwhm=max_rms_fwhm,
                        allow_pw=False,  # Alternativketten: pw waere zu flexibel
                        max_tol=float(args.chain_calib_max_tol),
                        tol_fwhm_frac=(0.75 if alt_grid else 0.5),
                        min_snr_match=float(args.chain_calib_min_snr),
                        max_missing_strong_frac=float(args.chain_calib_max_missing_strong),
                        min_score=float(args.chain_calib_min_score),
                        warn_score=float(args.chain_calib_warn_score),
                        min_strong_frac=float(args.chain_calib_min_strong_frac),
                    )
                finally:
                    grid_energies = user_grid
                if res is None:
                    print(f"  {alt_label}: no valid consensus.")
                    continue
                print(
                    f"  {alt_label}: {res['chain_matched']}/{res['groups_total']} groups "
                    f"(strong {res['strong_matched']}/{res['strong_total']}), Kern-RMS "
                    f"{res['rms_core']:.2f} keV, MatchingScore "
                    f"{res['matching_score']:.0f}/100 ({_verdict_tag(res)})"
                )
                if res["verdict_status"] != "reject":
                    alts.append((alt_label, res))
            if not alts:
                print("  No alternative chain available.")
            else:
                alt_label_best, alt_best = max(
                    alts, key=lambda a: float(a[1]["matching_score"])
                )
                gap = best_score - float(alt_best["matching_score"])
                if gap >= margin:
                    print(
                        f"  Discrimination clear: {best_label} {best_score:.0f}/100 "
                        f"vs. the best alternative {alt_label_best} "
                        f"{float(alt_best['matching_score']):.0f}/100 "
                        f"(distance {gap:.0f} >= {margin:.0f})."
                    )
                else:
                    contested: Dict[str, str] = {}
                    for m in best["matched"]:
                        if m.get("aux"):
                            continue
                        for alt_lab, alt_res in alts:
                            if float(alt_res["matching_score"]) < best_score - margin:
                                continue
                            hit = next(
                                (
                                    m2 for m2 in alt_res["matched"]
                                    if not m2.get("aux")
                                    and abs(float(m2["x"]) - float(m["x"])) <= 2.0
                                ),
                                None,
                            )
                            if hit is not None:
                                contested[str(m["label"])] = (
                                    f"{_compact_line_label(str(hit['label']))} [{alt_lab}]"
                                )
                                break
                    print(
                        f"  GHOST SUSPICION: {alt_label_best} explains the same peaks "
                        f"almost as well ({float(alt_best['matching_score']):.0f}/100 "
                        f"vs. {best_score:.0f}/100, distance {gap:.0f} < {margin:.0f})."
                    )
                    if contested:
                        print(
                            "  Contested anchors (both chains claim the same measured peak):"
                        )
                        for m in best["matched"]:
                            lab = str(m["label"])
                            if lab in contested:
                                print(
                                    f"    {_compact_line_label(lab):28s} roh "
                                    f"{float(m['x']):8.2f} keV  <-> {contested[lab]}"
                                )
                        print(
                            "  These anchors do not support the chosen chain - the "
                            "alternative chain probably explains the spectrum better."
                        )
                    ghost_info = {
                        "alt_label": alt_label_best,
                        "alt_score": float(alt_best["matching_score"]),
                        "gap": gap,
                        "contested": contested,
                    }
        if best is not None and best.get("pw") and eval_extra.get("others"):
            # Die uebernommene stueckweise Kalibrierung darf Anker der anderen
            # PASSENDEN Kandidaten (z. B. U235:chem-sptd aus der gemeinsamen
            # Auswertung) uebernehmen, wenn sie dieselben Peaks belegen und
            # alle pw-Guards erfuellen: so sitzt auch die U235-Linie 185.7
            # exakt auf ihrem Peak, obwohl die U238-Kette die Kalibrierung
            # fuehrt.
            ax = [float(v) for v in best["pw"][0]]
            ay = [float(v) for v in best["pw"][1]]
            extra_notes: List[str] = []
            for other in eval_extra["others"]:
                if _verdict_rank(other) < 2:
                    continue
                if float(other["matching_score"]) < float(best["matching_score"]) - 20.0:
                    continue
                for m in other["matched"]:
                    if m.get("aux") or m.get("grid"):
                        continue
                    rx = float(m.get("x_anchor") or m["x"])
                    ly = float(m["cen_lit"])
                    if any(abs(rx - a) <= 2.0 for a in ax) or ly in ay:
                        continue
                    cx = ax + [rx]
                    cy = ay + [ly]
                    order = sorted(range(len(cx)), key=lambda i: cx[i])
                    cx = [cx[i] for i in order]
                    cy = [cy[i] for i in order]
                    if any(b <= a for a, b in zip(cy, cy[1:])):
                        continue
                    if any(b - a < 1.0 for a, b in zip(cx, cx[1:])):
                        continue
                    if any(
                        abs((d2 - d1) / (c2 - c1) - 1.0) > 0.45
                        for c1, c2, d1, d2 in zip(cx, cx[1:], cy, cy[1:])
                    ):
                        continue
                    if any(abs(d - c) > max(12.0, 0.08 * c) for c, d in zip(cx, cy)):
                        continue
                    ax, ay = cx, cy
                    extra_notes.append(f"{m['label']} (roh {rx:.1f})")
            if extra_notes:
                best["pw"] = (ax, ay)
                best["anchor_lo"] = min(float(best["anchor_lo"]), min(ay))
                best["anchor_hi"] = max(float(best["anchor_hi"]), max(ay))
                print(
                    "  Anchors of the partial calibration completed by co-candidates: "
                    + ", ".join(extra_notes)
                )

        if (best is None or not best["verdict"]) and chain_specs and (
            not args.no_chain_offset_fallback
        ):
            # Ketten-Fit ohne gueltigen Konsens, aber mit mindestens einer
            # deutlich getroffenen Ketten-Linie: U235:chem-sptd stellt kuratiert nur
            # 143,8 und 185,7 keV, und 143,8 hat in diesem Spektrum keinen Peak.
            # Statt die Achse unbearbeitet zu lassen, wird dann ausschliesslich
            # ein konstanter Offset gesetzt (kein Gain, keine Biegung) - siehe
            # chain_offset_fallback(). Uebernommen wird er nur mit Warnung.
            for ck, cv in chain_specs:
                fb = chain_offset_fallback(
                    groups_of(ck, cv, False), peak_list, resolution,
                    max_tol=float(args.chain_calib_max_tol),
                    min_snr=float(args.chain_calib_min_snr),
                    max_offset_keV=float(args.calib_max_offset),
                )
                if fb is None:
                    continue
                label = (
                    f"{nuclide_label(ck)} "
                    f"[{CHAIN_VARIANT_LABELS.get(cv, cv)}] (offset only)"
                )
                fb["calib_label"] = label
                fb["chain"], fb["variant"], fb["joint"] = ck, cv, False
                fb["ladder"] = []
                print(
                    f"\n  No valid chain fit -> offset fallback for {label}: "
                    f"{fb['chain_matched']} anchored line(s) "
                    f"(strong {fb['strong_matched']}/{fb['strong_total']}), "
                    f"constant offset {fb['offset_keV']:+.2f} keV, "
                    f"anchors {fb['anchor_lo']:.0f}-{fb['anchor_hi']:.0f} keV"
                )
                for m in fb["matched"]:
                    print(
                        f"      {_compact_line_label(str(m['label'])):28s} roh "
                        f"{float(m['x']):8.2f} keV (Offset {float(m['resid']):+.2f} keV, "
                        f"SNR {float(m['snr']):.0f})"
                    )
                if fb["unmatched_strong"]:
                    print(
                        "      strong lines that are not anchored: "
                        + ", ".join(fb["unmatched_strong"])
                    )
                print(
                    "      A single anchor only moves the position of the axis, not its "
                    "scale: outside the anchor range the lines stay unscored."
                )
                best = fb
                break

        if best is not None and best["verdict"]:
            coef = best["coef"]
            pre_calib_energies = list(energies)
            pre_calib_annotations = [dict(a) for a in annotations
                                     if not a.get("nuclide_mark")]
            energies = [_calib_eval(best, e) for e in energies]
            annotations = [
                re_search_annotation(a, energies, search_ys, args, key, search_smooth,
                                     resolution, raw_ys=nets)
                for a in annotations
            ]
            # Einzelnuklide bei gewaehlter Kette: reiner Overlay. Markiert
            # werden genau die eigenen Gamma-Linien des Nuklids (Datenbank),
            # fest auf ihrer Nominalenergie in der kalibrierten Achse - ohne
            # Peak-Suche, ohne SNR-Test, ohne Pruefung der Ketten-Zuordnung.
            nuclide_mark_verdicts: List[str] = []
            for a in annotations:
                if a.get("nuclide_mark"):
                    a["mark_only"] = True
                    amp = a.get("rel_amp")
                    amp_txt = (
                        f" (rel. intensity {float(amp):.2f})"
                        if amp is not None else ""
                    )
                    nuclide_mark_verdicts.append(
                        f"  {a['label']}: own gamma line{amp_txt} - overlay"
                    )
            chain_calib = best
            if best.get("verdict_status") == "warn":
                if best.get("offset_only"):
                    warn_head = (
                        f"WARNING: {best['chain_matched']} chain anchor(s) only - constant "
                        f"offset {float(best['offset_keV']):+.2f} keV applied, axis not "
                        "stretched"
                    )
                elif float(best["matching_score"]) < float(args.chain_calib_min_score):
                    warn_head = (
                        f"WARNING: MatchingScore {best['matching_score']:.0f}/100 low "
                        f"(target >= {args.chain_calib_min_score:.0f})"
                    )
                else:
                    warn_head = (
                        f"WARNING: MatchingScore {best['matching_score']:.0f}/100, but "
                        "chain assignment incomplete"
                    )
                calib_warning = warn_head + "\nchain overlay possibly not matching"
            if ghost_info:
                ghost_txt = (
                    f"GHOST SUSPECT: {_calib_label_en(ghost_info['alt_label'])} explains "
                    f"the same peaks with {ghost_info['alt_score']:.0f}/100 "
                    f"(gap {ghost_info['gap']:.0f} < {float(args.ghost_margin):.0f}) "
                    "- chain assignment ambiguous"
                )
                calib_warning = f"{calib_warning}\n{ghost_txt}" if calib_warning else ghost_txt
            print(
                f"\nChain calibration applied: {best['calib_label']}, "
                f"{_calib_model_name(best)}, reliable roughly "
                f"{best['anchor_lo']:.0f}-{best['anchor_hi']:.0f} keV."
            )
            if best.get("verdict_status") == "warn":
                if best.get("offset_only"):
                    print(
                        f"WARNING: offset fallback - only {best['chain_matched']} chain line(s) "
                        f"anchored, the axis is shifted by "
                        f"{float(best['offset_keV']):+.2f} keV only (scale not checked) - the "
                        "overlay of the decay chain may not fit the spectrum."
                    )
                elif float(best["matching_score"]) < float(args.chain_calib_min_score):
                    print(
                        f"WARNING: MatchingScore {best['matching_score']:.0f}/100 is in the "
                        f"warning zone ({args.chain_calib_warn_score:.0f}-"
                        f"{args.chain_calib_min_score:.0f}) - the overlay of the decay chain "
                        "may not fit the spectrum."
                    )
                else:
                    print(
                        f"WARNING: MatchingScore {best['matching_score']:.0f}/100 is good, but the "
                        "chain assignment is incomplete (see the findings) - the overlay of the "
                        "decay chain may not fit the spectrum."
                    )
                if best.get("verdict_reasons"):
                    print("      Befund: " + "; ".join(best["verdict_reasons"]))
            if energies[-1] > best["anchor_hi"] + 100:
                print(
                    f"Note: the axis range above {best['anchor_hi']:.0f} keV lies outside the "
                    "reliable calibration (the calibration is extrapolated there)."
                )
            print("Residual per line (raw position -> calibrated, target = literature):")
            contested_labels = set((ghost_info or {}).get("contested") or {})
            for m in best["matched"]:
                tag = "extra anchor " if m.get("aux") else ""
                ghost_tag = "  [GHOST?]" if str(m["label"]) in contested_labels else ""
                amp_txt = (
                    f"{m['wsum']:.3f} ({m['n']} lines)" if int(m["n"]) > 1
                    else f"{m['wsum']:.3f}"
                )
                x_show = float(m.get("x_anchor") or m["x"])
                print(
                    f"  {tag}{_compact_line_label(m['label']):28s} lit {m['cen_lit']:8.2f}  "
                    f"roh {x_show:8.2f} -> kal. "
                    f"{_calib_eval(best, x_show):8.2f}  "
                    f"Residuum {m['resid']:+6.2f} keV  relAmp {amp_txt}  SNR {m['snr']:5.1f}"
                    f"{ghost_tag}"
                )
            if best["unmatched"]:
                print("Expected lines that were not matched: " + ", ".join(best["unmatched"]))
            if best.get("in_blob"):
                print(
                    "Inside an unresolved peak complex (cannot be told apart "
                    "on its own): " + ", ".join(best["in_blob"])
                )
            if nuclide_mark_verdicts:
                print("\nSingle-nuclide marks (in addition to the chosen chain):")
                for v in nuclide_mark_verdicts:
                    print(v)
            # --- Fremde Peaks: deutliche Peaks, die die gewaehlte Kette nicht
            # erklaert. Sie werden im Plot als "NA - <E> keV" markiert und mit
            # den besten Kandidaten aus allen Ketten + Referenznukliden gemeldet.
            if not args.no_foreign_report:
                sel_lines = [
                    float(e) for ck, cv in chain_specs for _n, e, _a in chain_lines(ck, cv)
                ]
                sel_lines += [float(e) for nk in nuclide_keys for e in NUCLIDES[nk]]
                matched_x = [float(m["x"]) for m in best["matched"] if not m.get("aux")]
                f_min_snr = max(4.0, float(args.foreign_min_snr))
                lo_raw = float(best["anchor_lo"]) - 40.0
                hi_raw = float(best["anchor_hi"]) + 40.0
                cand_db: List[Tuple[float, str, str]] = []
                cand_seen = set()
                for ck in sorted(manual_chain_keys()):
                    for cv in chain_variants(ck):
                        for n, e, _a in chain_lines(ck, cv):
                            key = (str(n).upper(), round(float(e), 2))
                            if key in cand_seen:
                                continue
                            cand_seen.add(key)
                            cand_db.append(
                                (float(e), str(n),
                                 f"{nuclide_label(ck)} {CHAIN_VARIANT_LABELS.get(cv, cv)}")
                            )
                for nk, nlines in NUCLIDES.items():
                    for e in nlines:
                        key = (nk.upper(), round(float(e), 2))
                        if key in cand_seen:
                            continue
                        cand_seen.add(key)
                        cand_db.append((float(e), nuclide_label(nk), "Referenznuklid"))
                peaks_cal = [
                    (_calib_eval(best, float(p["x_centroid"])), float(p.get("fwhm") or 0.0))
                    for p in peak_list
                    if not p.get("grid") and float(p["snr"]) >= f_min_snr
                ]
                if os.environ.get("GN_DEBUG_PEAKS"):
                    print("[debug] peaks_cal:", [(round(a,1), round(b,1)) for a, b in peaks_cal])
                foreign_peaks = []
                for p in peak_list:
                    if p.get("grid"):
                        continue  # synthetischer Grid-Buckel
                    if float(p["snr"]) < f_min_snr:
                        continue
                    x_raw = float(p["x_centroid"])
                    if not (lo_raw <= x_raw <= hi_raw):
                        continue  # ausserhalb des verlaesslichen Kalibrierbereichs
                    if any(
                        abs(x_raw - mx) <= max(2.0, 0.4 * float(p["fwhm"]))
                        for mx in matched_x
                    ):
                        continue  # Peak dient bereits als Ketten-Anker
                    cal_e = _calib_eval(best, x_raw)
                    fwhm_p = float(p["fwhm"]) or 0.0
                    # Formfilter: schmale Rausch-Rippen (FWHM < 2.5 % der
                    # Energie, maessige SNR) sind keine CsI(Tl)-Peaks und
                    # fluteten die NA-Liste (schwache Th-232-Probe: 9 von 14 'NA' waren
                    # 2-5 keV breite Noise-Strukturen bei 300-1500 keV).
                    # Schmale Strukturen mit SNR >= 20 bleiben erhalten
                    # (Compton-Kanten koennen schmale Maxima erzeugen).
                    if fwhm_p / max(abs(cal_e), 1.0) < 0.025 and float(p["snr"]) < 20.0:
                        continue
                    tol = max(2.5, 0.75 * fwhm_p)
                    if any(abs(cal_e - ce) <= tol for ce in sel_lines):
                        continue  # durch eine Ketten-/Nuklidlinie erklaerbar
                    cands, cands_bonus = _foreign_candidate_hints(
                        cal_e, fwhm_p, cand_db, peaks_cal
                    )
                    foreign_peaks.append({
                        "x_cal": cal_e, "x_raw": x_raw,
                        "snr": float(p["snr"]), "fwhm": fwhm_p, "cands": cands,
                        "cands_bonus": cands_bonus,
                    })
                def report_foreign_peaks_chain() -> None:
                    """NA-Nummern, Liste und Plot-Markierungen. V0.21: laeuft erst
                    nach dem Compton-Muster - ein Peak auf der Kante oder dem
                    Buckel traegt deren Markierung und keine zweite 'NA'-Marke."""
                    if not foreign_peaks:
                        print(
                            "\nForeign peaks: none - every clear peak is explained by the "
                            "chosen chain."
                        )
                        return
                    # Aufsteigend nach kalibrierter Energie; Index NA1, NA2, ...
                    foreign_peaks.sort(key=lambda fp: float(fp["x_cal"]))
                    for k, fp in enumerate(foreign_peaks, start=1):
                        fp["na_id"] = f"NA{k}"
                    print(
                        f"\n--- Foreign peaks: {len(foreign_peaks)} clear peak(s) without "
                        "chain assignment (plot label 'NA1 - <E> keV') ---"
                    )
                    print(
                        "  Candidate suggestions: by energy closeness; at the end the candidates "
                        "whose other lines also lie on peaks"
                    )
                    for fp in foreign_peaks:
                        print(
                            f"  {fp['na_id']}: Peak kal. {fp['x_cal']:.1f} keV "
                            f"(roh {fp['x_raw']:.1f}, "
                            f"SNR {fp['snr']:.1f}, FWHM {fp['fwhm']:.1f}):"
                        )
                        if fp["cands"]:
                            for c in fp["cands"]:
                                print(_format_foreign_candidate(c))
                        if fp.get("cands_bonus"):
                            for c in fp["cands_bonus"]:
                                print(_format_foreign_candidate(c, bonus=True))
                        if not fp["cands"] and not fp.get("cands_bonus"):
                            print("      no matching candidate in the chains/reference nuclides")
                        verdict = _format_foreign_verdict(
                            list(fp["cands"]) + list(fp.get("cands_bonus", []))
                        )
                        if verdict:
                            print(verdict)
                    for fp in foreign_peaks:
                        idx = min(
                            range(len(pre_calib_energies)),
                            key=lambda i: abs(pre_calib_energies[i] - fp["x_raw"]),
                        )
                        lbl = _foreign_label_text(
                            str(fp["na_id"]), float(fp["x_cal"]), fp
                        )
                        annotations.append(make_annotation(
                            x=float(fp["x_cal"]), y=float(search_ys[idx]),
                            detected=True, mark_only=True, foreign=True,
                            color="#9467bd", label=lbl, peak_text=lbl,
                        ))
                foreign_report = report_foreign_peaks_chain
        else:
            if best is not None:
                print(
                    f"No chain calibration applied: best candidate "
                    f"{best['calib_label']} "
                    f"with MatchingScore {best['matching_score']:.0f}/100"
                )
                if best.get("verdict_reasons"):
                    print("      Grund: " + "; ".join(best["verdict_reasons"]))
            else:
                print("No chain calibration applied: no valid fit candidate.")
            print(
                f"      Requirements: MatchingScore >= {args.chain_calib_min_score:.0f}/100 "
                f"(warning zone {args.chain_calib_warn_score:.0f}-"
                f"{args.chain_calib_min_score:.0f}: adopted with a warning), "
                f"at least {min_lines} strong lines, core RMS <= {max_rms_fwhm:.1f} x FWHM, "
                f"at most {args.chain_calib_max_missing_strong:.0%} missing strong lines."
            )

    # --- Fremde Peaks auch im Einzelnuklid-Modus (ohne Kettenkalibrierung):
    # Peak-Suche ueber mehrere Glaettungsskalen (fusioniert), Achse ist die
    # ungekalibrierte Rohachse; erklaerte Linien der gewaehlten Nuklide werden
    # uebergangen, der Rest wird als NA mit Kandidaten gemeldet.
    if (
        do_annotation and nuclide_keys and not chain_specs
        and not args.no_foreign_report and x_unit == "keV"
    ):
        pl = merge_peak_lists([
            spectrum_peak_list(energies, search_ys, resolution, smooth_window=s)
            for s in (5, 20, 60)
        ])
        sel_lines = [float(e) for nk in nuclide_keys for e in NUCLIDES[nk]]
        f_min_snr = max(4.0, float(args.foreign_min_snr))
        cand_db: List[Tuple[float, str, str]] = []
        cand_seen = set()
        for ck in sorted(manual_chain_keys()):
            for cv in chain_variants(ck):
                for n, e, _a in chain_lines(ck, cv):
                    key = (str(n).upper(), round(float(e), 2))
                    if key in cand_seen:
                        continue
                    cand_seen.add(key)
                    cand_db.append(
                        (float(e), str(n),
                         f"{nuclide_label(ck)} {CHAIN_VARIANT_LABELS.get(cv, cv)}")
                    )
        for nk, nlines in NUCLIDES.items():
            for e in nlines:
                key = (nk.upper(), round(float(e), 2))
                if key in cand_seen:
                    continue
                cand_seen.add(key)
                cand_db.append((float(e), nuclide_label(nk), "Referenznuklid"))
        peaks_raw = [
            (float(p["x_centroid"]), float(p.get("fwhm") or 0.0))
            for p in pl
            if not p.get("grid") and float(p["snr"]) >= f_min_snr
        ]
        for p in pl:
            if p.get("grid") or float(p["snr"]) < f_min_snr:
                continue
            x_raw = float(p["x_centroid"])
            fwhm_p = float(p["fwhm"]) or 0.0
            if fwhm_p / max(abs(x_raw), 1.0) < 0.025 and float(p["snr"]) < 20.0:
                continue  # schmale Noise-Rippe, kein CsI-Peak
            tol = max(2.5, 0.75 * fwhm_p)
            if any(abs(x_raw - ce) <= tol for ce in sel_lines):
                continue  # durch die gewaehlten Nuklidlinien erklaert
            cands, cands_bonus = _foreign_candidate_hints(
                x_raw, fwhm_p, cand_db, peaks_raw
            )
            foreign_peaks.append({
                "x_cal": x_raw, "x_raw": x_raw,
                "snr": float(p["snr"]), "fwhm": fwhm_p, "cands": cands,
                "cands_bonus": cands_bonus,
            })
        def report_foreign_peaks_manual() -> None:
            """NA-Nummern, Liste und Plot-Markierungen (laeuft nach dem
            Compton-Muster, siehe report_foreign_peaks_chain)."""
            if not foreign_peaks:
                print(
                    "\nForeign peaks: none - every clear peak lies on the lines "
                    "of the chosen nuclides."
                )
                return
            foreign_peaks.sort(key=lambda fp: float(fp["x_cal"]))
            for k, fp in enumerate(foreign_peaks, start=1):
                fp["na_id"] = f"NA{k}"
            print(
                f"\n--- Foreign peaks (single-nuclide mode): "
                f"{len(foreign_peaks)} clear peak(s) outside the chosen "
                "nuclide lines (plot label 'NA1 - <E> keV') ---"
            )
            print(
                "  Candidate suggestions: by energy closeness; at the end the candidates "
                "whose other lines also lie on peaks"
            )
            for fp in foreign_peaks:
                print(
                    f"  {fp['na_id']}: peak at {fp['x_cal']:.1f} keV "
                    f"(SNR {fp['snr']:.1f}, FWHM {fp['fwhm']:.1f}):"
                )
                if fp["cands"]:
                    for c in fp["cands"]:
                        print(_format_foreign_candidate(c))
                if fp.get("cands_bonus"):
                    for c in fp["cands_bonus"]:
                        print(_format_foreign_candidate(c, bonus=True))
                if not fp["cands"] and not fp.get("cands_bonus"):
                    print("      no matching candidate in the chains/reference nuclides")
                verdict = _format_foreign_verdict(
                    list(fp["cands"]) + list(fp.get("cands_bonus", []))
                )
                if verdict:
                    print(verdict)
            for fp in foreign_peaks:
                lbl = _foreign_label_text(
                    str(fp["na_id"]), float(fp["x_cal"]), fp
                )
                idx = min(
                    range(len(energies)),
                    key=lambda i: abs(energies[i] - fp["x_raw"]),
                )
                annotations.append(make_annotation(
                    x=float(fp["x_cal"]), y=float(search_ys[idx]),
                    detected=True, mark_only=True, foreign=True,
                    color="#9467bd", label=lbl, peak_text=lbl,
                ))
        foreign_report = report_foreign_peaks_manual

    # --- Compton-Muster im Einzelnuklid-Modus (Ein-Linien-Nuklide wie
    # Cs137/K40/Kr85): Compton-Continuum, Comptonkante und Backscatter-
    # Buckel nachweisen und im Plot markieren. Ab ~350 keV Linienenergie,
    # darunter fehlen Kante und Backscatter praktisch; Analyse immer mit
    # mindestens 30-Bin-Glaettung (Rohkurve ist zu verrauscht).
    comp_candidates = _compton_line_candidates(nuclide_keys, chain_specs, args)
    if (
        do_annotation and comp_candidates
        and not args.no_compton_pattern and x_unit == "keV"
    ):
        comp_mode = ("single nuclide with a one-line spectrum"
                     if (len(comp_candidates) == 1 and not chain_specs)
                     else "strongest line of the selection")
        nk_c, e_line = str(comp_candidates[0][0]), float(comp_candidates[0][1])
        if e_line >= COMPTON_MIN_LINE_KEV:
            comp_win = max(30, int(args.smooth or 0))
            comp_ys = smooth_counts(nets, comp_win)
            n_c = len(comp_ys)

            def _cmed(lo, hi):
                vals = [comp_ys[i] for i in range(n_c) if lo <= energies[i] <= hi]
                return float(median(vals)) if vals else 0.0

            def _cbins(lo, hi) -> int:
                return sum(1 for i in range(n_c) if lo <= energies[i] <= hi)

            def _bin_sigma(lo, hi) -> float:
                """Rauschen pro Bin im Fenster: MAD der Binkerdifferenzen.
                Trendunabhaengig - funktioniert auch auf dem fallenden Continuum."""
                vals = [nets[i] for i in range(n_c) if lo <= energies[i] <= hi]
                if len(vals) < 6:
                    return 0.0
                diffs = [vals[i + 1] - vals[i] for i in range(len(vals) - 1)]
                return float(_mad_sigma(diffs)) / math.sqrt(2.0)

            def _med_sigma(lo, hi) -> float:
                """Rauschen eines Fenster-Medians, konservativ gerechnet (ohne
                Anrechnung der 30-Bin-Glaettung), damit nichts durchs Sieben
                zum Peak wird."""
                sig_b = _bin_sigma(lo, hi)
                n_bins = _cbins(lo, hi)
                if sig_b <= 0.0 or n_bins < 2:
                    return 0.0
                return 1.25 * sig_b / math.sqrt(float(n_bins))

            comp_guard = not args.no_compton_noise_guard
            comp_min_snr = max(0.0, float(args.compton_min_snr))
            comp_bin_factor = max(0.0, float(args.compton_edge_min_bin_sigma))
            comp_min_peak_snr = max(0.0, float(args.compton_min_peak_snr))
            comp_bs_min_snr = max(0.0, float(args.compton_backscatter_min_snr))

            # Stehen mehrere Kandidaten zur Wahl (mehrfache Nuklidauswahl oder
            # Zerfallsreihe), nimmt das Programm die Linie, die im Spektrum
            # tatsaechlich steht: groesste Peakhoehe ueber dem lokalen Continuum,
            # ins Rauschen eines Bins gesetzt. Bei Gleichstand entscheidet die
            # Literaturintensitaet, dann die hoehere Energie.
            if len(comp_candidates) > 1:
                def _line_score(e_c: float) -> float:
                    half_c = max(45.0, 0.12 * e_c)
                    idx_c = max(
                        (i for i in range(n_c) if abs(energies[i] - e_c) <= half_c),
                        key=lambda i: comp_ys[i], default=None)
                    if idx_c is None:
                        return -1.0e6
                    vals_c = [comp_ys[i] for i in range(n_c)
                              if abs(energies[i] - e_c) <= half_c]
                    sig_c = _bin_sigma(e_c - half_c, e_c + half_c)
                    top_c = float(comp_ys[idx_c]) - float(median(vals_c))
                    snr_c = (top_c / sig_c) if sig_c > 0.0 else top_c
                    # Der staerkste Punkt muss auch an der Linie stehen: ein
                    # fremder Peak am Fensterrand darf die Linie nicht gewinnen
                    # lassen (sonst analysiert man etwa die Cs137-Kante als
                    # BI212-Kante).
                    dist_c = abs(float(energies[idx_c]) - e_c)
                    tol_c = max(15.0, 0.05 * e_c)
                    return snr_c if dist_c <= tol_c else snr_c - 1000.0

                comp_candidates = sorted(
                    comp_candidates,
                    key=lambda c: (-_line_score(float(c[1])), -float(c[2]), -float(c[1])),
                )
                nk_c, e_line = str(comp_candidates[0][0]), float(comp_candidates[0][1])

            half_a = max(45.0, 0.12 * e_line)
            idx_pk = max(
                (i for i in range(n_c) if abs(energies[i] - e_line) <= half_a),
                key=lambda i: comp_ys[i], default=None,
            )
            axis_off = (float(energies[idx_pk]) - e_line) if idx_pk is not None else 0.0
            edge_cal = e_line * (2.0 * e_line) / (511.0 + 2.0 * e_line)
            # Erste Sicherheitsebene: die eigene Linie muss sauber stehen. Ist ihr
            # SNR schlecht, sind Continueumsschwankungen keine Compton-Kante.
            sig_pk_bin = _bin_sigma(e_line - half_a, e_line + half_a)
            pk_vals = [comp_ys[i] for i in range(n_c)
                       if abs(energies[i] - e_line) <= half_a]
            pk_val = float(comp_ys[idx_pk]) if idx_pk is not None else 0.0
            pk_base = float(median(pk_vals)) if pk_vals else 0.0
            pk_snr = ((pk_val - pk_base) / sig_pk_bin) if (
                idx_pk is not None and sig_pk_bin > 0.0) else 0.0
            comp_skip = ""
            if comp_guard and pk_snr < comp_min_peak_snr:
                comp_skip = (
                    f"SNR of the {nuclide_label(nk_c)} line {e_line:.1f} keV is {pk_snr:.1f} "
                    f"(peak {pk_val - pk_base:.0f} counts above the continuum, "
                    f"noise {sig_pk_bin:.1f} counts/bin) - needed would be "
                    f"{comp_min_peak_snr:.1f}")
            edge_pred = edge_cal + axis_off
            steep_i, steep_g = None, 0.0
            for i in range(2, n_c - 2):
                if edge_pred - 45.0 <= energies[i] <= edge_pred + 45.0:
                    g = (comp_ys[i + 2] - comp_ys[i - 2]) / max(
                        energies[i + 2] - energies[i - 2], 1e-9)
                    if g < steep_g:
                        steep_g, steep_i = g, i
            lvl_b = _cmed(edge_pred - 38.0, edge_pred - 6.0)
            lvl_a = _cmed(edge_pred + 8.0, edge_pred + 55.0)
            edge_step = lvl_b - lvl_a
            sig_edge_bin = _bin_sigma(edge_pred - 60.0, edge_pred + 60.0)
            sig_step = math.sqrt(
                _med_sigma(edge_pred - 38.0, edge_pred - 6.0) ** 2
                + _med_sigma(edge_pred + 8.0, edge_pred + 55.0) ** 2
            )
            edge_snr = (edge_step / sig_step) if sig_step > 0.0 else 0.0
            edge_ok = (
                steep_i is not None and lvl_b >= 8.0
                and lvl_b >= 1.25 * lvl_a + 4.0
            )
            edge_reject = ""
            if edge_ok and comp_guard:
                if edge_step < comp_min_snr * sig_step:
                    edge_ok = False
                    edge_reject = (
                        f"step height {edge_step:.1f} counts = {edge_snr:.1f} sigma, "
                        f"needed would be {comp_min_snr:.1f} sigma")
                elif sig_edge_bin > 0.0 and edge_step < comp_bin_factor * sig_edge_bin:
                    edge_ok = False
                    edge_reject = (
                        f"step height {edge_step:.1f} counts stays below the noise "
                        f"of a single bin in the edge window ({sig_edge_bin:.1f} counts)")
            x_edge = float(energies[steep_i]) if edge_ok else edge_pred
            bs_lo, bs_hi = 165.0, 265.0
            bs_ok, bs_x, bs_v, bs_prom = False, 0.0, 0.0, 0.0
            bs_reject, bs_snr = "", 0.0
            if e_line - abs(axis_off) > bs_hi + 40.0:
                win_i = [i for i in range(n_c) if bs_lo <= energies[i] <= bs_hi]
                if win_i:
                    j = max(win_i, key=lambda i: comp_ys[i])
                    bs_x, bs_v = float(energies[j]), float(comp_ys[j])
                    # Untergrund linear zwischen den Flanken interpoliert:
                    # das Compton-Continuum steigt nach links stark an, ein
                    # Vergleich mit der (hoeheren) linken Flanke allein
                    # unterdrueckt echte Buckel (K40: 220-250-Fenster).
                    fl_l = _cmed(bs_lo, bs_x - 25.0)
                    fl_r = _cmed(bs_x + 25.0, bs_hi)
                    t = (bs_x - bs_lo) / max(bs_hi - bs_lo, 1e-9)
                    base_bs = (1.0 - t) * fl_l + t * fl_r
                    bs_prom = bs_v - base_bs
                    bs_ok = (
                        bs_prom >= max(12.0, 0.15 * bs_v) and bs_v >= 25.0
                        and bs_lo + 15.0 < bs_x < bs_hi - 15.0
                    )
                    # Rauschen der Prominenz: Flanken-Medians + Peakwert selbst
                    # (Peak ist ein geglaetteter Einzelbin, daher halbe Binbreite).
                    sig_bs = math.sqrt(
                        _med_sigma(bs_lo, bs_x - 25.0) ** 2
                        + _med_sigma(bs_x + 25.0, bs_hi) ** 2
                        + (0.5 * _bin_sigma(bs_lo, bs_hi)) ** 2
                    )
                    bs_snr = (bs_prom / sig_bs) if sig_bs > 0.0 else 0.0
                    if bs_ok and comp_guard and bs_prom < comp_bs_min_snr * sig_bs:
                        bs_ok = False
                        bs_reject = (
                            f"prominence +{bs_prom:.1f} counts = {bs_snr:.1f} sigma, "
                            f"needed would be {comp_bs_min_snr:.1f} sigma")
            cont_x = 0.55 * x_edge
            cont_lvl = _cmed(max(40.0, cont_x - 45.0), cont_x + 45.0)
            cont_sigma = _med_sigma(max(40.0, cont_x - 45.0), cont_x + 45.0)
            def _add_compton_marks() -> None:
                """Kante, Backscatter und Compton-Band als Plot-Markierungen."""
                band_x0 = bs_x if bs_ok else max(60.0, 0.13 * edge_cal)
                band_x1 = x_edge if edge_ok else edge_pred
                if edge_ok:
                    j_e = max(range(n_c), key=lambda i: abs(energies[i] - x_edge))
                    annotations.append(make_annotation(
                        x=x_edge, y=float(max(comp_ys[j_e], cont_lvl)),
                        detected=True, mark_only=True, color=plot_color("#17becf"),
                        label=f"Compton edge {x_edge:.0f} keV",
                        peak_text=f"Compton edge (of {nuclide_label(nk_c)} {e_line:.0f})",
                        compton_band=(band_x0, band_x1),
                        compton_band_owner=True, compton_marker=True,
                    ))
                if bs_ok:
                    j_b = max(range(n_c), key=lambda i: abs(energies[i] - bs_x))
                    annotations.append(make_annotation(
                        x=bs_x, y=float(bs_v), detected=True, mark_only=True,
                        color=plot_color("#17becf"), label=f"Backscatter {bs_x:.0f} keV",
                        peak_text=f"Backscatter bump (+{bs_prom:.0f} counts)",
                        compton_band=(
                            (band_x0, band_x1) if not edge_ok else None),
                        compton_marker=True,
                    ))

            if comp_skip:
                print(
                    f"\n--- Compton pattern ({nuclide_label(nk_c)} {e_line:.1f} keV, "
                    f"{comp_mode}): skipped ---"
                )
                print(f"  Reason: {comp_skip}")
                print(
                    "  No Compton mark in the plot (--compton-min-peak-snr, "
                    "--no-compton-noise-guard)."
                )
            elif edge_ok or bs_ok:
                print(
                    f"\n--- Compton pattern ({nuclide_label(nk_c)} {e_line:.1f} keV, "
                    f"line SNR {pk_snr:.1f}, "
                    f"{comp_mode}): ---"
                )
                print(
                    f"  Compton continuum: ~{cont_lvl:.0f} counts around "
                    f"{cont_x:.0f} keV (falling towards the edge), noise "
                    f"~{cont_sigma:.1f} counts"
                )
                if edge_ok:
                    print(
                        f"  Compton edge: formula {edge_cal:.0f} keV "
                        f"(axis-adapted ~{edge_pred:.0f}), sharpest drop "
                        f"at {x_edge:.0f} keV ({steep_g:.1f} counts/keV), "
                        f"step {lvl_b:.0f} -> {lvl_a:.0f} counts "
                        f"({edge_step:.1f} counts = {edge_snr:.1f} sigma)"
                    )
                else:
                    print(
                        f"  Compton edge (formula ~{edge_cal:.0f} keV): "
                        + (edge_reject if edge_reject else "no clear step measurable")
                    )
                if bs_ok:
                    print(
                        f"  Backscatter bump: {bs_x:.0f} keV, "
                        f"+{bs_prom:.0f} counts above the flanks ({bs_snr:.1f} sigma)"
                    )
                else:
                    print("  Backscatter bump (165-265 keV): "
                          + (bs_reject if bs_reject else "not pronounced"))
                _add_compton_marks()      # <-- angenommene Analyse: Markierungen setzen
            elif edge_reject or bs_reject:
                print(
                    f"\n--- Compton pattern ({nuclide_label(nk_c)} {e_line:.1f} keV, "
                    f"{comp_mode}): rejected ---"
                )
                print(
                    f"  Compton continuum: ~{cont_lvl:.0f} counts around "
                    f"{cont_x:.0f} keV, noise ~{cont_sigma:.1f} counts"
                )
                if edge_reject:
                    print(f"  Compton edge (formula ~{edge_cal:.0f} keV): {edge_reject}")
                if bs_reject:
                    print(f"  Backscatter bump (165-265 keV): {bs_reject}")
                print(
                    "  No Compton mark in the plot - the signal is too close to the noise "
                    "(--compton-min-snr, --no-compton-noise-guard)."
                )
                _add_compton_marks()

    # --- Fremde Peaks melden (V0.21: nach dem Compton-Muster) ---------------
    # Ein Peak, der auf der nachgewiesenen Compton-Kante oder dem gefundenen
    # Backscatter-Buckel sitzt, ist damit benannt: er faellt aus der NA-Liste
    # heraus und traegt die Compton-Markierung, nicht zwei Markierungen.
    if foreign_report is not None:
        compton_marks = [a for a in annotations if a.get("compton_marker")]
        if bool(getattr(args, "compton_owns_foreign", True)) and compton_marks:
            keep: List[Dict[str, object]] = []
            owned: List[Tuple[Dict[str, object], Dict[str, object], float, float]] = []
            for fp in foreign_peaks:
                tol = max(COMPTON_OWN_NA_MIN_KEV,
                          COMPTON_OWN_NA_FWHM * float(fp["fwhm"] or 0.0))
                mark = min(compton_marks,
                           key=lambda a: abs(float(a["x"]) - float(fp["x_cal"])))
                dist = abs(float(mark["x"]) - float(fp["x_cal"]))
                if dist <= tol:
                    owned.append((fp, mark, dist, tol))
                else:
                    keep.append(fp)
            if owned:
                foreign_peaks[:] = keep
                print(
                    "\nPeak(s) sitting on the Compton pattern - they keep the Compton "
                    "mark instead of an NA mark:"
                )
                for fp, mark, dist, tol in owned:
                    print(
                        f"  {float(fp['x_cal']):.1f} keV -> {mark['label']} "
                        f"({dist:.1f} keV away, window {tol:.1f} keV)"
                    )
        foreign_report()

    # --- Auto Detect: jeder Peak des Inventars wird im Spektrum markiert ----
    # (NA1, NA2, NA3 ... an seiner eigenen Position; kein Fit, kein ROI, keine
    # FWHM-Auswertung - die Markierung nennt den gefundenen Peak und, wenn das
    # Verdikt dazu ein Nuclid hat, dieses Nuclid in Klammern: 'NA1 - 83 keV (Pb212)').
    if auto_info is not None and do_annotation and not chain_specs and not nuclide_keys:
        annotations.extend(auto_detect_plot_marks(auto_info, energies, search_ys))

    if do_annotation:
        # Mehrere Solllinien desselben Nuklids, die auf demselben Peak landen,
        # bleiben nicht als Mehrfachmarkierung stehen.
        annotations = merge_same_peak_nuclide_marks(annotations)
        # --- ROI auf dem (ggf. kalibrierten) Spektrum ---
        for a in annotations:
            if a.get("auto_mark"):
                continue
            if a.get("calib_only"):
                # Nur-Achsenanker (Rolle 'anchor'): Peak-Suche stuetzt die
                # Kalibrierung, aber es gibt keine ROI/FWHM-Auswertung.
                continue
            add_roi_fields(a, energies, counts, analysis_ys, args, x_unit,
                           foot_smoothing=foot_smoothing_eff)

        print()
        print("Peak search / peak marking:")
        for a in annotations:
            if a.get("calib_only"):
                # Rolle 'anchor': Peak-Suche stuetzt nur die Kalibrierung, keine
                # ROI/FWHM-Auswertung - deshalb keine Messzeile hier.
                if str(a.get("nuclide_key") or "") in XRAY_SUPPLEMENT_KEYS:
                    msg = (f"  {a['label']}: X-ray evidence line "
                           "(no axis role, no ROI/FWHM evaluation)")
                else:
                    msg = f"  {a['label']}: calibration anchor (no ROI/FWHM evaluation)"
            elif a.get("overlay"):
                msg = f"  {a['label']}: overlay mark (no peak search)"
            elif a.get("nuclide_mark"):
                # Marke steht auf der Nominalenergie; die Auskunft sagt, ob
                # dort (kalibriert) ein Peak sitzt - ehrlich, ohne Anziehung.
                if a.get("detected"):
                    msg = f"  {a['label']}: peak at the line (mark only)"
                elif a.get("mark_peak_x") is not None:
                    d = abs(float(a["mark_peak_x"]) - float(a.get("x") or 0.0))
                    msg = (
                        f"  {a['label']}: nearest peak {float(a['mark_peak_x']):.1f} keV "
                        f"({d:.1f} keV away) - not at the line"
                    )
                elif a.get("local_max"):
                    msg = f"  {a['label']}: local maximum near the window, not at the line"
                else:
                    msg = f"  {a['label']}: no peak at this position"
            elif a.get("detected"):
                msg = f"  {a['label']}: found"
                if a.get("mark_only"):
                    msg += " (mark only)"
                if a.get("via_integral") and a.get("integral_snr") is not None:
                    msg += (
                        f" (integral over {int(a.get('integral_bins') or 0)} bins: "
                        f"{float(a.get('integral_excess') or 0.0):.0f} counts = "
                        f"{float(a['integral_snr']):.1f} sigma, "
                        f"needed {float(getattr(args, 'peak_integrated_snr', 0.0)):.1f})")
            elif a.get("drift_peak_x") is not None:
                ref_e = float(a.get("expected_energy") or a.get("x") or 0.0)
                msg = (
                    f"  {a['label']}: peak only at {float(a['drift_peak_x']):.1f} keV "
                    f"({float(a.get('drift_keV') or 0.0):.1f} keV away from the line) - "
                    "no signal at the line"
                )
            elif a.get("local_max"):
                msg = f"  {a['label']}: local maximum, but not strong enough"
                if a.get("integral_snr") is not None:
                    msg += (
                        f" (height {float(a.get('peak_height') or 0.0):.1f} counts, "
                        f"needed {float(a.get('needed_height') or 0.0):.1f}; integral "
                        f"{float(a['integral_snr']):.1f} sigma, needed "
                        f"{float(getattr(args, 'peak_integrated_snr', 0.0)):.1f})")
            elif not a.get("has_window", True):
                msg = f"  {a['label']}: no data in the search window"
            else:
                msg = f"  {a['label']}: no local maximum found"

            # Ein Peak, der nicht mittig auf der Linie sitzt, wird benannt:
            # der Marker gehoert zur Linie, und der Leser sieht, wie weit der
            # Gipfel wirklich daneben liegt.
            exp_e = a.get("expected_energy")
            if (exp_e is not None and a.get("x") is not None
                    and not a.get("overlay") and not a.get("mark_only")
                    and not a.get("nuclide_mark")):
                gap = float(a["x"]) - float(exp_e)
                if abs(gap) > max(2.0, 0.25 * float(a.get("fwhm") or 0.0)):
                    msg += (
                        f" (peak {float(a['x']):.1f} keV = {abs(gap):.1f} keV "
                        f"{'above' if gap > 0 else 'below'} the line)"
                    )

            extras: List[str] = []
            if a.get("detected") and not a.get("calib_only"):
                # ROI- und FWHM-Angaben hoeren zu einem als Peak erkannten
                # Signal. Bei Erwartungsmarkierungen (kein Signal) entfallen sie;
                # bei Nur-Achsenankern (Rolle 'anchor') ebenfalls - dort gibt es
                # bewusst keine ROI/FWHM-Auswertung.
                if a.get("roi_counts") is not None:
                    try:
                        extras.append(f"ROI={int(round(float(a['roi_counts'])))}")
                    except Exception:
                        extras.append(f"ROI={a['roi_counts']}")
                fwhm_percent = a.get("fwhm_percent")
                if fwhm_percent is not None:
                    extras.append(f"FWHM={float(fwhm_percent):.2f}%")
                elif a.get("fwhm") is not None:
                    extras.append(f"FWHM={float(a['fwhm']):.3g}")
            amp = a.get("rel_amp")
            if amp is not None:
                try:
                    extras.append(f"relAmp={float(amp):.3f}")
                except Exception:
                    pass
            if extras:
                msg += ", " + ", ".join(extras)
            if a.get("roi_basis"):
                msg += f" [{a['roi_basis']}]"
            print(msg)

            if (
                args.peak_diag
                and not a.get("overlay")
                and not a.get("mark_only")
                and a.get("sigma") is not None
            ):
                fm = a.get("fwhm_model")
                integ_txt = ""
                if a.get("integral_snr") is not None:
                    integ_txt = (
                        f" Integral={float(a.get('integral_snr') or 0.0):.1f} sigma"
                        f" ({float(a.get('integral_excess') or 0.0):.0f} Counts,"
                        f" {int(a.get('integral_bins') or 0)} Bins)")
                print(
                    f"    [diag] baseline={float(a.get('baseline') or 0.0):.1f}"
                    f" sigma={float(a.get('sigma') or 0.0):.1f}"
                    f" needed>{float(a.get('needed_height') or 0.0):.1f}"
                    f" height={float(a.get('peak_height') or 0.0):.1f}"
                    f" localmax={bool(a.get('local_max'))}"
                    + integ_txt
                    + " FWHM_model="
                    + (f"{float(fm):.1f} keV" if fm is not None else "no"))
    else:
        print("Peak search disabled.")

    # CSV mit ggf. kalibrierten Energien schreiben.
    out_rows = list(zip(energies, counts))
    write_csv(args.output, out_rows)
    print(f"Writing {len(out_rows)} rows to {args.output}")

    # ROI-CSV
    if not args.no_roi_output:
        if auto_info is not None and not nuclide_keys and not chain_specs:
            print("Auto Detect runs no ROI evaluation - no roi.csv is written "
                  "(the signal table of Auto Detect is auto_detect.csv).")
        else:
            roi_path = args.roi_output
            if roi_path is None:
                roi_path = os.path.join(os.path.dirname(args.output) or ".", "roi.csv")
            write_roi_csv(roi_path, annotations, x_unit)
            print(f"ROI file written: {roi_path}")

    # Auto Detect: die Signaltabelle als CSV (dieselben Zeilen wie die PDF-Seiten)
    if auto_info is not None:
        auto_csv = os.path.join(os.path.dirname(args.output) or ".", "auto_detect.csv")
        write_auto_detect_csv(auto_csv, auto_info)
        print(f"Auto Detect table written: {auto_csv}")

    # Plot
    plot_file: Optional[str] = None
    if not args.no_plot:
        x_label = "Index" if args.energy_source == "index" else "Energy [keV]"
        y_label = "Net counts"
        base_title = f"Net spectrum: {os.path.basename(args.output)}"
        if chain_specs:
            base_title += "  (Overlay: " + ", ".join(
                f"{nuclide_label(ck)} [{CHAIN_VARIANT_LABELS_EN.get(cv, cv)}]"
                for ck, cv in chain_specs
            ) + ")"
        if calibration_source:
            if calib is not None and calib.get("coef") is not None:
                # Eine Kurve ist kein Versatz: die Zahl gehoert zum Bezugspunkt,
                # nicht zur ganzen Achse.
                base_title += (
                    f"  (Calibration: {calibration_source}, "
                    f"{calibration_fit_type(calib)}, "
                    f"correction at the reference peak {calibration_offset:+.2f} keV)"
                )
            else:
                base_title += f"  (Calibration: {calibration_source}, Offset: {calibration_offset:+.2f} keV)"
        # "[fitted: ...]" nur im kalibrierten Plot, nicht im "unfitted"-Plot.
        fitted_suffix = ""
        if chain_calib:
            fitted_suffix = (
                f"  [fitted: {_calib_label_en(chain_calib['calib_label'])}, "
                f"{_calib_model_name(chain_calib, english=True)}, "
                f"weak {chain_calib['weak_matched']} - strong {chain_calib['strong_matched']}"
                f"/{chain_calib['strong_total']}, "
                f"MatchingScore = {chain_calib['matching_score']:.0f}/100"
                + (" WARN]" if chain_calib.get("verdict_status") == "warn" else "]")
            )

        use_png = args.plot_format == "png" and HAS_MATPLOTLIB
        use_pdf = args.plot_format == "pdf" and HAS_MATPLOTLIB
        if args.plot_format == "pdf" and not HAS_MATPLOTLIB:
            print("The PDF plot needs matplotlib - falling back to SVG.", file=sys.stderr)
        fmt = "pdf" if use_pdf else ("png" if use_png else "svg")
        plot_dir = os.path.dirname(args.output) or "."
        plot_stem = os.path.basename(os.path.splitext(args.output)[0])
        # PDF-Modus: alle Plots werden in EINE mehrseitige PDF geschrieben.
        # Name: Datum, Modus (manual/auto), dann - nur bei Auswahl - Nuklide und
        # Kette (z. B. 2026-12-11_manual_Eu155+K40_U238-sec.pdf, 2026-12-11_auto).
        pdf_pages = None
        pdf_stem = build_result_pdf_stem(
            nuclide_keys, chain_specs, auto_mode=bool(getattr(args, "auto_suggest", False)))
        pdf_path = os.path.join(plot_dir, f"{pdf_stem}.pdf")
        # OUTPUT wird bei jedem Lauf neu angelegt; liegt die Datei trotzdem
        # schon da (absichtlich behalten), bekommt der neue Lauf _2, _3 ...
        # statt sie zu ueberschreiben.
        pdf_variant = 2
        while os.path.exists(pdf_path) and pdf_variant < 100:
            pdf_path = os.path.join(plot_dir, f"{pdf_stem}_{pdf_variant}.pdf")
            pdf_variant += 1
        if use_pdf:
            try:
                pdf_pages = PdfPages(pdf_path)
            except Exception as exc:
                print(f"PDF backend not usable ({exc}) - falling back to PNG.",
                      file=sys.stderr)
                use_pdf = False
                fmt = "png" if use_png else "svg"

        # Score-Tabelle fuer den kalibrierten Plot.
        calib_table: Optional[Tuple[List[str], List[List[str]], str]] = None
        if chain_calib is not None and not args.no_table:
            calib_table = (
                ["Chain/line", "Literature", "Calibrated", "Residual", "relAmp", "SNR"],
                [
                    [("Z " if m.get("aux") else "") + _compact_line_label(m["label"]),
                     f"{m['cen_lit']:.1f}",
                     f"{_calib_eval(chain_calib, float(m.get('x_anchor') or m['x'])):.1f}",
                     f"{m['resid']:+.1f}", f"{m['wsum']:.3f}", f"{m['snr']:.0f}"]
                    for m in sorted(chain_calib["matched"],
                                    key=lambda m: float(m["cen_lit"]))
                ],
                (
                    f"MatchingScore = {chain_calib['matching_score']:.0f}/100  "
                    f"({_calib_label_en(chain_calib['calib_label'])}, "
                    f"{_calib_model_name(chain_calib, english=True)}): strong lines "
                    f"{chain_calib['strong_matched']}/{chain_calib['strong_total']} "
                    f"({chain_calib['strong_cov'] * 100:.0f} %), all lines "
                    f"{chain_calib['chain_matched']}/{chain_calib['groups_total']} "
                    f"({chain_calib['all_cov'] * 100:.0f} %), residual "
                    f"{chain_calib['rms_tol']:.2f} x tolerance"
                    + (
                        f", aux anchors {chain_calib['aux_matched']}/{chain_calib['aux_total']}"
                        if chain_calib.get("aux_total") else ""
                    )
                ),
            )

        # Plot-Jobs (a/b/c):
        #  a) "unfitted"   : Overlay auf Literatur-Energien, ohne Score-Tabelle
        #  b) Hauptplot    : kalibrierte Achse + Score-Tabelle (falls PASST)
        #  c) Zoom-Plots   : kalibrierte Achse + Overlay im Bereich, ohne Score
        # Kalibrier-Typ fuer Plot-Fusszeile und ROI-Tabelle (Spalte 'calib').
        # Die 'unfitted'-Seite laesst die Fusszeile weg: dort gilt die Achse
        # ohne Korrektur.
        calib_result = calib if calib is not None else chain_calib
        calibration_page_fit = calibration_fit_type(calib_result)
        calibration_page_note = calibration_note_text(
            calib_result, calibration_offset, calibration_source)

        jobs: List[Dict[str, object]] = []
        calib_attempted = pre_calib_energies is not None
        if calib_attempted and not args.no_calib_plot:
            unfitted_title = base_title + "  [unfitted: overlay at literature energies]"
            if chain_calib is None and not manual_axis_applied:
                unfitted_title = base_title + "  [unfitted: chain calibration not applied]"
            jobs.append({
                "stem": f"{plot_stem}_unfitted",
                "title": unfitted_title,
                "energies": pre_calib_energies,
                "ys": display_ys,
                "anns": pre_calib_annotations or [],
                "table": ([], [], None),
                "badge": "unfitted",
                "kind": "unfitted",
            })

        # b) Hauptplot. Wenn die Kalibrierung versucht, aber verworfen wurde,
        #    ist er identisch mit (a) -> doppelten Plot vermeiden.
        if not (calib_attempted and chain_calib is None
                and not manual_axis_applied and not args.no_calib_plot):
            main_stem = (f"{plot_stem}_fitted"
                         if (chain_calib or manual_axis_applied) else plot_stem)
            main_title = base_title + fitted_suffix
            main_badge: Optional[str] = (
                "fitted" if (chain_calib or manual_axis_applied) else
                ("unfitted" if (chain_specs and do_annotation) else None)
            )
            jobs.append({
                "stem": main_stem,
                "title": main_title,
                "energies": energies,
                "ys": display_ys,
                "anns": annotations,
                "table": calib_table,
                "badge": main_badge,
                "warning": calib_warning,
                "kind": "main",
            })

        for lo, hi in plot_ranges:
            fr = _filter_series_to_range(energies, display_ys, annotations, lo, hi)
            if fr is None:
                print(f"Plot range {lo:g}-{hi:g} {x_unit}: no data, skipped.")
                continue
            fe, fn, fa = fr
            # Zoom-Plots nutzen dieselbe Achse wie der Hauptplot -> gleiches Label,
            # aber weiterhin ohne Score-Tabelle.
            zoom_badge = ("fitted" if (chain_calib or manual_axis_applied)
                          else ("unfitted" if calib_attempted else None))
            zoom_suffix = f"  [Zoom {lo:g}-{hi:g} {x_unit}]"
            if chain_calib:
                zoom_suffix += "  [fitted]"
            jobs.append({
                "stem": f"{plot_stem}_zoom_{lo:g}-{hi:g}",
                "title": base_title + zoom_suffix,
                "energies": fe, "ys": fn, "anns": fa,
                "table": ([], [], None),
                "badge": zoom_badge,
                "warning": calib_warning if chain_calib else None,
                "kind": "zoom",
            })

        # --- Log-Ansichten (optional, --log-plot) ---------------------------
        # Jede Linearsicht bekommt ihr logarithmisches Gegenstueck, und zwar
        # als eigene Seite direkt nach allen linearen Spektrum-Seiten: das
        # volle Spektrum plus je eingestelltem Zoom-Bereich eine Seite. Der
        # "unfitted"-Plot (Overlay auf Literatur-Energien) hat dasselbe
        # Spektrum wie der Hauptplot - sein Log-Zwilling entfaellt, wenn der
        # Hauptplot ebenfalls eine Log-Seite bekommt.
        if args.log_plot:
            has_main = any(j.get("kind") == "main" for j in jobs)
            log_jobs: List[Dict[str, object]] = []
            for j in jobs:
                if j.get("kind") == "unfitted" and has_main:
                    continue
                badge = str(j.get("badge") or "")
                log_jobs.append({
                    "stem": f"{j['stem']}_log",
                    "title": f"{j['title']}  {LOG_TITLE_SUFFIX}",
                    "energies": j["energies"], "ys": j["ys"], "anns": j["anns"],
                    "table": ([], [], None),
                    "badge": f"{badge} + log" if badge else "log",
                    "warning": j.get("warning"),
                    "kind": "log",
                    "y_log": True,
                })
            print(f"Log views ({LOG_TITLE_SUFFIX}) as extra plot pages: "
                  f"{len(log_jobs)} page(s)")
            jobs.extend(log_jobs)

        for job in jobs:
            pe = job["energies"]
            pn = job["ys"]
            pann = job["anns"]
            table_override = job.get("table")
            if table_override is not None:
                t_cols, t_rows, t_title = table_override
            else:
                t_ann = [a for a in pann if not a.get("overlay")
                         and not a.get("mark_only") and not a.get("nuclide_mark")]
                if not args.no_table and t_ann:
                    t_cols, t_rows = _build_table_rows_from_annotations(
                        t_ann, x_unit, calibration_page_fit)
                    t_title = ("Peaks / ROI   (delta = literature energy - energy "
                               f"at x, {x_unit})")
                else:
                    t_cols, t_rows, t_title = [], [], None

            stem = str(job["stem"])
            title = str(job["title"])
            plot_file = pdf_path if use_pdf else os.path.join(plot_dir, f"{stem}.{fmt}")
            # Log-Seite: y-Achse logarithmisch (symlog), Achsentitel weis't darauf.
            job_ylabel = f"{y_label} (log)" if job.get("y_log") else y_label
            plot_kwargs = dict(
                title=title, table_title=t_title, table_cols=t_cols, table_rows=t_rows,
                calibration_offset=calibration_offset, calibration_source=calibration_source,
                calibration_note=(None if job.get("kind") == "unfitted" else calibration_page_note),
                relamp_bar_frac=float(args.relamp_bar_height),
                show_relamp=not args.no_relamp_bars,
                badge=job.get("badge"),
                warning=job.get("warning"),
                y_log=bool(job.get("y_log")),
                unfitted=bool(job.get("kind") == "unfitted"),
            )
            # V0.17: Auto Detect summary on the main (full-range) plot page only
            if auto_info is not None and job.get("kind") == "main":
                # V0.19: the summary of the verdict, empty or not - an Auto Detect
                # page always carries the CAUTION note, and the note is what tells the
                # reader that this spectrum was read by Auto Detect. An empty verdict
                # must not make the note disappear with it.
                plot_kwargs["auto_summary_lines"] = _auto_plot_summary_lines(auto_info)
            if use_pdf:
                plot_ok = save_matplotlib_plot(
                    plot_file, pe, pn, pann,
                    xlabel=x_label, ylabel=job_ylabel,
                    width=args.plot_width, height=args.plot_height,
                    pdf_pages=pdf_pages, **plot_kwargs,
                )
            elif use_png:
                plot_ok = save_matplotlib_plot(
                    plot_file, pe, pn, pann,
                    xlabel=x_label, ylabel=job_ylabel,
                    width=args.plot_width, height=args.plot_height, **plot_kwargs,
                )
            else:
                plot_ok = save_svg_plot(
                    plot_file, pe, pn, pann,
                    xlabel=x_label, ylabel=job_ylabel,
                    width=args.plot_width, height=args.plot_height, **plot_kwargs,
                )
            if use_pdf:
                print(f"PDF page ({stem}) added: {pdf_path}" if plot_ok
                      else f"Plot skipped: {stem}")
            else:
                print(f"Plot written: {plot_file}" if plot_ok else f"Plot skipped: {plot_file}")

        # --- Auto Detect: Tabellen-Seiten (Inventar, Reihen, Nuklide, Signale)
        if auto_info is not None:
            try:
                n_auto = save_auto_detect_pages(
                    pdf_pages if use_pdf else None, auto_info,
                    int(args.plot_width), int(args.plot_height))
                if n_auto and use_pdf:
                    print(f"Auto Detect table page(s) added ({n_auto}): {pdf_path}")
            except Exception as exc:
                print(f"Auto Detect table page failed: {exc}", file=sys.stderr)

        # --- Reduced Decay-Scheme der gewaehlten Einzelnuklide ------------
        # Immer ein Schema pro Seite (ein Nuklid, eine Seite): zwei Schemata
        # nebeneinander drueckten die Beschriftungen der Niveaus und der
        # Gamma-Uebergange ineinander. Mutter auf Hohe des Q-Werts, Niveaus
        # der Tochternuklide, beta-/EC/alpha-Zweige mit Zweigintensitaet,
        # Gamma-Uebergange in keV.
        if nuclide_keys and not args.no_nuclide_scheme:
            try:
                n_nuc_scheme = append_nuclide_scheme_pages(
                    nuclide_keys, pdf_pages if use_pdf else None,
                    plot_dir, plot_stem, fmt,
                    int(args.plot_width), int(args.plot_height))
                if n_nuc_scheme and use_pdf:
                    print(f"Nuclide scheme page(s) in the PDF: {pdf_path}")
            except Exception as exc:
                print(f"Nuclide scheme page failed: {exc}",
                      file=sys.stderr)

        # --- Schema-Seite der gewaehlten Zerfallsreihe(n) ------------------
        # Dominante Kette (auch ohne eigene Gamma-Linien), direkt nach den
        # Spektrum-Seiten; die Nuklide mit Linien dieser Variante leuchtend
        # markiert, bei 'chem-sptd' die fehlenden Kettenglieder nur grau angedeutet.
        if chain_specs and not args.no_chain_scheme:
            try:
                n_scheme = append_chain_scheme_pages(
                    chain_specs, pdf_pages if use_pdf else None,
                    plot_dir, plot_stem, fmt,
                    int(args.plot_width), int(args.plot_height))
                if n_scheme and use_pdf:
                    print(f"Chain scheme page(s) added ({n_scheme}): {pdf_path}")
            except Exception as exc:
                print(f"Chain scheme page failed: {exc}", file=sys.stderr)

        # --- Uebersichts-Sheet: alle Linien der Reihen + Referenznuklide ---
        if not args.no_lines_sheet:
            sheet_path = pdf_path if use_pdf else os.path.join(plot_dir, f"{plot_stem}_lines.{fmt}")
            n_sheet = save_lines_overview(sheet_path, fmt, int(args.plot_width),
                                          int(args.plot_height),
                                          pdf_pages=pdf_pages, foreign_peaks=foreign_peaks)
            if n_sheet:
                if use_pdf:
                    print(f"Overview sheet as PDF page(s) added ({n_sheet}): {pdf_path}")
                elif n_sheet == 1:
                    print(f"Overview sheet written: {sheet_path}")

        if use_pdf and pdf_pages is not None:
            try:
                n_rep = save_console_report_pages(
                    pdf_pages, console_lines,
                    int(args.plot_width), int(args.plot_height))
                if n_rep:
                    print(f"Console report as PDF page(s) added ({n_rep}): {pdf_path}")
            except Exception as exc:
                print(f"Console report page failed: {exc}", file=sys.stderr)
        if use_pdf and pdf_pages is not None:
            try:
                pdf_pages.close()
                print(f"PDF with all plot pages written: {pdf_path}")
            except Exception as exc:
                print(f"PDF could not be completed: {exc}", file=sys.stderr)

    if args.open:
        open_path(plot_file or args.output)


if __name__ == "__main__":
    main()