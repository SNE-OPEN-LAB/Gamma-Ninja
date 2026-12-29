#!/usr/bin/env python3
"""
geometry_view.py - detector/shielding geometry module for the calculator (SIM).

Stage 1 (GUI skeleton) of the efficiency-simulation module discussed on
26.12.2026. The calculator window is split into two sections: the left one
keeps the classic Bq/kg calculator, the right one shows this module:

  * a pseudo-3D cutaway cross-section of the measurement setup
    (detector crystal -> Marinelli beaker -> lead castle -> lid), drawn with
    a simple oblique projection (slightly tilted, slightly from above),
  * every part is labelled and clickable; clicking opens a dialog where the
    user fills in that part's data,
  * sample-matrix presets, nuclide selection, and the two simulation modes
    (pure estimate without calibration point / anchored on a saved
    reference set),
  * a result area that stays a placeholder until the simulation core
    (stage 2) is connected.

The physics of the simulation (stage 2) will be an independent, minimal
re-implementation of standard gamma-interaction physics (Klein-Nishina
Compton scattering, photoelectric absorption, pair production) - the logic
is inspired by GEANT4's published parameterisations, but no GEANT4 code is
copied. See README (English) for the attribution note.

All user-readable strings in this module are English (app rule).
"""

from __future__ import annotations

import json
import math
import os
from typing import Callable, Dict, List, Optional, Tuple

import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import matplotlib
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path as MplPath

from gn_button import GNButton

# --------------------------------------------------------------------------
# materials (our own compact table - NOT copied from any database)
# density in g/cm3, composition as mass fractions where useful (stage 2)
# --------------------------------------------------------------------------

MATERIALS: Dict[str, dict] = {
    "nai":  {"label": "NaI(Tl)",      "rho": 3.67, "kind": "crystal",
             "elements": {"Na": 0.33, "I": 0.67}},
    "csi":  {"label": "CsI(Tl)",      "rho": 4.51, "kind": "crystal",
             "elements": {"Cs": 0.59, "I": 0.41}},
    "pb":   {"label": "Lead (Pb)",    "rho": 11.35, "kind": "shield",
             "elements": {"Pb": 1.0}},
    "pbshot": {"label": "Lead shot",  "rho": 7.3,  "kind": "shield",
               # 27.12.: the effective density FOLLOWS the LeadBB diameter
               # (sphere-packing model - leadshot_packing/leadshot_density
               # in efficiency_mc.py); 7.3 g/cm3 = a 4.5 mm BB example.
               "note": "effective density from the LeadBB diameter",
               "elements": {"Pb": 1.0}},
    "cu":   {"label": "Copper (Cu)",  "rho": 8.96, "kind": "shield",
             "elements": {"Cu": 1.0}},
    "steel": {"label": "Steel",       "rho": 7.87, "kind": "shield",
              "elements": {"Fe": 1.0}},
    "paraffin": {"label": "Paraffin", "rho": 0.92, "kind": "shield",
                 "elements": {"H": 0.14, "C": 0.86}},
    "polystyrene": {"label": "Polystyrene", "rho": 1.05, "kind": "wall",
                    "elements": {"H": 0.08, "C": 0.92}},
    "pe":   {"label": "Polyethylene", "rho": 0.94, "kind": "wall",
             "elements": {"H": 0.14, "C": 0.86}},
    "pla":  {"label": "PLA",          "rho": 1.24, "kind": "wall",
             "elements": {"H": 0.07, "C": 0.50, "O": 0.43}},
    "petg": {"label": "PETG",         "rho": 1.27, "kind": "wall",
             "elements": {"H": 0.06, "C": 0.60, "O": 0.34}},
    "pp":   {"label": "PP",           "rho": 0.91, "kind": "wall",
             "elements": {"H": 0.14, "C": 0.86}},
    "al":   {"label": "Aluminium",    "rho": 2.70, "kind": "wall",
             "elements": {"Al": 1.0}},
}

# chemical notation as the user wants it in the dialogs (NaI, CsI, PLA,
# PETG, PP ...) <-> internal keys
MAT_DISPLAY = {
    "nai": "NaI", "csi": "CsI",
    "polystyrene": "Polystyrene", "pe": "PE", "pla": "PLA",
    "petg": "PETG", "pp": "PP",
    "pb": "Lead", "pbshot": "Lead shot", "cu": "Copper",
    "steel": "Steel", "paraffin": "Paraffin",
}
MAT_KEYS = {v: k for k, v in MAT_DISPLAY.items()}
BEAKER_MATERIALS = ["Polystyrene", "PE", "PLA", "PETG", "PP"]
SHIELD_MATERIALS = ["Lead", "Lead shot", "Copper", "Steel", "Paraffin"]

# sample matrix presets (density g/cm3 + rough elemental composition for
# stage 2 self-attenuation; names chosen to be self-explanatory)
MATRIX_PRESETS: Dict[str, dict] = {
    "Soil (dry)":    {"rho": 1.55, "elements": {"Si": 0.34, "O": 0.50,
                                                "Al": 0.08, "Fe": 0.04,
                                                "Ca": 0.02, "K": 0.01}},
    "Soil (wet)":    {"rho": 1.80, "elements": {"Si": 0.31, "O": 0.55,
                                                "Al": 0.07, "Fe": 0.04,
                                                "H": 0.02, "Ca": 0.01}},
    "Sand":          {"rho": 1.70, "elements": {"Si": 0.40, "O": 0.55,
                                                "Al": 0.02, "Fe": 0.01}},
    "Water":         {"rho": 1.00, "elements": {"H": 0.11, "O": 0.89}},
    "Concrete":      {"rho": 2.30, "elements": {"Si": 0.22, "O": 0.52,
                                                "Ca": 0.09, "Al": 0.06,
                                                "Fe": 0.03}},
    "Wood":          {"rho": 0.55, "elements": {"H": 0.06, "C": 0.44,
                                                "O": 0.44, "Ca": 0.01}},
    "Paper":         {"rho": 0.80, "elements": {"H": 0.06, "C": 0.44,
                                                "O": 0.44, "Ca": 0.01}},
    "Air filter":    {"rho": 0.10, "elements": {"H": 0.06, "C": 0.44,
                                                "O": 0.44, "Ca": 0.01}},
    # more common lab samples (user 26.12.: the list felt too short)
    "Sediment/sludge": {"rho": 1.40, "elements": {"Si": 0.28, "O": 0.50,
                                                  "Al": 0.07, "Fe": 0.04,
                                                  "H": 0.04, "C": 0.06,
                                                  "Ca": 0.01}},
    "Ash":           {"rho": 1.00, "elements": {"Si": 0.22, "O": 0.48,
                                                "Al": 0.09, "Fe": 0.05,
                                                "Ca": 0.06, "K": 0.02}},
    "Glass":         {"rho": 2.50, "elements": {"Si": 0.35, "O": 0.45,
                                                "Na": 0.07, "Ca": 0.06,
                                                "K": 0.02}},
    "Ceramic/brick": {"rho": 2.00, "elements": {"Si": 0.28, "O": 0.52,
                                                "Al": 0.10, "Fe": 0.05,
                                                "Ca": 0.02}},
    # very loose, moist forest soil (user's real reference sample,
    # 26.12.: 504 g in ~1.2 L -> ~0.42 g/cm3)
    "Forest soil (loose)": {"rho": 0.42, "elements": {"H": 0.06, "C": 0.40,
                                                      "O": 0.44, "N": 0.02,
                                                      "Si": 0.04, "Ca": 0.01}},
    # biological samples (user 26.12.): soft tissue approx. ICRU-like,
    # plant/grass-like; density is editable in the Sample dialog
    "Soft tissue (bio)": {"rho": 1.03, "elements": {"H": 0.10, "C": 0.24,
                                                    "N": 0.03, "O": 0.63}},
    "Plant/grass":   {"rho": 1.10, "elements": {"H": 0.07, "C": 0.44,
                                                "O": 0.44, "N": 0.02,
                                                "Ca": 0.01}},
    "Empty (no sample)": {"rho": 0.0, "elements": {}},
}

# colours per material kind (cutaway illustration)
KIND_COLORS = {
    "crystal": "#cfe3a1",     # pale green (fallback)
    "shield":  "#6b7a8c",     # blue-grey - lead castle
    "wall":    "#efe9dc",     # light - beaker wall
    "sample":  "#d9a24a",     # amber - the sample itself
}
# 27.12. (Nutzer): the crystals get their OWN colours - CsI stays the pale
# green it has now, NaI is light blue. (No filler pattern on crystals or
# beaker - the patterns are for the SHIELDING only, user 27.12.)
CRYSTAL_COLORS = {"csi": "#cfe3a1", "nai": "#a8cbe8"}
LEAD_HATCH = "///"
SHOT_HATCH = "ooo"
# 27.12. (Nutzer): filler patterns - ONLY for the SHIELDING (walls, floor,
# lid; each part carries its OWN material, so they can differ). Detector
# and Marinelli beaker stay pattern-FREE (user 27.12.); the crystals are
# told apart by their colours instead (CRYSTAL_COLORS).
MATERIAL_HATCH = {
    "pb": "///",           # lead: dense diagonal
    "pbshot": "ooo",       # lead shot / LeadBB: spheres
    "cu": "xxx",           # copper: crosshatch
    "steel": "++",         # steel: plus grid
    "paraffin": "..",      # paraffin: dots
}


def _default_geometry() -> dict:
    """Sensible lab default: 2x2 NaI + Marinelli + lead castle (mm)."""
    # Defaults taken from the user's CAD (Autodesk Fusion, 26.12.2026,
    # drawings/): shield STL bbox 213 x 213 x 255 mm; proportions of the
    # GS1515CsI_Marinelli cutaway. z = 0 is the cavity floor (beaker base).
    # Defaults = the user's REAL setup (26.12.2026): 1.5" CsI crystal,
    # Marinelli H1 133 / Ø 132 outer, PETG 3mm, H2 44; shield lead 35mm in
    # all directions + 2mm copper innermost layer, snug around the beaker.
    return {
        "detector": {"material": "csi", "radius": 19.05,
                     "crystal_height": 38.1, "pmt_height": 45.0,
                     # 27.12.: aluminium casing (tube wall) around the
                     # crystal; 0 = none (old setups keep working)
                     "casing_mm": 0.0},
        # Marinelli = cylinder with a central cylindrical well (hanging tube,
        # closed bottom); the detector column is inserted from above into the
        # well; the sample fills the beaker around the well.
        # H2 = distance from the beaker base plate to the bottom of the
        # detector finger recess (well bottom) - Marinelli dimension (user
        # definition 26.12.). H1/outer diameter are measured OUTSIDE.
        "marinelli": {"outer_radius": 66.0, "height": 133.0,   # H1
                      "wall": 3.0, "base": 3.0,
                      "well_radius": 22.8, "h2": 44.0,
                      "well_wall": 3.0,
                      "material": "petg", "headspace": 5.0},
        "shield": {"shape": "cylinder", "material": "pb", "wall": 35.0,
                   # 27.12.: LeadBB diameter for lead shot (mm) - the
                   # sphere-packing model turns it into the effective
                   # shield density (efficiency_mc.leadshot_density)
                   "bb_mm": 3.0,
                   "gap": 0.0, "copper": True, "copper_mm": 2.0,
                   # 27.12. (Nutzer): floor = SOLID plate (hole + skirt
                   # queries removed - "the floor has no hole"); floor_gap
                   # lifts it below the beaker bottom; the copper liner is
                   # a thin line on the floor's top face.
                   "floor": 35.0, "floor_gap": 0.0,
                   # 27.12. (Nutzer): the floor has its OWN material +
                   # LeadBB size - independent of the walls
                   "floor_material": "pb", "floor_bb_mm": 3.0,
                   "floor_copper": False, "floor_copper_mm": 1.0},
        # the lid is the castle's top plate with the central hole; its
        # shape follows the castle (the WALLS define it - user 27.12.).
        # gap_top = distance lid underside <-> beaker top face (query now).
        "lid": {"material": "pb", "inner_radius": 22.0, "bb_mm": 3.0,
                "wall": 35.0, "gap_top": 5.0, "copper": False,
                "copper_mm": 1.0},
        "matrix": "Forest soil (loose)",
    }


def _clone(geom: dict) -> dict:
    import copy
    return copy.deepcopy(geom)


def geom_sanity_issues(geom: dict) -> List[str]:
    """27.12. (Nutzer): CROSS-PART COLLISION checks - an alarm comes ONLY
    when parts STICK INTO EACH OTHER (objects overlapping), never for
    empty space: gaps (shield gap, floor gap, lid gap), H2 > 0, a crystal
    smaller than the well bore, or a wall thickness of 0 on purpose are
    all fine and never alarm. Reported BEFORE the values reach the
    simulation (the "my measurement was sloppy" case: a crystal wider
    than the well bore went unnoticed before). Empty list = no collision.
    """
    issues: List[str] = []
    det = geom.get("detector", {})
    mar = geom.get("marinelli", {})
    lid = geom.get("lid", {})
    try:
        cr = float(det.get("radius", 0))
        ch = float(det.get("crystal_height", 0))
        case = float(det.get("casing_mm", 0) or 0)
        orad = float(mar.get("outer_radius", 0))
        h1 = float(mar.get("height", 0))
        wall = float(mar.get("wall", 0))
        base = float(mar.get("base", 0))
        h2 = float(mar.get("h2", 0))
        wr = float(mar.get("well_radius", 0))
        ww = float(mar.get("well_wall", 0))
        lr = float(lid.get("inner_radius", 0))
    except (TypeError, ValueError):
        return ["Some geometry values are not numeric."]

    # --- collisions only (no empty-space alarms) ----------------------
    bore_d = 2.0 * (wr - ww)
    if wr > 0 and bore_d <= 0:
        # the well wall fills the whole well -> it IS the collision
        issues.append("The well wall (%.1f mm) leaves no bore - it fills "
                      "the well and collides with the crystal." % ww)
    elif cr + case > 0 and bore_d > 0 and 2.0 * (cr + case) > bore_d:
        issues.append("The crystal + casing (Ø %.1f mm) sticks into the "
                      "Marinelli well wall (bore Ø %.1f mm)."
                      % (2.0 * (cr + case), bore_d))
    if wr > 0 and orad - wall > 0 and wr > orad - wall:
        issues.append("The Marinelli well (outer Ø %.1f mm) sticks into "
                      "the beaker wall (inner Ø %.1f mm)."
                      % (2.0 * wr, 2.0 * (orad - wall)))
    # crystal must not stick out of the beaker (model: bottom = base+H2+2)
    ztop = base + h2 + 2.0 + ch
    if h1 > 0 and cr > 0 and ztop > h1:
        issues.append("The crystal (+H2, top at %.1f mm) sticks out of "
                      "the beaker (H1 = %.1f mm)." % (ztop, h1))
    # the detector column must not stick into the lid
    if lr > 0 and cr > 0 and lr < cr:
        issues.append("The detector column (Ø %.1f mm) sticks into the "
                      "lid (hole Ø %.1f mm)." % (2.0 * cr, 2.0 * lr))
    return issues


class GeometryView:
    """Pseudo-3D cutaway cross-section with clickable parts.

    Projection: oblique. A world point (x, y_depth, z) in mm maps to screen
    (x + DEPTH_X * y, z + DEPTH_Y * y) - the depth axis recedes to the upper
    right, which reads as "slightly tilted, slightly from above".
    """

    DEPTH_X = 0.34
    DEPTH_Y = 0.20

    def __init__(self, master, palette: Optional[dict] = None,
                 on_part_click: Optional[Callable[[str], None]] = None,
                 on_change: Optional[Callable[[], None]] = None) -> None:
        self.pal = dict(palette or {})
        self.on_part_click = on_part_click
        # 27.12. (Nutzer): fired on EVERY canvas click - the panel uses it
        # to close an open parameter dialog (Cancel) automatically.
        self.on_canvas_click: Optional[Callable[[], None]] = None
        self.on_change = on_change
        self.geom = _default_geometry()
        # 26.12. (Nutzer): die Geometrie-Daten ueberleben jede Sitzung -
        # geladen/gespeichert in sim_geometry.json neben dieser Datei;
        # self.filled merkt sich, welche Teile Daten haben (gruen) oder
        # noch leer sind (rot).
        self.geom_file = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "sim_geometry.json")
        self.filled: Dict[str, bool] = {}
        # 26.12. (Nutzer): green/red follows the explicit confirm checkbox
        self.confirmed: Dict[str, bool] = {}
        self._buttons: List[Tuple[str, float, float, float, float]] = []
        self._checks: List[Tuple[str, float, float, float, float]] = []
        self.load_geom()
        self._hover = None

        # 26.12. (Nutzer): hohe Aufloesung (dpi 150 statt 100), ABER kompakte
        # Groesse - eine zu breite Figur wurde im Pane abgeschnitten und die
        # Buttons waren unsichtbar/nicht klickbar, dazu zerdehnte das Fenster
        # die linke Calculator-Sektion.
        # 27.12. (Nutzer): dpi 150 -> 220 fuer eine FEINERE Zeichnung - aber
        # die Widget-Flaeche (figsize x dpi = 675x645 px) bleibt DIE ALTE,
        # sonst frisst die Leinwand das pane und die Sektionen darunter
        # werden unsichtbar (Nutzer-Report 27.12.: "Schema fuellt das ganze
        # Fenster aus").
        self.fig = Figure(figsize=(3.07, 2.93), dpi=220,
                          facecolor=self.pal.get("bg", "#101010"))
        self.ax = self.fig.add_subplot(111)
        # 28.12. (Nutzer): the calculator's _fit_to_screen may shrink the
        # WHOLE sketch (width AND height, proportionally) when the window
        # is shorter than the SIM column - see set_fit_scale. Base size
        # and bounds live here so the helper stays the single source.
        self._fig_base_w = 3.07
        self._fig_base_h = 2.93
        self._fig_h_min = 2.2
        self._fig_h_max = 2.93
        self._fit_scale = 1.0
        # 28.12. (Nutzer): margins slimmed (top 0.93->0.95, bottom
        # 0.03->0.02) - the figure height itself follows the drawing's
        # aspect now (see _fit_figure_to_content), so unused black space
        # above/below the sketch is trimmed.
        self.fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.02)

        self.canvas = None  # set by embed()
        self._bind = None

    # ------------------------------------------------------------------ API

    def embed(self, parent) -> None:
        """Embed the matplotlib canvas into a Tk frame.
        28.12. (Nutzer, layout bug): the canvas is packed at its NATURAL
        size (no fill/expand). matplotlib's TkAgg backend resizes the
        FIGURE to whatever size the widget is allocated (<Configure> ->
        _resize_figure_for_canvas_size) - with fill/expand the parent
        stretched the widget to the column width, the figure followed,
        the content aspect no longer matched and black letterbox bands
        appeared above/below the drawing; the column's requested height
        also stayed wrong, so the window never fitted (the 'Simulation
        setup' buttons were cut off). Natural packing makes the explicit
        size set by _fit_figure_to_content/set_fit_scale the single
        source of truth."""
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.canvas = FigureCanvasTkAgg(self.fig, master=parent)
        self.canvas.get_tk_widget().pack(anchor="w")
        self._bind = self.canvas.mpl_connect(
            "button_press_event", self._on_click)
        self.redraw()

    def set_geometry(self, geom: dict) -> None:
        self.geom = geom
        self.redraw()

    def _fit_figure_to_content(self, content_w: float,
                               content_h: float) -> None:
        """28.12. (Nutzer): trim the unused black space above/below the
        sketch. The height follows the content aspect so the axes box
        fills the figure (with aspect='equal' matplotlib would otherwise
        letterbox the scene into black bands); the width stays at the
        base width at scale 1.0. Clamped: never taller than the old
        2.93 in (the canvas must not eat the pane again - 27.12. report),
        never shorter than _fig_h_min. _fit_scale shrinks width AND
        height TOGETHER (set_fit_scale) so the drawing keeps its
        proportions when the screen is too small. Only applied on
        changes > 0.03 in to keep redraws stable."""
        try:
            if content_w <= 0.0 or content_h <= 0.0:
                return
            axes_frac = 0.95 - 0.02        # subplots_adjust top - bottom
            h_nat = self._fig_base_w * (content_h / content_w) / axes_frac
            h_nat = max(self._fig_h_min, min(self._fig_h_max, h_nat))
            k = self._fit_scale
            w_t = self._fig_base_w * k
            h_t = h_nat * k
            w_cur, h_cur = self.fig.get_size_inches()
            if abs(w_t - w_cur) > 0.03 or abs(h_t - h_cur) > 0.03:
                self.fig.set_size_inches(w_t, h_t)
                self.fig.subplots_adjust(left=0.02, right=0.98, top=0.95,
                                         bottom=0.02)
                if self.canvas is not None:
                    # matplotlib 3.11's TkAgg does NOT resize the widget
                    # on a figure resize (verified 28.12.) - the widget
                    # size is configured EXPLICITLY, otherwise the column
                    # keeps its old requested height and the window stays
                    # too tall (the "Simulation setup" cut-off bug).
                    dpi = float(self.fig.dpi)
                    self.canvas.get_tk_widget().configure(
                        width=int(w_t * dpi), height=int(h_t * dpi))
                    self.canvas.draw_idle()
        except (ValueError, tk.TclError, AttributeError):
            pass

    @property
    def figure_natural_size(self) -> Tuple[float, float]:
        """(width, height) in inches at fit scale 1.0 - the reference
        for calculator_window._fit_to_screen's proportional shrink."""
        return (self._fig_base_w, self._fig_base_h)

    def set_fit_scale(self, k: float) -> None:
        """28.12. (Nutzer): shrink the WHOLE sketch proportionally
        (width AND height) when the calculator window is shorter than
        the SIM column - the drawing keeps its proportions, no
        letterbox bands. Called by calculator_window._fit_to_screen."""
        try:
            k = max(0.55, min(1.0, float(k)))
        except (TypeError, ValueError):
            return
        if abs(k - self._fit_scale) < 0.005:
            return
        self._fit_scale = k
        self.redraw()

    def refresh_reference_list(self, _names: Optional[List[str]] = None) -> None:
        pass

    # ----------------------------------------------------------- persistence

    def load_geom(self) -> None:
        """Load saved geometry + filled-state (survives sessions)."""
        if not os.path.isfile(self.geom_file):
            return
        try:
            with open(self.geom_file, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError):
            return
        if not isinstance(data, dict):
            return
        base = _default_geometry()
        for sec in ("detector", "marinelli", "shield", "lid"):
            if isinstance(data.get(sec), dict):
                base[sec].update(data[sec])
        if isinstance(data.get("matrix"), str):
            base["matrix"] = data["matrix"]
        if isinstance(data.get("matrix_rho"), (int, float)):
            base["matrix_rho"] = float(data["matrix_rho"])
        filled = data.get("_filled")
        self.filled = filled if isinstance(filled, dict) else {}
        conf = data.get("_confirmed")
        self.confirmed = conf if isinstance(conf, dict) else {}
        self.geom = base

    def save_geom(self) -> None:
        data = dict(self.geom)
        data["_filled"] = dict(self.filled)
        data["_confirmed"] = dict(self.confirmed)
        try:
            with open(self.geom_file, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError:
            pass

    # ------------------------------------------------------------- projection

    def _proj(self, x: float, y: float, z: float) -> Tuple[float, float]:
        return (x + self.DEPTH_X * y, z + self.DEPTH_Y * y)

    def _circle(self, r: float, z: float, n: int = 48) -> List[Tuple[float, float]]:
        pts = []
        for i in range(n):
            t = 2 * math.pi * i / n
            pts.append(self._proj(r * math.cos(t), r * math.sin(t), z))
        return pts

    def _rect3d(self, x0: float, x1: float, z0: float, z1: float,
                y: float = 0.0) -> List[Tuple[float, float]]:
        return [self._proj(x0, y, z0), self._proj(x1, y, z0),
                self._proj(x1, y, z1), self._proj(x0, y, z1)]

    # ------------------------------------------------------------- drawing

    def _draw_shell(self, name: str, r0: float, r1: float, z0: float, z1: float,
                    color: str, hatch: str = "", alpha: float = 1.0,
                    edge: str = "#20242a", top: bool = True,
                    zband: int = 10, flat_top: float = 1.0) -> None:
        """One cylindrical shell as cutaway: two front rectangles (the cut
        plane through the axis) + the BACK half of the top face.

        The view is slightly from above and the front quarter of the setup is
        removed, so every top face stays visible only as its back half
        (half annulus, or half disc when r0 == 0) - that is what gives the
        drawing the tilted 3D cutaway look.

        zband: explicit draw layer per part family (shield 10, marinelli 20,
        sample 30, detector 40, lid 50) - ties on the default zorder made
        the raster hide the sample between equal-z patches."""
        ax = self.ax
        # front cut rectangles (left + right of the axis)
        for xa, xb in ((-r1, -r0), (r0, r1)):
            poly = self._rect3d(xa, xb, z0, z1)
            ax.add_patch(PathPatch(MplPath(poly + [poly[0]]),
                                   facecolor=color, edgecolor=edge,
                                   linewidth=1.0, hatch=hatch, alpha=alpha,
                                   zorder=zband))
        if top and r1 > 0.0:
            # flat_top < 1 flattens the top face (lids/plates read as thin
            # plates seen slightly from above instead of tall domes)
            def _pr(x: float, y: float) -> Tuple[float, float]:
                return (x + self.DEPTH_X * y * flat_top,
                        z1 + self.DEPTH_Y * y * flat_top)
            n = 32
            ts = [math.pi * i / (n - 1) for i in range(n)]      # 0..pi = back
            outer = [_pr(r1 * math.cos(t), r1 * math.sin(t)) for t in ts]
            if r0 > 0.0:
                inner = [_pr(r0 * math.cos(t), r0 * math.sin(t))
                         for t in reversed(ts)]
                poly = outer + inner          # ring: chords close both sides
            else:
                poly = outer                  # half disc
            ax.add_patch(PathPatch(MplPath(poly + [poly[0]]),
                                   facecolor=color, edgecolor=edge,
                                   linewidth=1.0, hatch=hatch, alpha=alpha,
                                   zorder=zband + 1))

    def redraw(self) -> None:
        """Rebuild the whole scene from self.geom."""
        ax = self.ax
        ax.clear()
        g = self.geom
        det = g["detector"]
        mar = g["marinelli"]
        sh = g["shield"]
        lid = g["lid"]

        bg = self.pal.get("bg", "#101010")
        ax.set_facecolor(self.pal.get("panel", "#1e1e1e"))
        self.fig.patch.set_facecolor(bg)
        ax.set_aspect("equal")
        ax.axis("off")

        # --- 27.12. (Nutzer): SCHEMATIC sketch ------------------------------
        # The drawing is NOT to scale: wild setup dimensions would blow the
        # picture up. Fixed representative values (the real lab setup); only
        # the 0-vs-nonzero distinction is meaningful visually:
        #   * thickness > 0 -> standard value, == 0 -> really zero/absent
        #   * gap > 0       -> standard gap,    == 0 -> flush (buendig)
        #   * H2 > 0        -> 40 mm,           == 0 -> 0
        #   * copper on & >0 -> always a clearly visible band, off/0 ->
        #     not drawn
        # The SIMULATION still uses the REAL geometry (Setup reads geom).
        S_THICK = 35.0    # shield wall / lid / floor thickness
        S_GAP = 5.0       # any gap > 0
        S_H2 = 40.0       # H2 > 0 ("meinetwegen die 4 cm")
        # 27.12. (Nutzer): 2 mm was INVISIBLE in the drawing -> visible
        # width, then 30% REDUCED again (7.0 -> 4.9, Nutzer-Wunsch) -
        # still clearly orange, but less bulky. Schematic only; the
        # simulation uses the real mm value (which only switches on/off).
        S_CU = 4.9        # copper liner (schematic, visible width)

        def _thk(v: float) -> float:
            return S_THICK if v > 0 else 0.0

        def _gap(v: float) -> float:
            return S_GAP if v > 0 else 0.0

        # representative (schematic) setup dimensions:
        r_col = 19.05                 # crystal radius
        pmt_h = 45.0                  # PMT height
        r_m = 66.0                    # beaker outer radius
        h1 = 133.0                    # beaker height H1
        wall_m = 3.0                  # beaker wall
        base = 3.0                    # beaker base plate
        well_r = 27.0                 # well radius
        well_wall = 3.0               # well wall
        h2 = S_H2 if mar.get("h2", 0) > 0 else 0.0
        well_bot = base + h2
        sample_top = h1 - 5.0         # headspace (schematic)

        # 27.12. (Nutzer): filler patterns for ALL materials
        # (MATERIAL_HATCH) - every part carries its OWN material, so lid /
        # walls / floor / beaker / crystal can differ and each shows its
        # own pattern. (Bugfix: the lid used to draw plain lead hatching
        # even for Lead shot, and Copper/Steel/Paraffin all looked like
        # lead - now each material has its distinct pattern.)
        wall_mat = str(sh.get("material", "pb"))
        floor_mat = str(sh.get("floor_material", wall_mat))
        shield_hatch = MATERIAL_HATCH.get(wall_mat, "")
        floor_hatch = MATERIAL_HATCH.get(floor_mat, "")
        floor_col = KIND_COLORS.get(
            MATERIALS.get(floor_mat, MATERIALS["pb"]).get("kind", "shield"),
            "#9aa2ad")
        lid_mat = MATERIALS.get(lid["material"], MATERIALS["pb"])
        lid_hatch = MATERIAL_HATCH.get(str(lid["material"]), "")
        lid_col = KIND_COLORS.get(lid_mat.get("kind", "shield"), "#9aa2ad")
        # 27.12. (Nutzer): no filler pattern on beaker or crystal - the
        # crystals are distinguished by colour (CsI pale green, NaI blue)
        crystal_col = CRYSTAL_COLORS.get(str(det["material"]),
                                         KIND_COLORS["crystal"])

        r_sh_in = r_m + _gap(sh.get("gap", 0.0))
        wall_s = _thk(sh.get("wall", 0.0))
        r_sh_out = r_sh_in + wall_s
        floor_s = _thk(sh.get("floor", 0.0))
        floor_top = -_gap(sh.get("floor_gap", 0.0))
        z_sh0 = floor_top - floor_s            # castle bottom
        cav_top = h1 + _gap(lid.get("gap_top", 0.0))   # lid underside
        z_lid0 = cav_top
        lid_s = _thk(lid.get("wall", 0.0))
        z_lid1 = z_lid0 + lid_s                # lid top = castle top

        # --- shield castle: side wall + floor -------------------------------
        # 27.12. (Nutzer): schematic - thickness >0 -> standard value,
        # ==0 -> the part is NOT drawn; copper is always a 2 mm line (off
        # or 0 -> not drawn).
        if wall_s > 0:
            self._draw_shell("shield", r_sh_in, r_sh_out, z_sh0, cav_top,
                             KIND_COLORS["shield"], hatch=shield_hatch,
                             zband=10)
        if floor_s > 0:
            self._draw_shell("shield", 0.0, r_sh_out, z_sh0, floor_top,
                             floor_col, hatch=floor_hatch,
                             zband=10)
        if sh.get("floor_copper") and sh.get("floor_copper_mm", 0) > 0:
            self._draw_shell("shield", 0.0, r_sh_out, floor_top,
                             floor_top + S_CU, "#b87333", alpha=0.95,
                             zband=11, top=False)
        if sh.get("copper") and sh.get("copper_mm", 0) > 0:
            # copper = innermost layer, directly before the beaker; in the
            # schematic sketch always 2 mm (Nutzer 27.12.)
            self._draw_shell("shield", r_sh_in, r_sh_in + S_CU, 0.0, cav_top,
                             "#b87333", alpha=0.95, zband=11)

        # --- lid: top plate with central hole ------------------------------
        # 27.12. (Nutzer): schematic - lid thickness >0 -> standard value,
        # ==0 -> no lid drawn; copper always a 2 mm line (off/0 -> none).
        r_lid_in = lid.get("inner_radius", r_col + 4.0)
        if lid_s > 0:
            # flat_top=0.3: the lid is a PLATE, not a dome (no Escher look)
            self._draw_shell("lid", r_lid_in, r_sh_out, z_lid0, z_lid1,
                             lid_col, hatch=lid_hatch, zband=50, flat_top=0.3)
        if lid.get("copper") and lid.get("copper_mm", 0) > 0:
            self._draw_shell("lid", r_lid_in, r_sh_out,
                             z_lid0, z_lid0 + S_CU,
                             "#b87333", alpha=0.95, zband=51, top=False)

        # --- sample FIRST: the sample fills the whole beaker volume except
        # well tube + detector column (user note 26.12.: the amber zones are
        # the full sample volume, not just an annulus) -----------------------
        if g.get("matrix") and g["matrix"] != "Empty (no sample)":
            self._draw_shell("sample", 0.0, r_m - wall_m, base, sample_top,
                             KIND_COLORS["sample"], alpha=0.85, zband=25)

        # --- Marinelli beaker: base + outer wall ----------------------------
        self._draw_shell("marinelli", 0.0, r_m, 0.0, base,
                         KIND_COLORS["wall"], alpha=0.95, zband=27,
                         flat_top=0.3)
        self._draw_shell("marinelli", r_m - wall_m, r_m, 0.0, h1,
                         KIND_COLORS["wall"], alpha=0.95, zband=27)
        # --- central well: hanging tube with closed bottom ------------------
        self._draw_shell("marinelli", well_r - well_wall, well_r,
                         well_bot, h1, KIND_COLORS["wall"], alpha=0.95,
                         zband=26)
        self._draw_shell("marinelli", 0.0, well_r, well_bot - well_wall,
                         well_bot, KIND_COLORS["wall"], alpha=0.95,
                         zband=26)

        # --- detector column: inserted from above into the well -------------
        z_cr0 = well_bot + 2.0             # crystal bottom, above the well cap
        z_col_top = z_lid1 + 6.0           # column ends just above the lid
        self._draw_shell("detector", 0.0, r_col, z_cr0, z_col_top,
                         "#c9c9c9", alpha=0.95, top=False, zband=60)
        z_cr1 = min(z_cr0 + 38.1, z_col_top)   # schematic crystal height
        self._draw_shell("detector", 0.0, r_col, z_cr0, z_cr1,
                         crystal_col, zband=61)
        z_pmt0 = z_col_top
        z_pmt1 = z_pmt0 + pmt_h
        self._draw_shell("detector", 0.0, r_col * 1.05, z_pmt0, z_pmt1,
                         "#40465a", zband=62)               # PMT on top
        # cable stub above the PMT
        z_cab1 = z_pmt1 + 22.0
        for off in (0.0, 5.0):
            pts = [self._proj(off, 0.0, z_pmt1),
                   self._proj(off + 3.0, 0.0, z_pmt1 + 8.0),
                   self._proj(off - 2.0, 0.0, z_pmt1 + 16.0),
                   self._proj(off + 1.0, 0.0, z_cab1)]
            ax.plot([p[0] for p in pts], [p[1] for p in pts],
                    color="#d8b04a", linewidth=1.3, zorder=65)

        # --- part BUTTONS (right column) ------------------------------------
        # One rounded button per editable part (Nutzer 26.12.): green = data
        # entered, red = data missing. The leader line is HORIZONTAL (button
        # sits at the same height as its anchor) and the buttons are stacked
        # in anchor order - so lines can never cross ("never ever").
        # (PMT belongs to Detector, the well to Marinelli - 5 buttons cover
        # every editable part.)
        fg = self.pal.get("fg", "#f2f2f2")
        # 27.12. (Nutzer): the buttons NEVER move - every anchor and the
        # button column are FIXED schematic positions (the representative
        # "drawn" setup). Before, a wall thickness of 0 dragged the Lid
        # button down (its anchor followed the thinner geometry); now the
        # horizontal leader line always sits at the SAME height, for every
        # part, whatever the user enters.
        F_SH_IN = r_m + S_GAP                 # 71  shield inner radius
        F_SH_OUT = F_SH_IN + S_THICK          # 106 shield outer radius
        F_Z_SH0 = -(S_GAP + S_THICK)          # -40 castle bottom
        F_CAV_TOP = h1 + S_GAP                # 138 lid underside
        F_LID_IN = 22.0                       # schematic lid hole radius
        F_Z_CR0 = base + S_H2 + 2.0           # 45 crystal bottom (H2 > 0)
        col_x = F_SH_OUT + 22.0               # 128 fixed button column
        self._buttons = []
        self._btn_texts = []      # (text, bx) for the post-extent fit pass
        # 26.12. (Nutzer): neutral buttons, NO red/green colors - the
        # confirm state is shown by a check mark in the checkbox instead.
        btn_face = "#4a505c"
        chk_ok = "#7ee787"
        # 26.12. (Nutzer): shield floor gets its own query point, the walls
        # are named "Shield walls"; green/red follows an explicit checkbox
        # next to each button (confirm the values), not the dialog OK.
        parts = [
            ("Lid", (F_LID_IN + F_SH_OUT) * 0.5,
             F_CAV_TOP + S_THICK * 0.5),
            ("Marinelli", r_m - wall_m * 0.5, h1 - 6.0),
            ("Sample", (well_r + r_m) * 0.55,
             base + (sample_top - base) * 0.72),
            ("Detector", r_col * 0.5, F_Z_CR0 + 38.1 * 0.5),
            ("Shield walls", (F_SH_IN + F_SH_OUT) * 0.5,
             F_Z_SH0 + (F_CAV_TOP - F_Z_SH0) * 0.30),
            ("Floor", F_SH_OUT * 0.55, F_Z_SH0 * 0.5),
        ]
        self._checks = []
        for name, ax_, az in parts:
            ok = bool(self.confirmed.get(name))
            px, py = self._proj(ax_, 0.0, az)
            bx, by = self._proj(col_x, 0.0, az)
            ax.plot([px, bx], [py, by], color=fg, linewidth=0.6, alpha=0.6,
                    zorder=60)
            # 27.12. (Nutzer): buttons + text SMALLER and FINER (filigran):
            # 72x13 -> 66x10, fontsize 8 -> 5.5, duenne Ränder, nicht bold.
            # (54x10 @ 6.5 liess "Shield walls" ueberstehen - Nutzer-Report.)
            ax.add_patch(FancyBboxPatch((bx, by - 5.0), 66.0, 10.0,
                                        boxstyle="round,pad=0.7",
                                        facecolor=btn_face,
                                        edgecolor="#e8e8e8", linewidth=0.7,
                                        zorder=70))
            # 27.12. (Nutzer): Schrift 30% KLEINER als bisher (5.5/5.0/
            # 4.6 -> 3.9/3.5/3.2 pt); der Renderer-Fit-Pass unten garantiert
            # weiter, dass der Text IMMER in den Button passt.
            fs = 3.9 if len(name) <= 8 else (3.5 if len(name) <= 11 else 3.2)
            txt = ax.text(bx + 33.0, by, name, color="#ffffff", fontsize=fs,
                          ha="center", va="center", zorder=71)
            self._btn_texts.append((txt, bx))
            # real checkbox next to the button: check mark when confirmed
            # 27.12. (Nutzer): the BOX is 50% bigger (6.4 -> 9.6); the green
            # check itself stays the SAME size, centred in the bigger box
            ax.add_patch(PathPatch(MplPath([(bx + 71.0, by - 4.8),
                                            (bx + 80.6, by - 4.8),
                                            (bx + 80.6, by + 4.8),
                                            (bx + 71.0, by + 4.8)]),
                                   facecolor="#20242a",
                                   edgecolor="#e8e8e8", linewidth=0.7,
                                   zorder=70))
            if ok:
                ax.plot([bx + 74.2, bx + 75.8, bx + 77.4],
                        [by - 0.8, by - 2.4, by + 2.4],
                        color=chk_ok, linewidth=1.0, zorder=71)
            self._buttons.append((name, bx, by - 5.0, 66.0, 10.0))
            self._checks.append((name, bx + 71.0, by - 4.8, 9.6, 9.6))

        # dimension hints on the LEFT side (H1 beaker height, H2 base plate
        # -> well bottom) and Ø at the bottom - the right side is reserved
        # for the part buttons, so no line can ever cross a leader line.
        ax.annotate("", xy=self._proj(-r_m - 12, 0, h1),
                    xytext=self._proj(-r_m - 12, 0, 0.0),
                    arrowprops=dict(arrowstyle="<->", color=fg, lw=0.7),
                    zorder=60)
        hx, hy = self._proj(-r_m - 16, 0, h1 / 2)
        ax.text(hx, hy, "H1", color=fg, fontsize=6.5, ha="right", va="center",
                zorder=60)
        # H2 arrow (Nutzer 27.12.): belongs AT THE WELL - between the well
        # bottom and the beaker's base plate (was floating in the shield).
        _hx2 = -(well_r + 4.0)
        ax.annotate("", xy=self._proj(_hx2, 0, well_bot),
                    xytext=self._proj(_hx2, 0, base),
                    arrowprops=dict(arrowstyle="<->", color="#7ec8ff",
                                    lw=0.8),
                    zorder=60)
        hx, hy = self._proj(_hx2 - 5.0, 0, (well_bot + base) / 2)
        ax.text(hx, hy, "H2", color="#7ec8ff", fontsize=6.5, ha="right",
                va="center", zorder=60)
        z_dia = z_sh0 - 8.0        # below the castle (Nutzer 27.12.)
        ax.annotate("", xy=self._proj(-r_m, 0, z_dia),
                    xytext=self._proj(r_m, 0, z_dia),
                    arrowprops=dict(arrowstyle="<->", color=fg, lw=0.7),
                    zorder=60)
        hx, hy = self._proj(0.0, 0, z_dia - 6.0)
        ax.text(hx, hy, "Ø Marinelli", color=fg, fontsize=6.5, ha="center",
                va="top", zorder=60)

        # extents
        # 27.12. (Nutzer): the whole drawing 20% SMALLER - the visible data
        # range grows by 25% around its centre, so the scene fills 80% of
        # the frame instead of ~100%.
        # 28.12. (Nutzer): that shrink is GONE - the unused black space
        # above/below the drawing is trimmed instead. The drawing keeps
        # its size (only a small mat of 6% stays), and the figure height
        # follows the content aspect, so the widget hugs the drawing and
        # the panel regains room for the explanation text above and the
        # buttons below ("Simulation setup" was half cut off).
        x0, x1 = -r_sh_out - 40.0, col_x + 95.0
        y0 = z_sh0 - 55.0
        y1 = max(z_cab1, z_lid1 + lid["wall"]) + 12.0
        cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
        pad = 1.06
        ax.set_xlim(cx - (cx - x0) * pad, cx + (x1 - cx) * pad)
        ax.set_ylim(cy - (cy - y0) * pad, cy + (y1 - cy) * pad)
        self._fit_figure_to_content((x1 - x0) * pad, (y1 - y0) * pad)

        # 27.12. (Nutzer, dritter Report): bulletproof button-text fit -
        # measure with the REAL renderer (font metrics differ per machine!)
        # and shrink until the name fits INSIDE the button. Needs the final
        # transData -> runs AFTER set_xlim.
        for txt, tbx in self._btn_texts:
            try:
                rend = self.fig.canvas.get_renderer()
                w_px = (self.ax.transData.transform((tbx + 62.0, 0))[0]
                        - self.ax.transData.transform((tbx + 4.0, 0))[0])
                while (txt.get_window_extent(rend).width > w_px
                       and txt.get_fontsize() > 2.4):
                    txt.set_fontsize(txt.get_fontsize() - 0.2)
            except Exception:
                pass

        if self.canvas is not None:
            self.fig.canvas.draw_idle()

    # ------------------------------------------------------------- clicking

    def _button_screen_pos(self, x: float, y: float) -> Tuple[int, int]:
        """Data coords -> Tk screen coords (for popups at the button)."""
        dx, dy = self.ax.transData.transform((x, y))
        widget = self.canvas.get_tk_widget()
        fw, fh = self.fig.get_size_inches() * self.fig.dpi
        sw = max(1, widget.winfo_width())
        sh = max(1, widget.winfo_height())
        sx = widget.winfo_rootx() + dx * sw / fw
        sy = widget.winfo_rooty() + (fh - dy) * sh / fh
        return int(sx), int(sy)

    def _on_click(self, event) -> None:
        if event.xdata is None or event.ydata is None:
            return
        # 27.12. (Nutzer): ANY click into the drawing closes an open
        # parameter dialog (as Cancel) before the click is evaluated.
        if self.on_canvas_click is not None:
            self.on_canvas_click()
        # confirm checkboxes first (Nutzer 26.12.: green/red = confirmed)
        for name, cx, cy, cw, ch in self._checks:
            if cx <= event.xdata <= cx + cw and cy <= event.ydata <= cy + ch:
                self.confirmed[name] = not self.confirmed.get(name)
                self.save_geom()
                self.redraw()
                return
        # then the buttons (they sit above the drawing)
        for name, bx, by, bw, bh in self._buttons:
            if bx <= event.xdata <= bx + bw and by <= event.ydata <= by + bh:
                if self.on_part_click:
                    self.on_part_click(
                        name,
                        screen_pos=self._button_screen_pos(bx + bw, by + bh))
                return
        # NOTE (Nutzer 26.12.): only the BUTTONS are clickable - the drawing
        # surfaces are not (no accidental dialogs while inspecting the sketch).


class PartDialog:
    """Small modal dialog to edit one part of the geometry (mm)."""

    def __init__(self, parent, title: str, fields: List[dict],
                 values: dict, on_ok: Callable[[dict], None],
                 pos: Optional[Tuple[int, int]] = None,
                 hint: Optional[str] = None) -> None:
        self.top = tk.Toplevel(parent)
        self.top.title(title)
        self.top.resizable(False, False)
        if pos is not None:
            # open the mask exactly at the clicked button (Nutzer 26.12.)
            self.top.geometry(f"+{max(0, pos[0] - 10)}+{max(0, pos[1] - 10)}")
        self._hint = hint
        self._hint_row = 1 if hint else 0
        # 27.12. (Nutzer): NO grab - a click into the drawing below must
        # reach the canvas so the open dialog can close itself (Cancel).
        self.values = dict(values)
        self.on_ok = on_ok
        self.vars: Dict[str, object] = {}
        # 27.12. (Nutzer): "factor" fields DISPLAY a converted value (the
        # diameter queries: shown = radius x 2) and convert back on OK -
        # the internal storage stays radius (simulation + sketch use radii)
        self._factors: Dict[str, float] = {}

        body = ttk.Frame(self.top)
        body.pack(padx=12, pady=10)
        if self._hint:
            # small user note inside the mask (user 26.12.: H1/outer diameter
            # measured outside, cavity fits the crystal, ...)
            ttk.Label(body, text=self._hint, wraplength=300, justify="left",
                      font=("Helvetica", 8)).grid(
                row=0, column=0, columnspan=3, sticky="w", pady=(0, 6))
        # 27.12. (Nutzer): conditional fields ("show_if") - e.g. the
        # LeadBB diameter only appears while the material is "Lead shot";
        # every choices-combobox refreshes the visibility live.
        self._cond: List[Tuple[dict, List[object]]] = []
        for i, f in enumerate(fields):
            row = self._hint_row + i
            widgets: List[object] = []
            lab = ttk.Label(body, text=f["label"])
            lab.grid(row=row, column=0, sticky="w", pady=3)
            widgets.append(lab)
            if f.get("choices"):
                var = tk.StringVar(value=str(values.get(f["key"],
                                                        f["choices"][0])))
                combo = ttk.Combobox(body, textvariable=var,
                                     values=f["choices"], state="readonly",
                                     width=18)
                combo.grid(row=row, column=1, sticky="w", pady=3,
                           padx=(8, 0))
                combo.bind("<<ComboboxSelected>>",
                           lambda _e: self._refresh_visibility())
                widgets.append(combo)
            elif f.get("bool"):
                var = tk.BooleanVar(value=bool(values.get(f["key"], False)))
                chk = ttk.Checkbutton(body, variable=var)
                chk.grid(row=row, column=1, sticky="w", pady=3, padx=(8, 0))
                widgets.append(chk)
            else:
                factor = float(f.get("factor", 1.0))
                if factor != 1.0:
                    self._factors[f["key"]] = factor
                raw = values.get(f["key"], "")
                try:
                    init = "%g" % (float(str(raw).replace(",", "."))
                                   * factor)
                except (TypeError, ValueError):
                    init = str(raw)
                var = tk.StringVar(value=init)
                ent = ttk.Entry(body, textvariable=var, width=12)
                ent.grid(row=row, column=1, sticky="w", pady=3, padx=(8, 0))
                widgets.append(ent)
                if f.get("unit"):
                    unit = ttk.Label(body, text=f["unit"])
                    unit.grid(row=row, column=2, sticky="w", padx=(4, 0))
                    widgets.append(unit)
            self.vars[f["key"]] = var
            if f.get("show_if"):
                self._cond.append((f["show_if"], widgets))
        self._refresh_visibility()

        # 27.12. BUGFIX: the OK/Cancel buttons are built ONCE, here in
        # __init__ - they had accidentally ended up inside
        # _refresh_visibility, so every material-combobox change created
        # a NEW button pair (the "duplicated OK/Cancel" bug).
        btns = ttk.Frame(self.top)
        btns.pack(pady=(0, 10))
        GNButton(btns, text="OK", width=8,
                 command=self._ok).pack(side="left", padx=4)
        GNButton(btns, text="Cancel", width=8,
                 command=self.top.destroy).pack(side="left", padx=4)

    def _refresh_visibility(self) -> None:
        """Show/hide the conditional rows (LeadBB diameter etc.)."""
        for cond, widgets in self._cond:
            var = self.vars.get(cond["key"])
            ok = var is not None and str(var.get()) == cond["value"]
            for w in widgets:
                if ok:
                    w.grid()
                else:
                    w.grid_remove()

    def _ok(self) -> None:
        out = {}
        for key, var in self.vars.items():
            v = var.get()
            if isinstance(v, bool):
                out[key] = v
                continue
            try:
                val = float(str(v).replace(",", "."))
            except ValueError:
                out[key] = v
                continue
            # 27.12.: convert factor fields back (diameter -> radius)
            fac = self._factors.get(key, 1.0)
            out[key] = val / fac if fac != 1.0 else val
        self.on_ok(out)
        self.top.destroy()


# --------------------------------------------------------------------------
# separate result window (calibration curve + file saving)
# --------------------------------------------------------------------------

# folder for the historical (saved) efficiency curves - user 26.12.:
# dropdown of all historic curves, overlay, delete-as-file
# 27.12. (Nutzer): simulated curves live in their OWN project folder
# ("Synthetic Calibration") - the history dropdown lists ONLY this
# folder's files (not gui/sim_curves, not OUTPUT).
CURVES_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "Synthetic Calibration")
# 27.12. (Nutzer): named SETUP files live in their own folder
# "Setup Files" (save/load buttons below the sketch)
SETUP_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "Setup Files")
# 29.12.: reference sets live in the visible top-level folder "Reference
# Points" (moved out of gui/ so the user can SEE them, like Setup Files
# & Co). The SIM reads them to ANCHOR the efficiency curve to a reference
# point ("Use reference point" mode).
REFS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "Reference Points")
# unique colour per curve in the overlay plot
CURVE_COLORS = ["#ff7f2a", "#4fc3f7", "#81c784", "#e57373", "#ba68c8",
                "#ffd54f", "#4db6ac", "#f06292"]


def _curve_label(data: dict, n_lines: int) -> str:
    # 27.12. (Nutzer): the annotation is ONLY matrix + timestamp - the old
    # label carried geometry details nobody reads.
    return (f"{data.get('matrix', '?')} | "
            f"{data.get('created', '?')}")


def _load_reference_data(name: str):
    """29.12.: read a saved reference set ('Reference Points'/<name>.json)
    and return its 'reference' dict, or None when missing/unreadable."""
    if not name:
        return None
    path = os.path.join(REFS_DIR, os.path.basename(str(name)) + ".json")
    try:
        with open(path, "r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return None
    ref = data.get("reference") if isinstance(data, dict) else None
    return ref if isinstance(ref, dict) else None


def _branching_for(nuc: str, e_keV: float) -> float:
    """29.12.: branching ratio of the nuclide line nearest to e_keV (from
    the app's COMMON_LINES table). Returns 0.0 when the nuclide is unknown
    or no line lies within 5 % of e_keV - the caller then refuses to anchor
    instead of silently using a wrong factor."""
    import efficiency_mc as emc
    key = (nuc or "").strip().lower().replace(" ", "")
    if not key:
        return 0.0
    for k, lines in emc.COMMON_LINES.items():
        if k.strip().lower().replace(" ", "") == key and lines:
            best = min(lines, key=lambda L: abs(L[1] - e_keV))
            if best[1] > 0 and abs(best[1] - e_keV) / best[1] <= 0.05:
                return float(best[2])
            return 0.0
    return 0.0


class ResultWindow:
    """Own window for the calibration curves (user 26.12.).

    Opens WITHOUT a simulation request. Left side: dropdown with all
    historical curve files (gui/sim_curves/*.json); curves can be added to
    the plot (overlay, unique colour + legend), removed from the view, and
    deleted completely as files. Right side: the plot. 'Save simulation as
    file' stores the current setup for later use."""

    def __init__(self, parent, palette: Optional[dict], panel) -> None:
        self.panel = panel
        self.pal = dict(palette or {})
        self.top = tk.Toplevel(parent)
        self.top.title("Efficiency SIM - calibration curves")
        try:
            self.top.configure(background=self.pal.get("panel", "#1e1e1e"))
        except tk.TclError:
            pass

        # ------------------------------------------------ left: controls
        left = ttk.Frame(self.top)
        left.pack(side="left", fill="y", padx=(10, 6), pady=8)
        self.info = tk.Label(
            left, text="", justify="left", wraplength=250,
            background=self.pal.get("panel", "#1e1e1e"),
            foreground=self.pal.get("fg", "#f2f2f2"),
            font=("Helvetica", 9))
        self.info.pack(fill="x", pady=(0, 6))

        ttk.Label(left, text="Historical curves:").pack(anchor="w")
        self.hist_var = tk.StringVar()
        self.hist_box = ttk.Combobox(left, textvariable=self.hist_var,
                                     values=[], width=30, state="readonly")
        self.hist_box.pack(anchor="w", pady=(2, 4))
        r1 = ttk.Frame(left)
        r1.pack(anchor="w", pady=2)
        GNButton(r1, text="Add to plot", width=12,
                 command=self._add_to_plot).pack(side="left")
        GNButton(r1, text="Delete file...", width=13,
                 command=self._delete_file).pack(side="left", padx=(4, 0))
        GNButton(r1, text="Refresh", width=9,
                 command=self._refresh_hist).pack(side="left", padx=(4, 0))

        ttk.Label(left, text="In view:").pack(anchor="w", pady=(6, 0))
        self.view_var = tk.StringVar()
        self.view_box = ttk.Combobox(left, textvariable=self.view_var,
                                     values=[], width=30, state="readonly")
        self.view_box.pack(anchor="w", pady=(2, 4))
        r2 = ttk.Frame(left)
        r2.pack(anchor="w", pady=2)
        GNButton(r2, text="Remove from view", width=16,
                 command=self._remove_from_view).pack(side="left")
        GNButton(r2, text="Clear view", width=10,
                 command=self._clear_view).pack(side="left", padx=(4, 0))

        r3 = ttk.Frame(left)
        r3.pack(anchor="w", pady=(8, 0))
        GNButton(r3, text="Save simulation as file", width=22,
                 command=self._save_file).pack(side="left")

        # 28.12. (Nutzer-Bug): the curve legend used to sit INSIDE the
        # plot (matplotlib loc="best") and covered the curves in the
        # middle of the view. Now it lives in this left column, OUTSIDE
        # the plot: one compact row per curve (colour swatch + name);
        # long names wrap onto more lines. Rebuilt by _sync_view_box.
        ttk.Label(left, text="Legend:").pack(anchor="w", pady=(8, 0))
        self._legend_frame = tk.Frame(
            left, background=self.pal.get("panel", "#1e1e1e"))
        self._legend_frame.pack(fill="x", pady=(2, 0))

        # 28.12. (Nutzer): the SIM loading bar lives in THIS window now
        # (it used to be packed under the sketch in the SIM panel) - the
        # progress is shown right where the calibration curve appears.
        # Not packed at start; show_progress()/hide_progress() toggle it.
        self._sim_bar = ttk.Progressbar(left, length=140, mode="determinate",
                                        maximum=64)
        # 28.12. (Nutzer): the "simulating... x/y points (Ns)" line moved
        # with the bar into this window - shown right ABOVE the bar.
        self._sim_status = tk.Label(
            left, text="", anchor="w", justify="left", wraplength=180,
            background=self.pal.get("panel", "#1e1e1e"),
            foreground=self.pal.get("muted", "#c0c0c0"),
            font=("Helvetica", 8))

        # ------------------------------------------------ right: plot
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.fig = Figure(figsize=(5.8, 4.0), dpi=150,
                          facecolor=self.pal.get("bg", "#101010"))
        self.ax = self.fig.add_subplot(111)
        self._style_axes()
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.top)
        self.canvas.get_tk_widget().pack(side="left", fill="both", expand=True,
                                         padx=(0, 10), pady=8)

        self._series: List[dict] = []      # {label, data, color}
        self._hist: List[Tuple[str, str]] = []   # (label, path)
        self._sim_n = 20000                # photons per line (stage 2)
        self._refresh_hist()
        self._redraw()
        self._rebuild_legend()

    def _style_axes(self) -> None:
        fg = self.pal.get("fg", "#f2f2f2")
        self.ax.set_facecolor(self.pal.get("panel", "#1e1e1e"))
        self.fig.patch.set_facecolor(self.pal.get("bg", "#101010"))
        # 27.12. (Nutzer): short labels - "log (energy)" / "log (efficiency)"
        # are enough; the long ylabel was cut off at the window edge.
        self.ax.set_title("Efficiency calibration curve epsilon(E)",
                          color=fg)
        self.ax.set_xlabel("log (energy)", color=fg)
        self.ax.set_ylabel("log (efficiency)", color=fg)
        # 27.12. (Nutzer-Bugfix): which="both" - ohne das blieben die
        # MINOR-TICK-Beschriftungen (2x10^-3, 4x10^-3 ...) schwarz auf
        # dunkelgrau: tick_params faerbt per Default nur which="major",
        # und auf der log-Achse sitzen die meisten Labels auf den minor
        # ticks. Verifiziert per Headless-Render.
        self.ax.tick_params(colors=fg, which="both")
        self.ax.xaxis.label.set_color(fg)
        self.ax.yaxis.label.set_color(fg)
        # 27.12. (Nutzer): feines logarithmisches Gitter - major UND
        # minor mesh ("logarithmisches Mesh"); Linien duenner, damit
        # die Kurve lesbar bleibt.
        self.ax.minorticks_on()
        self.ax.grid(True, which="both",
                     color=self.pal.get("border", "#4a4a4a"),
                     linewidth=0.4, alpha=0.35)
        for side in ("top", "right", "left", "bottom"):
            self.ax.spines[side].set_color(self.pal.get("border", "#4a4a4a"))
        self.fig.subplots_adjust(left=0.17, right=0.97, top=0.88, bottom=0.16)

    # ------------------------------------------------------- historical list

    def _refresh_hist(self) -> None:
        self._hist = []
        if os.path.isdir(CURVES_DIR):
            for fn in sorted(os.listdir(CURVES_DIR)):
                if not fn.lower().endswith(".json"):
                    continue
                path = os.path.join(CURVES_DIR, fn)
                try:
                    with open(path, "r", encoding="utf-8") as handle:
                        data = json.load(handle)
                except (OSError, ValueError):
                    continue
                if not isinstance(data, dict):
                    continue
                # 27.12. (Nutzer): the dropdown lists ONLY the files that
                # were explicitly confirmed and saved ("Save simulation as
                # file") - the automatic per-run sim_curve_*.json files are
                # NOT listed any more. Label = the REAL file name.
                if not (data.get("confirmed_saved")
                        or data.get("type")
                        == "gamma-ninja-efficiency-sim"):
                    continue
                self._hist.append((fn, path))
        self.hist_box.configure(values=[lab for lab, _p in self._hist])
        if self._hist and self.hist_var.get() not in [l for l, _ in
                                                      self._hist]:
            self.hist_var.set(self._hist[0][0])

    # ------------------------------------------------------- plot handling

    def _add_to_plot(self) -> None:
        lab = self.hist_var.get()
        path = next((p for l, p in self._hist if l == lab), None)
        if path is None:
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError):
            return
        used = {s["color"] for s in self._series}
        color = next((c for c in CURVE_COLORS if c not in used),
                     CURVE_COLORS[len(self._series) % len(CURVE_COLORS)])
        self._series.append({"label": lab, "data": data, "color": color})
        self._sync_view_box()
        self._redraw()
        self.set_info(f"added to view: {lab}")

    def add_curve_data(self, data: dict) -> None:
        """Add a freshly simulated curve to the view (unique colour)."""
        used = {s["color"] for s in self._series}
        color = next((c for c in CURVE_COLORS if c not in used),
                     CURVE_COLORS[len(self._series) % len(CURVE_COLORS)])
        self._series.append({
            "label": _curve_label(data, len(data.get("lines", []))),
            "data": data, "color": color})
        self._refresh_hist()
        self._sync_view_box()
        self._redraw()

    def _remove_from_view(self) -> None:
        lab = self.view_var.get()
        self._series = [s for s in self._series if s["label"] != lab]
        self._sync_view_box()
        self._redraw()

    def _clear_view(self) -> None:
        self._series = []
        self._sync_view_box()
        self._redraw()

    def _sync_view_box(self) -> None:
        self.view_box.configure(values=[s["label"] for s in self._series])
        if self._series and self.view_var.get() not in [s["label"] for s in
                                                        self._series]:
            self.view_var.set(self._series[-1]["label"])
        # 28.12. (Nutzer-Bug): the legend outside the plot follows the view
        self._rebuild_legend()

    def _rebuild_legend(self) -> None:
        """28.12. (Nutzer-Bug): rebuild the left-column legend - one
        compact row per curve in view (colour swatch + name); names that
        are too long wrap onto more lines instead of covering the plot."""
        try:
            children = self._legend_frame.winfo_children()
        except tk.TclError:
            return          # the window was closed mid-session
        for w in children:
            w.destroy()
        pal_bg = self.pal.get("panel", "#1e1e1e")
        if not self._series:
            tk.Label(self._legend_frame, text="(no curves in view)",
                     background=pal_bg,
                     foreground=self.pal.get("muted", "#c0c0c0"),
                     font=("Helvetica", 8)).pack(anchor="w")
            return
        for s in self._series:
            row = tk.Frame(self._legend_frame, background=pal_bg)
            row.pack(fill="x", pady=1)
            sw = tk.Canvas(row, width=18, height=8, background=pal_bg,
                           highlightthickness=0)
            sw.pack(side="left")
            sw.create_line(1, 4, 17, 4, fill=s["color"], width=3)
            tk.Label(row, text=str(s["label"]), background=pal_bg,
                     foreground=s["color"], font=("Helvetica", 8),
                     justify="left", anchor="w", wraplength=170).pack(
                side="left", fill="x", expand=True, padx=(4, 0))

    def _redraw(self) -> None:
        self.ax.clear()
        self._style_axes()
        fg = self.pal.get("fg", "#f2f2f2")
        if not self._series:
            self.ax.text(0.5, 0.5, "no curves in view - load historical "
                                   "curves from the dropdown",
                         transform=self.ax.transAxes, ha="center",
                         va="center",
                         color=self.pal.get("muted", "#c0c0c0"))
        for s in self._series:
            # the GRID makes the real curve (line); line energies get markers
            grid = s["data"].get("curve")
            if isinstance(grid, list) and grid:
                pts = sorted(((float(p.get("E_keV", 0)),
                               float(p.get("eps_per_emitted", 0)))
                              for p in grid if isinstance(p, dict)),
                             key=lambda p: p[0])
                xs = [p[0] for p in pts if p[0] > 0 and p[1] > 0]
                ys = [p[1] for p in pts if p[0] > 0 and p[1] > 0]
                if xs:
                    self.ax.plot(xs, ys, color=s["color"], linewidth=1.8,
                                 label=s["label"])
            # (line markers removed 26.12.: the curve is nuclide-independent;
            # a stray dot confused the user)
            # 29.12.: anchor marker - the point where this curve is pinned
            # to its reference (nuclide + line + factor).
            anch = s["data"].get("anchor")
            if isinstance(anch, dict):
                ea = float(anch.get("line_keV", 0) or 0)
                ya = float(anch.get("eps_per_emitted_at_ref", 0) or 0)
                if 30.0 <= ea <= 3000.0 and ya > 0:
                    self.ax.plot([ea], [ya], marker="o", markersize=7,
                                 color=s["color"], markeredgecolor="white",
                                 markeredgewidth=0.8, zorder=6)
                    self.ax.annotate(
                        "anchor %s %g keV (\u00d7%.2f)" % (
                            anch.get("nuclide", ""), ea,
                            float(anch.get("factor", 0) or 0)),
                        (ea, ya), textcoords="offset points", xytext=(9, 9),
                        fontsize=7, color=s["color"], zorder=6,
                        bbox=dict(boxstyle="round,pad=0.2",
                                  facecolor=self.pal.get("panel", "#1e1e1e"),
                                  edgecolor="none", alpha=0.7))
        # 28.12. (Nutzer-Bug): NO in-plot legend any more - it sat right
        # on top of the curves ("loc=best" picked the middle of the view).
        # The legend lives outside the plot now (left column,
        # _rebuild_legend).
        self.ax.set_xscale("log")
        self.ax.set_yscale("log")
        # 27.12. (Nutzer): the energy axis is FORCED to the simulation
        # range 30-3000 keV - before, curves that ended at 0 (the old
        # broken files) silently shrank the axis and looked like a cliff.
        self.ax.set_xlim(30.0, 3000.0)
        # 27.12. (Nutzer): vertical marker for the nuclide selected at the
        # TOP LEFT of the calculator - the app's standard annotation
        # (V0.27 wording): dashed vertical line + horizontal label at its
        # top. The label is anchored away from the axis edges so it never
        # gets cut off.
        mark = None
        try:
            prov = getattr(self.panel, "nuclide_mark_provider", None)
            mark = prov() if callable(prov) else None
        except Exception:
            mark = None
        if mark is not None:
            try:
                e = float(mark[1])
            except (TypeError, ValueError):
                e = 0.0
            if 30.0 <= e <= 3000.0:
                self.ax.axvline(e, color=fg, linestyle="--", linewidth=1.0,
                                alpha=0.85, zorder=3)
                import math as _m
                lx = _m.log10(e)
                ha = ("left" if lx - _m.log10(30.0) < 0.35 else
                      ("right" if _m.log10(3000.0) - lx < 0.35 else "center"))
                dx = {"left": 5.0, "right": -5.0, "center": 0.0}[ha]
                self.ax.text(e + dx, 0.965, f"{mark[0]}  {e:g} keV",
                             transform=self.ax.get_xaxis_transform(),
                             ha=ha, va="top", fontsize=7.5, color=fg,
                             zorder=5,
                             bbox=dict(boxstyle="round,pad=0.25",
                                       facecolor=self.pal.get("panel",
                                                              "#1e1e1e"),
                                       edgecolor="none", alpha=0.7))
        self.fig.canvas.draw_idle()

    # ------------------------------------------------------- file actions

    def _delete_file(self) -> None:
        lab = self.hist_var.get()
        path = next((p for l, p in self._hist if l == lab), None)
        if path is None:
            return
        if not messagebox.askyesno("Delete curve file",
                                   f"Delete '{os.path.basename(path)}' "
                                   "completely?", parent=self.top):
            return
        try:
            os.remove(path)
        except OSError as exc:
            messagebox.showerror("Delete curve file", f"Could not delete:\n{exc}", parent=self.top)
            return
        self._refresh_hist()
        self.set_info(f"deleted file: {os.path.basename(path)}")

    def set_info(self, text: str) -> None:
        self.info.configure(text=text)

    # 28.12. (Nutzer): the SIM loading bar moved here from the SIM panel
    # (under the sketch) - shown only while a simulation runs.
    def show_progress(self, total: int = 64) -> None:
        """Pack the status line + loading bar (a simulation starts)."""
        try:
            self._sim_status.configure(text="simulating...")
            self._sim_status.pack(fill="x", pady=(10, 0))
            self._sim_bar["value"] = 0
            self._sim_bar["maximum"] = max(1, int(total))
            self._sim_bar.pack(fill="x", pady=(2, 0))
        except (tk.TclError, ValueError, TypeError):
            pass

    def set_progress(self, done: int, total: int = 0) -> None:
        """Update the loading bar (called from the main-thread poll)."""
        try:
            if total:
                self._sim_bar["maximum"] = max(1, int(total))
            self._sim_bar["value"] = done
        except (tk.TclError, ValueError, TypeError):
            pass

    def set_status_text(self, text: str) -> None:
        """28.12. (Nutzer): the progress line right above the bar -
        'simulating... 29/64 points (56 s)' now lives in THIS window."""
        try:
            self._sim_status.configure(text=text)
        except tk.TclError:
            pass

    def hide_progress(self) -> None:
        """Unpack the status line + loading bar (run finished/failed)."""
        try:
            self._sim_status.pack_forget()
        except tk.TclError:
            pass
        try:
            self._sim_bar.pack_forget()
        except tk.TclError:
            pass

    def _save_file(self) -> None:
        import datetime as _dt
        panel = self.panel
        view = panel.view
        data = {
            "type": "gamma-ninja-efficiency-sim",
            # 27.12. (Nutzer): this flag marks the file as CONFIRMED-SAVED
            # (the user confirmed the name in the dialog) - only these
            # files appear in the "Historical curves" dropdown.
            "confirmed_saved": True,
            "created": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
            # 27.12.: no nuclide - the SIM setup is nuclide-independent
            "mode": panel.mode_var.get(),
            "reference": panel.ref_var.get(),
            "matrix": view.geom.get("matrix"),
            "geometry": view.geom,
        }
        # 27.12.: the latest simulated curve is stored WITH the setup, so
        # the saved file can be reloaded for the calibration AND plotted
        # right away from the dropdown.
        res = getattr(panel, "_sim_result", None)
        if isinstance(res, dict) and isinstance(res.get("curve"), list):
            data["curve"] = res["curve"]
        # 29.12.: keep the anchor metadata (if present) so a saved curve
        # stays traceable to its reference (factor, nuclide, line).
        if isinstance(res, dict) and isinstance(res.get("anchor"), dict):
            data["anchor"] = res["anchor"]
        # 29.12. (Nutzer): file-naming convention - the app builds
        # SynCal_<name>_<YYYYMMDD_HHMMSS>.json; the dialog only asks for
        # the name part, the folder is fixed ("Synthetic Calibration").
        import efficiency_mc as emc
        out_dir = CURVES_DIR
        os.makedirs(out_dir, exist_ok=True)
        path = filedialog.asksaveasfilename(
            parent=self.top, title="Save simulation as file",
            defaultextension=".json", filetypes=[("JSON", "*.json")],
            initialfile="gamma_ninja_sim.json",
            initialdir=out_dir)
        if not path:
            return
        _stem = os.path.splitext(os.path.basename(path))[0]
        if _stem.startswith("SynCal_"):
            _stem = _stem[len("SynCal_"):]
        path = os.path.join(out_dir, emc.convention_filename("SynCal", _stem))
        try:
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            messagebox.showerror("Save simulation", f"Could not write:\n{exc}", parent=self.top)
            return
        self.set_info(f"Simulation saved: {os.path.basename(path)} - listed "
                      "in the dropdown, can be reloaded for the calibration.")
        # 27.12.: the new file appears in the dropdown immediately
        self._refresh_hist()
        base = os.path.basename(path)
        if base in [lab for lab, _p in self._hist]:
            self.hist_var.set(base)


# --------------------------------------------------------------------------
# the right-hand panel of the calculator window
# --------------------------------------------------------------------------

class ShieldingWindow:
    """28.12. (Nutzer): shielding evaluation - the shield data of the
    sketch, assessed WITHOUT touching the efficiency curve (the castle
    never enters it; see efficiency_mc.py). Two parts:
    a) energy bands: how well the castle blocks the OUTSIDE world per
       300 keV band (transmission at the band midpoint per path) plus the
       transmission curve T(E);
    b) a short report on the Pb K-fluorescence leaking past the liner.
    ANALYTIC model (narrow-beam exp(-mu*x), Pb/Cu tables ~+-30 %), NOT
    Monte Carlo; gaps, floor hole and skirt are not modelled. The legend
    lives OUTSIDE the plot (user rule): left column."""

    _PATH_COLORS = (("wall", "#ff7f2a"), ("floor", "#4fc3f7"),
                    ("lid", "#81c784"))

    def __init__(self, parent, palette: Optional[dict], geom: dict) -> None:
        import efficiency_mc as emc
        self._emc = emc
        self.geom = dict(geom)
        self.pal = dict(palette or {})
        self._paths = {k: v for k, v in emc.shield_paths(self.geom).items()
                       if v["d_mm"] > 0.0}
        self.top = tk.Toplevel(parent)
        self.top.title("Gamma-Ninja - Shielding evaluation")
        self.top.geometry("1100x620")
        try:
            self.top.configure(background=self.pal.get("panel", "#1e1e1e"))
        except tk.TclError:
            pass
        pal_bg = self.pal.get("panel", "#1e1e1e")
        pal_fg = self.pal.get("fg", "#f2f2f2")
        pal_muted = self.pal.get("muted", "#c0c0c0")
        pal_border = self.pal.get("border", "#4a4a4a")

        # ------------------------------------------------ left: info panel
        left = ttk.Frame(self.top)
        left.pack(side="left", fill="y", padx=(10, 6), pady=8)
        tk.Label(
            left, justify="left", wraplength=235,
            text=("Analytic narrow-beam attenuation exp(-mu*x) with "
                  "approximate Pb/Cu tables (~+-30 %) - NOT Monte Carlo. "
                  "Path lengths from the sketch (wall / floor / lid + Cu "
                  "liners); gaps, floor hole and skirt are NOT modelled."),
            background=pal_bg, foreground=pal_muted,
            font=("Helvetica", 8)).pack(fill="x", pady=(0, 8))

        # legend OUTSIDE the plot (user rule 28.12.)
        ttk.Label(left, text="Legend:").pack(anchor="w")
        self._legend_frame = tk.Frame(left, background=pal_bg)
        self._legend_frame.pack(fill="x", pady=(2, 8))
        for name, col in self._PATH_COLORS:
            pt = self._paths.get(name)
            if pt is None:
                continue
            row = tk.Frame(self._legend_frame, background=pal_bg)
            row.pack(fill="x", pady=1)
            sw = tk.Canvas(row, width=18, height=8, background=pal_bg,
                           highlightthickness=0)
            sw.pack(side="left")
            sw.create_line(1, 4, 17, 4, fill=col, width=3)
            cu = (f" + Cu {pt['cu_mm']:.1f} mm" if pt["cu_mm"] > 0.0
                  else "")
            tk.Label(row, text=f"{name} {pt['d_mm']:.0f} mm{cu}",
                     background=pal_bg, foreground=col,
                     font=("Helvetica", 8)).pack(side="left", padx=(4, 0))

        # band table
        ttk.Label(left, text="Transmission per 300 keV band "
                             "(at the band midpoint):").pack(anchor="w")
        self._bands_frame = tk.Frame(left, background=pal_bg)
        self._bands_frame.pack(fill="x", pady=(2, 8))
        names = [n for n, _c in self._PATH_COLORS if n in self._paths]
        head = tk.Label(self._bands_frame,
                        text="band [keV]  |  " + "  |  ".join(names),
                        background=pal_bg, foreground=pal_muted,
                        font=("Helvetica", 8, "bold"))
        head.pack(fill="x")
        for lo, hi, tt in self._emc.shield_band_table(self.geom):
            vals = "  |  ".join(self._fmt_pct(tt[n]) for n in names)
            tk.Label(self._bands_frame,
                     text=f"{lo:.0f}-{hi:.0f}  |  {vals}",
                     background=pal_bg, foreground=pal_fg,
                     font=("Helvetica", 8)).pack(fill="x")

        # Pb K fluorescence report
        ttk.Label(left, text="Pb K-fluorescence (estimate):").pack(anchor="w")
        self._fluor_label = tk.Label(
            left, justify="left", wraplength=235, background=pal_bg,
            foreground=pal_fg, font=("Helvetica", 8))
        self._fluor_label.pack(fill="x", pady=(2, 8))
        GNButton(left, text="Close", width=10,
                 command=self.top.destroy).pack(anchor="w", pady=(4, 0))

        # ------------------------------------------------ right: plot
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        self.fig = Figure(figsize=(6.4, 4.6), dpi=150,
                          facecolor=self.pal.get("bg", "#101010"))
        self.ax = self.fig.add_subplot(111)
        fg = pal_fg
        self.ax.set_facecolor(pal_bg)
        self.fig.patch.set_facecolor(self.pal.get("bg", "#101010"))
        # 28.12. (Nutzer): the title was cut off at the window edge -
        # two lines, smaller font; the keV axis is LINEAR now (user:
        # the log axis "sieht logarithmisch aus" twice).
        self.ax.set_title("Shield transmission\noutside -> crystal region "
                          "(shield + Cu liner)", color=fg, fontsize=10)
        self.ax.set_xlabel("energy [keV]", color=fg)
        self.ax.set_ylabel("transmitted fraction", color=fg)
        self.ax.tick_params(colors=fg, which="both")
        self.ax.xaxis.label.set_color(fg)
        self.ax.yaxis.label.set_color(fg)
        self.ax.minorticks_on()
        self.ax.grid(True, which="both", color=pal_border,
                     linewidth=0.4, alpha=0.35)
        for side in ("top", "right", "left", "bottom"):
            self.ax.spines[side].set_color(pal_border)
        self.fig.subplots_adjust(left=0.13, right=0.97, top=0.90,
                                 bottom=0.14)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.top)
        self.canvas.get_tk_widget().pack(side="left", fill="both",
                                         expand=True, padx=(0, 10), pady=8)
        self._redraw_plot()
        self._fill_fluorescence()

    # ------------------------------------------------------------ helpers
    @staticmethod
    def _fmt_pct(v: float) -> str:
        """transmission fraction -> short % string (adaptive precision)."""
        if v <= 0.0:
            return "0 %"
        if v < 1e-5:
            return "<0.001 %"
        if v < 0.001:
            return f"{v * 100.0:.4f} %"
        if v < 0.01:
            return f"{v * 100.0:.3f} %"
        if v < 0.1:
            return f"{v * 100.0:.2f} %"
        return f"{v * 100.0:.1f} %"

    def _redraw_plot(self) -> None:
        emc = self._emc
        es = [30.0 * (3000.0 / 30.0) ** (i / 149.0) for i in range(150)]
        for name, col in self._PATH_COLORS:
            if name not in self._paths:
                continue
            ys = [emc.shield_transmission(self.geom, e * 0.001)[name]
                  for e in es]
            self.ax.plot(es, ys, color=col, linewidth=1.8)
        # 28.12. (Nutzer): LINEAR y-axis - the interesting region
        # (~5-20 % at 600-3000 keV) is easier to read on a % scale than
        # on log; everything below ~400 keV sits honestly at 0 (the
        # castle blocks it completely). The energy axis stays logarithmic.
        self.ax.set_xscale("linear")
        self.ax.set_yscale("linear")
        self.ax.set_xlim(0.0, 3000.0)
        self.ax.set_ylim(0.0, 1.0)
        from matplotlib.ticker import FuncFormatter
        self.ax.yaxis.set_major_formatter(
            FuncFormatter(lambda v, _pos: f"{v * 100.0:.0f}%"))
        # the Pb K fluorescence band (72-88 keV) - why the liner matters
        self.ax.axvspan(72.8, 87.24, color="#e57373", alpha=0.18)
        self.ax.text(320.0, 0.16, "Pb K X-rays 72-88 keV",
                     color=self.pal.get("fg", "#f2f2f2"), fontsize=7.5,
                     ha="left")
        self.fig.canvas.draw_idle()

    def _fill_fluorescence(self) -> None:
        rep = self._emc.fluorescence_report(self.geom)
        rows = [f"Pb K lines generated at the inner surface "
                f"(omega_K ~0.96, half emitted inward):"]
        for kev, _inten, t_lin, t_cas, leak in rep["lines"]:
            rows.append(f"  {kev:.1f} keV: liner+casing let "
                        f"~{leak * 100.0:.0f} % through")
        rows.append("")
        rows.append(f"Weighted leak: ~{rep['weighted_leak'] * 100.0:.0f} % "
                    f"-> verdict: {rep['verdict'].upper()}")
        rows.append(rep["advice"])
        rows.append("")
        rows.append("Estimate (analytic, ~+-30 %); the full MC version "
                    "(castle in the transport, your own background as "
                    "source) is a future item.")
        self._fluor_label.configure(text="\n".join(rows))


class EfficiencySimPanel:
    """Right section of the calculator: geometry view + sim controls."""

    def __init__(self, master, palette: Optional[dict] = None,
                 nuclides: Optional[List[Tuple[str, str]]] = None,
                 list_references: Optional[Callable[[], List[str]]] = None,
                 get_mode: Optional[Callable[[], str]] = None) -> None:
        self.pal = dict(palette or {})
        self.nuclides = list(nuclides or [])
        self.list_references = list_references or (lambda: [])
        self.get_mode = get_mode or (lambda: "light")
        # 27.12. (Nutzer): callable returning (nuclide, E_keV) or None -
        # the curve window draws it as the dashed vertical marker (set by
        # the calculator window).
        self.nuclide_mark_provider: Optional[Callable[[], Optional[
            Tuple[str, float]]]] = None

        head = ttk.LabelFrame(master, text="3 · Detector geometry (efficiency SIM)")
        # 27.12. (Nutzer): the frame was MUCH larger than the sketch -
        # expand=True let it swallow the whole right column, the
        # aspect-locked drawing then floated in empty margins. No
        # vertical expansion: the frame hugs the drawing (its natural
        # height); leftover space stays below the sections.
        head.pack(fill="x", expand=False, padx=(6, 8), pady=(4, 4))
        hint = tk.Label(head,
                        text=("Click a part of the drawing to edit its data "
                              "(detector, Marinelli beaker, shielding, lid)."),
                        background=self.pal.get("panel", "#1e1e1e"),
                        foreground=self.pal.get("muted", "#c0c0c0"),
                        font=("Helvetica", 9))
        hint.pack(anchor="w", padx=6, pady=(4, 0))
        # 28.12. (Nutzer): "what does this simulate" block ABOVE the
        # sketch - three blocks with BOLD all-caps headings (user rule:
        # the caps parts in bold) and a readable font (was 8 pt: "kaum
        # lesbar"). Method (Monte Carlo), what determines the curve, and
        # the explicit note that shielding/copper/lid do NOT enter it.
        _ebg = self.pal.get("panel", "#1e1e1e")
        _efg = self.pal.get("fg", "#f2f2f2")
        _emut = self.pal.get("muted", "#c0c0c0")
        # 29.12. (Nutzer): the sketch description now shares the top row
        # with a DISCLAIMER box on the RIGHT (classic Marinelli + filled
        # completely only). The description stays on the left, unchanged.
        _toprow = tk.Frame(head, background=_ebg)
        _toprow.pack(fill="x", padx=6, pady=(4, 2))
        self.sim_expl = tk.Frame(_toprow, background=_ebg)
        self.sim_expl.pack(side="left", anchor="n")
        # 28.12. (Nutzer): TWO compact blocks - one per mode: a) the MC
        # efficiency-curve simulation (how it is computed, what enters
        # from the sketch), b) Evaluate Shielding (what it computes,
        # what enters). Knackig praegnant, bold headings.
        for _i, (_hd, _bd) in enumerate((
                ("EFFICIENCY CURVE (MONTE CARLO)",
                 "Monte Carlo photon transport: ~80,000 photons per "
                 "energy point (64 points, 30-3000 keV; Compton + "
                 "photoelectric + pair production) - the full-energy-peak "
                 "efficiency for the DIRECT path sample -> well -> "
                 "crystal. From the sketch: detector (material, size, Al "
                 "casing), Marinelli beaker (dimensions, well, H2) and "
                 "the sample matrix + density. Shielding, copper liner "
                 "and lid do NOT enter the curve."),
                ("EVALUATE SHIELDING (ANALYTIC)",
                 "Narrow-beam attenuation exp(-mu*x) with approximate "
                 "Pb/Cu tables (~+-30 %), NOT Monte Carlo. From the "
                 "sketch: shield wall + floor (thickness, lead-shot "
                 "diameter -> packing density), lid and copper liners; "
                 "gaps, floor hole and skirt are not modelled. Output: "
                 "transmission per 300 keV band + curve, and a Pb K-"
                 "fluorescence leak report."))):
            tk.Label(self.sim_expl, text=_hd, background=_ebg,
                     foreground=_efg, font=("Helvetica", 10, "bold"),
                     anchor="w").pack(fill="x",
                                      pady=(0 if _i == 0 else 5, 0))
            tk.Label(self.sim_expl, text=_bd, background=_ebg,
                     foreground=_emut, font=("Helvetica", 9),
                     justify="left", anchor="w",
                     wraplength=330).pack(fill="x")
        # 29.12. (Nutzer): DISCLAIMER textbox, top right next to the
        # description - the SIM is valid for classic Marinelli beakers
        # that are filled completely ONLY (user 29.12.). Amber border so
        # it reads as a distinct box on the dark panel.
        _disc = tk.Frame(_toprow, background=_ebg,
                         highlightbackground="#d8b04a",
                         highlightcolor="#d8b04a", highlightthickness=1)
        _disc.pack(side="right", anchor="n", padx=(14, 0))
        tk.Label(_disc, text="DISCLAIMER", background=_ebg,
                 foreground="#d8b04a", font=("Helvetica", 10, "bold"),
                 anchor="w").pack(fill="x", padx=8, pady=(6, 2))
        tk.Label(_disc,
                 text=("This efficiency simulation is valid for CLASSIC "
                       "Marinelli beakers ONLY - and only when they are "
                       "FILLED COMPLETELY with sample (up to the "
                       "headspace). Other sample containers (box, vial, "
                       "Petri dish) or partially filled beakers are NOT "
                       "covered by this model; the curve can then be "
                       "wrong."),
                 background=_ebg, foreground=_emut, font=("Helvetica", 9),
                 justify="left", anchor="w", wraplength=290).pack(
                     fill="x", padx=8, pady=(0, 8))

        self.view = GeometryView(head, self.pal, on_part_click=self._part_clicked)
        # 27.12. (Nutzer): a click into the drawing closes an open dialog
        self.view.on_canvas_click = self._close_open_dialog
        self.view.embed(head)
        # 27.12. (Nutzer): short instruction block BELOW the sketch
        self.step_hint = tk.Label(
            head, justify="left",
            text=("What to do here:  1) click a part button -> enter its "
                  "data -> OK.   2) confirm every part with its checkbox "
                  "(green check).   The simulation starts ONLY when ALL "
                  "parts are confirmed."),
            background=self.pal.get("panel", "#1e1e1e"),
            foreground=self.pal.get("muted", "#c0c0c0"),
            font=("Helvetica", 8), wraplength=320)
        self.step_hint.pack(anchor="w", padx=6, pady=(2, 6))
        # 27.12. (Nutzer): the sketch setup can be SAVED and LOADED as
        # named files (folder "Setup Files") - next to the auto-save in
        # sim_geometry.json, these are the user's named variants
        srow = ttk.Frame(head)
        srow.pack(fill="x", padx=6, pady=(2, 6))
        GNButton(srow, text="Save setup...", width=14,
                 command=self._save_setup).pack(side="left")
        GNButton(srow, text="Load setup...", width=14,
                 command=self._load_setup).pack(side="left", padx=(6, 0))

        # --- controls -------------------------------------------------------
        ctrl = ttk.LabelFrame(master, text="Simulation setup")
        ctrl.pack(fill="x", padx=(6, 8), pady=4)

        # 27.12. (Nutzer): the "Sample matrix" dropdown is REMOVED here -
        # matrix + density have ONE edit point now: the Sample button in
        # the sketch (dialog). Two places for the same value were confusing.
        # 27.12. (Nutzer): NO nuclide query on the SIM side - the
        # calibration curve is nuclide-independent (geometry + matrix
        # only); the nuclide is selected in the LEFT analysis section.

        row2 = ttk.Frame(ctrl)
        row2.pack(fill="x", padx=6, pady=2)
        self.mode_var = tk.StringVar(value="noanchor")
        ttk.Radiobutton(row2, text="Without calibration point (estimate, "
                                   "up to ~20% uncertainty)",
                        variable=self.mode_var, value="noanchor").pack(
            side="left")
        ttk.Radiobutton(row2, text="Use reference point:",
                        variable=self.mode_var, value="anchor").pack(
            side="left", padx=(12, 0))
        self.ref_var = tk.StringVar()
        self.ref_box = ttk.Combobox(row2, textvariable=self.ref_var,
                                    values=self.list_references(),
                                    width=18, state="readonly")
        self.ref_box.pack(side="left", padx=(6, 0))

        row3 = ttk.Frame(ctrl)
        row3.pack(fill="x", padx=6, pady=(2, 0))
        # 28.12. (Nutzer): resolution of the simulated curve - number of
        # grid points on the log-energy axis (30-3000 keV). More points =
        # smoother curve, longer runtime (roughly proportional).
        ttk.Label(row3, text="Curve resolution:").pack(side="left")
        self._sim_grid_var = tk.StringVar(value="64")
        ttk.Combobox(row3, textvariable=self._sim_grid_var,
                     values=["32", "64", "128", "256"], width=6,
                     state="readonly").pack(side="left", padx=(6, 0))
        ttk.Label(row3, text="grid points (30-3000 keV) - "
                             "more points = longer runtime").pack(
            side="left", padx=(8, 0))
        # 28.12. (Nutzer): the buttons + status get their own row below
        # the resolution selector.
        row3b = ttk.Frame(ctrl)
        row3b.pack(fill="x", padx=6, pady=(2, 6))
        # 28.12. (Nutzer): the shielding evaluation (bands + Pb K
        # fluorescence) gets its OWN button here - the shield data of the
        # sketch is the input, the efficiency curve stays untouched.
        GNButton(row3b, text="Evaluate Shielding", width=18,
                 command=self._evaluate_shielding).pack(side="left")
        GNButton(row3b, text="Simulate efficiency", width=20,
                 command=self._simulate).pack(side="left", padx=(6, 0))
        self.status = tk.Label(row3b, text="", anchor="w",
                               background=self.pal.get("panel", "#1e1e1e"),
                               foreground=self.pal.get("muted", "#c0c0c0"),
                               font=("Helvetica", 9))
        self.status.pack(side="left", padx=10)
        # 28.12. (Nutzer): the loading bar is NOT here any more - it was
        # moved into the curve window (ResultWindow.show_progress /
        # set_progress / hide_progress), right where the curve appears.

        # 27.12. (Nutzer): the "Result window" button at the bottom of the
        # panel is REMOVED - the curve window opens from the "Curve window"
        # button in section 3 (left side), and _simulate opens it
        # automatically after a run. (_open_result stays for that.)
        self._result_win = None
        # 28.12. (Nutzer): the shielding evaluation window (one at a time)
        self._shield_win = None
        self._sim_n = 80000          # photons per grid point (stage 2 MC;
                                     # 27.12.: 40k -> 80k gegen das
                                     # Zacken-Rauschen, ~35 s Laufzeit)

    # ------------------------------------------------------------- callbacks

    # 27.12.: set_nuclides removed - the SIM no longer has a nuclide
    # dropdown (the curve is nuclide-independent, user 27.12.).

    def refresh_references(self) -> None:
        self.ref_box.configure(values=self.list_references())

    def _open_result(self) -> None:
        """Open (or raise) the separate result window."""
        if self._result_win is None or not self._result_win.top.winfo_exists():
            self._result_win = ResultWindow(
                self.view.canvas.get_tk_widget().winfo_toplevel(),
                self.pal, self)
        else:
            self._result_win.top.lift()

    def _evaluate_shielding(self) -> None:
        """28.12. (Nutzer): open the shielding evaluation window - a) how
        well the castle blocks the OUTSIDE world per 300 keV band, b) a
        short report on the Pb K-fluorescence leaking past the liner.
        Input: the shield/lid data of the sketch. The efficiency curve is
        NOT touched (the shield never enters it)."""
        geom = dict(self.view.geom)
        sh = geom.get("shield") or {}
        lid = geom.get("lid") or {}
        if not (float(sh.get("wall") or 0.0)
                or float(sh.get("floor") or 0.0)
                or float(lid.get("wall") or 0.0)):
            messagebox.showinfo(
                "Evaluate Shielding",
                "No shield data in the sketch yet.\n\nClick the shielding "
                "or lid part in the drawing, enter its data and confirm "
                "it first.", parent=self._popup_parent())
            return
        if self._shield_win is not None:
            try:
                self._shield_win.top.destroy()
            except tk.TclError:
                pass
            self._shield_win = None
        self._shield_win = ShieldingWindow(
            self.view.canvas.get_tk_widget().winfo_toplevel(),
            self.pal, geom)

    # ------------------------------------------------- named setup files
    # 27.12. (Nutzer): save/load the sketch setup as named files in the
    # "Setup Files" folder (the auto-save sim_geometry.json stays as the
    # WORKING setup; these are the user's named variants)

    def _save_setup(self) -> None:
        """Save the current sketch setup (all part data + confirmations)
        as a named file in 'Setup Files'."""
        import datetime as _dt
        os.makedirs(SETUP_DIR, exist_ok=True)
        data = dict(self.view.geom)
        data["_filled"] = dict(self.view.filled)
        data["_confirmed"] = dict(self.view.confirmed)
        data["type"] = "gamma-ninja-setup"
        data["saved"] = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
        # 29.12. (Nutzer): file-naming convention - the app builds
        # Setup_<name>_<YYYYMMDD_HHMMSS>.json; the dialog only asks for the
        # name part (matrix hint), the folder is fixed ("Setup Files") - so
        # the old "move into Setup Files" workaround (28.12.) is not needed.
        import efficiency_mc as emc
        _hint = str(self.view.geom.get("matrix", "?")).replace(" ", "_")
        path = filedialog.asksaveasfilename(
            parent=self.view.canvas.get_tk_widget().winfo_toplevel(),
            title="Save setup as file",
            defaultextension=".json", filetypes=[("JSON", "*.json")],
            initialfile="%s.json" % _hint,
            initialdir=SETUP_DIR)
        if not path:
            return
        _stem = os.path.splitext(os.path.basename(path))[0]
        if _stem.startswith("Setup_"):
            _stem = _stem[len("Setup_"):]
        fname = emc.convention_filename("Setup", _stem)
        path = os.path.join(SETUP_DIR, fname)
        try:
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            messagebox.showerror("Save setup", f"Could not write:\n{exc}", parent=self._popup_parent())
            return
        self._set_status(f"setup saved: {fname} (Setup Files)")

    def _load_setup(self) -> None:
        """Load a named setup file from 'Setup Files' into the sketch."""
        if not os.path.isdir(SETUP_DIR):
            messagebox.showinfo(
                "Load setup",
                "The 'Setup Files' folder does not exist yet - save a "
                "setup first.", parent=self._popup_parent())
            return
        path = filedialog.askopenfilename(
            parent=self.view.canvas.get_tk_widget().winfo_toplevel(),
            title="Load setup file",
            filetypes=[("JSON", "*.json")],
            initialdir=SETUP_DIR)
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError) as exc:
            messagebox.showerror("Load setup", f"Could not read:\n{exc}", parent=self._popup_parent())
            return
        if not (isinstance(data, dict) and "detector" in data
                and "marinelli" in data):
            messagebox.showerror(
                "Load setup",
                "This file has no geometry - it is not a setup file.\n"
                "(Setup files are created by 'Save setup...'.)", parent=self._popup_parent())
            return
        # merge into the defaults so missing keys get sensible values
        base = _default_geometry()
        for sec in ("detector", "marinelli", "shield", "lid"):
            if isinstance(data.get(sec), dict):
                base[sec].update(data[sec])
        if isinstance(data.get("matrix"), str):
            base["matrix"] = data["matrix"]
        if isinstance(data.get("matrix_rho"), (int, float)):
            base["matrix_rho"] = float(data["matrix_rho"])
        self.view.geom = base
        filled = data.get("_filled")
        self.view.filled = filled if isinstance(filled, dict) else {}
        conf = data.get("_confirmed")
        self.view.confirmed = conf if isinstance(conf, dict) else {}
        self.view.save_geom()          # the WORKING setup follows the load
        self.view.redraw()
        self._set_status(f"setup loaded: {os.path.basename(path)}")

    # 27.12.: _matrix_changed removed - the matrix dropdown in "Simulation
    # setup" is gone (the Sample dialog is the ONE edit point now).

    def _show_values(self, sec: str) -> dict:
        """Section values with materials in display notation (NaI, CsI...)."""
        d = dict(self.view.geom[sec])
        if "material" in d:
            d["material"] = MAT_DISPLAY.get(str(d["material"]),
                                            str(d["material"]))
        return d

    def _part_clicked(self, name: str,
                      screen_pos: Optional[Tuple[int, int]] = None) -> None:
        parent = self.view.canvas.get_tk_widget()
        g = self.view.geom
        # popup exactly at the clicked button (Nutzer 26.12.)
        self._dialog_pos = screen_pos
        # the buttons carry display names ("Lid"), the dialogs the section
        # keys ("lid") - normalize (bugfix 26.12.: button clicks did nothing)
        key = {"Lid": "lid", "Shield walls": "shield", "Shield": "shield",
               "Floor": "floor", "Marinelli": "marinelli",
               "Detector": "detector", "Sample": "sample"}.get(name, name)
        if key == "detector":
            # user note 26.12.: "CsI" not "csi", crystal radius + crystal
            # height (not column radius / PMT height)
            fields = [
                {"key": "material", "label": "Crystal material:",
                 "choices": ["NaI", "CsI"]},
                # 27.12. (Nutzer): DIAMETER queries (factor 2: the dialog
                # shows/accepts the diameter, stores the radius internally)
                {"key": "radius", "label": "Crystal diameter:", "unit": "mm",
                 "factor": 2.0},
                {"key": "crystal_height", "label": "Crystal height:",
                 "unit": "mm"},
                # 27.12. (Nutzer): the crystal sits in an aluminium tube
                # (wall thickness); inside: foam + insulating tape (not
                # modelled - air-like density)
                {"key": "casing_mm", "label": "Casing thickness (Al):",
                 "unit": "mm"},
            ]
            self._dialog("Detector (crystal)", fields, self._show_values("detector"),
                         lambda out, sec="detector": self._apply(sec, out))
        elif key == "marinelli":
            # user note 26.12.: H2 belongs to the Marinelli dialog; beaker
            # materials now also PLA / PETG / PP
            vals = self._show_values("marinelli")
            # 27.12. (Nutzer): the "Well diameter" field asks for the BORE
            # (inner) diameter - that is what the user measures (the hole
            # the crystal drops into = crystal Ø + ~1 mm, e.g. 39 mm); the
            # model stores the OUTER radius. Shown = 2 x (well_radius -
            # well_wall); on OK: well_radius = bore/2 + well_wall. The well
            # wall is now editable too ("walls everywhere 2.5 mm").
            vals["well_cavity_d"] = 2.0 * (
                float(vals.get("well_radius", 22.0))
                - float(vals.get("well_wall", 2.5)))
            fields = [
                {"key": "outer_radius", "label": "Outer diameter:",
                 "unit": "mm", "factor": 2.0},
                {"key": "height", "label": "Height H1:", "unit": "mm"},
                # 27.12. (Nutzer): H2 is the INSIDE distance (well bottom
                # -> beaker floor) - label it so users don't subtract walls
                {"key": "h2", "label": "H2 (inside: well bottom -> floor):",
                 "unit": "mm"},
                {"key": "wall", "label": "Wall thickness:", "unit": "mm"},
                {"key": "base", "label": "Base thickness:", "unit": "mm"},
                {"key": "well_cavity_d", "label": "Well diameter (bore):",
                 "unit": "mm"},
                {"key": "well_wall", "label": "Well wall thickness:",
                 "unit": "mm"},
                {"key": "material", "label": "Beaker material:",
                 "choices": BEAKER_MATERIALS},
            ]

            def _ok_mar(out, sec="marinelli"):
                # bore diameter -> stored OUTER radius (bore/2 + wall)
                cav = out.get("well_cavity_d")
                wall = out.get("well_wall",
                               self.view.geom[sec].get("well_wall", 2.5))
                out.pop("well_cavity_d", None)
                try:
                    self.view.geom[sec]["well_radius"] = float(cav) / 2.0 \
                        + float(wall)
                except (TypeError, ValueError):
                    pass   # keep the stored well_radius
                self._apply(sec, out)

            self._dialog("Marinelli beaker", fields, vals, _ok_mar,
                         hint=("H1 and the outer diameter are measured on "
                               "the OUTSIDE of the beaker. H2 is the INSIDE "
                               "distance from the well bottom to the "
                               "beaker floor (measure inside - no wall "
                               "subtraction). 'Well diameter' is the BORE "
                               "(inner hole) the crystal drops into: "
                               "crystal diameter + ~1 mm; the well wall is "
                               "added around it."))
        elif key == "shield":
            s = self._show_values("shield")
            fields = [
                {"key": "shape", "label": "Castle shape:",
                 "choices": ["cylinder", "box"]},
                {"key": "material", "label": "Shield material:",
                 "choices": SHIELD_MATERIALS},
                # 27.12. (Nutzer): Lead shot -> ask for the LeadBB diameter
                # (the sphere-packing model turns it into the effective
                # shield density)
                {"key": "bb_mm", "label": "LeadBB diameter:", "unit": "mm",
                 "show_if": {"key": "material", "value": "Lead shot"}},
                {"key": "wall", "label": "Wall thickness:", "unit": "mm"},
                {"key": "gap", "label": "Gap to beaker:", "unit": "mm"},
                {"key": "copper", "label": "Copper liner?", "bool": True},
                {"key": "copper_mm", "label": "Copper thickness:", "unit": "mm"},
            ]
            self._dialog("Shield walls (sides + top)", fields, s,
                         lambda out, sec="shield": self._apply(sec, out),
                         hint=("Wall thickness counts in ALL directions "
                               "(floor, side, top). 'Gap to beaker' = air/"
                               "spacing between beaker and shield wall; the "
                               "copper layer (if enabled) is the innermost "
                               "layer directly before the beaker. Lead "
                               "shot: the effective density follows the "
                               "LeadBB diameter (sphere-packing model: "
                               "60-78% of solid lead)."))
        elif key == "floor":
            # 27.12. (Nutzer): the floor is a SOLID plate - shape (defined
            # by the WALLS), central hole and skirt queries REMOVED ("the
            # floor has no hole"); the gap to the beaker's bottom face is
            # a query now.
            s = self._show_values("shield")
            # 27.12. (Nutzer): the floor has its OWN material now - fully
            # independent of the walls (shown/edited via floor_material;
            # walls and floor can now be different materials)
            s["floor_material"] = MAT_DISPLAY.get(
                str(s.get("floor_material", s.get("material", "pb"))),
                "Lead")
            fields = [
                {"key": "floor_material", "label": "Floor material:",
                 "choices": SHIELD_MATERIALS},
                {"key": "floor_bb_mm", "label": "LeadBB diameter:",
                 "unit": "mm",
                 "show_if": {"key": "floor_material", "value": "Lead shot"}},
                {"key": "floor", "label": "Floor thickness:", "unit": "mm"},
                {"key": "floor_gap", "label": "Gap to beaker bottom:",
                 "unit": "mm"},
                {"key": "floor_copper", "label": "Copper liner?",
                 "bool": True},
                {"key": "floor_copper_mm", "label": "Copper thickness:",
                 "unit": "mm"},
            ]
            self._dialog("Shield floor", fields, s,
                         lambda out, sec="shield": self._apply(sec, out),
                         hint=("Floor of the shield castle - a solid plate. "
                               "'Gap to beaker bottom' lifts the floor "
                               "below the beaker; the copper liner sits on "
                               "the floor's top face."))
        elif key == "lid":
            # 27.12. (Nutzer): shape + inner height (skirt) REMOVED - the
            # lid's shape follows the castle (the WALLS define it); the gap
            # to the beaker's top face is a query now.
            l = self._show_values("lid")
            fields = [
                {"key": "material", "label": "Lid material:",
                 "choices": SHIELD_MATERIALS},
                # 27.12. (Nutzer): Lead shot -> LeadBB diameter (packing
                # model -> effective density)
                {"key": "bb_mm", "label": "LeadBB diameter:", "unit": "mm",
                 "show_if": {"key": "material", "value": "Lead shot"}},
                {"key": "inner_radius", "label": "Hole diameter:",
                 "unit": "mm", "factor": 2.0},
                {"key": "wall", "label": "Lid thickness:", "unit": "mm"},
                {"key": "gap_top", "label": "Gap to beaker top:",
                 "unit": "mm"},
                {"key": "copper", "label": "Copper liner?", "bool": True},
                {"key": "copper_mm", "label": "Copper thickness:",
                 "unit": "mm"},
            ]
            self._dialog("Lid", fields, l,
                         lambda out, sec="lid": self._apply(sec, out),
                         hint=("The lid is the castle's top plate. 'Gap to "
                               "beaker top' = distance from the lid "
                               "underside to the beaker's top face."))
        elif key == "sample":
            # the Sample button edits the matrix AND its density: density is
            # the dominant attenuation parameter (user 26.12.), and biological
            # / wet samples often need an edited value -> editable override.
            mname = g.get("matrix", "Soil (dry)")
            rho_def = MATRIX_PRESETS.get(mname, {}).get("rho", 1.0)
            rho_val = g.get("matrix_rho", rho_def)

            def _ok_sample(out, _v=self.view):
                nm = str(out.get("matrix", mname))
                _v.geom["matrix"] = nm
                try:
                    rho = float(str(out.get("rho", "")).replace(",", "."))
                except (TypeError, ValueError):
                    rho = MATRIX_PRESETS.get(nm, {}).get("rho", 1.0)
                _v.geom["matrix_rho"] = rho
                _v.filled["Sample"] = True
                _v.save_geom()
                _v.redraw()
                # 27.12.: the matrix dropdown in "Simulation setup" is gone
                # - the Sample dialog is the ONE place for matrix + density
                self._set_status(f"sample updated - saved "
                                 f"(matrix {nm}, rho {rho} g/cm3)")
            self._dialog("Sample (matrix + density)",
                         [{"key": "matrix", "label": "Sample matrix:",
                           "choices": list(MATRIX_PRESETS.keys())},
                          {"key": "rho", "label": "Density (g/cm3):"}],
                         {"matrix": mname, "rho": rho_val},
                         _ok_sample)
        else:
            return

    def _dialog(self, title, fields, values, on_ok,
                hint: Optional[str] = None) -> None:
        # 27.12. (Nutzer): track the open dialog so a canvas click can
        # close it (Cancel) automatically.
        self._open_dialog = PartDialog(
            self.view.canvas.get_tk_widget().winfo_toplevel(),
            title, fields, values, on_ok,
            pos=getattr(self, "_dialog_pos", None), hint=hint)

    def _close_open_dialog(self) -> None:
        dlg = getattr(self, "_open_dialog", None)
        if dlg is not None:
            try:
                if dlg.top.winfo_exists():
                    dlg.top.destroy()      # = Cancel
            except Exception:
                pass
            self._open_dialog = None

    def _apply(self, section: str, out: dict) -> None:
        for key, val in out.items():
            if key == "floor_material" and isinstance(val, str):
                # 27.12. (Nutzer): the floor's OWN material (independent of
                # the walls) - stored as internal key like "material"
                self.view.geom[section]["floor_material"] = MAT_KEYS.get(
                    val, val)
            elif key == "material" and isinstance(val, str):
                # dialogs show "NaI"/"CsI"/"PLA"...; store the internal key
                self.view.geom[section]["material"] = MAT_KEYS.get(val, val)
            elif key == "shape" and isinstance(val, str):
                self.view.geom[section]["shape"] = val
            elif key == "copper":
                self.view.geom[section]["copper"] = bool(val)
            else:
                try:
                    self.view.geom[section][key] = float(val)
                except (TypeError, ValueError):
                    pass
        # 26.12. (Nutzer): Daten sind jetzt gepflegt -> Button wird gruen
        # und bleibt ueber die Sitzung hinaus erhalten (sim_geometry.json).
        self.view.filled[section] = True
        self.view.save_geom()
        self.view.redraw()
        # 27.12. (Nutzer): SANITY CHECK - parts whose dimensions cannot
        # fit together are reported immediately. The values are still
        # saved (so you can fix the OTHER part next), but the simulation
        # refuses to start until the geometry is consistent.
        _issues = geom_sanity_issues(self.view.geom)
        if _issues:
            messagebox.showerror(
                "Geometry check",
                "These dimensions do not fit together:\n\n"
                + "\n".join("  - " + i for i in _issues)
                + "\n\nThe values are saved, but the simulation will "
                  "not start until the geometry is consistent.", parent=self._popup_parent())
            self._set_status("saved - BUT the geometry check failed "
                             "(see popup)")
            return
        # 27.12. (Nutzer): Lead shot -> report the sphere-packing result
        msg = f"{section} updated - saved"
        try:
            import efficiency_mc as emc
            gsec = self.view.geom[section]
            if "floor_material" in out:
                mat = str(gsec.get("floor_material", ""))
                bb_key = "floor_bb_mm"
            else:
                mat = str(gsec.get("material", ""))
                bb_key = "bb_mm"
            if mat == "pbshot":
                d = float(gsec.get(bb_key, 3.0))
                msg = (f"{section} updated - lead shot {d:g} mm: "
                       f"packing {emc.leadshot_packing(d) * 100:.0f}% of "
                       f"solid lead, rho_eff "
                       f"{emc.leadshot_density(d):.2f} g/cm3")
        except Exception:
            pass
        self._set_status(msg)

    def _simulate(self) -> None:
        """Stage 2: run the MC core in a background thread and show the
        curve in the result window. 28.12. (Nutzer): the curve is kept in
        memory ONLY - writing it to disk is manual ("Save simulation as
        file" in the curve window); before, every run dumped a
        sim_curve_<matrix>_<stamp>.json without asking."""
        import threading
        import datetime as _dt
        import efficiency_mc as emc
        # 27.12. (Nutzer): the simulation starts ONLY when every part is
        # confirmed (green check) - the hint below the sketch says so too.
        _parts = ["Lid", "Marinelli", "Sample", "Detector", "Shield walls",
                  "Floor"]
        _missing = [p for p in _parts if not self.view.confirmed.get(p)]
        if _missing:
            messagebox.showinfo(
                "Efficiency SIM",
                "The simulation starts only when ALL inputs are confirmed "
                "(green check in the checkbox next to each part button).\n\n"
                "Not confirmed yet: " + ", ".join(_missing), parent=self._popup_parent())
            return
        # 27.12. (Nutzer): sanity gate - inconsistent geometry does not
        # start (same checks as in the dialogs)
        _issues = geom_sanity_issues(self.view.geom)
        if _issues:
            messagebox.showinfo(
                "Efficiency SIM",
                "The geometry is not consistent - fix it before "
                "simulating:\n\n"
                + "\n".join("  - " + i for i in _issues), parent=self._popup_parent())
            return
        self.refresh_references()
        # 29.12. (Nutzer): "Use reference point" now REALLY anchors the
        # curve. The reference is validated on the MAIN thread (so problems
        # surface as a messagebox), and the numbers the worker needs are
        # prepared here - the worker itself stays free of Tk calls.
        anchor_prep = None
        if self.mode_var.get() == "anchor":
            ref_name = self.ref_var.get()
            if not ref_name:
                messagebox.showwarning(
                    "Efficiency SIM",
                    "No reference point selected.\n\nPick a saved reference set "
                    "from the dropdown (left section: Save), or choose "
                    "'Without calibration point'.", parent=self._popup_parent())
                return
            ref = _load_reference_data(ref_name)
            if not ref:
                messagebox.showerror(
                    "Efficiency SIM",
                    f"Reference '{ref_name}' could not be read from "
                    f"the 'Reference Points' folder.", parent=self._popup_parent())
                return
            try:
                conc = float(ref.get("conc_bq_kg", 0) or 0)
                mass = float(ref.get("mass_kg", 0) or 0)
                counts = float(ref.get("roi_counts", 0) or 0)
                t = float(ref.get("duration_s", 0) or 0)
                e_ref = float(ref.get("line_keV", 0) or 0)
            except (TypeError, ValueError):
                conc = mass = counts = t = e_ref = 0.0
            nuc = str(ref.get("nuclide", "") or "").strip()
            if conc <= 0 or mass <= 0 or counts <= 0 or t <= 0:
                messagebox.showerror(
                    "Efficiency SIM",
                    "The reference set lacks complete data (concentration, "
                    "mass, ROI counts, measuring time). Re-save it.", parent=self._popup_parent())
                return
            if not nuc or e_ref <= 0:
                messagebox.showerror(
                    "Efficiency SIM",
                    f"Reference '{ref_name}' has no nuclide / line info - "
                    "needed to anchor.\n\nRe-save the reference (it stores "
                    "the selected nuclide + its line), or add 'nuclide' and "
                    "'line_keV' to its JSON.", parent=self._popup_parent())
                return
            branching = _branching_for(nuc, e_ref)
            if branching <= 0:
                messagebox.showerror(
                    "Efficiency SIM",
                    f"No gamma line for '{nuc}' near {e_ref:g} keV in the "
                    "nuclide table - cannot anchor to this reference.", parent=self._popup_parent())
                return
            anchor_prep = {"reference": ref_name, "nuclide": nuc,
                           "line_keV": e_ref, "branching": branching,
                           "A_bq": conc * mass, "R_cps": counts / t}
        # 27.12. (Nutzer): NO nuclide query on the SIM side - the curve is
        # nuclide-independent (geometry + matrix only); nuclides read their
        # lines off it in the LEFT analysis section.
        rho = self.view.geom.get("matrix_rho")
        if rho is None:
            rho = MATRIX_PRESETS.get(self.view.geom.get("matrix"),
                                     {}).get("rho", 1.0)
        geom = dict(self.view.geom)
        widget = self.view.canvas.get_tk_widget()

        import time as _time
        t0 = _time.time()
        # 28.12. (Nutzer): the number of grid points comes from the
        # "Curve resolution" dropdown in the simulation setup (32/64/128/
        # 256); an unexpected value falls back to 64.
        try:
            n_grid = int(self._sim_grid_var.get())
            if n_grid not in (32, 64, 128, 256):
                n_grid = 64
        except (TypeError, ValueError):
            n_grid = 64
        self._set_status(f"simulating curve (30-3000 keV, {n_grid} points, "
                         f"{self._sim_n} photons/point)...")
        self._open_result()

        # Tk is NOT thread-safe: the worker only computes + writes; the
        # MAIN thread polls a done-flag and updates the GUI there.
        self._sim_done = False
        self._sim_result = None
        self._sim_file = None
        # 27.12. (Nutzer): loading bar - the worker writes plain counters,
        # the main thread's poll() shows them (NO Tk calls in the worker!).
        # 28.12. (Nutzer): the bar itself lives in the curve window
        # (ResultWindow), opened just above - not under the sketch.
        self._sim_progress = 0
        self._sim_total = n_grid      # 28.12.: from the resolution dropdown
        if self._result_win is not None:
            self._result_win.show_progress(n_grid)

        def work() -> None:
            # curve = geometry + matrix ONLY (nuclide-independent, 30-3000
            # keV); the selected nuclide only reads its lines off the curve
            crystal = ("nai" if geom.get("detector", {}).get("material")
                       == "nai" else "csi")

            def _prog(done: int, total: int) -> None:
                self._sim_progress = done
                self._sim_total = total

            curve = emc.run_curve(geom, float(rho), crystal_mat=crystal,
                                  n_photons=self._sim_n, seed=7,
                                  n_grid=n_grid, progress=_prog)
            # 29.12. (Nutzer): ANCHOR the curve to the reference point -
            # every eps is scaled by factor = eps_true / eps_sim at the
            # reference line, so the reference's KNOWN activity is
            # reproduced exactly. One point => assumes the MC bias is
            # roughly constant over energy; exact for the reference nuclide.
            anchor = None
            if anchor_prep is not None:
                e_ref = anchor_prep["line_keV"]
                eps_em = emc.interpolate_curve(curve, e_ref)
                if eps_em > 0:
                    eps_true = anchor_prep["R_cps"] / anchor_prep["A_bq"]
                    factor = eps_true / (eps_em * anchor_prep["branching"])
                    for p in curve:
                        if isinstance(p, dict):
                            p["eps_per_emitted"] = float(
                                p.get("eps_per_emitted", 0)) * factor
                    anchor = {"reference": anchor_prep["reference"],
                              "nuclide": anchor_prep["nuclide"],
                              "line_keV": e_ref,
                              "branching": anchor_prep["branching"],
                              "factor": factor,
                              "eps_per_emitted_at_ref": eps_em * factor,
                              "eps_at_ref_per_decay": eps_true}
            data = {"type": "gamma-ninja-efficiency-curve",
                    "label": ("%s | Marinelli H1 %g / Ø %g | %s" % (
                        geom.get("matrix", "?"),
                        geom.get("marinelli", {}).get("height", 0),
                        2 * geom.get("marinelli", {}).get("outer_radius", 0),
                        crystal)),
                    "matrix": geom.get("matrix"),
                    "n_grid": n_grid,
                    "created": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
                    "curve": curve}
            if anchor is not None:
                data["anchor"] = anchor
            # 28.12. (Nutzer): NO auto-save any more - the simulated curve
            # lives in memory only; it reaches disk EXCLUSIVELY through
            # "Save simulation as file" (curve window, confirmed name).
            self._sim_result = data
            self._sim_file = None
            self._sim_done = True

        def poll() -> None:
            if not self._sim_done:
                # 27.12. (Nutzer): loading bar + elapsed time - the user
                # asked to SEE that something happens ("sonst fragt sich
                # der Nutzer, was hier los ist....")
                done = self._sim_progress
                tot = self._sim_total or 64
                # 28.12. (Nutzer): bar AND progress text are in the curve
                # window now; if the user closed it mid-run the calls
                # fail quietly. The panel status keeps the start/finish
                # messages only.
                _txt = (f"simulating... {done}/{tot} points "
                        f"({_time.time() - t0:.0f} s)")
                if self._result_win is not None:
                    self._result_win.set_progress(done, tot)
                    self._result_win.set_status_text(_txt)
                widget.after(150, poll)
                return
            if self._result_win is not None:
                self._result_win.hide_progress()
            data = self._sim_result
            path = self._sim_file
            if self._result_win is not None:
                self._result_win.add_curve_data(data)
                # 28.12. (Nutzer): the run is NOT saved automatically -
                # the info text says so and names the manual save.
                # 29.12.: when anchored, name the reference + factor.
                _anch = data.get("anchor") if isinstance(data, dict) else None
                _anch_txt = ""
                if isinstance(_anch, dict):
                    _anch_txt = (" - ANCHORED to '%s' (%s %g keV, factor "
                                 "%.3f)" % (
                                     _anch.get("reference", ""),
                                     _anch.get("nuclide", ""),
                                     float(_anch.get("line_keV", 0) or 0),
                                     float(_anch.get("factor", 0) or 0)))
                self._result_win.set_info(
                    f"curve ready (30-3000 keV, "
                    f"{len(data['curve'])} points){_anch_txt} - NOT saved "
                    f"yet; 'Save simulation as file' keeps it"
                    + (f": {os.path.basename(path)}" if path else ""))
            self._set_status("simulation done - not saved "
                             "(use 'Save simulation as file')"
                             + (f" -> {os.path.basename(path)}"
                                if path else ""))
        widget.after(150, poll)
        threading.Thread(target=work, daemon=True).start()

    def _popup_parent(self):
        """29.12.2026 (Nutzer-Bug, Windows): Popups (messagebox) haengen am
        Fenster, in dem dieses Panel sitzt (Activity-Calculator). Ohne
        parent haengten sie an der Haupt-GUI (StartGUI) und holten diese
        in den Vordergrund - das aktive Fenster rutschte dahinter weg."""
        try:
            return self.view.canvas.get_tk_widget().winfo_toplevel()
        except Exception:
            return None

    def _set_status(self, text: str) -> None:
        self.status.configure(text=text)