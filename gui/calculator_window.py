#!/usr/bin/env python3
"""
calculator_window.py - activity calculator window (V0.25).

Opened from the menu (File > Activity calculator). It converts a measured
ROI peak into an activity concentration (Bq/kg) with a single calibration
factor from one reference measurement:

    Reference:  A(REF) = C(LAB) * m(REF)            [Bq/kg * kg = Bq]
                R(REF) = N(REF) / t(REF)            [counts / s = CPS]
                CF     = A(REF) / R(REF)            [Bq per CPS]
    Sample:     R(Prob)= N(Prob) / t(Prob)
                A(Prob)= CF * R(Prob)               [Bq]
                C(Prob)= A(Prob) / m(Prob)          [Bq/kg]
                dC     = C(Prob) * err%/100,  range = C +/- dC

The math mirrors Cs137_Quantifizierung.xlsx (Cs137Quantifizierung folder).
The ROI counts are net counts (background already subtracted) - the same
kind of counts the main analysis reports for a peak.

The reference values are saved and reloaded automatically (calculator.json
next to this file). Since V0.26 the reference section also offers named
reference sets: Save / Load / Delete with a file name, one JSON file per
set in the top-level folder 'Reference Points'; editing means load,
change the values and Save again. Every saved sample measurement stays in
the history of the plot: one point per measurement with date, sample name
and nuclide, error bar = +/- dC. A horizontal scroll bar pans through the
history; a click on a point loads its values back into the form; Delete
removes the selected point.

IMPORTANT (also shown as a banner in the window): the sample geometry must
be exactly the same as for the reference measurement (same container, same
position, same detector setup), otherwise CF - and every result - is void.
"""

from __future__ import annotations

import datetime
import json
import os
import sys
import re
import textwrap
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
from typing import Callable, Dict, List, Optional, Tuple

import matplotlib
# V0.29 Bugfix: KEIN matplotlib.use("TkAgg") hier! Die Engine setzt beim
# Start matplotlib.use("Agg") und rendert die PDF-Seiten mit plt.subplots()
# in einem Worker-Thread. Wuerde dieser Modul das globale Backend auf
# TkAgg umstellen, erzeugte plt.subplots() im Thread eine Tk-Figur aus
# einem Nicht-Hauptthread -> Tk-Absturz / Black Screen beim PDF-Lauf,
# solange dieser Kalkulator jemals geoeffnet wurde. FigureCanvasTkAgg
# braucht keinen Backend-Wechsel - die Klasse wird direkt importiert und
# bettet sich selbst ins Tk-Widget ein; das Agg-Backend der Engine bleibt
# unangetastet.
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

HERE = os.path.dirname(os.path.abspath(__file__))

if HERE not in sys.path:
    sys.path.insert(0, HERE)
# 25.12.2026 (Nutzer-Wunsch): derselbe runde Button wie in der Haupt-
# GUI (gn_button.py) - keine alten viereckigen ttk-Buttons mehr.
# 26.12.2026 (Nutzer-Bug): gn_set_theme_background - Button-Hintergrund
# folgt der Fenster-Palette (kein viereckiger Canvas-Rand mehr).
from gn_button import GNButton, gn_set_theme_background  # noqa: E402
# 26.12.2026 (SIM-Modul Stufe 1): rechte Fenstersektion mit dem
# Detektor/Abschirmungs-Querschnitt und den Sim-Steuerungen.
from geometry_view import EfficiencySimPanel, ResultWindow  # noqa: E402
DATA_PATH = os.path.join(HERE, "calculator.json")
# Named reference sets (V0.26): one JSON file per reference, saved/loaded/
# edited/deleted from the reference section with the user's file name.
# 29.12. (Nutzer): moved OUT of gui/ into the visible top-level folder
# "Reference Points" (next to Setup Files / Synthetic Calibration / ...),
# so the user can actually SEE and manage the reference JSONs.
REFS_DIR = os.path.join(os.path.dirname(HERE), "Reference Points")
# Default folder for "Save to PDF" (V0.33) - the same OUTPUT the engine uses.
OUTPUT_DIR = os.path.join(os.path.dirname(HERE), "OUTPUT")
# 27.12. (Nutzer): simulated efficiency curves live in their own folder
# "Synthetic Calibration" - the curve loader + history use it, NOT OUTPUT.
SYNTH_DIR = os.path.join(os.path.dirname(HERE), "Synthetic Calibration")
# 28.12. (Nutzer): the activity results saved with "Save" live here
ACTIVITY_DIR = os.path.join(os.path.dirname(HERE), "Activity Results")

# Fallback nuclide list - only used when the app cannot hand over its own
# nuclide table (e.g. when this module is tested on its own).
DEFAULT_NUCLIDES = [
    ("cs137", "Cs137"), ("cs134", "Cs134"), ("co60", "Co60"), ("k40", "K40"),
    ("na22", "Na22"), ("mn54", "Mn54"), ("zn65", "Zn65"), ("sr90", "Sr90"),
    ("eu152", "Eu152"), ("eu154", "Eu154"), ("am241", "Am241"),
    ("pb214", "Pb214"), ("bi214", "Bi214"), ("tl208", "Tl208"),
    ("ac228", "Ac228"), ("ra226", "Ra226"),
]

# How many points fit into the visible plot window before the horizontal
# scroll bar starts to pan. V0.30 (Nutzer-Wunsch): maximal 5 Punkte auf
# einmal - alle weiteren erreichen den Nutzer per Scrollbar.
POINTS_VISIBLE = 5

# V0.33 (Nutzer-Wunsch): Shift+Click markiert Punkte fuer den PDF-Export;
# markierte Punkte zeichnen sich in dieser eigenen Farbe.
MARK_COLOR = "#ff7f2a"

# V0.33: PDF-Farbwelta pro Anzeigemodus. Die App-Regel gilt auch hier:
# light = helle PDF-Ausgabe, dark/matrix spiegeln den Fenster-Look.
PDF_MODE_STYLES: Dict[str, Dict[str, str]] = {
    "light":  {"bg": "#ffffff", "fg": "#111111", "grid": "#c8c8c8",
               "marker": "#c43e00", "note_fc": "#f5f5f5",
               "note_ec": "#555555", "edge": "#888888"},
    "dark":   {"bg": "#101010", "fg": "#f2f2f2", "grid": "#4a4a4a",
               "marker": "#ff7f2a", "note_fc": "#1e1e1e",
               "note_ec": "#6f6f6f", "edge": "#888888"},
    "matrix": {"bg": "#000000", "fg": "#00ff66", "grid": "#005522",
               "marker": "#ff5544", "note_fc": "#001a00",
               "note_ec": "#00aa44", "edge": "#00aa44"},
}


def _num(text: str) -> Optional[float]:
    """Parses a number where ',' may be the decimal separator."""
    t = str(text).strip().replace(",", ".")
    if not t:
        return None
    try:
        return float(t)
    except ValueError:
        return None


class HScrollBar:
    """A horizontal scrollbar drawn on a tk.Canvas (V0.35).

    Reason: on the user's macOS Tk, both tk.Scrollbar (native Aqua scroller,
    white-on-white) and ttk.Scrollbar under the app's clam theme repeatedly
    rendered in system colours instead of the configured ones - the bar was
    invisible three times. A canvas-drawn bar has colours that are 100 % ours.

    API on purpose compatible with the parts of tk.Scrollbar the calculator
    uses: set(lo, hi), get() -> (lo, hi) and command(origin, fraction), where
    fraction is the thumb's position on the track (0..1). When the selected
    window spans the whole track (nothing to scroll), the bar shows only the
    trough - no thumb.
    """

    def __init__(self, master, command=None, height: int = 16,
                 trough: str = "#101010", border: str = "#4a4a4a",
                 slider: str = "#9a9a9a", slider_active: str = "#d8d8d8") -> None:
        self.command = command
        self.trough = trough
        self.border = border
        self.slider = slider
        self.slider_active = slider_active
        self.height = int(height)
        self.lo = 0.0
        self.hi = 1.0
        self._drag = False
        self.canvas = tk.Canvas(master, height=self.height,
                                highlightthickness=0, borderwidth=0,
                                bg=trough)
        self.canvas.bind("<Configure>", lambda _e: self._redraw())
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<B1-Motion>", self._on_drag)
        self.canvas.bind("<ButtonRelease-1>", self._on_release)

    # --- Scrollbar-like API ------------------------------------------------
    def set(self, lo: float, hi: float) -> None:
        self.lo = max(0.0, min(1.0, float(lo)))
        self.hi = max(0.0, min(1.0, float(hi)))
        if self.hi < self.lo:
            self.hi = self.lo
        self._redraw()

    def get(self) -> Tuple[float, float]:
        return (self.lo, self.hi)

    # --- drawing -----------------------------------------------------------
    def _full_window(self) -> bool:
        return (self.hi - self.lo) >= 0.999

    def _redraw(self) -> None:
        c = self.canvas
        c.delete("all")
        w = int(c.winfo_width())
        if w < 10:
            return
        # subtle border around the trough
        c.create_rectangle(0, 0, w, self.height - 1, outline=self.border,
                           width=1)
        if self._full_window():
            return                      # nothing to scroll -> no thumb
        span = self.hi - self.lo
        tw = max(28, int(w * span))
        x0 = int((w - tw) * self.lo)
        color = self.slider_active if self._drag else self.slider
        c.create_rectangle(x0, 2, x0 + tw, self.height - 3,
                           fill=color, outline="")

    # --- interaction -------------------------------------------------------
    def _frac_from_event(self, event) -> float:
        w = max(1, int(self.canvas.winfo_width()))
        span = self.hi - self.lo
        pos = (event.x / w) - span / 2.0      # thumb centres on the click
        return max(0.0, min(1.0, pos))

    def _on_click(self, event) -> None:
        self._drag = True
        if self.command and not self._full_window():
            self.command("moveto", self._frac_from_event(event))
        else:
            self._redraw()

    def _on_drag(self, event) -> None:
        if self.command and not self._full_window():
            self.command("dragto", self._frac_from_event(event))

    def _on_release(self, _event) -> None:
        self._drag = False
        self._redraw()


class VScrollBar:
    """A vertical scrollbar drawn on a tk.Canvas (28.12.).

    Same reason as HScrollBar: on the user's macOS Tk the native and ttk
    scrollbars repeatedly rendered in system colours instead of the
    configured ones - a canvas-drawn bar has colours that are 100 % ours.
    API compatible with the parts of tk.Scrollbar the calculator uses:
    set(lo, hi), get() -> (lo, hi) and command(origin, fraction), where
    fraction is the thumb's position on the track (0..1, top = 0). When
    nothing can be scrolled, only the trough is drawn - no thumb.
    """

    def __init__(self, master, command=None, width: int = 14,
                 trough: str = "#101010", border: str = "#4a4a4a",
                 slider: str = "#9a9a9a",
                 slider_active: str = "#d8d8d8") -> None:
        self.command = command
        self.trough = trough
        self.border = border
        self.slider = slider
        self.slider_active = slider_active
        self.width = int(width)
        self.lo = 0.0
        self.hi = 1.0
        self._drag = False
        self.canvas = tk.Canvas(master, width=self.width,
                                highlightthickness=0, borderwidth=0,
                                bg=trough)
        self.canvas.bind("<Configure>", lambda _e: self._redraw())
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<B1-Motion>", self._on_drag)
        self.canvas.bind("<ButtonRelease-1>", self._on_release)

    # --- Scrollbar-like API ------------------------------------------------
    def set(self, lo: float, hi: float) -> None:
        self.lo = max(0.0, min(1.0, float(lo)))
        self.hi = max(0.0, min(1.0, float(hi)))
        if self.hi < self.lo:
            self.hi = self.lo
        self._redraw()

    def get(self) -> Tuple[float, float]:
        return (self.lo, self.hi)

    # --- drawing -----------------------------------------------------------
    def _full_window(self) -> bool:
        return (self.hi - self.lo) >= 0.999

    def _redraw(self) -> None:
        c = self.canvas
        c.delete("all")
        h = int(c.winfo_height())
        if h < 10:
            return
        # subtle border around the trough
        c.create_rectangle(0, 0, self.width - 1, h, outline=self.border,
                           width=1)
        if self._full_window():
            return                      # nothing to scroll -> no thumb
        span = self.hi - self.lo
        th = max(28, int(h * span))
        y0 = int((h - th) * self.lo)
        color = self.slider_active if self._drag else self.slider
        c.create_rectangle(2, y0, self.width - 3, y0 + th,
                           fill=color, outline="")

    # --- interaction -------------------------------------------------------
    def _frac_from_event(self, event) -> float:
        h = max(1, int(self.canvas.winfo_height()))
        span = self.hi - self.lo
        pos = (event.y / h) - span / 2.0      # thumb centres on the click
        return max(0.0, min(1.0, pos))

    def _on_click(self, event) -> None:
        self._drag = True
        if self.command and not self._full_window():
            self.command("moveto", self._frac_from_event(event))
        else:
            self._redraw()

    def _on_drag(self, event) -> None:
        if self.command and not self._full_window():
            self.command("dragto", self._frac_from_event(event))

    def _on_release(self, _event) -> None:
        self._drag = False
        self._redraw()


class ActivityCalculatorWindow:
    """The Bq/kg activity calculator as its own (dark) window."""

    def __init__(self, parent: tk.Misc,
                 palette: Optional[Dict[str, str]] = None,
                 nuclides: Optional[List[Tuple[str, str]]] = None,
                 on_close: Optional[Callable[[], None]] = None,
                 get_mode: Optional[Callable[[], str]] = None) -> None:
        self.parent = parent
        self.pal = dict(palette or {})
        # 26.12.2026 (Nutzer-Bug): die Buttons dieses Fensters bekommen die
        # Panel-Farbe als Hintergrund (Theme-Hook aus gn_button.py) - der
        # Tk-Canvas-Standard (weiss auf Windows / dunkelgrau auf macOS)
        # war der viereckige Rand um die runden Buttons.
        _panel = self.pal.get("panel")
        if _panel:
            gn_set_theme_background(_panel)
        self.on_close = on_close
        self._nuclides_input = list(nuclides) if nuclides else None
        self.selected: Optional[int] = None   # index into history
        self.sim_panel = None                 # set in __init__ after _build_plot
        self._saving = False                  # guard against save loops
        # V0.33: indices of the points marked (Shift+Click) for the PDF.
        # V0.26 (Nutzer-Bug): eine LISTE, nicht ein Set - die Reihenfolge der
        # Markierungen ist die Reihenfolge im PDF (Punkt 1, 2, ... in der
        # Auswahl-Reihenfolge, nicht nach Mess-Nummer).
        # get_mode() names the current window look (light/dark/matrix) and
        # decides the PDF's colour scheme at save time.
        self.marked: List[int] = []
        self.get_mode = get_mode or (lambda: "light")

        self.top = tk.Toplevel(parent)
        self.top.title("Activity calculator - Bq/kg  +  Efficiency SIM")
        try:
            self.top.configure(background=self.pal.get("panel", "#1e1e1e"))
        except tk.TclError:
            pass

        # 26.12.2026 (SIM-Modul Stufe 1): das Fenster ist zweigeteilt -
        # links der klassische Calculator (unveraendert), rechts das neue
        # Detektor/Abschirmungs-Modul. Der rechte Pane ist so breit wie der
        # linke Inhalt, dadurch wird das Fenster automatisch ~2x breit.
        # 28.12. (Nutzer): BOTH columns are SCROLLABLE now - when the
        # window or the screen is small, all content stays reachable via
        # the mouse wheel (over that column) or its vertical bar.
        # 28.12. (Nutzer-Korrektur): the LEFT bar sits at the OUTER LEFT
        # edge of the window, the RIGHT bar in the MIDDLE (between the
        # columns); both columns split the remaining width EQUALLY. The
        # inner frames keep ALL content, so every build method below is
        # unchanged. (Canvas-drawn bars for the same reason as the
        # horizontal plot scrollbar: the macOS-Tk native bars are
        # invisible.)
        def _make_col():
            bar = VScrollBar(
                self.top,
                trough=self.pal.get("bg", "#101010"),
                border=self.pal.get("border", "#4a4a4a"),
                slider="#9a9a9a", slider_active="#d8d8d8")
            canvas = tk.Canvas(self.top,
                               bg=self.pal.get("panel", "#1e1e1e"),
                               highlightthickness=0, borderwidth=0)
            frame = ttk.Frame(canvas)
            win_id = canvas.create_window((0, 0), window=frame, anchor="nw")
            bar.canvas.pack(side="left", fill="y", padx=(2, 0), pady=2)
            canvas.pack(side="left", fill="both", expand=True)
            # back-references so the generic handlers know the trio
            bar._gn_canvas = canvas
            canvas._gn_bar = bar
            canvas._gn_win_id = win_id
            frame.bind("<Configure>",
                       lambda _e, c=canvas, f=frame:
                       self._on_col_frame_configure(c, f))
            canvas.bind("<Configure>",
                        lambda _e, c=canvas, f=frame:
                        self._on_col_canvas_configure(c, f, _e))
            bar.command = lambda origin, frac, c=canvas: \
                self._on_col_bar(c, origin, frac)
            return bar, canvas, frame, win_id

        (self._left_bar, self.left_canvas, self.left,
         self._left_win_id) = _make_col()
        (self._right_bar, self.right_canvas, self.right,
         self._right_win_id) = _make_col()

        # --- persistent data ------------------------------------------------
        data = self._load_data()
        ref = data.get("reference") or {}
        self.history: List[dict] = [e for e in (data.get("history") or [])
                                    if isinstance(e, dict)]
        self.last_ref_name = str(data.get("last_ref_name") or "")

        # --- top: hint banner + nuclide dropdown ----------------------------
        self._build_header()
        # --- section 1: reference ------------------------------------------
        self._build_reference(ref)
        # --- section 2: sample ---------------------------------------------
        self._build_sample()
        # --- results + buttons ----------------------------------------------
        self._build_result()
        # --- section 3: optional SIM efficiency curve (left) -----------------
        # --- plot + horizontal scroll bar -----------------------------------
        self._build_plot()
        # --- right section: efficiency SIM module (stage 1) ------------------
        self.sim_panel = EfficiencySimPanel(
            self.right, self.pal,
            nuclides=self._nuclides(),
            list_references=self._ref_names,
            get_mode=self.get_mode)
        # 27.12. (Nutzer): the curve window gets a dashed vertical marker
        # at the nuclide selected at the TOP LEFT of this window (standard
        # app annotation: dashed line + horizontal label at the top).
        self.sim_panel.nuclide_mark_provider = self._nuclide_mark

        # 28.12. (Nutzer): nothing is computed on open - the result box
        # waits for the "Calculate" click.
        self.res_activity.configure(text="Activity of sample:  -")
        self.res_conc.configure(text="press 'Calculate' to compute the "
                                     "activity concentration")
        self._refresh_plot()
        # 28.12. (Nutzer-Report "Optik zerschossen"): propagate the
        # content's natural size to BOTH canvases once, right here - the
        # frame Configure events do not necessarily fire for every added
        # child, and without this the toplevel opens tiny and
        # _fit_to_screen shrinks both figures to slivers.
        for _c, _f in ((self.left_canvas, self.left),
                       (self.right_canvas, self.right)):
            self._on_col_frame_configure(_c, _f)
        # V0.34: wenn das Fensterhoehe + alles andere hoeher ist als der
        # nutzbare Bildschirm, wird der Plot verkleinert - der Scrollbalken
        # muss immer sichtbar bleiben (Nutzer: "Scrollbar ganz unten ist weg").
        self._fit_to_screen()
        # 28.12. (Nutzer): second pass once the window is mapped - the WM
        # may give less height than requested (the SIM column was cut
        # off at the bottom before this).
        self.top.after(350, self._fit_to_screen)
        # 28.12. (Nutzer): the doubled-plot fix runs shortly after map
        # (twice - the map timing varies with the window manager).
        self.top.after(150, self._clean_plot_canvas)
        self.top.after(600, self._clean_plot_canvas)
        self.top.protocol("WM_DELETE_WINDOW", self._close)
        # 28.12. (Nutzer): the mouse wheel scrolls the column the pointer
        # is over (the binding lives on the toplevel - Tk wheel events
        # only fire on the widget under the pointer).
        self.top.bind("<MouseWheel>", self._on_mousewheel)

    # --- 28.12. (Nutzer): scrollable columns (left AND right) --------------
    def _on_col_frame_configure(self, canvas: tk.Canvas,
                                frame: ttk.Frame, _event=None) -> None:
        """The inner frame grew or shrank - the scroll region follows the
        content, the bar follows the visible fraction.

        SIZE PROPAGATION (28.12. Nutzer-Report "Optik zerschossen, Fenster
        startet verkleinert"): a canvas does NOT request the size of its
        embedded window items - without this the toplevel opened tiny,
        _fit_to_screen then saw a tiny 'avail' and shrank BOTH figures to
        slivers. The canvas' REQUESTED width AND height therefore follow
        the content's NATURAL size (width: pinning it to the allocation
        used to squeeze the column in a feedback loop)."""
        try:
            bbox = canvas.bbox("all")
            if bbox is not None:
                canvas.configure(scrollregion=bbox)
        except tk.TclError:
            pass
        try:
            req_w = int(frame.winfo_reqwidth())
            if req_w > 1:
                canvas.configure(width=req_w)
            req_h = int(frame.winfo_reqheight())
            if req_h > 1:
                canvas.configure(height=req_h)
        except (tk.TclError, ValueError):
            pass
        self._update_col_bar(canvas)

    def _on_col_canvas_configure(self, canvas: tk.Canvas,
                                 frame: ttk.Frame, event) -> None:
        """The item takes the canvas' width - but NEVER less than the
        content's natural width (pinning it to the allocation squeezed
        the column). Extra room still stretches the content, like the
        plain-frame layout before."""
        try:
            w = max(int(event.width), int(frame.winfo_reqwidth()))
            canvas.itemconfigure(canvas._gn_win_id, width=w)
        except (tk.TclError, ValueError, AttributeError):
            pass
        self._update_col_bar(canvas)

    def _update_col_bar(self, canvas: tk.Canvas) -> None:
        bar = getattr(canvas, "_gn_bar", None)
        if bar is None:
            return
        try:
            lo, hi = canvas.yview()
            bar.set(lo, hi)
        except tk.TclError:
            pass

    def _on_col_bar(self, canvas: tk.Canvas, _origin: str,
                    frac: float) -> None:
        """Drag on a vertical bar: the fraction is the thumb's CENTRE -
        shift it so the visible window ends up around it."""
        try:
            lo, hi = canvas.yview()
        except tk.TclError:
            return
        span = hi - lo
        if span >= 0.999:
            return                      # nothing to scroll
        new = frac - span / 2.0
        canvas.yview_moveto(max(0.0, min(1.0 - span, new)))
        self._update_col_bar(canvas)

    def _on_mousewheel(self, event) -> None:
        """Scroll the column the pointer is over (left OR right)."""
        try:
            w = self.top.winfo_containing(int(event.x_root),
                                          int(event.y_root))
        except tk.TclError:
            return
        target = None
        while w is not None:
            for canvas in (self.left_canvas, self.right_canvas):
                if w is canvas:
                    target = canvas
                    break
            if target is not None:
                break
            w = getattr(w, "master", None)
        if target is None:
            return
        try:
            lo, hi = target.yview()
        except tk.TclError:
            return
        span = hi - lo
        if span >= 0.999:
            return                      # nothing to scroll
        delta = int(event.delta)
        if abs(delta) <= 3:             # Linux: lines per notch
            step = -0.12 * delta
        else:                           # macOS / Windows: +/-120 per notch
            step = -0.12 if delta > 0 else 0.12
        target.yview_moveto(max(0.0, min(1.0 - span, lo + step)))
        self._update_col_bar(target)

    def _clean_plot_canvas(self) -> None:
        """28.12. (Nutzer: "Plot erscheint doppelt beim ersten Oeffnen,
        ein Resize repariert es"): a resize goes through the backend's
        clean path (_resize_figure_for_canvas_size deletes the stale
        image item and re-creates it at the new size). On first open that
        path can miss the first size change, so the OLD photo stays
        stacked under the new one. Run the clean path once shortly after
        the window is mapped and drop any stale image item besides the
        current one - the resize fix, applied automatically."""
        try:
            lw = self.canvas.get_tk_widget()
            w, h = int(lw.winfo_width()), int(lw.winfo_height())
            if w > 1 and h > 1:
                fn = getattr(self.canvas, "_resize_figure_for_canvas_size",
                             None)
                if callable(fn):
                    fn(w, h)
            cur = getattr(self.canvas, "_tkcanvas_image_region", None)
            for it in lw.find_all():
                if it != cur and lw.type(it) == "image":
                    lw.delete(it)
            self.fig.canvas.draw_idle()
        except (tk.TclError, AttributeError, ValueError):
            pass

    def _fit_to_screen(self) -> None:
        """28.12. (Nutzer, rewrite after the SIM panel made the window
        taller than the screen): BOTH columns are fitted. The old version
        only shrank the left plot - and its 'chrome' included the whole
        tall SIM panel, so the plot was squeezed to a sliver (the history
        points vanished) while the window bottom stayed cut off
        (Simulation setup buttons half visible). Now each overflowing
        column shrinks its own figure: the left plot by pixels, the SIM
        sketch proportionally (GeometryView.set_fit_scale). A second pass
        runs after the window is mapped - the WM may hand out less
        height than requested."""
        try:
            self.top.update_idletasks()
            screen_h = int(self.top.winfo_screenheight())
            avail = max(320, screen_h - 90)        # menue + fensterrand
            # mapped windows may be shorter than requested (WM cap):
            try:
                win_h = int(self.top.winfo_height())
                if win_h > 1:
                    avail = min(avail, win_h)
            except (tk.TclError, ValueError):
                pass

            # --- left column: the measurement plot -------------------
            lw = self.canvas.get_tk_widget()
            lw.update_idletasks()
            left_req = int(self.left.winfo_reqheight())
            if left_req > avail:
                over = left_req - avail
                w_in, h_in = self.fig.get_size_inches()
                dpi = float(self.fig.dpi)
                new_h = max(1.5, h_in - over / dpi)   # 1.5 in keeps the chrome readable
                self.fig.set_size_inches(w_in, new_h)
                lw.configure(width=int(lw.winfo_reqwidth()),
                             height=int(new_h * dpi))
                self.fig.canvas.draw_idle()
            self.top.update_idletasks()

            # --- right column: the SIM sketch -------------------------
            if self.sim_panel is not None:
                view = self.sim_panel.view
                right_req = int(self.right.winfo_reqheight())
                if right_req > avail:
                    over = right_req - avail
                    sk = view.canvas.get_tk_widget()
                    sk.update_idletasks()
                    sk_h_px = int(sk.winfo_reqheight())
                    # the scale is RELATIVE TO THE NATURAL size: k maps
                    # the natural height (inches x dpi) onto the pixels
                    # that are left after the overflow was cut.
                    nat_h_px = view.figure_natural_size[1] * float(view.fig.dpi)
                    if sk_h_px > 1 and nat_h_px > 1:
                        k = max(0.55, float(sk_h_px - over) / nat_h_px)
                        view.set_fit_scale(k)
            # 28.12. (Nutzer "Bild doppelt beim ersten Oeffnen"): the
            # first-open fit resizes both figures; an idle draw can leave
            # the stale photo on the canvas for a moment (looks doubled).
            # Force ONE synchronous draw after the fit so the first
            # visible frame is always the final, single one.
            try:
                # process the pending <Configure> events FIRST - the
                # canvas photo is only resized/replaced when the backend
                # sees them; drawing before that can leave the stale
                # photo (the "doubled plot on first open" look).
                lw0 = self.canvas.get_tk_widget()
                lw0.update_idletasks()
                self.fig.canvas.draw()
                if self.sim_panel is not None:
                    sk0 = self.sim_panel.view.canvas.get_tk_widget()
                    sk0.update_idletasks()
                    self.sim_panel.view.fig.canvas.draw()
            except (tk.TclError, ValueError, AttributeError):
                pass
        except (tk.TclError, ValueError, AttributeError):
            pass

    # ------------------------------------------------------------------ UI

    def _build_header(self) -> None:
        pal = self.pal
        head = ttk.Frame(self.left)
        head.pack(fill="x", padx=8, pady=(8, 2))
        ttk.Label(head, text="Nuclide:").pack(side="left")
        self.nuclide_var = tk.StringVar(value=self._initial_nuclide())
        values = [sym for _k, sym in self._nuclides()]
        self.nuclide_box = ttk.Combobox(head, textvariable=self.nuclide_var,
                                        values=values, width=10, state="readonly")
        self.nuclide_box.pack(side="left", padx=(6, 0))
        # 27.12.: switching the nuclide re-reads the SIM curve's lines
        self.nuclide_box.bind("<<ComboboxSelected>>", self._nuclide_changed)

        # The geometry warning - the whole calculation depends on it.
        warn = tk.Label(self.left,
                        text=("IMPORTANT: the measurement geometry must be exactly the "
                              "same as for the reference measurement (same container, "
                              "same position, same detector setup). Any other geometry "
                              "voids the calibration factor - and every result!"),
                        wraplength=700, justify="left",
                        background=self.pal.get("panel", "#1e1e1e"),
                        foreground=self.pal.get("warn_text", "#ff8f86"),
                        font=("Helvetica", 10, "bold"))
        warn.pack(fill="x", padx=8, pady=(4, 2))

    def _build_reference(self, ref: dict) -> None:
        pal = self.pal
        sec = ttk.LabelFrame(self.left, text="1 · Reference (calibration)")
        sec.pack(fill="x", padx=8, pady=(4, 4))

        # V0.26: named reference sets - the values below are kept in one file
        # per name (folder 'Reference Points'), saved/loaded/edited/deleted here.
        name_row = ttk.Frame(sec)
        name_row.pack(fill="x", padx=8, pady=(6, 2))
        ttk.Label(name_row, text="Reference set:").pack(side="left")
        self.ref_name_var = tk.StringVar(value=self.last_ref_name)
        self.ref_name_box = ttk.Combobox(name_row, textvariable=self.ref_name_var,
                                         width=18)          # editable: new names
        self.ref_name_box.pack(side="left", padx=(6, 4))
        self._refresh_ref_list()
        GNButton(name_row, text="Save", width=7,
                   command=self._save_reference_file).pack(side="left", padx=(4, 0))
        GNButton(name_row, text="Load", width=7,
                   command=self._load_reference_file).pack(side="left", padx=(4, 0))
        GNButton(name_row, text="Delete", width=7,
                   command=self._delete_reference_file).pack(side="left", padx=(4, 0))
        GNButton(name_row, text="New", width=7,
                   command=self._new_reference).pack(side="left", padx=(4, 0))

        # The value rows live in their own frame: pack (name row above) and
        # grid (the rows) cannot be mixed inside the same LabelFrame.
        grid = ttk.Frame(sec)
        grid.pack(fill="x")
        self.ref_conc = self._entry_row(grid, 1, "Activity concentration of reference:",
                                        "Bq/kg", ref.get("conc_bq_kg"))
        self.ref_mass = self._entry_row(grid, 2, "Mass of reference:",
                                        "kg", ref.get("mass_kg"))
        self.ref_counts = self._entry_row(grid, 3, "ROI counts (net):",
                                          "counts", ref.get("roi_counts"))
        self.ref_time = self._entry_row(grid, 4, "Measuring time:",
                                        "s", ref.get("duration_s"))

        self.cf_label = tk.Label(grid, text="", anchor="w", justify="left",
                                 background=pal.get("panel", "#1e1e1e"),
                                 foreground=pal.get("ok_text", "#8ec7ff"),
                                 font=("Helvetica", 10, "bold"))
        self.cf_label.grid(row=5, column=0, columnspan=3, sticky="w",
                           padx=8, pady=(4, 6))

        # Reference changes are stored right away (auto-save of the last used
        # values; the named files are only written by the Save button).
        for var in (self.ref_conc, self.ref_mass, self.ref_counts, self.ref_time):
            var.trace_add("write", lambda *_a: self._save_reference())

        # 28.12. (Nutzer): the SIM curve belongs HERE - it is the
        # ALTERNATIVE calibration source next to the reference point:
        # either the reference rows above OR the loaded curve. cf_label
        # (above) shows the calibration factor / line for the selected
        # nuclide for BOTH sources. (Was the separate "3 - Efficiency
        # curve" section - merged to save vertical space and because it
        # is content-wise part of the calibration.)
        curve_sec = ttk.LabelFrame(sec, text="Alternative source: "
                                             "simulated curve (optional)")
        curve_sec.pack(fill="x", padx=6, pady=(2, 6))
        self.sim_use_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(curve_sec,
                        text="Use the loaded curve instead of the reference "
                             "factor",
                        variable=self.sim_use_var,
                        command=self._recalc).pack(anchor="w", padx=8,
                                                   pady=(4, 0))
        row = ttk.Frame(curve_sec)
        row.pack(fill="x", padx=8, pady=2)
        GNButton(row, text="Load curve file...",
                 command=self._load_sim_curve).pack(side="left")
        GNButton(row, text="Curve window", command=self._open_curve_win
                 ).pack(side="left", padx=(6, 0))
        self.sim_line_var = tk.StringVar()
        self.sim_line_box = ttk.Combobox(row, textvariable=self.sim_line_var,
                                         values=[], width=26,
                                         state="readonly")
        self.sim_line_box.pack(side="left", padx=(6, 0))
        # 27.12.: changing the line also moves the curve window's marker
        self.sim_line_box.bind(
            "<<ComboboxSelected>>",
            lambda _e: self._curve_win_refresh())
        self.sim_info = tk.Label(curve_sec, text="", anchor="w", justify="left",
                                 background=pal.get("panel", "#1e1e1e"),
                                 foreground=pal.get("ok_text", "#8ec7ff"),
                                 font=("Helvetica", 9))
        self.sim_info.pack(anchor="w", padx=8, pady=(2, 4))
        self.sim_curve: Optional[dict] = None
        self._sim_lines: List[dict] = []

    # --- named reference sets (V0.26) ---------------------------------------

    def _safe_ref_name(self, raw: str) -> str:
        """User text -> usable file name: no path separators, nothing exotic."""
        name = re.sub(r"[^\w\-. ]", "_", str(raw or "")).strip().strip(".")
        return name or "reference"

    def _ref_path(self, name: str) -> str:
        base = os.path.basename(self._safe_ref_name(name))   # no folders, no ..
        return os.path.join(REFS_DIR, base + ".json")

    def _ref_names(self) -> List[str]:
        if not os.path.isdir(REFS_DIR):
            return []
        names = []
        for fn in sorted(os.listdir(REFS_DIR)):
            if fn.lower().endswith(".json"):
                names.append(fn[:-5])
        return names

    def _refresh_ref_list(self) -> None:
        self.ref_name_box.configure(values=self._ref_names())

    def _save_reference_file(self) -> None:
        """Write the current reference values under the convention name
        RefP_<name>_<YYYYMMDD_HHMMSS>.json (29.12. file-naming rule)."""
        raw = self.ref_name_var.get().strip()
        # defensively drop an existing convention prefix so re-saving a
        # reference that was picked from the dropdown does not double it
        if raw.startswith("RefP_"):
            raw = raw[len("RefP_"):]
        # also drop a trailing timestamp (in case a full filename was picked
        # from the dropdown) so a re-save gets a fresh stamp, not a stacked one
        import re as _re
        raw = _re.sub(r"_\d{8}_\d{4,6}$", "", raw).strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Please type a file name for the reference "
                                   "first (e.g. 'Cs137_Marinelli').", parent=self.top)
            return
        import efficiency_mc as emc
        fname = emc.convention_filename("RefP", raw)
        path = os.path.join(REFS_DIR, fname)
        if os.path.exists(path) and not messagebox.askyesno(
                "Reference", f"'{fname}' already exists.\nOverwrite?", parent=self.top):
            return
        try:
            os.makedirs(REFS_DIR, exist_ok=True)
            data = {"name": raw,
                    "saved": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                    "reference": self._reference_dict()}
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            messagebox.showerror("Reference", f"Could not save:\n{path}\n{exc}", parent=self.top)
            return
        self.ref_name_var.set(raw)      # keep the plain name in the field
        self.last_ref_name = raw
        self._save_reference()          # also refresh the auto-save copy
        self._refresh_ref_list()
        self._set_status(f"reference saved: {fname}")

    def _load_reference_file(self) -> None:
        """Read a saved reference set into the form."""
        raw = self.ref_name_var.get().strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Pick a reference set from the list or type "
                                   "its file name.", parent=self.top)
            return
        path = self._ref_path(raw)
        if not os.path.isfile(path):
            messagebox.showwarning("Reference",
                                   f"No reference file found:\n{path}", parent=self.top)
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError) as exc:
            messagebox.showerror("Reference", f"Could not read:\n{path}\n{exc}", parent=self.top)
            return
        ref = data.get("reference") if isinstance(data, dict) else None
        if not isinstance(ref, dict):
            messagebox.showerror("Reference", f"File has no reference data:\n{path}", parent=self.top)
            return
        self._saving = True             # fields must not trigger a re-save yet
        try:
            self.ref_conc.set(self._fmt(ref.get("conc_bq_kg")))
            self.ref_mass.set(self._fmt(ref.get("mass_kg")))
            self.ref_counts.set(self._fmt(ref.get("roi_counts")))
            self.ref_time.set(self._fmt(ref.get("duration_s")))
        finally:
            self._saving = False
        self.last_ref_name = os.path.basename(path)[:-5]
        self._save_reference()
        # 28.12.: no auto-calc - "Calculate" computes from the new values.
        self._set_status(f"reference loaded: {os.path.basename(path)}"
                         + (f"  (saved {data.get('saved', '?')})"
                            if data.get("saved") else ""))

    def _delete_reference_file(self) -> None:
        raw = self.ref_name_var.get().strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Pick a reference set from the list first.", parent=self.top)
            return
        path = self._ref_path(raw)
        if not os.path.isfile(path):
            messagebox.showwarning("Reference",
                                   f"No reference file found:\n{path}", parent=self.top)
            return
        if not messagebox.askyesno("Reference",
                                   f"Delete reference '{os.path.basename(path)}'?", parent=self.top):
            return
        try:
            os.remove(path)
        except OSError as exc:
            messagebox.showerror("Reference", f"Could not delete:\n{path}\n{exc}", parent=self.top)
            return
        self._refresh_ref_list()
        self._set_status(f"reference deleted: {os.path.basename(path)}")

    def _new_reference(self) -> None:
        """Clear the form for a brand-new reference set."""
        self._saving = True
        try:
            self.ref_name_var.set("")
            self.ref_conc.set("")
            self.ref_mass.set("")
            self.ref_counts.set("")
            self.ref_time.set("")
        finally:
            self._saving = False
        self._recalc()
        self._set_status("new reference - fill in the values and press Save")

    def _build_sample(self) -> None:
        sec = ttk.LabelFrame(self.left, text="2 · Sample")
        sec.pack(fill="x", padx=8, pady=4)
        self.samp_name = self._entry_row(sec, 0, "Sample name:", "", "")
        self.samp_mass = self._entry_row(sec, 1, "Net mass of sample:",
                                         "kg", "")
        self.samp_counts = self._entry_row(sec, 2, "ROI counts (net):",
                                           "counts", "")
        self.samp_time = self._entry_row(sec, 3, "Measuring time:",
                                         "s", "")
        self.samp_err = self._entry_row(sec, 4, "Uncertainty (error):",
                                        "%", "25")
        # 28.12. (Nutzer): NO live recompute any more - the result is
        # computed by the "Calculate" button in the Result box only.

    @staticmethod
    def _fmt(value: object) -> str:
        """Saved numbers as clean text: 72.0 -> '72', 0.504 -> '0.504'."""
        if value is None or value == "":
            return ""
        try:
            f = float(value)
        except (TypeError, ValueError):
            return str(value)
        if f == int(f) and abs(f) < 1e15:
            return str(int(f))
        return str(f)

    def _entry_row(self, parent: ttk.Frame, row: int, label: str,
                   unit: str, value: object) -> tk.StringVar:
        var = tk.StringVar(value=self._fmt(value))
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w",
                                           padx=(8, 4), pady=2)
        ent = ttk.Entry(parent, textvariable=var, width=12)
        ent.grid(row=row, column=1, sticky="w", pady=2)
        if unit:
            ttk.Label(parent, text=unit).grid(row=row, column=2, sticky="w",
                                              padx=(4, 0))
        return var

    def _build_result(self) -> None:
        pal = self.pal
        sec = ttk.LabelFrame(self.left, text="Result")
        sec.pack(fill="x", padx=8, pady=4)
        self.res_activity = tk.Label(sec, text="", anchor="w",
                                     background=pal.get("panel", "#1e1e1e"),
                                     foreground=pal.get("fg", "#f2f2f2"),
                                     font=("Helvetica", 10, "bold"))
        self.res_activity.pack(anchor="w", padx=8, pady=(6, 0))
        self.res_conc = tk.Label(sec, text="", anchor="w",
                                 background=pal.get("panel", "#1e1e1e"),
                                 foreground=pal.get("fg", "#f2f2f2"),
                                 font=("Helvetica", 10, "bold"))
        self.res_conc.pack(anchor="w", padx=8, pady=(0, 4))
        # 28.12. (Nutzer): Save/Delete belong to the RESULT - they store /
        # remove the activity-concentration POINT shown in the plot below.
        # (They used to sit next to the note box, far from what they do.)
        btns = ttk.Frame(sec)
        btns.pack(fill="x", padx=8, pady=(0, 2))
        # 28.12. (Nutzer): Calculate computes the activity concentration
        # from Sample + Reference (reference point OR loaded SIM curve)
        # for the nuclide selected at the top - on THIS click only.
        GNButton(btns, text="Calculate", width=11,
                 command=self._calculate).pack(side="left")
        GNButton(btns, text="Save", width=8,
                 command=self._save_sample).pack(side="left", padx=(6, 0))
        self.delete_button = GNButton(btns, text="Delete", width=8,
                                        command=self._delete_selected)
        self.delete_button.pack(side="left", padx=(6, 0))
        # 28.12. (Nutzer): Load reads result files from the "Activity
        # Results" folder into the Bq/kg plot (in file order).
        GNButton(btns, text="Load", width=8,
                 command=self._load_results).pack(side="left", padx=(6, 0))
        btns2 = ttk.Frame(sec)
        btns2.pack(fill="x", padx=8, pady=(0, 6))
        tk.Label(btns2, text="Calculate computes · Save writes a result "
                             "file + point · Delete removes the point · "
                             "Load reads the Activity Results folder",
                 anchor="w", background=pal.get("panel", "#1e1e1e"),
                 foreground=pal.get("muted", "#c0c0c0"),
                 font=("Helvetica", 8)).pack(fill="x")
        # 28.12. (Nutzer): the fixed "Note for the PDF" box is GONE - the
        # note now lives in a popup ("Note for PDF..." under the plot),
        # which frees vertical space for the plot.
        self._pdf_note = ""

    def _note_popup(self) -> None:
        """28.12. (Nutzer): free-text note for the PDF in a popup that
        closes with OK or Cancel - replaces the fixed note box."""
        pal = self.pal
        top = tk.Toplevel(self.top)
        top.title("Note for the PDF")
        top.configure(background=pal.get("panel", "#1e1e1e"))
        top.transient(self.top)
        ttk.Label(top, text="Free text - written into the PDF together "
                            "with the marked points:",
                  anchor="w", justify="left",
                  background=pal.get("panel", "#1e1e1e"),
                  foreground=pal.get("fg", "#f2f2f2"),
                  font=("Helvetica", 9)).pack(fill="x", padx=10, pady=(8, 0))
        txt = tk.Text(top, height=6, width=64, wrap="word",
                      background=pal.get("field", "#161616"),
                      foreground=pal.get("fg", "#f2f2f2"),
                      insertbackground=pal.get("fg", "#f2f2f2"),
                      selectbackground=pal.get("select", "#28425c"),
                      relief="flat", padx=6, pady=4,
                      font=("Helvetica", 10))
        txt.pack(fill="both", expand=True, padx=10, pady=6)
        if self._pdf_note:
            txt.insert("1.0", self._pdf_note)

        def ok() -> None:
            self._pdf_note = txt.get("1.0", "end").strip()
            self._set_status("note saved for the PDF"
                             if self._pdf_note else "note cleared")
            top.destroy()

        def cancel() -> None:
            top.destroy()

        row = ttk.Frame(top)
        row.pack(fill="x", padx=10, pady=(0, 8))
        GNButton(row, text="OK", command=ok).pack(side="left")
        GNButton(row, text="Cancel", command=cancel).pack(side="left",
                                                          padx=(6, 0))
        top.protocol("WM_DELETE_WINDOW", cancel)
        txt.focus_set()

    def _build_plot(self) -> None:
        pal = self.pal
        frame = ttk.Frame(self.left)
        # V0.30 (Nutzer-Wunsch): der Plot sitzt ganz unten im Fenster und
        # bekommt echte Raender (subplots_adjust): unten fuer die
        # Beschriftung, oben fuer Titel + die Punkt-Annotationen.
        # V0.34 (Nutzer: "Scrollbar ganz unten ist weg"): Hoehe 3.4 -> 3.0
        # Zoll - das ganze Fenster war 1046 px hoch und auf vielen
        # Bildschirmen hoeher als der nutzbare Bereich; der unternste Balken
        # fiel raus. _fit_to_screen shrumpft zusaetzlich, wenn es enger wird.
        # 28.12. (Nutzer): "Save to PDF" + the new note popup live UNDER
        # the Bq/kg plot now (the plot keeps the freed space above).
        pdf_row = ttk.Frame(self.left)
        pdf_row.pack(side="bottom", fill="x", padx=8, pady=(2, 6))
        GNButton(pdf_row, text="Save to PDF",
                 command=self._save_pdf).pack(side="left")
        GNButton(pdf_row, text="Note for PDF...",
                 command=self._note_popup).pack(side="left", padx=(6, 0))
        self.status_label = tk.Label(pdf_row, text="", anchor="w",
                                     background=pal.get("panel", "#1e1e1e"),
                                     foreground=pal.get("muted", "#c0c0c0"),
                                     font=("Helvetica", 9))
        self.status_label.pack(side="left", padx=10)
        frame.pack(fill="both", expand=True, padx=8, pady=(0, 2))
        bg = pal.get("bg", "#101010")
        self.fig = Figure(figsize=(7.2, 3.0), dpi=100, facecolor=bg)
        self.fig.subplots_adjust(left=0.10, right=0.985, top=0.84, bottom=0.19)
        self.ax = self.fig.add_subplot(111)
        self._style_axes()
        self.canvas = FigureCanvasTkAgg(self.fig, master=frame)

        # V0.34: Scrollbalken ERST packen (side=bottom) - packte der Canvas
        # zuerst, bekam bei knapper Fensterhoehe den ganzen Platz und der
        # Balken fiel als letzte Zeile raus.
        # V0.35 (Nutzer: "weiss auf weiss, unsichtbar"): KEIN ttk-/tk-
        # Scrollbar mehr - das macOS-Tk hat die Farben ueber drei Versionen
        # ueber Liste hinweg immer wieder ignoriert (nativ Weiss, dann
        # dunkel-auf-dunkel, dann Weiss-auf-Weiss). Stattdessen eine selbst
        # gezeichnete Canvas-Leiste: Farben sind zu 100 % unsere eigenen.
        self.hscroll = HScrollBar(
            frame,
            command=self._on_hscroll,
            trough=pal.get("bg", "#101010"),
            border=pal.get("border", "#4a4a4a"),
            slider="#9a9a9a",
            slider_active="#d8d8d8")
        self.hscroll.canvas.pack(side="bottom", fill="x", pady=(2, 0))
        self.hscroll.set(0.0, 1.0)

        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("button_press_event", self._on_plot_click)

    def _style_axes(self) -> None:
        pal = self.pal
        fg = pal.get("fg", "#f2f2f2")
        bg = pal.get("bg", "#101010")
        panel = pal.get("panel", "#1e1e1e")
        self.ax.set_facecolor(panel)
        self.fig.patch.set_facecolor(bg)
        # V0.31 (Nutzer-Bug "sehe 7-8 Punkte statt 5"): errorbar/scatter
        # stoessen matplotlibs autoscale_view an, das die gesetzten
        # Scroll-Limits ueberschrieb und ALLE Punkte zeigte. Autolimits
        # aus - _refresh_plot/_on_hscroll setzen die Grenzen selbst.
        self.ax.autoscale(False)
        for side in ("top", "right", "left", "bottom"):
            self.ax.spines[side].set_color(pal.get("border", "#4a4a4a"))
        self.ax.tick_params(colors=fg)
        self.ax.xaxis.label.set_color(fg)
        self.ax.yaxis.label.set_color(fg)
        # 28.12. (Nutzer): _fit_to_screen shrinks this plot on small
        # screens - the long title then ran into the top edge (cut off).
        # Short figures get a smaller title + more top/bottom room.
        _h_in = float(self.fig.get_size_inches()[1])
        _short = _h_in < 2.0
        if _short:
            # 28.12. (Nutzer): on small screens _fit_to_screen shrinks
            # this plot - at ~1.5 in the default chrome (title 10 pt,
            # axis labels 10 pt, annotations 7.5 pt) got cut off at all
            # four edges. Everything scales down together instead.
            self.fig.subplots_adjust(left=0.13, right=0.985, top=0.86,
                                     bottom=0.21)
            self.ax.set_title("Saved measurements - click: load  ·  "
                              "Shift+Click: mark for PDF (orange)",
                              color=fg, fontsize=8)
        else:
            self.fig.subplots_adjust(left=0.10, right=0.985, top=0.84,
                                     bottom=0.13)
            self.ax.set_title("Saved measurements - click: load  ·  "
                              "Shift+Click: mark for PDF (orange)",
                              color=fg)
        # 28.12. (Nutzer): the "measurement (oldest -> newest)" caption
        # UNDER the plot is REMOVED - its space goes to the plot itself
        # (the bottom margins shrank). The x tick labels stay; the order
        # is still oldest -> newest.
        self.ax.set_ylabel("activity concentration [Bq/kg]",
                           fontsize=8 if _short else 10)
        self.ax.grid(True, color=pal.get("border", "#4a4a4a"),
                     linewidth=0.5, alpha=0.4)

    # ------------------------------------------------------------- data I/O

    def _load_data(self) -> dict:
        if not os.path.isfile(DATA_PATH):
            return {}
        try:
            with open(DATA_PATH, "r", encoding="utf-8") as handle:
                data = json.load(handle)
            return data if isinstance(data, dict) else {}
        except (OSError, ValueError):
            return {}

    def _write_data(self) -> None:
        data = {"reference": self._reference_dict(),
                "last_ref_name": self.last_ref_name,
                "history": self.history}
        try:
            with open(DATA_PATH, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            self._set_status(f"could not save: {exc}")

    def _primary_line_keV(self, nuc: str):
        """29.12.: energy of the nuclide's PRIMARY gamma line (from the
        app's COMMON_LINES table). Stored with the reference so the SIM can
        ANCHOR the efficiency curve to it. None when the nuclide is unknown.
        """
        import efficiency_mc as emc
        key = (nuc or "").strip().lower().replace(" ", "")
        if not key:
            return None
        for k, lines in emc.COMMON_LINES.items():
            if k.strip().lower().replace(" ", "") == key and lines:
                return float(lines[0][1])
        return None

    def _reference_dict(self) -> dict:
        # 29.12. (Nutzer): nuclide + line are stored WITH the reference -
        # the reference ROI belongs to this nuclide's line, and the SIM
        # needs them to anchor the efficiency curve to the reference.
        nuc = self.nuclide_var.get().strip()
        return {
            "conc_bq_kg": _num(self.ref_conc.get()),
            "mass_kg": _num(self.ref_mass.get()),
            "roi_counts": _num(self.ref_counts.get()),
            "duration_s": _num(self.ref_time.get()),
            "nuclide": nuc,
            "line_keV": self._primary_line_keV(nuc),
        }

    def _save_reference(self, *_args) -> None:
        if self._saving:
            return
        self._write_data()

    # ------------------------------------------------------------ math core

    def _calibration_factor(self) -> Optional[float]:
        conc = _num(self.ref_conc.get())
        mass = _num(self.ref_mass.get())
        counts = _num(self.ref_counts.get())
        t = _num(self.ref_time.get())
        if None in (conc, mass, counts, t) or conc <= 0 or mass <= 0:
            return None
        if counts <= 0 or t <= 0:
            return None
        a_ref = conc * mass                     # Bq
        r_ref = counts / t                      # CPS
        return a_ref / r_ref                    # Bq per CPS

    def _sample_values(self) -> Optional[Tuple[float, float, float, float, float]]:
        """(cf, activity Bq, conc Bq/kg, err Bq/kg, err%) or None."""
        cf = self._calibration_factor()
        mass = _num(self.samp_mass.get())
        counts = _num(self.samp_counts.get())
        t = _num(self.samp_time.get())
        err = _num(self.samp_err.get())
        if cf is None or None in (mass, counts, t, err):
            return None
        if mass <= 0 or counts < 0 or t <= 0:
            return None
        activity = cf * (counts / t)
        conc = activity / mass
        d = conc * err / 100.0
        return cf, activity, conc, d, err

    # ----------------------------------------------------------- behaviour

    def _nuclides(self) -> List[Tuple[str, str]]:
        return self._nuclides_input or DEFAULT_NUCLIDES

    def _initial_nuclide(self) -> str:
        for key, sym in self._nuclides():
            if key == "cs137":
                return sym
        return self._nuclides()[0][1]

    def set_nuclides(self, nuclides: List[Tuple[str, str]]) -> None:
        """Optional: the app hands over its own nuclide table after creation."""
        if not nuclides:
            return
        self._nuclides_input = list(nuclides)
        values = [sym for _k, sym in nuclides]
        current = self.nuclide_var.get()
        self.nuclide_box.configure(values=values)
        if current not in values:
            self.nuclide_var.set(self._initial_nuclide())
        # 27.12.: the SIM module no longer needs the nuclide table - the
        # calibration curve is nuclide-independent (user 27.12.).

    # --- optional SIM efficiency curve (left section, V0.29+) ---------------

    def _load_sim_curve(self) -> None:
        # 27.12. (Nutzer): curves come from / go to "Synthetic Calibration"
        os.makedirs(SYNTH_DIR, exist_ok=True)
        path = filedialog.askopenfilename(
            parent=self.top, title="Load simulated efficiency curve",
            filetypes=[("JSON", "*.json")], initialdir=SYNTH_DIR)
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError) as exc:
            messagebox.showerror("Efficiency curve",
                                 f"Could not read:\n{exc}", parent=self.top)
            return
        curve = data.get("curve") if isinstance(data, dict) else None
        if not (isinstance(curve, list) and curve):
            messagebox.showwarning(
                "Efficiency curve",
                "This file has no 'curve' list - it is a setup file, not a "
                "curve file. The efficiency curve is created by the "
                "simulation (right section: Simulate efficiency).", parent=self.top)
            return
        # 27.12.: the curve is nuclide-INDEPENDENT - the lines of the
        # SELECTED nuclide (left dropdown) are read off it live.
        self.sim_curve = data
        self._rebuild_sim_lines()
        # 28.12.: no auto-calc - the result updates on "Calculate".
        self._set_status(f"efficiency curve loaded: "
                         f"{os.path.basename(path)}")

    def _rebuild_sim_lines(self) -> None:
        """(Re)fill the line dropdown from the loaded curve + the selected
        nuclide (27.12.: the curve is nuclide-independent; eps_per_decay =
        epsilon(E) * branching is computed here, not baked into the file
        any more)."""
        curve = (self.sim_curve or {}).get("curve")
        if not (isinstance(curve, list) and curve):
            return
        import efficiency_mc as emc
        nuc = self.nuclide_var.get().strip().lower().replace(" ", "")
        self._sim_lines = []
        for key, lines in emc.COMMON_LINES.items():
            if key.strip().lower().replace(" ", "") == nuc:
                for nm, e, b in lines:
                    eps = emc.interpolate_curve(curve, e)
                    if eps > 0.0:
                        self._sim_lines.append(
                            {"line": nm, "E_keV": e, "branching": b,
                             "eps_per_decay": eps * b})
                break
        values = [f"{float(l['E_keV']):g} keV  "
                  f"(eps={float(l['eps_per_decay']):.4g})"
                  for l in self._sim_lines]
        self.sim_line_box.configure(values=values)
        self.sim_line_var.set(values[0] if values else "")
        self.sim_info.configure(
            text=(f"matrix {self.sim_curve.get('matrix', '?')}   "
                  f"({len(self._sim_lines)} line(s) for "
                  f"{self.nuclide_var.get()})"
                  + ("" if values else
                     "   - no gamma lines in the table for this nuclide, "
                     "pick another one")))
        # 27.12.: the curve window's nuclide marker follows the selection
        self._curve_win_refresh()

    def _nuclide_changed(self, _event=None) -> None:
        # 27.12.: switching the nuclide re-reads its lines off the loaded
        # curve (the curve itself does not change)
        if self.sim_curve is not None:
            # 28.12.: lines re-read, but NO auto-calc (Calculate button)
            self._rebuild_sim_lines()
        # 27.12.: the curve window's dashed marker moves with the selection
        self._curve_win_refresh()

    def _open_curve_win(self) -> None:
        """Open (or raise) the calibration-curve window - works without a
        simulation request (user 26.12.)."""
        if self.sim_panel is None:
            return
        if (not hasattr(self, "_curve_win") or self._curve_win is None
                or not self._curve_win.top.winfo_exists()):
            self._curve_win = ResultWindow(self.top, self.pal,
                                           self.sim_panel)
        else:
            self._curve_win.top.lift()

    def _nuclide_mark(self) -> Optional[Tuple[str, float]]:
        """(nuclide, E_keV) for the curve window's dashed vertical marker
        (user 27.12.: "a vertical line to the nuclide set at the top left,
        annotated the way the app annotates - dashed line + horizontal
        label"). The line shown is the one currently used in section 3;
        without a loaded curve it falls back to the nuclide's first gamma
        line, so the marker also works before the first simulation."""
        nuc = self.nuclide_var.get().strip()
        if not nuc:
            return None
        line = self._sim_line_selected()
        if line is not None:
            return (nuc, float(line["E_keV"]))
        import efficiency_mc as emc
        key = nuc.lower().replace(" ", "")
        for k, lines in emc.COMMON_LINES.items():
            if k.strip().lower().replace(" ", "") == key:
                if lines:
                    return (nuc, float(lines[0][1]))
                break
        return None

    def _curve_win_refresh(self) -> None:
        """Repaint the curve window IF it is open (the nuclide marker
        follows the top-left selection)."""
        w = getattr(self, "_curve_win", None)
        if w is not None:
            try:
                if w.top.winfo_exists():
                    w._redraw()
            except Exception:
                pass

    def _sim_line_selected(self) -> Optional[dict]:
        if not self._sim_lines:
            return None
        cur = self.sim_line_var.get()
        for l, v in zip(self._sim_lines,
                        self.sim_line_box.cget("values")):
            if v == cur:
                return l
        return self._sim_lines[0]

    def _sim_result(self) -> Optional[Tuple[float, float, float, dict]]:
        """(activity Bq, conc Bq/kg, dconc Bq/kg, line) via the loaded curve.

        Multi-line nuclides: the line dropdown selects which peak is used;
        each line gives its own activity (a weighted mean over lines can be
        added later)."""
        if not (self.sim_use_var.get() and self.sim_curve):
            return None
        line = self._sim_line_selected()
        counts = _num(self.samp_counts.get())
        t = _num(self.samp_time.get())
        mass = _num(self.samp_mass.get())
        err = _num(self.samp_err.get())
        if not line or None in (counts, t, mass, err) or t <= 0 or mass <= 0:
            return None
        eps = float(line["eps_per_decay"])
        if eps <= 0:
            return None
        activity = counts / t / eps        # eps = counts per decay (line)
        conc = activity / mass
        return activity, conc, conc * err / 100.0, line

    def _recalc(self) -> None:
        """Live update of CF + result labels (no history change)."""
        # SIM curve takes precedence when enabled (user 26.12.)
        sim = self._sim_result()
        if sim is not None:
            activity, conc, d, line = sim
            err = _num(self.samp_err.get()) or 0.0
            self.cf_label.configure(
                text=(f"Calibration from SIM curve, line "
                      f"{float(line['E_keV']):g} keV  "
                      f"(eps = {float(line['eps_per_decay']):.4g})"))
            self.res_activity.configure(
                text=f"Activity of sample (SIM):  A = {activity:,.2f} Bq")
            self.res_conc.configure(
                text=(f"Activity concentration (SIM):  C = {conc:,.2f} Bq/kg  "
                      f"(±{err:g} %:  {conc - d:,.2f}  to  {conc + d:,.2f} "
                      f"Bq/kg)"))
            return
        cf = self._calibration_factor()
        if cf is None:
            self.cf_label.configure(
                text="Calibration factor: enter complete reference data "
                     "(concentration, mass, ROI counts, measuring time)")
        else:
            self.cf_label.configure(
                text=f"Calibration factor  CF = {cf:,.2f} Bq/CPS")
        vals = self._sample_values()
        if vals is None:
            self.res_activity.configure(text="Activity of sample:  -")
            self.res_conc.configure(text="Activity concentration:  -")
            return
        _cf, activity, conc, d, err = vals
        self.res_activity.configure(
            text=f"Activity of sample:  A = {activity:,.2f} Bq")
        self.res_conc.configure(
            text=(f"Activity concentration:  C = {conc:,.2f} Bq/kg   "
                  f"(±{err:g} %:  {conc - d:,.2f}  to  {conc + d:,.2f} Bq/kg)"))

    def _calculate(self) -> None:
        """28.12. (Nutzer): the single place where the activity
        concentration is computed - from Sample + Reference (reference
        point OR the loaded simulated curve) for the nuclide selected at
        the top. Nothing recomputes on its own any more."""
        self._recalc()
        self._set_status("calculated")

    def _load_results(self) -> None:
        """28.12. (Nutzer): Load result files from the "Activity Results"
        folder; they are appended to the Bq/kg plot in file order."""
        os.makedirs(ACTIVITY_DIR, exist_ok=True)
        paths = filedialog.askopenfilenames(
            parent=self.top, title="Load activity results (Activity "
                                   "Results folder)",
            initialdir=ACTIVITY_DIR, filetypes=[("JSON", "*.json")])
        if not paths:
            return
        n = 0
        for path in sorted(paths):
            try:
                with open(path, "r", encoding="utf-8") as handle:
                    data = json.load(handle)
            except (OSError, ValueError):
                continue
            if not isinstance(data, dict) or "conc" not in data:
                continue
            entry = {
                "date": str(data.get("date", "")),
                "name": str(data.get("name", "?")),
                "nuclide": str(data.get("nuclide", "?")),
                "mass_kg": data.get("mass_kg"),
                "roi_counts": data.get("roi_counts"),
                "duration_s": data.get("duration_s"),
                "err_pct": data.get("err_pct"),
                "cf": data.get("cf"),
                "activity_bq": data.get("activity_bq"),
                "conc": float(data.get("conc", 0.0)),
                "dconc": float(data.get("dconc", 0.0)),
                "sim": bool(data.get("sim", False)),
                "sim_line_keV": data.get("sim_line_keV"),
            }
            self.history.append(entry)
            n += 1
        if n:
            self.selected = len(self.history) - 1
            self._refresh_plot()
            if len(self.history) > POINTS_VISIBLE:
                self._on_hscroll("moveto", 1.0)
        self._set_status(f"loaded {n} result(s) from Activity Results")

    def _save_sample(self) -> None:
        vals = self._sample_values()
        sim = self._sim_result()
        # SIM curve wins when enabled (same precedence as _recalc)
        if sim is not None:
            activity, conc, d, line = sim
            err = _num(self.samp_err.get()) or 0.0
            _cf = None
        elif vals is not None:
            _cf, activity, conc, d, err = vals
            line = None
        else:
            messagebox.showwarning(
                "Activity calculator",
                "Sample data incomplete or invalid:\n"
                "- reference must be complete and positive\n"
                "- net mass > 0, ROI counts >= 0, measuring time > 0, "
                "uncertainty in %\n\n"
                "ROI counts are net counts (background subtracted).", parent=self.top)
            return
        name = self.samp_name.get().strip() or "Sample"
        if line is not None:
            name += "_SIM"     # user rule: synthetic calibration -> "_SIM"
        # 29.12. (Nutzer): file-naming convention - the app builds
        # ActR_<name>_<YYYYMMDD_HHMMSS>.json; the dialog only asks for the
        # middle part (sample name + nuclide), the folder is fixed.
        os.makedirs(ACTIVITY_DIR, exist_ok=True)
        import efficiency_mc as emc
        _hint = "%s_%s" % (name, self.nuclide_var.get().strip() or "nuc")
        path = filedialog.asksaveasfilename(
            parent=self.top, title="Save activity result",
            initialdir=ACTIVITY_DIR, defaultextension=".json",
            filetypes=[("JSON", "*.json")],
            initialfile="%s.json" % _hint)
        if not path:
            return
        _stem = os.path.splitext(os.path.basename(path))[0]
        if _stem.startswith("ActR_"):
            _stem = _stem[len("ActR_"):]
        path = os.path.join(ACTIVITY_DIR, emc.convention_filename("ActR", _stem))
        entry = {
            "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "name": name,
            "nuclide": self.nuclide_var.get().strip() or "?",
            "mass_kg": _num(self.samp_mass.get()),
            "roi_counts": _num(self.samp_counts.get()),
            "duration_s": _num(self.samp_time.get()),
            "err_pct": err,
            "cf": _cf,
            "activity_bq": activity,
            "conc": conc,
            "dconc": d,
            "sim": line is not None,
            "sim_line_keV": (float(line["E_keV"]) if line else None),
        }
        # the result file in "Activity Results" (values + source)
        data = dict(entry)
        data["sample"] = {
            "mass_kg": _num(self.samp_mass.get()),
            "roi_counts": _num(self.samp_counts.get()),
            "duration_s": _num(self.samp_time.get()),
            "err_pct": err,
        }
        data["source"] = (("SIM curve" + (f", line {float(line['E_keV']):g} keV"
                                          if line else ""))
                          if sim is not None
                          else f"reference: "
                               f"{self.ref_name_var.get().strip() or '?'}")
        try:
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            messagebox.showerror("Save activity result",
                                 f"Could not write:\n{exc}", parent=self.top)
            return
        self.history.append(entry)
        self.selected = len(self.history) - 1
        self._write_data()
        self._refresh_plot()
        # jump to the newest point (plot + canvas scroll bar to the right end)
        # V0.35: ueber _on_hscroll - das zieht auch den Daumen des
        # Canvas-Scrollbalkens mit (set() allein zeichnet nur den Daumen).
        if len(self.history) > POINTS_VISIBLE:
            self._on_hscroll("moveto", 1.0)
        self._set_status(f"saved: {os.path.basename(path)}  "
                         f"{entry['date']}  {name}  {entry['nuclide']}")

    def _delete_selected(self) -> None:
        if self.selected is None or not (0 <= self.selected < len(self.history)):
            self._set_status("no point selected - click a point in the plot first")
            return
        gone = self.selected
        entry = self.history.pop(gone)
        self.selected = None
        # V0.33: PDF marks follow the deletion - the gone index drops out,
        # everything behind it shifts one to the left (order preserved).
        self.marked = [m - 1 if m > gone else m
                       for m in self.marked if m != gone]
        self._write_data()
        self._refresh_plot()
        self._set_status(f"deleted: {entry.get('name', '?')} "
                         f"({entry.get('date', '?')})")

    # --- PDF export of the marked points (V0.33) ---------------------------

    def _save_pdf(self) -> None:
        """Exports the Shift+Click-marked points (+ optional note) as a PDF.
        The colour scheme follows the window's display mode (light / dark /
        matrix) - the same rule as the app's other outputs.

        V0.26 (Nutzer-Wunsch): die Punkte erscheinen in der AUSWAHL-Reihenfolge
        (wer zuerst markiert wurde steht an Stelle 1) und werden neu
        nummeriert (1..k); die urspruengliche Mess-Nummer steht als
        "#n" in der Annotation."""
        # Reihenfolge = Reihenfolge der Shift+Clicks (self.marked ist eine Liste)
        marked = [i for i in self.marked if 0 <= i < len(self.history)]
        if not marked:
            messagebox.showinfo(
                "Save to PDF",
                "No points marked yet.\n\n"
                "Shift+Click a point in the plot to mark it (it turns "
                "orange), then press 'Save to PDF'.", parent=self.top)
            return
        note = self._pdf_note
        mode = str(self.get_mode())
        if mode not in PDF_MODE_STYLES:
            mode = "light"
        st = PDF_MODE_STYLES[mode]
        entries = [self.history[i] for i in marked]
        now = datetime.datetime.now()

        # V0.26 (Nutzer-Wunsch): QUERFORMAT (A4 landscape) - die Punkte
        # brauchen die Breite, die Annotationen stehen nebeneinander.
        fig = Figure(figsize=(11.69, 8.27), dpi=150, facecolor=st["bg"])  # A4 quer
        ax = fig.add_axes([0.08, 0.38, 0.88, 0.52])
        ax.set_facecolor(st["bg"])
        for side in ("top", "right", "left", "bottom"):
            ax.spines[side].set_color(st["edge"])
        ax.tick_params(colors=st["fg"])
        ax.grid(True, color=st["grid"], linewidth=0.6, alpha=0.6)

        # V0.26: neue Nummerierung 1..k in Auswahl-Reihenfolge
        xs = list(range(1, len(marked) + 1))
        ys = [float(e.get("conc", 0.0)) for e in entries]
        ds = [float(e.get("dconc", 0.0)) for e in entries]
        ax.errorbar(xs, ys, yerr=ds, fmt="o", color=st["marker"],
                    ecolor=st["marker"], markersize=8, markeredgecolor=st["edge"],
                    markeredgewidth=1.2, capsize=6, linewidth=1.6,
                    elinewidth=1.6, zorder=3)
        for pos, e, orig in zip(xs, entries, marked):
            y = float(e.get("conc", 0.0))
            d = float(e.get("dconc", 0.0))
            date = str(e.get("date", ""))
            if len(date) >= 16:
                short = f"{date[8:10]}.{date[5:7]}.{date[2:4]} {date[11:16]}"
            else:
                short = date
            ax.annotate(f"{e.get('name', '?')} - {e.get('nuclide', '?')}  "
                        f"(#{orig + 1})\n"
                        f"{short}\n"
                        f"C = {y:,.2f} +/- {d:,.2f} Bq/kg",
                        (pos, y), textcoords="offset points", xytext=(0, 14),
                        ha="center", va="bottom", fontsize=9, color=st["fg"])
        all_y = [v for pair in zip(ys, ds) for v in (pair[0] - pair[1],
                                                      pair[0] + pair[1])]
        pad = max(2.0, (max(all_y) - min(all_y)) * 0.25)
        ax.set_ylim(min(all_y) - pad, max(all_y) + pad)
        ax.set_xlim(min(xs) - 0.8, max(xs) + 0.8)
        ax.set_xticks(xs)
        ax.set_xticklabels([str(v) for v in xs], color=st["fg"])
        ax.set_xlabel("selected order (1 = first marked; #n = measurement number)",
                      color=st["fg"])
        ax.set_ylabel("activity concentration [Bq/kg]", color=st["fg"])
        ax.set_title("Marked measurements - activity concentrations (in selection order)\n"
                     f"Gamma-Ninja activity calculator - {now.strftime('%Y-%m-%d %H:%M')}"
                     f"  ({len(entries)} of {len(self.history)} measurements, "
                     f"mode: {mode})",
                     color=st["fg"], fontsize=13)

        # The free-text note, if the user wrote one: boxed under the plot.
        # V0.26 (Querformat): breitere Zeile (120 Zeichen), Box weiter links.
        if note:
            wrapped = textwrap.fill(note, 120)
            fig.text(0.08, 0.30, wrapped, fontsize=10, color=st["fg"],
                     ha="left", va="top",
                     bbox=dict(boxstyle="round,pad=0.7",
                               facecolor=st["note_fc"], edgecolor=st["note_ec"]))
        fig.text(0.08, 0.05,
                 "Created with the Gamma-Ninja activity calculator - "
                 "ROI counts are net counts; geometry identical to the "
                 "reference measurement assumed.",
                 fontsize=8, color=st["fg"], ha="left", va="center")

        os.makedirs(OUTPUT_DIR, exist_ok=True)
        path = filedialog.asksaveasfilename(
            parent=self.top,
            title="Save marked measurements as PDF",
            defaultextension=".pdf",
            filetypes=[("PDF", "*.pdf")],
            initialfile=f"gamma_ninja_calculator_{now.strftime('%Y-%m-%d_%H%M')}.pdf",
            initialdir=OUTPUT_DIR)
        if not path:
            return
        try:
            fig.savefig(path, dpi=150, facecolor=st["bg"])
        except (OSError, ValueError) as exc:
            messagebox.showerror("Save to PDF", f"Could not write:\n{path}\n{exc}", parent=self.top)
            return
        # 28.12. (Nutzer): the saved report opens right away.
        self._open_pdf(path)
        self._set_status(f"PDF written: {os.path.basename(path)} "
                         f"({len(entries)} marked point(s), mode {mode})")

    def _open_pdf(self, path: str) -> None:
        """28.12. (Nutzer): open the freshly saved PDF with the system
        viewer (macOS: open, Windows: startfile, Linux: xdg-open). A
        failing open never blocks the calculator - the file exists."""
        try:
            if sys.platform == "darwin":
                import subprocess
                subprocess.Popen(["open", path])
            elif sys.platform.startswith("win"):
                os.startfile(path)          # type: ignore[attr-defined]
            else:
                import subprocess
                subprocess.Popen(["xdg-open", path])
        except Exception:
            pass

    def _load_entry(self, index: int) -> None:
        """Click on a plot point: its values go back into the form."""
        if not (0 <= index < len(self.history)):
            return
        entry = self.history[index]
        self.selected = index
        self.samp_name.set(str(entry.get("name", "")))
        self.samp_mass.set(self._fmt(entry.get("mass_kg")))
        self.samp_counts.set(self._fmt(entry.get("roi_counts")))
        self.samp_time.set(self._fmt(entry.get("duration_s")))
        self.samp_err.set(self._fmt(entry.get("err_pct", "25")))
        nu = str(entry.get("nuclide", "")).strip()
        if nu:
            values = list(self.nuclide_box.cget("values"))
            if nu in values:
                self.nuclide_var.set(nu)
        # 28.12.: the point's values land in the form, but the result
        # updates on "Calculate" only.
        self._refresh_plot()
        self._set_status(f"loaded: {entry.get('name', '?')} "
                         f"({entry.get('date', '?')}) - Save adds it as a new measurement")

    # -------------------------------------------------------------- plot

    def _visible_window(self) -> Tuple[float, float]:
        n = len(self.history)
        if n <= POINTS_VISIBLE:
            return -0.7, n - 0.3 if n else 9.3
        # V0.35: get()[0] ist die DAUMEN-Position (0 .. 1-Daumenbreite);
        # sie wird auf die Scroll-Position (left) zurueckgerechnet, damit
        # Drag und Refresh dasselbe Bild ergeben.
        frac = self.hscroll.get()[0]
        width = POINTS_VISIBLE / float(n)          # Daumenbreite als Anteil
        span = n - POINTS_VISIBLE
        track = 1.0 - width
        left = (frac / track) * span if track > 1e-9 else 0.0
        # V0.31: Breite POINTS_VISIBLE - 0.2 (< 5) - so sind bei jeder
        # Scroll-Position maximal 5 ganzzahlige Punkte im Fenster (frueher
        # 5.4 breit: manche Positionen zeigten 6 Punkte).
        return left - 0.4, left + POINTS_VISIBLE - 0.6

    def _refresh_plot(self) -> None:
        self.ax.clear()
        self._style_axes()
        _h_in = float(self.fig.get_size_inches()[1])
        n = len(self.history)
        if n == 0:
            self.ax.text(0.5, 0.5, "no saved measurements yet",
                         transform=self.ax.transAxes, ha="center", va="center",
                         color=self.pal.get("muted", "#c0c0c0"))
        else:
            xs = list(range(n))
            ys = [float(e.get("conc", 0.0)) for e in self.history]
            ds = [float(e.get("dconc", 0.0)) for e in self.history]
            accent = self.pal.get("accent", "#90ee90")
            edge_sel = self.pal.get("warn_text", "#ff8f86")
            # error bars without markers of their own, markers on top so the
            # selected point can be drawn bigger / with its own edge colour
            self.ax.errorbar(xs, ys, yerr=ds, fmt="none", color=accent,
                             ecolor=accent, capsize=4, linewidth=1.2,
                             elinewidth=1.2, zorder=3)
            self.ax.scatter(xs, ys,
                            s=[150 if i == self.selected else 70 for i in xs],
                            c=accent,
                            edgecolors=[edge_sel if i == self.selected
                                        else accent for i in xs],
                            linewidths=[2.0 if i == self.selected else 0.8
                                        for i in xs],
                            zorder=4)
            # Annotations: name + nuclide + date. V0.30: alle Annotationen
            # UEBER den Punkten (vorher im Wechsel ueber/unter) - die unteren
            # ueberlagerten die X-Beschriftung, die der Nutzer abgeschnitten
            # sah. Der obere Rand (ylim-Pad + Figure-Rand) faengt sie auf.
            for i, e in enumerate(self.history):
                date = str(e.get("date", ""))
                # "2026-12-23 14:30" -> "23.12. 14:30"
                if len(date) >= 16:
                    short = f"{date[8:10]}.{date[5:7]}. {date[11:16]}"
                else:
                    short = date
                label = f"{e.get('name', '?')}\n{e.get('nuclide', '?')}  {short}"
                y = ys[i] + ds[i]
                self.ax.annotate(label, (xs[i], y),
                                 textcoords="offset points",
                                 xytext=(0, 6 if _h_in < 2.0 else 12),
                                 ha="center", va="bottom",
                                 fontsize=7.0 if _h_in < 2.0 else 7.5,
                                 color=self.pal.get("fg", "#f2f2f2"))
            all_y = [v for pair in zip(ys, ds) for v in (pair[0] - pair[1],
                                                          pair[0] + pair[1])]
            span = max(all_y) - min(all_y)
            # unten knapp (nur Fehlerbalken), oben gross (Annotationen)
            _pad_top = 0.18 if _h_in < 2.0 else 0.30
            self.ax.set_ylim(min(all_y) - max(1.0, span * 0.10),
                             max(all_y) + max(2.0, span * _pad_top))
            # V0.33: Shift+Click-marked points in their own colour, on top of
            # the normal drawing (error bars + markers re-drawn in MARK_COLOR).
            mk = [i for i in self.marked if 0 <= i < n]
            if mk:
                mx = [xs[i] for i in mk]
                my = [ys[i] for i in mk]
                md = [ds[i] for i in mk]
                self.ax.errorbar(mx, my, yerr=md, fmt="none", color=MARK_COLOR,
                                 ecolor=MARK_COLOR, capsize=5, linewidth=1.6,
                                 elinewidth=1.6, zorder=5)
                self.ax.scatter(mx, my, s=170, c=MARK_COLOR,
                                edgecolors="#ffffff", linewidths=1.2, zorder=6)
            # V0.26 (Nutzer-Bug): der Auswahl-Ring (roter Kreis) wurde von der
            # orangen Markierungs-Zeichnung ueberdeckt, wenn der gewaehlte
            # Punkt bereits markiert war. Der Ring wird jetzt ZULETZT mit
            # hoechstem zorder gezeichnet - sichtbar auf jedem Punkt.
            if self.selected is not None and 0 <= self.selected < n:
                self.ax.scatter([xs[self.selected]], [ys[self.selected]],
                                s=320, facecolors="none",
                                edgecolors=self.pal.get("warn_text", "#ff8f86"),
                                linewidths=2.2, zorder=9)
            # V0.31: Ticks ERST, Grenzen ZULETZT. set_xticks() mit Positionen
            # ausserhalb der aktuellen Ansicht dehnt die x-Achse bis zur
            # letzten Tick-Position (Matplotlib-Verhalten) und hat das
            # Scrollfenster damit wieder aufgehoeben (Nutzer sah alle 8
            # Punkte). set_xlim als letzter Aufruf gewinnt immer.
            self.ax.set_xticks(xs)
            self.ax.set_xticklabels([str(i + 1) for i in xs], fontsize=7.5)
            lo, hi = self._visible_window()
            self.ax.set_xlim(lo, hi)
        self.fig.canvas.draw_idle()
        # V0.35: den Canvas-Scrollbalken auf die aktuelle Ansicht stellen
        self._sync_scrollbar()

    def _sync_scrollbar(self) -> None:
        """Stellt den Daumen des Canvas-Scrollbalkens auf das aktuelle
        Plot-Fenster (kein Callback zurueck - keine Endlosschleife).
        V0.35: Daumenbreite = POINTS_VISIBLE/n; die Position laeuft von 0
        bis 1-Breite, damit der Daumen nie aus der Leiste ragt."""
        n = len(self.history)
        if n <= POINTS_VISIBLE:
            self.hscroll.set(0.0, 1.0)      # nichts zu scrollen
            return
        travel = float(n - POINTS_VISIBLE)
        lo, _hi = self.ax.get_xlim()
        left = max(0.0, min(travel, float(lo) + 0.4))
        width = POINTS_VISIBLE / float(n)
        pos = (left / travel) * (1.0 - width) if travel > 0 else 0.0
        pos = max(0.0, min(1.0 - width, pos))
        self.hscroll.set(pos, pos + width)

    def _on_hscroll(self, origin: str, fraction: float) -> None:
        n = len(self.history)
        if n <= POINTS_VISIBLE:
            return
        width = POINTS_VISIBLE / float(n)
        track = 1.0 - width
        # fraction = Daumen-Position (0 .. 1-Breite); auf left abbilden
        frac = max(0.0, min(track, float(fraction))) if track > 1e-9 else 0.0
        left = (frac / track) * (n - POINTS_VISIBLE) if track > 1e-9 else 0.0
        # gleiche Breite wie _visible_window: maximal 5 Punkte sichtbar
        self.ax.set_xlim(left - 0.4, left + POINTS_VISIBLE - 0.6)
        self.fig.canvas.draw_idle()
        # Daumen mitziehen (ohne Rueckruf in _on_hscroll)
        self._sync_scrollbar()

    def _on_plot_click(self, event) -> None:
        if event.inaxes is not self.ax or not self.history:
            return
        # nearest point in x (indices), tolerance half a slot
        idx = int(round(event.xdata))
        if not (0 <= idx < len(self.history)) or abs(event.xdata - idx) > 0.5:
            return
        # V0.33: Shift+Click toggles the PDF mark instead of loading data.
        # V0.26: the mark list keeps the selection ORDER (the PDF numbers the
        # marked points 1..k in this order).
        if getattr(event, "key", None) == "shift":
            if idx in self.marked:
                self.marked.remove(idx)
            else:
                self.marked.append(idx)
            self._refresh_plot()
            self._set_status(f"{len(self.marked)} point(s) marked for the PDF "
                             f"(Shift+Click toggles)")
            return
        self._load_entry(idx)

    # ------------------------------------------------------------- window

    def _set_status(self, text: str) -> None:
        self.status_label.configure(text=text)

    def _close(self) -> None:
        self._save_reference()
        try:
            self.top.destroy()
        except tk.TclError:
            pass
        if self.on_close is not None:
            try:
                self.on_close()
            except Exception:
                pass