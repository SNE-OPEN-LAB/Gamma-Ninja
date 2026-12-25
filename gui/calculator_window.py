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
set in the folder calculator_refs next to this file; editing means load,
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
DATA_PATH = os.path.join(HERE, "calculator.json")
# Named reference sets (V0.26): one JSON file per reference, saved/loaded/
# edited/deleted from the reference section with the user's file name.
REFS_DIR = os.path.join(HERE, "calculator_refs")
# Default folder for "Save to PDF" (V0.33) - the same OUTPUT the engine uses.
OUTPUT_DIR = os.path.join(os.path.dirname(HERE), "OUTPUT")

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
        self.top.title("Activity calculator - Bq/kg")
        try:
            self.top.configure(background=self.pal.get("panel", "#1e1e1e"))
        except tk.TclError:
            pass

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
        # --- plot + horizontal scroll bar -----------------------------------
        self._build_plot()

        self._recalc()
        self._refresh_plot()
        # V0.34: wenn das Fensterhoehe + alles andere hoeher ist als der
        # nutzbare Bildschirm, wird der Plot verkleinert - der Scrollbalken
        # muss immer sichtbar bleiben (Nutzer: "Scrollbar ganz unten ist weg").
        self._fit_to_screen()
        self.top.protocol("WM_DELETE_WINDOW", self._close)

    def _fit_to_screen(self) -> None:
        """Shrinks the plot figure so the whole window (scroll bar included)
        fits the usable screen area. No-op when there is room."""
        try:
            self.top.update_idletasks()
            screen_h = int(self.top.winfo_screenheight())
            canvas_widget = self.canvas.get_tk_widget()
            canvas_h = int(canvas_widget.winfo_reqheight())
            total_h = int(self.top.winfo_reqheight())
            chrome = max(0, total_h - canvas_h)     # everything but the plot
            avail = screen_h - 90 - chrome          # menue + fensterrand + padding
            avail = max(200, min(avail, canvas_h))
            cur_h_px = canvas_h
            if cur_h_px > avail:
                new_in = max(2.0, avail / 100.0)
                self.fig.set_size_inches(float(self.fig.get_size_inches()[0]),
                                         new_in)
                # das Tk-Widget dem neuen Figure-Format folgen lassen
                canvas_widget.configure(width=int(canvas_widget.winfo_reqwidth()),
                                        height=int(new_in * 100))
                self.fig.canvas.draw_idle()
        except (tk.TclError, ValueError, AttributeError):
            pass

    # ------------------------------------------------------------------ UI

    def _build_header(self) -> None:
        pal = self.pal
        head = ttk.Frame(self.top)
        head.pack(fill="x", padx=8, pady=(8, 2))
        ttk.Label(head, text="Nuclide:").pack(side="left")
        self.nuclide_var = tk.StringVar(value=self._initial_nuclide())
        values = [sym for _k, sym in self._nuclides()]
        self.nuclide_box = ttk.Combobox(head, textvariable=self.nuclide_var,
                                        values=values, width=10, state="readonly")
        self.nuclide_box.pack(side="left", padx=(6, 0))

        # The geometry warning - the whole calculation depends on it.
        warn = tk.Label(self.top,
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
        sec = ttk.LabelFrame(self.top, text="1 · Reference (calibration)")
        sec.pack(fill="x", padx=8, pady=(4, 4))

        # V0.26: named reference sets - the values below are kept in one file
        # per name (folder calculator_refs), saved/loaded/edited/deleted here.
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
        """Write the current reference values under the given file name."""
        raw = self.ref_name_var.get().strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Please type a file name for the reference "
                                   "first (e.g. 'Cs137_Marinelli').")
            return
        path = self._ref_path(raw)
        if os.path.exists(path) and not messagebox.askyesno(
                "Reference", f"'{os.path.basename(path)}' already exists.\nOverwrite?"):
            return
        try:
            os.makedirs(REFS_DIR, exist_ok=True)
            data = {"name": os.path.basename(path)[:-5],
                    "saved": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                    "reference": self._reference_dict()}
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=1)
        except OSError as exc:
            messagebox.showerror("Reference", f"Could not save:\n{path}\n{exc}")
            return
        self.ref_name_var.set(os.path.basename(path)[:-5])
        self.last_ref_name = os.path.basename(path)[:-5]
        self._save_reference()          # also refresh the auto-save copy
        self._refresh_ref_list()
        self._set_status(f"reference saved: {os.path.basename(path)}")

    def _load_reference_file(self) -> None:
        """Read a saved reference set into the form."""
        raw = self.ref_name_var.get().strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Pick a reference set from the list or type "
                                   "its file name.")
            return
        path = self._ref_path(raw)
        if not os.path.isfile(path):
            messagebox.showwarning("Reference",
                                   f"No reference file found:\n{path}")
            return
        try:
            with open(path, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError) as exc:
            messagebox.showerror("Reference", f"Could not read:\n{path}\n{exc}")
            return
        ref = data.get("reference") if isinstance(data, dict) else None
        if not isinstance(ref, dict):
            messagebox.showerror("Reference", f"File has no reference data:\n{path}")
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
        self._recalc()
        self._set_status(f"reference loaded: {os.path.basename(path)}"
                         + (f"  (saved {data.get('saved', '?')})"
                            if data.get("saved") else ""))

    def _delete_reference_file(self) -> None:
        raw = self.ref_name_var.get().strip()
        if not raw:
            messagebox.showwarning("Reference",
                                   "Pick a reference set from the list first.")
            return
        path = self._ref_path(raw)
        if not os.path.isfile(path):
            messagebox.showwarning("Reference",
                                   f"No reference file found:\n{path}")
            return
        if not messagebox.askyesno("Reference",
                                   f"Delete reference '{os.path.basename(path)}'?"):
            return
        try:
            os.remove(path)
        except OSError as exc:
            messagebox.showerror("Reference", f"Could not delete:\n{path}\n{exc}")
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
        sec = ttk.LabelFrame(self.top, text="2 · Sample")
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
        for var in (self.samp_mass, self.samp_counts, self.samp_time, self.samp_err):
            var.trace_add("write", lambda *_a: self._recalc())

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
        sec = ttk.LabelFrame(self.top, text="Result")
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
        self.res_conc.pack(anchor="w", padx=8, pady=(0, 6))

        # V0.33: note box - the text (if not empty) goes into the PDF.
        # V0.34: 3 -> 2 Zeilen - jeder Pixel im Fenster zaehlt, damit der
        # Scrollbalken unten nicht aus dem Bildschirm faellt.
        note_frame = ttk.LabelFrame(self.top, text="Note for the PDF (optional, free text)")
        note_frame.pack(fill="x", padx=8, pady=4)
        self.note_text = tk.Text(note_frame, height=2, wrap="word",
                                 background=pal.get("field", "#161616"),
                                 foreground=pal.get("fg", "#f2f2f2"),
                                 insertbackground=pal.get("fg", "#f2f2f2"),
                                 selectbackground=pal.get("select", "#28425c"),
                                 relief="flat", padx=6, pady=4,
                                 font=("Helvetica", 10))
        self.note_text.pack(fill="x", padx=6, pady=(4, 6))

        btns = ttk.Frame(self.top)
        btns.pack(fill="x", padx=8, pady=(2, 6))
        GNButton(btns, text="Save", command=self._save_sample).pack(side="left")
        self.delete_button = GNButton(btns, text="Delete",
                                        command=self._delete_selected)
        self.delete_button.pack(side="left", padx=(6, 0))
        # V0.33: exports the Shift+Click-marked points (+ note) as PDF.
        GNButton(btns, text="Save to PDF",
                   command=self._save_pdf).pack(side="left", padx=(6, 0))
        self.status_label = tk.Label(btns, text="", anchor="w",
                                     background=self.pal.get("panel", "#1e1e1e"),
                                     foreground=self.pal.get("muted", "#c0c0c0"),
                                     font=("Helvetica", 9))
        self.status_label.pack(side="left", padx=10)

    def _build_plot(self) -> None:
        pal = self.pal
        frame = ttk.Frame(self.top)
        # V0.30 (Nutzer-Wunsch): der Plot sitzt ganz unten im Fenster und
        # bekommt echte Raender (subplots_adjust): unten fuer die
        # Beschriftung, oben fuer Titel + die Punkt-Annotationen.
        # V0.34 (Nutzer: "Scrollbar ganz unten ist weg"): Hoehe 3.4 -> 3.0
        # Zoll - das ganze Fenster war 1046 px hoch und auf vielen
        # Bildschirmen hoeher als der nutzbare Bereich; der unternste Balken
        # fiel raus. _fit_to_screen shrumpft zusaetzlich, wenn es enger wird.
        frame.pack(fill="both", expand=True, padx=8, pady=(0, 8))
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
        self.ax.set_title("Saved measurements - click: load  ·  Shift+Click: "
                          "mark for PDF (orange)", color=fg)
        self.ax.set_xlabel("measurement (oldest -> newest)")
        self.ax.set_ylabel("activity concentration [Bq/kg]")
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

    def _reference_dict(self) -> dict:
        return {
            "conc_bq_kg": _num(self.ref_conc.get()),
            "mass_kg": _num(self.ref_mass.get()),
            "roi_counts": _num(self.ref_counts.get()),
            "duration_s": _num(self.ref_time.get()),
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

    def _recalc(self) -> None:
        """Live update of CF + result labels (no history change)."""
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

    def _save_sample(self) -> None:
        vals = self._sample_values()
        if vals is None:
            messagebox.showwarning(
                "Activity calculator",
                "Sample data incomplete or invalid:\n"
                "- reference must be complete and positive\n"
                "- net mass > 0, ROI counts >= 0, measuring time > 0, "
                "uncertainty in %\n\n"
                "ROI counts are net counts (background subtracted).")
            return
        if self._calibration_factor() is None:
            return
        _cf, activity, conc, d, err = vals
        name = self.samp_name.get().strip() or "Sample"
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
        }
        self.history.append(entry)
        self.selected = len(self.history) - 1
        self._write_data()
        self._refresh_plot()
        # jump to the newest point (plot + canvas scroll bar to the right end)
        # V0.35: ueber _on_hscroll - das zieht auch den Daumen des
        # Canvas-Scrollbalkens mit (set() allein zeichnet nur den Daumen).
        if len(self.history) > POINTS_VISIBLE:
            self._on_hscroll("moveto", 1.0)
        self._set_status(f"saved: {entry['date']}  {name}  {entry['nuclide']}")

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
                "orange), then press 'Save to PDF'.")
            return
        note = self.note_text.get("1.0", "end").strip()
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
            messagebox.showerror("Save to PDF", f"Could not write:\n{path}\n{exc}")
            return
        self._set_status(f"PDF written: {os.path.basename(path)} "
                         f"({len(entries)} marked point(s), mode {mode})")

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
        self._recalc()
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
                                 xytext=(0, 12),
                                 ha="center", va="bottom",
                                 fontsize=7.5,
                                 color=self.pal.get("fg", "#f2f2f2"))
            all_y = [v for pair in zip(ys, ds) for v in (pair[0] - pair[1],
                                                          pair[0] + pair[1])]
            span = max(all_y) - min(all_y)
            # unten knapp (nur Fehlerbalken), oben gross (Annotationen)
            self.ax.set_ylim(min(all_y) - max(1.0, span * 0.10),
                             max(all_y) + max(2.0, span * 0.30))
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