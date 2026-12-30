#!/usr/bin/env python3
"""
hard_subtract_gui.py - graphical interface for hard_subtract.py

Usage:
  1. Put the spectra into the INPUT folder. Any two .csv files work - the one
     with more total counts is used as the sample, the other as the background
     ("Swap roles" reverses that). Names sample.csv / background.csv (case
     insensitive) still decide the roles. Button "Open INPUT folder".
  2. Pick a decay chain (none / Th232 / U238 / U235, variant selectable).
  3. Pick single nuclides in the list (multi-select with Ctrl/Shift).
  4. Smoothing: 5, 15, 30, 45, 60, 120 or none.
  5. Plot ranges: default 0-1000 / 1000-2000 / 2000-3000 keV, custom ranges
     can be added, unwanted ones removed. "Log-scale views" (same section)
     adds one extra PDF page per view - the full range and every range listed
     - with a logarithmic counts axis; the linear pages stay as they are.
  6. "Run analysis" - result: PDF in the OUTPUT folder (opened right away),
     preview of the PDF pages in the window, log below it.
  6b. "Auto Detect" (next to "Run analysis") - no entry needed anywhere: the
      engine lists every local maximum of the net spectrum (net counts smoothed
      with 30 bins), numbers them NA1, NA2, NA3 ..., marks them in the spectrum
      plot and works through them in a fixed order: first every NA peak against
      the decay chains (a series is a fingerprint) - a peak score above 70 is a
      chain match, below it the peak reads "no chain match found" - and only
      then the peaks the chains did not explain, one by one, against the single
      nuclides (again score above 70). No calibration, no ROI, no FWHM
      evaluation, no fit: Auto Detect indicates and selects nothing. Its tables
      go into the result PDF ("Auto Detect 1..4", 3b for the patterns) and into
      OUTPUT/auto_detect.csv; the panel lists the candidates and "use" puts one
      of them into sections 2 and 3 for a normal analysis.

The engine (hard_subtract.py) is called unchanged; all interactive
console prompts are replaced by the values from this form.
"""

from __future__ import annotations

import bisect
import builtins
import importlib.util
import io
import json
import math
import os
import re
import queue
import shutil
import subprocess
import sys
import threading
import time
import traceback
import webbrowser
from typing import Any, Dict, List, Optional, Tuple

import tkinter as tk
from tkinter import ttk, messagebox, simpledialog

from PIL import Image, ImageFilter, ImageTk

HERE = os.path.dirname(os.path.abspath(__file__))

if HERE not in sys.path:
    sys.path.insert(0, HERE)
# 25.12.2026: runder Button aus dem gemeinsamen Modul (gn_button.py) -
# nutzt jetzt auch das Kalkulator-Fenster.
# 26.12.2026 (Nutzer-Bug): gn_set_theme_background - der Button-Hintergrund
# folgt der Palette (kein weisser Rand auf Windows, kein dunkelgrauer auf
# macOS mehr um die runden Buttons).
from gn_button import (GNButton, _gn_font,  # noqa: E402
                       _GN_PAD_X, _GN_SCALE, gn_set_theme_background)
ROOT = os.path.dirname(HERE)
ENGINE_PATH = os.path.join(ROOT, "hard_subtract.py")
INPUT_DIR = os.path.join(ROOT, "INPUT")
OUTPUT_DIR = os.path.join(ROOT, "OUTPUT")
PREVIEW_DIR = os.path.join(HERE, "_preview")
# 25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): Ordner fuer automatisch
# gespeicherte Netto-Spektren der interaktiven Sessions (Name + Zeitstempel),
# aus dem das interaktive Fenster Spektren als Zusatz-Kurven laden kann.
HISTORY_DIR = os.path.join(ROOT, "Net Spectra History")
# Maximal Anzahl zusaetzlich uebereinander darstellbarer historischer Spektren
# (Nutzer-Vorgabe: "theoretisch 30 Spektren uebereinander, maximal").
MAX_OVERLAY_SPECTRA = 30
# V0.26: Decay-Scheme-Schnellansicht - hier entstehen die PNG-Zwischendateien
# des Viewers (Laufzeit-Daten, wie _preview).
SCHEME_VIEW_DIR = os.path.join(HERE, "_scheme_viewer")
# ReadMe as plain text, opened inside the window (Help > ReadMe). It sits next
# to the program so it travels with the project folder.
README_PATH = os.path.join(ROOT, "README.txt")
# The project's public repository - the Help button links to it for updates.
GITHUB_URL = "https://github.com/SNE-OPEN-LAB/Gamma-Ninja"

# Running version of the app, shown small in the bottom-right corner of the
# window and in the ReadMe window. Every further change of the interface gets the
# next number: 0.1 -> 0.2 -> 0.3 ... (a bigger change bumps the whole number).
# The matching note for each number is kept in the development diary
# (App_Hinweise.txt, German), which stays out of this repository.
APP_VERSION = "0.31"
APP_VERSION_LABEL = f"V{APP_VERSION}"

# Quality of the page preview inside the window. The pages are exported clearly
# bigger than the preview area and then scaled down with LANCZOS plus a light
# unsharp mask: Tk shows an image one pixel per screen point, so on a Retina /
# scaled display every preview pixel is enlarged again - a plain 1:1 export looks
# soft and the small plot text turns pixelated.
PREVIEW_DPI = 220
PREVIEW_SHARPEN_RADIUS = 1.3
PREVIEW_SHARPEN_PERCENT = 85
PREVIEW_SHARPEN_THRESHOLD = 2

# Preview zoom and the "Full size" window. One preview pixel per screen point is
# a hard limit of Tk, so the only way to give a page more preview pixels is to
# give the page more screen points: the "Full size" window uses the whole screen
# (about 1.7 times the field in the window) and the zoom levels show a part of
# the page taken from the full export instead of squeezing the whole page into
# the field. The export is generated with PREVIEW_ZOOM_1TO1 times the width of
# the preview field, so that this zoom level uses one export pixel per preview
# pixel (no interpolation at all).
PREVIEW_ZOOM_STEPS = ("Fit", "150 %", "200 %", "300 %")
PREVIEW_ZOOM_FACTORS = {"Fit": 0.0, "150 %": 1.5, "200 %": 2.0, "300 %": 3.0}
PREVIEW_ZOOM_1TO1 = 2.6
PREVIEW_DPI_MAX = 400
PREVIEW_MAX_PIXEL_HEIGHT = 3200   # ceiling for very tall pages (report pages)
# A Tk picture also decides how much space its widget asks for. If the preview
# picture were as big as its field, the field would ask for a little more at
# every render and would slowly push the log out of the window - the picture
# therefore stays PREVIEW_FIELD_MARGIN points smaller than the field.
PREVIEW_FIELD_MARGIN = 16
PREVIEW_SCROLL_BAR = 17       # width/height of the pan scrollbars
PREVIEW_PAN_STEP = 0.06       # one mouse wheel click, in fractions of the page
WHEEL_FORM_STEP_PX = 30       # one wheel click over the form: how far it moves
SETTINGS_PATH = os.path.join(HERE, "gui_settings.json")
# Two image sets are kept in AppIcon/: the current one first, the older one as a
# fallback. So the window works even if only the older picture is present.
HEADER_PATHS = (os.path.join(ROOT, "AppIcon", "SNE_BANNER.jpg"),
                os.path.join(ROOT, "AppIcon", "HEADER.png"))
HEADER_PATH = next((p for p in HEADER_PATHS if os.path.isfile(p)), HEADER_PATHS[0])

# Title banner at the top of the window (AppIcon/SNE_BANNER.jpg, 3009x640, 4.7:1
# - seal on the left, word mark right of it). The picture is used whole, nothing
# of it is cut away. The height grows a little with the window width but stays a
# compact strip; the short description fills the space right of the picture.
HEADER_DIVISOR = 18
HEADER_MIN_H = 40
HEADER_MAX_H = 72
HEADER_CACHE_MAX = 24

# Short description of the app, shown in the free space right of the banner
# artwork (same strip, above the output window). Kept as constants so the
# wording can be changed in one place.
HEADER_CAPTION_TITLE = "Razorblade fast gamma spectra analysis tool"
HEADER_CAPTION_BODY = (
    "a) hard background subtraction from the sample    "
    "b) fast analysis of the usual suspects: decay chains and single nuclides\n"
    "INSTRUCTION: both spectra have to be placed in the INPUT folder"
)
HEADER_CAPTION_TITLE_FONT = ("Helvetica", 10, "bold")
HEADER_CAPTION_BODY_FONT = ("Helvetica", 9)
HEADER_CAPTION_PAD = 14          # gap between the banner image and the text
HEADER_CAPTION_MIN_WRAP = 280    # narrowest text column before it stops shrinking
HEADER_CAPTION_MAX_WRAP = 820

# The round SNE page seal that used to sit at the top left of every PDF page
# was removed on the user's wish (12.12.2026): the pages carry no picture
# anymore. PDF_PAGE_DPI stays - the pages are written at this resolution.
PDF_PAGE_DPI = 400            # dpi used when a page is written into the PDF

# Window palettes. Dark mode mirrors the window (white -> black, black text ->
# white) and is passed to the engine as --dark so the PDF/plots mirror as well.
THEME_LIGHT = {
    "panel": "#ececec", "bg": "#ffffff", "field": "#ffffff", "border": "#b8b8b8",
    "fg": "#111111", "muted": "#555555", "accent": "#1f77b4", "button": "#e2e2e2",
    "select": "#d5e6f7", "preview": "#f2f2f2", "preview_frame": "#ffffff",
    "log_bg": "#ffffff", "log_fg": "#111111", "trough": "#d8d8d8",
    "ok_text": "#1a4a8a", "warn_text": "#b00020",
}
THEME_DARK = {
    "panel": "#1e1e1e", "bg": "#101010", "field": "#161616", "border": "#4a4a4a",
    "fg": "#f2f2f2", "muted": "#c0c0c0", "accent": "#90ee90", "button": "#2c2c2c",
    "select": "#28425c", "preview": "#000000", "preview_frame": "#101010",
    "log_bg": "#000000", "log_fg": "#ffffff", "trough": "#101010",
    "ok_text": "#1a4a8a", "warn_text": "#b00020",
}
# Matrix mode (V0.23): black background, glowing green - like the old
# ImpulseQT terminal look. Only the STRUCTURE is recoloured; the functional
# colours (NA marks, chain ticks, calibration rings, list selection meaning)
# keep their dark-palette values so every legend stays truthful.
THEME_MATRIX = {
    "panel": "#000000", "bg": "#000000", "field": "#001a00",
    "border": "#00aa44", "fg": "#00ff66", "muted": "#00cc55",
    "accent": "#66ff99", "button": "#002200", "select": "#005522",
    "preview": "#000000", "preview_frame": "#000000",
    "log_bg": "#000000", "log_fg": "#00ff66", "trough": "#001a00",
    "ok_text": "#66ff99", "warn_text": "#ff5544",
}
# Light output mode, but the macOS window itself is drawn in dark appearance
# (aqua system colours): the lists, the log and the empty areas beside the form
# then follow the dark window - dark grey fields with white text - instead of
# forcing white boxes with dark grey text on it. The page preview (the "output
# window") is deliberately NOT listed here and stays light, as before.
# 22.12.2026: NICHT mehr benutzt - die GUI ist seit dem Nutzer-Wunsch in
# allen Modus dunkel (siehe _palette()); die Konstante bleibt als Doku stehen.
THEME_LIGHT_ON_DARK_WINDOW = {
    "panel": "#1e1e1e", "bg": "#1e1e1e", "field": "#2b2b2b", "border": "#4a4a4a",
    "fg": "#f2f2f2", "muted": "#c8c8c8", "select": "#2f5f8f",
    "log_bg": "#242424", "log_fg": "#f2f2f2",
    "ok_text": "#8ec7ff", "warn_text": "#ff8f86",
}

# Buttons in dark output mode: they keep the look of the light mode buttons and
# do not mirror the dark palette.
# Reason for the earlier bulky look: dark output restyles the window with the
# 'clam' theme (aqua, the macOS look of light mode, cannot be recoloured), and
# the clam defaults give a 2 px bevel, 5 px padding and a face in the colour of
# the panel - only a grey frame stays visible. Now: 1 px outline, the inner
# padding of the native buttons and a face that reads as a button.
# Measured on the native buttons ('Open INPUT folder'): aqua 155 x 28 px,
# these settings 153 x 28 px.
DARK_BUTTON_STYLE = "auto"     # "auto" = like the buttons of light mode (see below),
                               # or force "native" (grey face) / "light" (bright face)
DARK_BUTTON_PADDING = (16, 3)  # left/right, top/bottom - the metrics of the native buttons
DARK_BUTTON_COLORS: Dict[str, Dict[str, str]] = {
    # macOS draws the window dark: there the light mode buttons are grey with white text.
    "native": {"face": "#4a4a4a", "text": "#ffffff", "edge": "#6f6f6f",
               "hover": "#585858", "pressed": "#383838",
               "off_face": "#2c2c2c", "off_text": "#858585"},
    # macOS draws the window light: there the light mode buttons are bright with dark text.
    "light":  {"face": "#e4e4e4", "text": "#111111", "edge": "#a9a9a9",
               "hover": "#f2f2f2", "pressed": "#d0d0d0",
               "off_face": "#c8c8c8", "off_text": "#858585"},
}


def window_shows_dark(root: "tk.Misc") -> bool:
    """True when macOS draws the window itself in dark appearance (aqua colours)."""
    try:
        raw = root.tk.call("winfo", "rgb", str(root), "systemWindowBackgroundColor")
        red, green, blue = (int(value) for value in str(raw).split())
    except (tk.TclError, ValueError):
        return False
    return (red + green + blue) / 3.0 < 32768.0


COMPTON_MODES = ("robust", "sensitive")

# 19.12. (Nutzer-Wunsch): Farb-Dots fuer die drei Analyse-Modi - Gruen =
# Interactive Mode, Orange = Manual Overlay, Rot = Auto Detect. Ein Dot vor
# jedem Startknopf in der "Analysis Options"-Box; in den Sektionen 2-6 steht
# hinter der Relevant-Hinzeil die Dot-Reihenfolge der Modi, fuer die die
# Sektion gilt.
MODE_DOT_GREEN = "#22aa22"
MODE_DOT_ORANGE = "#ff8800"
MODE_DOT_RED = "#dd2222"


def _mode_dot(parent, color: str, size: int = 18) -> ttk.Label:
    """Kleiner kreisruender Farbpunkt (schwarzer Kreis U+25CF in Mode-Farbe).
    19.12. (Nutzer-Wunsch): Doppelt so gross wie anfangs (9 -> 18)."""
    return ttk.Label(parent, text="\u25CF", foreground=color,
                     font=("Helvetica", size, "bold"))


def _mode_relevance_note(parent_frame, text: str, mode_colors=()) -> None:
    """19.12. (Nutzer-Wunsch): kleine graue Zeile in einer Sektion, die sagt,
    fuer welchen Analyse-Modus die Sektion relevant ist (Manual Overlay /
    Auto Detect / Interactive Mode) - und die Farb-Dots der Modi dahinter."""
    row = ttk.Frame(parent_frame)
    row.pack(anchor="w", padx=8, pady=(2, 0))
    ttk.Label(row, text=text, foreground="#555555",
              font=("Helvetica", 8, "italic")).pack(side="left")
    for color in mode_colors:
        _mode_dot(row, color, size=16).pack(side="left", padx=(4, 0))


# 22.12. (Nutzer-Wunsch): Checkboxen im linken Menue sollen ihren Text nicht
# abschneiden, sondern umbrechen. ttk.Checkbutton kann das nicht (kein
# wraplength) -> tk.Checkbutton, moeglichst flach gestylt (ohne Rahmen).
CHECK_WRAP_WIDTH = 360


SMOOTH_CHOICES: List[Optional[int]] = [5, 15, 30, 45, 60, 120]
DEFAULT_SMOOTH: Optional[int] = 30

# Nutzer-Regel 12.12.2026: eigene Farbe fuer die Geschwister-Linien-Hinweise im
# interaktiven Modus (uebrige Linien des gewaehlten Nuklids, nur solange das
# Auswahlfenster offen ist). Fuchsia - unverkennbar zu allen Palette-Farben.
INTERACTIVE_HINT_COLOR = "#d946ef"


def _ibox_trace(msg: str) -> None:
    """Nutzer-Hilfe 12.12.: Diagnose-Trace fuer die interaktiven Gesten -
    schreibt jede Press/Motion/Release-Entscheidung in gui/box_debug.log,
    damit ein nicht sichtbares Auswahl-Rechteck eingegrenzt werden kann."""
    try:
        import os
        import time
        if not os.environ.get("GAMMA_IBOX_DEBUG"):
            return   # Diagnose-Trace nur mit gesetzter Umgebung veroeffentlicht
        p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "box_debug.log")
        with open(p, "a") as fh:
            fh.write(f"{time.strftime('%H:%M:%S')} {msg}\n")
    except OSError:
        pass
DEFAULT_RANGES: List[Tuple[float, float]] = [(0.0, 1000.0), (1000.0, 2000.0), (2000.0, 3000.0)]
MAX_LOG_CHARS = 120_000

# Chain heads without gamma lines of their own (their NUCLIDES entry lists
# daughter lines only) - not offered as single nuclides in the GUI.
SINGLE_NUCLIDE_EXCLUDE = ("th232", "u238")
# Reference entries that are X-ray lines (not gamma lines) - labelled so the
# list is not mistaken for a nuclide's gamma emission.
REFERENCE_TAGS = {"lux": "Lu K X-rays"}

# What the engine does with every nuclide selected in section 3 (panel "3b").
# The two tick boxes 'calibrate' and 'ROI/FWHM' map onto four engine roles:
#   full    : calibrate + ROI/FWHM  (peak search, ROI/FWHM, peaks correct axis)
#   anchor  : calibrate only        (peak search feeds the axis fit, NO ROI/FWHM)
#   roi     : ROI/FWHM only         (peak search + ROI/FWHM, axis NOT calibrated)
#   overlay : neither               (lines drawn only, no peak search, no ROI)
# Default without a decay chain: full. With a decay chain: overlay (the chain
# calibrates the axis). 'calibrate' and 'ROI/FWHM' are independent (user request
# 11.12.2026): a nuclide can calibrate the axis without any ROI/FWHM evaluation.
NUCLIDE_ROLE_CHOICES = ("full", "anchor", "roi", "overlay")

# The two chem-sptd uranium variants may be analysed in one run (chemically separated
# sample: both series are present, together they anchor the energy axis).
COMBINABLE_CHAINS = ("u238", "u235")
COMBINE_VARIANT = "chemsptd"
# How many suggestions the auto mode lists in the window (engine cap: 26).
AUTO_VARIANT_COUNT = 4
NUCLIDE_ROLE_LABELS_EN = {
    "full": "calibrates + ROI/FWHM",
    "anchor": "calibration anchor only (no ROI/FWHM)",
    "roi": "ROI/FWHM only",
    "overlay": "overlay only",
}


MONO_FONT = ("Menlo", 10)
UI_FONT = ("Helvetica", 11)


# ---------------------------------------------------------------------------
# Engine hook
# ---------------------------------------------------------------------------

def load_engine():
    if not os.path.isfile(ENGINE_PATH):
        raise SystemExit(f"Engine not found: {ENGINE_PATH}")
    spec = importlib.util.spec_from_file_location("hard_subtract_engine", ENGINE_PATH)
    if spec is None or spec.loader is None:
        raise SystemExit("Engine could not be loaded.")
    module = importlib.util.module_from_spec(spec)
    sys.modules["hard_subtract_engine"] = module
    spec.loader.exec_module(module)
    return module


class QueueStream:
    """Engine stdout/stderr of a run -> log queue (no widget access)."""

    def __init__(self, put) -> None:
        self._put = put
        self._buf = ""

    def write(self, text: str) -> int:
        if not text:
            return 0
        self._buf += text
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            self._put(("log", line))
        return len(text)

    def flush(self) -> None:
        if self._buf:
            self._put(("log", self._buf))
            self._buf = ""

    def isatty(self) -> bool:
        return False


def page_label(fig, index: int) -> str:
    """Readable name of a PDF/preview page, as far as the figure allows."""
    try:
        for ax in getattr(fig, "axes", []):
            # Der Plot-Titel steht links ueber dem Spektrum (loc="left"); dann
            # sitzt er im linken Titel-Kuenstler und ax.get_title() ist leer.
            title = ""
            for cand in (ax.get_title(), getattr(ax, "_left_title", None),
                         getattr(ax, "_right_title", None)):
                txt = str(getattr(cand, "get_text", lambda: cand)() or "").strip()
                if txt:
                    title = txt
                    break
            if title:
                first = title.split("\n")[0].strip()
                if first.lower().startswith("auto detect"):
                    # Table pages of Auto Detect: the block name plus its own
                    # page marker is the whole title - no range note, no zoom.
                    return first if len(first) <= 70 else first[:67] + "..."
                base = first.split("  (")[0].strip() or first
                match = re.search(r"\[Zoom [^\]]*\]", first)
                if match and "[Zoom" not in base:
                    base = f"{base}  {match.group(0)}"
                if "[Zoom" not in base and not base.lower().startswith("auto detect"):
                    # Table pages of Auto Detect show no spectrum, so the range
                    # note would be wrong there.
                    base += " (full range)"
                # Log pages carry the same title as their linear twin plus the
                # log marker - without it the two pages look identical in the
                # page list.
                log_match = re.search(r"\[log[^\]]*\]", first, flags=re.IGNORECASE)
                if log_match and "[log" not in base.lower():
                    base = f"{base}  {log_match.group(0)}"
                if len(base) > 58:
                    base = base[:55] + "..."
                return base
        for ax in getattr(fig, "axes", []):
            for artist in getattr(ax, "texts", []):
                text = str(artist.get_text() or "").strip()
                if text.startswith("Gamma line overview"):
                    # The overview can span several pages - keep that visible in
                    # the page list so the pages are tellable apart.
                    mark = re.search(r"\(page \d+/\d+\)", text)
                    return ("Line overview (chains + reference nuclides)"
                            + (f"  {mark.group(0)}" if mark else ""))
                if text.startswith("Decay chain scheme"):
                    return "Decay-chain scheme page"
                if text.startswith("Decay scheme:"):
                    return "Nuclide decay-scheme page"
                if text.startswith("Console report"):
                    mark = re.search(r"\(page \d+/\d+\)", text)
                    return ("Console report"
                            + (f"  {mark.group(0)}" if mark else ""))
    except Exception:
        pass
    return f"Page {index}"


# ---------------------------------------------------------------------------
# Interface
# ---------------------------------------------------------------------------

def _sharpen_preview(image: Image.Image) -> Image.Image:
    """Light unsharp mask after the downscale - brings the thin plot lines and the
    small annotation text back, which the preview area always softens a little."""
    try:
        return image.filter(ImageFilter.UnsharpMask(
            radius=PREVIEW_SHARPEN_RADIUS,
            percent=PREVIEW_SHARPEN_PERCENT,
            threshold=PREVIEW_SHARPEN_THRESHOLD))
    except Exception:
        return image


def _preview_view(image: Image.Image, viewport_w: int, viewport_h: int,
                  zoom: float, centre_x: float, centre_y: float):
    """Cut the part of a page that a preview shows and report that part.

    zoom 0 keeps the whole page inside the preview field: the page is scaled down
    to the field but keeps its own proportions, so there may be free stripes at
    the sides - the page is never stretched.

    1.5 / 2 / 3 fill the field completely and take the shown part from the full
    export, so the visible part gets more picture points instead of being
    squeezed - the rest of the page is reached with the scrollbars, by dragging
    or with the mouse wheel. The shown part always has the proportions of the
    field, so nothing is distorted either.

    Returns the image for the preview and the fractions (left, top, right,
    bottom) of the page that are visible, used to place the scrollbars.
    """
    width, height = image.size
    fit = min(viewport_w / max(1, width), viewport_h / max(1, height))
    if zoom <= 0.0:
        out = image.resize((max(1, int(round(width * fit))),
                            max(1, int(round(height * fit)))), Image.LANCZOS)
        if fit < 1.0:
            out = _sharpen_preview(out)
        return out, (0.0, 0.0, 1.0, 1.0)
    cover = max(viewport_w / max(1, width), viewport_h / max(1, height))
    scale = max(zoom * fit, cover)          # small zooms can not show more than the page
    crop_w = min(width, max(1, int(round(viewport_w / scale))))
    crop_h = min(height, max(1, int(round(viewport_h / scale))))
    left = max(0, min(int(round(centre_x * width - crop_w / 2.0)), width - crop_w))
    top = max(0, min(int(round(centre_y * height - crop_h / 2.0)), height - crop_h))
    out = image.crop((left, top, left + crop_w, top + crop_h))
    if out.size != (viewport_w, viewport_h):
        out = out.resize((viewport_w, viewport_h), Image.LANCZOS)
    if crop_w >= viewport_w and crop_h >= viewport_h:
        out = _sharpen_preview(out)     # downscaled: bring the thin lines back
    return out, (left / width, top / height,
                 (left + crop_w) / width, (top + crop_h) / height)


def preview_dpi_for(fig, viewport_px: int) -> int:
    """Export resolution of one preview page, in dpi.

    Enough picture points that PREVIEW_ZOOM_1TO1 is a 1:1 zoom for the width of
    the preview field, but never more than PREVIEW_DPI_MAX (320 dpi is about
    3840 points for a 12 inch page) and never less than PREVIEW_DPI. Very tall
    pages are limited by PREVIEW_MAX_PIXEL_HEIGHT instead.
    """
    try:
        width_in, height_in = (float(v) for v in fig.get_size_inches())
    except Exception:
        width_in, height_in = 12.0, 6.5
    if width_in < 0.5 or height_in < 0.5:
        width_in, height_in = 12.0, 6.5
    dpi = int(round(max(600, viewport_px) * PREVIEW_ZOOM_1TO1 / width_in))
    dpi = min(dpi, PREVIEW_DPI_MAX)
    if height_in * dpi > PREVIEW_MAX_PIXEL_HEIGHT:      # very tall pages stay affordable
        dpi = int(PREVIEW_MAX_PIXEL_HEIGHT / height_in)
    return max(PREVIEW_DPI, dpi)


class GammaGui:
    def __init__(self) -> None:
        os.chdir(ROOT)
        self.engine = load_engine()
        self.root = tk.Tk()
        self.root.title("Gamma-Ninja")
        self.root.geometry("1220x820")
        self.root.minsize(1050, 700)
        self.startup_width = 1220      # width used for the first banner draw
        try:
            self.root.option_add("*Font", UI_FONT)
        except Exception:
            pass

        self.native_dark = window_shows_dark(self.root)

        self.queue: "queue.Queue[Tuple[str, object]]" = queue.Queue()
        self.worker: Optional[threading.Thread] = None
        self.pages: List[Tuple[str, str]] = []          # (png path, page title)
        self.current_page = 0
        self.photo: Optional[ImageTk.PhotoImage] = None
        self.fit_job: Optional[str] = None
        # Preview views: the field in the window and, when opened, the "Full
        # size" window. Each one carries its own zoom and pan position.
        self.full_view: Optional[Dict[str, object]] = None
        # ReadMe window (Help > ReadMe), kept as one window: {top, text, muted}
        self.readme_view: Optional[Dict[str, object]] = None
        # Activity calculator window (File > Activity calculator, V0.25)
        self.calculator = None
        self.preview_target_px = 900     # plain copy for the worker thread
        self.src_path: Optional[str] = None
        self.src_img = None              # current page as PIL image (RGB)
        self.preview_zoom_choice = "Fit"
        self.preview_zoom_choice_full = "Fit"
        self.run_started = 0.0
        self.pdf_path: Optional[str] = None
        self.net_csv_path: Optional[str] = None
        self.roi_csv_path: Optional[str] = None

        # Selection states
        self.chain_choices = self._chain_choices()
        self.chain_var = tk.StringVar(value="none")
        self.chain_variant_choice: Dict[str, str] = {}
        self.variant_var = tk.StringVar(value="")
        self.chain_extra_var = tk.BooleanVar(value=False)   # 2nd chem-sptd chain
        # Auto Detect: candidates of the last run (A, B, C ...) and its peak inventory.
        self.auto_csv_path: Optional[str] = None
        self.smooth_var = tk.StringVar(value=str(DEFAULT_SMOOTH) if DEFAULT_SMOOTH else "none")
        self.open_pdf_var = tk.BooleanVar(value=True)
        self.auto_fresh_var = tk.BooleanVar(value=False)   # Auto Detect: short-lived
        # 19.12. (Nutzer-Wunsch): Compton-Standard AUS - wer das Paket von
        # GitHub laedt hat keine gui_settings.json und bekommt die Defaults:
        # die Sektion-6-Checkbox soll beim ersten Benutzen aus sein.
        self.compton_var = tk.BooleanVar(value=False)
        self.compton_mode_var = tk.StringVar(value=COMPTON_MODES[0])
        self.dark_var = tk.BooleanVar(value=True)     # dark output is the default look
        self.matrix_var = tk.BooleanVar(value=False)  # V0.23 matrix mode (green on black)
        self.chain_scheme_var = tk.BooleanVar(value=True)   # scheme page in the PDF
        self.nuclide_scheme_var = tk.BooleanVar(value=True)  # decay scheme per nuclide
        self.header_var = tk.BooleanVar(value=True)
        self.header_src = None
        self.header_photo = None
        self.header_cache: Dict[int, Any] = {}
        self.header_fit_job: Optional[str] = None
        self.header_height = 0
        self.header_frame = None
        self.header_label = None
        self.left_bar = None
        self.left_bar_job = None
        self.left_bar_shown = False
        self.left_canvas_height = -1
        self.header_caption = None
        self.header_caption_title = None
        self.header_caption_body = None
        self.header_shown = False
        self.header_menu = None
        self.header_menu_index = 2
        self.body_frame: Optional[ttk.Frame] = None
        self.style = ttk.Style()
        self.base_theme = self.style.theme_use()
        self._label_fg: Dict[int, str] = {}
        self.raw_log: List[Tuple[str, bool]] = []
        self.nuc_filter_var = tk.StringVar(value="")
        self.nuclide_master: List[Tuple[str, str]] = self._nuclide_master()
        self.nuclide_selected: set = set()
        self.nuclide_visible: List[str] = []
        self.nuclide_roles: Dict[str, str] = {}        # key -> full / roi / overlay
        self.nuclide_roles_touched: set = set()        # roles set by hand or by memory
        self.nuc_role_vars: Dict[str, Tuple[tk.BooleanVar, tk.BooleanVar]] = {}
        self.chain_extra_box = None
        self.chain_extra_note = None
        self.nuc_role_frame = None
        self.nuc_role_note = None
        self.nuc_role_status = None
        self.ranges: List[Tuple[float, float]] = list(DEFAULT_RANGES)
        self.log_plot_var = tk.BooleanVar(value=False)   # extra log-scale pages in the PDF
        self.input_swap_var = tk.BooleanVar(value=False)   # reverse an automatic role guess
        self.input_sample_path: Optional[str] = None
        self.input_background_path: Optional[str] = None
        self.swap_button = None
        self.input_note = None
        self.left_form = None
        self.saved_geometry = ""     # window size from the preferences, if any
        # 25.12.2026: gespeicherte PDF-Preferences des interaktiven Fensters
        # (wird in _load_settings gefuellt; Default = leer)
        self._pdf_prefs_loaded: Dict[str, object] = {}

        self._build_ui()
        self._load_settings()
        self._apply_header_state()
        if self.header_src is None:
            self._append_log("Title banner image not found: " + HEADER_PATH)
        self._update_header_menu()
        self._apply_theme()
        self._refresh_nuclide_list()
        self._refresh_range_list()
        self._refresh_variant_ui()
        self._refresh_input_labels()
        self._fit_window_to_content()
        self._append_log("Ready. Check the spectra in INPUT, then press 'Run analysis'.")

        self.root.protocol("WM_DELETE_WINDOW", self._on_close)
        self.root.after(80, self._drain_queue)

    # --- Helper data ---------------------------------------------------------

    def _manual_chain_keys(self) -> List[str]:
        """Chains the manual evaluation may use. A construct that only Auto Detect
        works with (the merged U-238/U-235 pattern) is not offered here."""
        func = getattr(self.engine, "manual_chain_keys", None)
        if callable(func):
            try:
                return [str(k) for k in func()]
            except Exception:
                pass
        skip = set(getattr(self.engine, "AUTO_ONLY_CHAIN_KEYS", ()) or ())
        return [str(k) for k in self.engine.DECAY_CHAINS.keys() if str(k) not in skip]

    def _chain_choices(self) -> List[Tuple[str, str, List[str]]]:
        out: List[Tuple[str, str, List[str]]] = []
        names_en = getattr(self.engine, "CHAIN_DISPLAY_NAMES_EN", {}) or {}
        for key in sorted(self._manual_chain_keys()):
            # English in the window (the console of the engine stays German).
            display = names_en.get(key) or self.engine.CHAIN_DISPLAY_NAMES.get(key, self._symbol(key))
            display = str(display).capitalize()
            variants = list(self.engine.chain_variants(key)) or [""]
            out.append((key, display, variants))
        return out

    def _symbol(self, key: object) -> str:
        """Nuclide or chain key written as element symbol: bi214 -> Bi214,
        th232 -> Th232, cs137 -> Cs137 (first letter upper, second letter lower)."""
        func = getattr(self.engine, "nuclide_label", None)
        if callable(func):
            try:
                return str(func(key))
            except Exception:
                pass
        text = str(key or "").strip().lower()
        return (text[:1].upper() + text[1:]) if text else ""

    def _chain_membership(self) -> Dict[str, str]:
        """Map a chain member nuclide to the decay chain it belongs to."""
        out: Dict[str, str] = {}
        manual_keys = set(self._manual_chain_keys())
        for chain_key, variants in self.engine.DECAY_CHAINS.items():
            if str(chain_key) not in manual_keys:
                continue
            for _variant, entries in variants.items():
                for entry in entries:
                    member = str(entry[0]).lower()
                    out.setdefault(member, chain_key)
        return out

    def _nuclide_master(self) -> List[Tuple[str, str]]:
        """Selectable single nuclides.

        U238 and Th232 are left out on purpose: their entry in the engine only
        carries lines of their daughters (Pb214, Bi214, Tl208, ...), the parent
        itself emits nothing worth marking - so a 'U238' tick would only draw
        ghosts. Those daughter nuclides are listed here instead (tagged with
        their series); the series as a whole is selected in section 2.
        """
        member_of = self._chain_membership()
        own_rows: List[Tuple[str, str]] = []
        member_rows: List[Tuple[str, str]] = []
        for key in sorted(self.engine.NUCLIDES.keys(), key=str.lower):
            if key in SINGLE_NUCLIDE_EXCLUDE:
                continue
            energies = [float(e) for e in self.engine.NUCLIDES[key]]
            amps = self.engine.NUCLIDE_RELAMP.get(key) if hasattr(self.engine, "NUCLIDE_RELAMP") else None
            extra = len(energies) - 1
            tail = f"  (+{extra} lines)" if extra > 0 else ""
            if amps:
                strongest = max(amps, key=lambda pair: float(pair[1]))[0]
                label = f"{self._symbol(key):8s} {strongest:8.1f} keV{tail}"
            else:
                shown = ", ".join(f"{e:.1f}" for e in energies[:2])
                label = f"{self._symbol(key):8s} {shown:>8s} keV{tail}"
            tag = REFERENCE_TAGS.get(key)
            if tag:
                label += f"  [{tag}]"
            if key in member_of:
                label += f"  [{self._symbol(member_of[key])} series]"
                member_rows.append((key, label))
            elif key in set(self._manual_chain_keys()):
                label += "  [chain head]"
                own_rows.append((key, label))
            else:
                own_rows.append((key, label))
        return own_rows + member_rows

    # --- Layout -------------------------------------------------------------

    def _build_ui(self) -> None:
        self._build_menu()

        pal = self._palette()

        # Title banner across the very top, then the two-column body below it.
        self._build_header()

        body = ttk.Frame(self.root)
        self.body_frame = body
        body.pack(fill="both", expand=True)

        # Left column: the form. Its scrollbar sits on the LEFT so it clearly belongs
        # to the form and not to the output area next to it.
        self.left_canvas = tk.Canvas(body, width=430, highlightthickness=0, bg=pal["bg"])
        left_bar = ttk.Scrollbar(body, orient="vertical", command=self.left_canvas.yview)
        self.left_bar = left_bar
        left = ttk.Frame(self.left_canvas)
        self.left_form = left
        self.left_win = self.left_canvas.create_window((0, 0), window=left, anchor="nw")
        left.bind("<Configure>", lambda e: self.left_canvas.configure(scrollregion=self.left_canvas.bbox("all")))
        self.left_canvas.bind("<Configure>", self._on_left_canvas_configure)
        self.left_canvas.configure(yscrollcommand=left_bar.set)
        self.left_canvas.pack(side="left", fill="y")

        right = ttk.Frame(body)
        right.pack(side="left", fill="both", expand=True, padx=(6, 8))

        self._build_inputs(left)
        self._build_right(right)

        self.status_var = tk.StringVar(value="")
        # Footer row: status text on the left, the running version number small
        # and grey in the bottom-right corner of the window.
        self.footer_frame = ttk.Frame(self.root)
        self.footer_frame.pack(side="bottom", fill="x", padx=8, pady=(0, 4))
        self.status_label = ttk.Label(self.footer_frame, textvariable=self.status_var,
                                      anchor="w", font=("Helvetica", 10),
                                      foreground="#333333")
        self.status_label.pack(side="left", fill="x", expand=True)
        self.version_label = ttk.Label(self.footer_frame, text=APP_VERSION_LABEL,
                                       font=("Helvetica", 8), foreground="#8a8a8a")
        self.version_label.pack(side="right", padx=(10, 0))

        # Mausrad: ein Handler fuer das ganze Fenster (Formular, Vorschau, Listen).
        self._install_wheel_dispatch()

    def _build_menu(self) -> None:
        menu = tk.Menu(self.root)
        file_menu = tk.Menu(menu, tearoff=0)
        file_menu.add_command(label="Open INPUT folder", command=self.open_input_dir)
        file_menu.add_command(label="Open OUTPUT folder", command=self.open_output_dir)
        file_menu.add_command(label="Open result PDF", command=lambda: self._open_path(self.pdf_path))
        file_menu.add_separator()
        file_menu.add_command(label="Activity calculator (Bq/kg)",
                              command=self._open_calculator)
        file_menu.add_separator()
        file_menu.add_command(label="Quit", command=self._on_close)
        menu.add_cascade(label="File", menu=file_menu)
        edit_menu = tk.Menu(menu, tearoff=0)
        edit_menu.add_command(label="Save preferences", command=self._save_settings)
        edit_menu.add_command(label="Restore default ranges", command=self._reset_ranges)
        edit_menu.add_command(label="Hide title banner", command=self._toggle_header)
        self.header_menu = edit_menu
        self.header_menu_index = 2
        menu.add_cascade(label="Settings", menu=edit_menu)
        help_menu = tk.Menu(menu, tearoff=0)
        help_menu.add_command(label="ReadMe (README.txt)", command=self._show_readme)
        menu.add_cascade(label="Help", menu=help_menu)
        self.root.config(menu=menu)

    def _build_inputs(self, parent: ttk.Frame) -> None:
        pad = dict(padx=6, pady=4)

        # --- 1 Spectra -------------------------------------------------
        sec1 = ttk.LabelFrame(parent, text="1 · Spectra in the INPUT folder")
        sec1.pack(fill="x", **pad)
        self.sample_label = ttk.Label(sec1, text="sample: -", wraplength=390)
        self.sample_label.pack(anchor="w", padx=6, pady=(4, 0))
        self.background_label = ttk.Label(sec1, text="background: -", wraplength=390)
        self.background_label.pack(anchor="w", padx=6)
        row1 = ttk.Frame(sec1)
        row1.pack(fill="x", padx=6, pady=(2, 2))
        GNButton(row1, text="Open INPUT folder", command=self.open_input_dir).pack(side="left")
        GNButton(row1, text="Check files", width=14, command=self._refresh_input_labels).pack(
            side="left", padx=(6, 0))
        row2 = ttk.Frame(sec1)
        row2.pack(fill="x", padx=6, pady=(0, 2))
        self.swap_button = GNButton(row2, text="Swap roles", width=12, command=self._swap_input_roles)
        self.swap_button.pack(side="left")
        ttk.Label(row2, text="sample / background", foreground="#555555").pack(side="left", padx=(6, 0))
        self.input_note = ttk.Label(
            sec1,
            text=("Any two .csv files work - the one with more total counts is the sample.\n"
                  "sample.csv / background.csv always decide the roles."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.input_note.pack(anchor="w", padx=6, pady=(0, 6))
        # red warning, shown only while INPUT holds a single spectrum
        # (packed on demand by _refresh_input_labels)
        self.no_bg_warning = ttk.Label(
            sec1,
            text=("WARNING: No background spectrum detected. For a proper evaluation, "
                  "always record a background spectrum. Without one, the analysis "
                  "options below may produce wrong results or fail!"),
            wraplength=390, justify="left", font=("Helvetica", 9, "bold"))
        # V0.23: the clip choice drives the engine modes.
        # 25.12.2026 (Nutzer-Wunsch + Bug): die Checkbox steuert NUR noch
        # Manual Overlay + Auto Detect (engine --clip). Der Interactive Mode
        # hat seine eigene "Clip negatives"-Checkbox im Menüband seines
        # Fensters (eigene, gespeicherte Wahl self.interactive_clip_var) -
        # vorher las er diese Checkbox hier mit und die Fenster-Anzeige
        # klemmte die Kurve zusaetzlich immer auf 0 (Bug "cut off immer an").
        self.clip_neg_var = tk.BooleanVar(value=True)
        self.clip_neg_box = self._wrap_checkbutton(
            sec1, "Clip negative net counts to 0 (Manual Overlay + Auto Detect)",
            variable=self.clip_neg_var, command=self._save_settings)
        self.clip_neg_box.pack(anchor="w", padx=6, pady=(0, 4))
        # 25.12.2026: eigene, gespeicherte Wahl des Interactive Mode
        # (Checkbox im interaktiven Fenster); Default wie bisher: AN.
        self.interactive_clip_var = tk.BooleanVar(value=True)

        # --- Analysis Options (V0.23): the three ways to read a spectrum --
        # Below section 1, as the decision tree of the PNG sketch: three boxes
        # under another, each with its start button and a short note. The old
        # start row below section 6 is gone; the buttons live here now.
        opts = ttk.LabelFrame(parent, text="Analysis Options")
        opts.pack(fill="x", **pad)

        # 19.12. (Nutzer-Wunsch): Reihenfolge der drei Modi umgestellt -
        # Interactive Mode oben (bevorzugter Weg), Manual Overlay, Auto Detect
        # zuletzt. Die Variablen/Buttons behalten ihre Namen.
        box_c = ttk.Frame(opts)
        box_c.pack(fill="x", padx=6, pady=(4, 0))
        # 19.12. (Nutzer-Wunsch): grüner Farb-Dot vor dem Startknopf -
        # Gruen = Interactive Mode.
        _mode_dot(box_c, MODE_DOT_GREEN).pack(side="left", padx=(2, 5))
        self.interactive_button = GNButton(
            box_c, text="Interactive Mode", command=self._start_interactive)
        self.interactive_button.pack(side="left")
        ttk.Label(
            opts,
            text=("Interactive Mode: the net spectrum in a window with pan and zoom - "
                  "hover shows the likely nuclides with a score. A LEFT DOUBLE-CLICK "
                  "sets a new mark on free spectrum or opens the editor for an existing "
                  "one (NA1, NA2, ...): assign a candidate or type one in, calibrate on "
                  "the signal. A left PRESS-AND-HOLD drag draws the selection box over "
                  "several marks (info window with Done/Delete); dragging a mark moves "
                  "it. The window's 'Smooth' box (top bar) and the 'PDF-preferences' "
                  "button shape the PDF report."),
            wraplength=390, foreground="#555555", justify="left").pack(
            anchor="w", padx=12, pady=(2, 6))

        box_b = ttk.Frame(opts)
        box_b.pack(fill="x", padx=6, pady=(0, 0))
        # 19.12. (Nutzer-Wunsch): oranger Farb-Dot vor dem Startknopf -
        # Orange = Manual Overlay.
        _mode_dot(box_b, MODE_DOT_ORANGE).pack(side="left", padx=(2, 5))
        self.start_button = GNButton(box_b, text="Manual Overlay",
                                       command=self._start_run)
        self.start_button.pack(side="left")
        ttk.Label(
            opts,
            text=("Manual Overlay: you pick decay chain and nuclides with their roles "
                  "(ROI / calibrate / overlay) and the engine evaluates them. "
                  "May need inputs in sections 2, 3, 4, 5 and 6."),
            wraplength=390, foreground="#555555", justify="left").pack(
            anchor="w", padx=12, pady=(2, 6))

        box_a = ttk.Frame(opts)
        box_a.pack(fill="x", padx=6, pady=(0, 0))
        # 19.12. (Nutzer-Wunsch): roter Farb-Dot vor dem Startknopf -
        # Rot = Auto Detect.  22.12.: Dot+Knopf in eigene Zeile (row_a), damit
        # die Checkbox darunter die volle Breite hat - neben dem Knopf liess
        # pack nur 213 px uebrig und der Text wurde weiterhin abgeschnitten.
        row_a = ttk.Frame(box_a)
        row_a.pack(fill="x")
        _mode_dot(row_a, MODE_DOT_RED).pack(side="left", padx=(2, 5))
        self.auto_button = GNButton(row_a, text="Auto Detect",
                                      command=self._start_auto_run)
        self.auto_button.pack(side="left")
        # 22.12. (Nutzer-Wunsch): "also" gestrichen + Text bricht um.
        self._wrap_checkbutton(
            box_a,
            "Short-lived nuclides (fresh samples, half-life under 1 year)",
            wraplength=350,
            variable=self.auto_fresh_var, command=self._save_settings).pack(
            anchor="w", padx=(30, 0), pady=(10, 2))
        # 15.12. (Nutzer-Wunsch): roter Disclaimer unter dem Auto-Detect-Button -
        # der Auto-Modus ist experimentell, Fehler sind einzuplanen.
        self.auto_disclaimer = ttk.Label(
            opts,
            text=("AUTO-DETECT is at an experimental stage - it highly depends on "
                  "good SNR and spectrometer calibration - expect errors!"),
            wraplength=390, foreground=self._palette()["warn_text"],
            justify="left", font=("TkDefaultFont", 9, "bold"))
        self.auto_disclaimer.pack(anchor="w", padx=12, pady=(2, 2))
        ttk.Label(
            opts,
            text=("Auto Detect: every local maximum of the net spectrum becomes NA1, "
                  "NA2, ... and is cross-checked against the decay chains, then the "
                  "single nuclides; it selects and applies nothing. "
                  "May need inputs in sections 4 & 5."),
            wraplength=390, foreground="#555555", justify="left").pack(
            anchor="w", padx=12, pady=(2, 6))

        # --- 2 Decay chain --------------------------------------------
        sec2 = ttk.LabelFrame(parent, text="2 · Decay chain (overlay + calibration)")
        sec2.pack(fill="x", **pad)
        _mode_relevance_note(sec2, "Manual Overlay only (Auto Detect checks every chain itself)",
                             (MODE_DOT_ORANGE,))
        ttk.Radiobutton(sec2, text="no decay chain", value="none",
                        variable=self.chain_var, command=self._on_chain_change).pack(
            anchor="w", padx=8, pady=(4, 0))
        for key, display, variants in self.chain_choices:
            label = f"{self._symbol(key)} - {display}" + ("" if len(variants) < 2 else "   (variants)")
            ttk.Radiobutton(sec2, text=label, value=key, variable=self.chain_var,
                            command=self._on_chain_change).pack(anchor="w", padx=8)
        self.variant_frame = ttk.Frame(sec2)
        self.variant_frame.pack(fill="x", padx=14, pady=(2, 6))
        # U238 [chem-sptd] and U235 [chem-sptd] in one run: an old, chemically
        # separated uranium sample contains both series, and together they give the
        # axis far more anchors than either one alone.
        self.chain_extra_box = self._wrap_checkbutton(
            sec2, text="", variable=self.chain_extra_var,
            command=self._on_chain_extra_change)
        self.chain_extra_box.pack(anchor="w", padx=8, pady=(0, 2))
        self.chain_extra_note = ttk.Label(
            sec2, text="", wraplength=390, foreground="#555555", justify="left")
        self.chain_extra_note.pack(anchor="w", padx=8, pady=(0, 4))
        self.scheme_box = self._wrap_checkbutton(
            sec2, "Scheme page in the PDF (dominant chain, gamma nuclides marked)",
            variable=self.chain_scheme_var)
        self.scheme_box.pack(anchor="w", padx=8, pady=(0, 2))
        self.scheme_note = ttk.Label(
            sec2,
            text=("Scheme page after the spectrum pages: the dominant chain with "
                  "half-lives and alpha / beta arrows. Gold box = nuclide whose "
                  "gamma lines this variant uses (strongest line in keV in the box), "
                  "teal = gamma emitter outside the fitted list, grey dashed = "
                  "absent in a chemically separated sample."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.scheme_note.pack(anchor="w", padx=6, pady=(0, 6))

        # --- 3 Single nuclides -------------------------------------------
        sec3 = ttk.LabelFrame(parent, text="3 · Single nuclides (multi-select)")
        sec3.pack(fill="both", expand=False, **pad)
        _mode_relevance_note(sec3, "Manual Overlay only (Auto Detect checks every nuclide itself)",
                             (MODE_DOT_ORANGE,))
        filter_row = ttk.Frame(sec3)
        filter_row.pack(fill="x", padx=6, pady=(4, 2))
        ttk.Label(filter_row, text="Search:").pack(side="left")
        entry = ttk.Entry(filter_row, textvariable=self.nuc_filter_var, width=18)
        entry.pack(side="left", padx=(4, 6))
        entry.bind("<KeyRelease>", lambda e: self._refresh_nuclide_list())
        GNButton(filter_row, text="Clear selection", width=16,
                   command=self._clear_nuclide_selection).pack(side="left")
        self.nuc_note = ttk.Label(
            sec3,
            text=("Daughter nuclides (Bi214, Pb214, Tl208, ...) are listed here as "
                  "single nuclides; U238 / Th232 emit no gamma lines of their own.\n"
                  "Delete key here: the highlighted nuclides leave the selection."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.nuc_note.pack(anchor="w", padx=6, pady=(0, 2))
        list_row = ttk.Frame(sec3)
        list_row.pack(fill="x", padx=6, pady=(0, 2))
        self.nuc_listbox = tk.Listbox(list_row, selectmode=tk.EXTENDED, height=6,
                                      font=("Menlo", 10), exportselection=False)
        nuc_bar = ttk.Scrollbar(list_row, orient="vertical", command=self.nuc_listbox.yview)
        self.nuc_listbox.configure(yscrollcommand=nuc_bar.set)
        self.nuc_listbox.pack(side="left", fill="x", expand=True)
        nuc_bar.pack(side="right", fill="y")
        self.nuclide_scheme_box = self._wrap_checkbutton(
            sec3, "Decay-scheme page in the PDF (levels and gamma transitions)",
            variable=self.nuclide_scheme_var)
        self.nuclide_scheme_box.pack(anchor="w", padx=8, pady=(4, 0))
        self.nuclide_scheme_note = ttk.Label(
            sec3,
            text=("Reduced decay scheme after the spectrum pages: parent level at "
                  "the decay energy, daughter levels in keV, beta / EC / alpha "
                  "branches with their intensities and the gamma transitions. Gold "
                  "labels are the lines the evaluation actually uses. One scheme "
                  "per page - one nuclide each."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.nuclide_scheme_note.pack(anchor="w", padx=6, pady=(0, 4))
        self.nuc_listbox.bind("<<ListboxSelect>>", self._on_nuclide_select)
        # Delete / Backspace: the highlighted entries leave the selection (macOS
        # sends Backspace for the delete key, so both work).
        self.nuc_listbox.bind("<Delete>", self._remove_highlighted_nuclides)
        self.nuc_listbox.bind("<BackSpace>", self._remove_highlighted_nuclides)
        self.nuc_info = ttk.Label(sec3, text="Selected: none", foreground="#555555")
        self.nuc_info.pack(anchor="w", padx=6, pady=(0, 6))

        # --- 3b What to do with every selected nuclide --------------------
        # The list in 3 decides WHICH nuclides appear; here each of them gets
        # its role: calibration anchor, measured line (ROI/FWHM) or pure
        # overlay. Nothing ticked = no calibration at all.
        sec3b = ttk.LabelFrame(parent, text="3b · Selected nuclides: calibrate / measure / overlay")
        sec3b.pack(fill="x", **pad)
        _mode_relevance_note(sec3b, "Manual Overlay only", (MODE_DOT_ORANGE,))
        self.nuc_role_note = ttk.Label(
            sec3b,
            text=("One row per selected nuclide.\n"
                  "ROI/FWHM: peak search here, peak area and FWHM in the table and in roi.csv.\n"
                  "calibrate: its found peaks are allowed to shift the energy axis. On its own "
                  "it only feeds the axis fit - no ROI/FWHM evaluation (no roi.csv / table row); "
                  "tick ROI/FWHM as well to measure area and width too.\n"
                  "Neither: the lines are only drawn as overlay marks, without any evaluation.\n"
                  "remove: this nuclide leaves the selection (Delete key in the list of 3 does "
                  "the same for every highlighted row).\n"
                  "Without a decay chain the axis is only corrected when at least one nuclide "
                  "says 'calibrate'; with a chain the chain calibrates and a 'calibrate' nuclide "
                  "acts as an extra anchor."),
            wraplength=390, foreground="#555555", justify="left")
        self.nuc_role_note.pack(anchor="w", padx=6, pady=(4, 2))
        role_row = ttk.Frame(sec3b)
        role_row.pack(fill="x", padx=6, pady=(0, 2))
        GNButton(role_row, text="all calib", width=10,
                   command=lambda: self._set_all_nuclide_roles("full")).pack(side="left")
        GNButton(role_row, text="all ROI", width=9,
                   command=lambda: self._set_all_nuclide_roles("roi")).pack(
            side="left", padx=(4, 0))
        GNButton(role_row, text="all overlay", width=11,
                   command=lambda: self._set_all_nuclide_roles("overlay")).pack(
            side="left", padx=(4, 0))
        self.nuc_role_frame = ttk.Frame(sec3b)
        self.nuc_role_frame.pack(fill="x", padx=8, pady=(2, 2))
        self.nuc_role_status = ttk.Label(sec3b, text="", foreground="#555555",
                                         wraplength=390, justify="left")
        self.nuc_role_status.pack(anchor="w", padx=6, pady=(0, 6))

        # --- 4 Smoothing ------------------------------------------------
        sec4 = ttk.LabelFrame(parent, text="4 · Smoothing (--smooth)")
        sec4.pack(fill="x", **pad)
        _mode_relevance_note(sec4, "Manual Overlay + Auto Detect (Interactive Mode has its own Smooth box)",
                             (MODE_DOT_ORANGE, MODE_DOT_RED))
        smooth_row = ttk.Frame(sec4)
        smooth_row.pack(fill="x", padx=8, pady=4)
        ttk.Radiobutton(smooth_row, text="none", value="none",
                        variable=self.smooth_var).pack(side="left")
        for choice in SMOOTH_CHOICES:
            ttk.Radiobutton(smooth_row, text=str(choice), value=str(choice),
                            variable=self.smooth_var).pack(side="left", padx=(2, 0))

        # --- 5 Plot ranges ---------------------------------------------
        sec5 = ttk.LabelFrame(parent, text="5 · Plot ranges (zoom, keV) and log views")
        sec5.pack(fill="x", **pad)
        # 22.12. (Nutzer-Wunsch): der interaktive Modus nutzt Sektion 5 nicht
        # mehr (eigenes PDF-preferences-Fenster) - gruener Punkt und
        # "All three modes"-Hinweis entfallen.
        _mode_relevance_note(sec5, "Manual Overlay + Auto Detect only",
                             (MODE_DOT_ORANGE, MODE_DOT_RED))
        range_lists = ttk.Frame(sec5)
        range_lists.pack(fill="x", padx=6, pady=(4, 2))
        self.range_listbox = tk.Listbox(range_lists, height=4, font=("Menlo", 10),
                                        exportselection=False)
        range_bar = ttk.Scrollbar(range_lists, orient="vertical", command=self.range_listbox.yview)
        self.range_listbox.configure(yscrollcommand=range_bar.set)
        self.range_listbox.pack(side="left", fill="x", expand=True)
        range_bar.pack(side="right", fill="y")
        range_row = ttk.Frame(sec5)
        range_row.pack(fill="x", padx=6, pady=(0, 6))
        ttk.Label(range_row, text="new:").pack(side="left")
        self.range_entry = ttk.Entry(range_row, width=12)
        self.range_entry.pack(side="left", padx=(4, 6))
        self.range_entry.insert(0, "30-700")
        self.range_entry.bind("<Return>", lambda e: self._add_range())
        GNButton(range_row, text="Add", width=7, command=self._add_range).pack(side="left")
        GNButton(range_row, text="Remove", width=8, command=self._remove_range).pack(
            side="left", padx=(4, 0))
        # 'Default' sits on its own line under Add / Remove: in one line the three
        # buttons plus the entry are wider than the form column (430 px) and the
        # last button was cut off at the right edge.
        range_default_row = ttk.Frame(sec5)
        range_default_row.pack(fill="x", padx=6, pady=(0, 6))
        GNButton(range_default_row, text="Default", width=8, command=self._reset_ranges).pack(
            side="left")
        ttk.Label(range_default_row, text="back to the three default ranges",
                  foreground="#555555").pack(side="left", padx=(8, 0))

        # --- 5b Log-scale views (optional) ------------------------------
        # The linear pages stay as they are; every view additionally gets a
        # page with a logarithmic y axis - the full range and one page per
        # range in the list above.
        log_row = ttk.Frame(sec5)
        log_row.pack(fill="x", padx=6, pady=(2, 0))
        self.log_plot_box = self._wrap_checkbutton(
            log_row, "Log-scale views (extra pages, full range and every range above)",
            variable=self.log_plot_var)
        self.log_plot_box.pack(side="left")
        self.log_plot_note = ttk.Label(
            sec5,
            text=("On: the PDF gets one extra page per view - the whole spectrum plus "
                  "each range listed above - with a logarithmic counts axis. Weak peaks "
                  "stay visible next to strong ones. The linear pages are unchanged; the "
                  "log pages follow them and are titled '[log scale]'."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.log_plot_note.pack(anchor="w", padx=6, pady=(2, 6))

        # --- 6 Optional analysis and output ---------------------------
        # V0.23: section 6 is the Compton pattern alone; "Dark output" and
        # "Open PDF afterwards" moved to the top-right output row.
        sec6 = ttk.LabelFrame(parent, text="6 · Compton pattern analysis")
        sec6.pack(fill="x", **pad)
        _mode_relevance_note(sec6, "Manual Overlay only (needs the selected nuclides / chain)",
                             (MODE_DOT_ORANGE,))
        comp_row = ttk.Frame(sec6)
        comp_row.pack(fill="x", padx=8, pady=(4, 2))
        self.compton_box = ttk.Checkbutton(comp_row, text="Compton pattern analysis",
                                           variable=self.compton_var)
        self.compton_box.pack(side="left")
        ttk.Label(comp_row, text="sensitivity:").pack(side="left", padx=(14, 4))
        self.compton_mode_box = ttk.Combobox(comp_row, width=10, state="readonly",
                                             textvariable=self.compton_mode_var,
                                             values=COMPTON_MODES)
        self.compton_mode_box.pack(side="left")
        self.compton_note = ttk.Label(
            sec6,
            text=("On: also looks for the Compton continuum, Compton edge and backscatter "
                  "bump (strongest line of the selection).\n"
                  "robust: clear edges only / sensitive: also weak ones."),
            wraplength=390,
            foreground="#555555", justify="left")
        self.compton_note.pack(anchor="w", padx=6, pady=(0, 4))

        # --- Start (V0.23: the start buttons live in the Analysis Options box
        # under section 1; only the output note stays here) ----------------
        self.output_note = ttk.Label(
            parent,
            text="Output: OUTPUT/<date>_<mode>[_<nuclides>_<chain>].pdf, net.csv, roi.csv "
                 "(mode = manual or auto; Auto Detect: plus auto_detect.csv and its table "
                 "pages; Interactive Mode: the date_interactive PDF of your marked signals)",
            wraplength=390, justify="left", foreground="#666666")
        self.output_note.pack(anchor="w", padx=8, pady=(0, 8))

    def _build_right(self, parent: ttk.Frame) -> None:
        pal = self._palette()
        # V0.23: the two output switches moved here to the top right, above the
        # preview buttons: "Dark output" (app-wide, was in section 6) and
        # "Open PDF afterwards" (was on the old start row).
        out_row = ttk.Frame(parent)
        out_row.pack(fill="x", pady=(2, 0))
        # Help button (top right): a small menu with the ReadMe and a link to the
        # GitHub repository (updates). Clicking pops the menu under the button.
        self.help_button = GNButton(out_row, text="Help", width=6,
                                      command=lambda: None)
        self.help_button.pack(side="right", padx=(0, 6))
        self.help_button.bind("<Button-1>", self._open_help_menu)
        # V0.27: the activity calculator got its own button in this top-right
        # row, left of Help (the File-menu item opens the same window).
        GNButton(out_row, text="Calculator", width=9,
                   command=self._open_calculator).pack(side="right", padx=(0, 6))
        self.matrix_box = ttk.Checkbutton(
            out_row, text="Matrix mode (green on black)",
            variable=self.matrix_var, command=self._on_matrix_toggle)
        self.matrix_box.pack(side="right", padx=(0, 6))
        self.dark_box = ttk.Checkbutton(
            out_row, text="Dark output (window, plots and PDF)",
            variable=self.dark_var, command=self._apply_theme)
        self.dark_box.pack(side="right", padx=(0, 6))
        ttk.Checkbutton(out_row, text="Open PDF afterwards",
                        variable=self.open_pdf_var).pack(side="right", padx=(0, 6))
        nav = ttk.Frame(parent)
        nav.pack(fill="x", pady=(4, 2))
        GNButton(nav, text="◀", width=4, command=lambda: self._step_page(-1)).pack(side="left")
        self.page_box = ttk.Combobox(nav, state="readonly", width=52, font=("Helvetica", 10))
        self.page_box.pack(side="left", padx=6)
        self.page_box.bind("<<ComboboxSelected>>", lambda e: self._select_page_index())
        GNButton(nav, text="▶", width=4, command=lambda: self._step_page(1)).pack(side="left")
        GNButton(nav, text="Open OUTPUT", command=self.open_output_dir).pack(side="right")
        GNButton(nav, text="Open PDF", command=lambda: self._open_path(self.pdf_path)).pack(
            side="right", padx=(0, 6))
        GNButton(nav, text="Full size", width=10, command=self._open_full_preview).pack(
            side="right", padx=(0, 6))
        self.preview_zoom_box = ttk.Combobox(nav, state="readonly", width=8,
                                             values=list(PREVIEW_ZOOM_STEPS),
                                             font=("Helvetica", 10))
        self.preview_zoom_box.set(self.preview_zoom_choice)
        self.preview_zoom_box.pack(side="right", padx=(0, 8))
        self.preview_zoom_box.bind(
            "<<ComboboxSelected>>",
            lambda e: self._set_preview_zoom(self.dock_view, self.preview_zoom_box.get()))
        ttk.Label(nav, text="Zoom", foreground="#777777").pack(side="right", padx=(0, 3))

        dock = self._make_preview_area(parent)
        self.dock_view = dock
        self.preview_frame = dock["frame"]
        self.preview_label = dock["label"]
        self.preview_frame.pack(fill="both", expand=True)
        self.preview_frame.bind("<Configure>", self._on_preview_resize)

        log_frame = ttk.LabelFrame(parent, text="Log")
        log_frame.pack(fill="x", pady=(6, 2))
        log_head = ttk.Frame(log_frame)
        log_head.pack(side="top", fill="x", padx=2, pady=(0, 2))
        self.log_hint = ttk.Label(log_head, text="(click to select / copy)",
                                  foreground="#777777")
        self.log_hint.pack(side="left")
        GNButton(log_head, text="Clear log", command=self._clear_log).pack(side="right",
                                                                            padx=(0, 6))
        # A Tk Text widget in the "disabled" state renders its text nearly
        # white on macOS, so the widget stays normal and typing is blocked by
        # a key binding instead (selection and copy keep working).
        self.log_text = tk.Text(
            log_frame, height=11, font=MONO_FONT, wrap="none",
            background=pal["log_bg"], foreground=pal["log_fg"],
            insertbackground=pal["log_fg"],
            selectbackground=pal["select"], selectforeground=pal["log_fg"],
            relief="flat", padx=4, pady=3)
        self.log_text.bind("<Key>", self._block_log_keys)
        log_bar = ttk.Scrollbar(log_frame, orient="vertical", command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=log_bar.set)
        self.log_text.pack(side="left", fill="x", expand=True)
        log_bar.pack(side="right", fill="y")

    # --- Mouse wheel (one handler for the whole window) ----------------------

    def _install_wheel_dispatch(self) -> None:
        """Ein einziger Mausrad-Handler fuer das ganze Fenster.

        Vorher setzte jeder Bereich (Formular links, Vorschau rechts) beim Betreten
        eine globale Mausrad-Bindung und entfernte sie beim Verlassen wieder. Die
        beiden haben sich ueberlappt, und Spaeter-eingebaute Widgets
        (Auswahlzeilen, Auto-Vorschlaege) waren gar nicht gebunden - das Rad hat
        links oft nichts bewegt. Ausserdem meldet der Mac pro Raste delta = 1, die
        Windows-Formel delta / 120 macht daraus 0: gar keine Bewegung.

        Jetzt entscheidet der Handler, was unter dem Mauszeiger liegt."""
        self._bind_wheel_to_toplevel(self.root)

    def _bind_wheel_to_toplevel(self, top) -> None:
        """Dasselbe fuer jedes Fenster (Hauptfenster, Vorschau in voller Groesse).
        Button-4 / Button-5 sind das Mausrad unter Linux."""
        top.bind_all("<MouseWheel>", self._on_wheel)
        top.bind_all("<Shift-MouseWheel>", lambda e: self._on_wheel(e, shift=True))
        top.bind_all("<Button-4>", lambda e: self._on_wheel(e, direction=-1.0))
        top.bind_all("<Button-5>", lambda e: self._on_wheel(e, direction=1.0))

    def _wheel_target(self, event):
        """Das Widget, unter dem die Maus gerade steht."""
        widget = getattr(event, "widget", None)
        # Tk meldet das Widget, in dem das Ereignis angekommen ist - das ist die
        # sureste Angabe. Nur wenn sie aufs Fenster selbst zeigt (bei manchen
        # Fensterverwaltern der Fall), wird ueber den Mauszeiger gesucht.
        try:
            needs_pointer = widget is None or str(widget) == str(widget.winfo_toplevel())
        except tk.TclError:
            needs_pointer = True
        if needs_pointer:
            try:
                found = self.root.winfo_containing(int(event.x_root), int(event.y_root))
                if found is not None:
                    widget = found
            except (tk.TclError, AttributeError, TypeError, ValueError):
                pass
        return widget

    @staticmethod
    def _wheel_chain(widget) -> List[str]:
        """Pfade des Widgets unter dem Mauszeiger und aller seiner Eltern - daran
        sieht man, zu welchem Bereich die Maus gehoert."""
        paths: List[str] = []
        w = widget
        for _ in range(40):
            if w is None:
                break
            try:
                paths.append(str(w))
            except tk.TclError:
                break
            w = getattr(w, "master", None)
        return paths

    def _on_wheel(self, event, direction: Optional[float] = None,
                  shift: bool = False) -> Optional[str]:
        """Mausrad: ueber dem Auswahlbereich wandert das Formular hoch/runter,
        ueber einem Vorschau-Feld wandert das Bild (Shift + Rad seitlich), und
        Felder, die ihr eigenes Rad-Verhalten haben (Listen, Text, Combobox,
        Spinbox, Eingabefelder), bleiben ungestoert."""
        paths = self._wheel_chain(self._wheel_target(event))
        if not paths:
            return None
        notches = self._wheel_notches(event, direction)
        if not notches:
            return "break"
        widget = getattr(event, "widget", None)
        if widget is not None and isinstance(
                widget, (tk.Listbox, tk.Text, tk.Entry, ttk.Entry,
                         ttk.Combobox, ttk.Spinbox)):
            return None
        for view in [v for v in self._preview_views() if v]:
            for key in ("frame", "label", "vbar", "hbar"):
                part = view.get(key)
                if part is not None and str(part) in paths:
                    self._pan_preview_wheel(view, max(-1.0, min(1.0, notches)), shift)
                    return "break"
        for key in ("left_canvas", "left_bar"):
            area = getattr(self, key, None)
            if area is not None and str(area) in paths:
                self._scroll_canvas_px(self.left_canvas, notches * WHEEL_FORM_STEP_PX)
                return "break"
        return None

    def _pan_preview_wheel(self, view: Dict[str, object], direction: float,
                           shift: bool) -> None:
        """Mausrad in einem Vorschau-Feld: eine Raste = ein kleiner Schritt,
        Shift + Rad = seitlich."""
        step = PREVIEW_PAN_STEP * float(direction)
        if shift:
            self._move_preview(view, step * float(view["span_x"]), 0.0)
        else:
            self._move_preview(view, 0.0, step * float(view["span_y"]))

    @staticmethod
    def _wheel_notches(event, direction: Optional[float] = None) -> float:
        """Starke einer Mausrad-Bewegung, vorzeichenbehaftet (nach oben = negativ).

        Windows und X11 melden 120 pro Raste, Mac und Trackpad melden 1 - beides
        soll gleich wirken. Linux-Rad wird ueber direction angegeben (Button-4 =
        nach oben)."""
        if direction is not None:
            return float(direction)
        try:
            delta = int(getattr(event, "delta", 0) or 0)
        except (TypeError, ValueError):
            return 0.0
        if not delta:
            return 0.0
        notches = -float(delta) / 120.0 if abs(delta) >= 20 else -float(delta)
        return max(-3.0, min(3.0, notches))

    @staticmethod
    def _scroll_canvas_px(canvas: tk.Canvas, pixels: float) -> None:
        """Canvas um eine feste Zahl Pixel schieben - yview_scroll arbeitet in
        Einheiten, deren Groesse von Tk unterschiedlich ausgelegt wird."""
        try:
            if canvas is None or not canvas.winfo_exists():
                return
            top, bottom = canvas.yview()
            region = canvas.bbox("all") or (0, 0, 0, 1)
            total = max(1.0, float(region[3]))
            visible = max(0.0, float(bottom) - float(top))
            first = float(top) + float(pixels) / total
            first = max(0.0, min(first, max(0.0, 1.0 - visible)))
            canvas.yview_moveto(first)
        except (tk.TclError, AttributeError, TypeError, ValueError):
            pass

    # --- Title banner --------------------------------------------------------

    def _build_header(self) -> None:
        """Small 'GAMMA NINJA' banner as a plate at the top of the window,
        plus the short description of the app in the space right of the artwork."""
        pal = self._palette()
        self.header_src = self._load_header_image()
        frame = tk.Frame(self.root, bg=pal["panel"])
        label = tk.Label(frame, bg=pal["panel"])
        label.pack(side="left")          # left edge, above the input sections
        self.header_frame = frame
        self.header_label = label

        # Description text in the empty area right of the banner.
        cap = tk.Frame(frame, bg=pal["panel"])
        cap.pack(side="left", fill="x", expand=True, padx=(HEADER_CAPTION_PAD, 4))
        self.header_caption_title = tk.Label(
            cap,
            text=HEADER_CAPTION_TITLE,
            anchor="w",
            bg=pal["panel"],
            foreground=pal["fg"],
            font=HEADER_CAPTION_TITLE_FONT,
        )
        self.header_caption_title.pack(anchor="w")
        self.header_caption_body = tk.Label(
            cap,
            text=HEADER_CAPTION_BODY,
            justify="left",
            anchor="w",
            bg=pal["panel"],
            foreground=pal["muted"],
            font=HEADER_CAPTION_BODY_FONT,
        )
        self.header_caption_body.pack(anchor="w")
        self.header_caption = cap
        self.header_shown = False
        if self.header_src is not None and self.header_var.get():
            frame.pack(side="top", fill="x", padx=(6, 8), pady=(6, 2))
            self.header_shown = True
            self.root.bind("<Configure>", self._on_window_resize)
            self._refresh_header()
            self.root.after(250, self._refresh_header)   # real width once the window is mapped
        else:
            frame.pack_forget()
            self._update_header_menu()

    def _load_header_image(self):
        try:
            image = Image.open(HEADER_PATH)
            image.load()
            return image.convert("RGBA")
        except Exception:
            return None

    def _refresh_header(self, width: Optional[int] = None) -> None:
        """Rebuild the banner bitmap for the current window width (kept compact)."""
        if self.header_frame is None or self.header_src is None or not self.header_var.get():
            return
        if width is None:
            width = self._window_width()
        if width <= 1:
            return
        height = max(HEADER_MIN_H, min(HEADER_MAX_H, width // HEADER_DIVISOR))
        wide = max(1, int(round(height * self.header_src.width / self.header_src.height)))
        photo = self.header_cache.get(height)
        if photo is None:
            photo = ImageTk.PhotoImage(self.header_src.resize((wide, height), Image.LANCZOS))
            if len(self.header_cache) >= HEADER_CACHE_MAX:
                self.header_cache.clear()
            self.header_cache[height] = photo
        self.header_photo = photo          # keep a reference, Tk images are garbage collected
        self.header_height = height
        if self.header_label is not None:
            self.header_label.configure(image=photo)
        self._refresh_header_caption(width, wide)
        self._update_minsize()

    def _refresh_header_caption(self, width: int, image_width: int) -> None:
        """Give the description text the space that is left right of the banner."""
        if self.header_caption_title is None or self.header_caption_body is None:
            return
        room = width - image_width - HEADER_CAPTION_PAD - 30
        room = max(HEADER_CAPTION_MIN_WRAP, min(HEADER_CAPTION_MAX_WRAP, room))
        self.header_caption_title.configure(wraplength=room)
        self.header_caption_body.configure(wraplength=room)

    def _window_width(self) -> int:
        """Current window width, also before the window is first mapped."""
        width = int(self.root.winfo_width())
        if width <= 260:
            # Tk still reports its 200x200 default until the window is mapped,
            # so the width requested in __init__ is used for the first draw.
            return self.startup_width
        return int(width)

    def _on_window_resize(self, event) -> None:
        if event.widget is not self.root:
            return
        if self.header_fit_job is not None:
            try:
                self.root.after_cancel(self.header_fit_job)
            except ValueError:
                pass
        self.header_fit_job = self.root.after(140, self._refresh_header)

    def _toggle_header(self) -> None:
        if self.header_src is None:
            return
        self.header_var.set(not self.header_var.get())
        self._apply_header_state()
        self._save_settings()

    def _apply_header_state(self) -> None:
        """Show or hide the banner so that the packing matches header_var."""
        if self.header_src is None or self.header_frame is None:
            return
        if self.header_var.get():
            if not self.header_shown:
                self.header_frame.pack(side="top", fill="x", padx=(6, 8), pady=(6, 2), before=self.body_frame)
            self.root.bind("<Configure>", self._on_window_resize)
            self._refresh_header()
        else:
            if self.header_fit_job is not None:
                try:
                    self.root.after_cancel(self.header_fit_job)
                except ValueError:
                    pass
                self.header_fit_job = None
            self.root.unbind("<Configure>")
            if self.header_shown:
                self.header_frame.pack_forget()
            self.header_photo = None
            if self.header_label is not None:
                self.header_label.configure(image="")
            self.header_height = 0
            self._update_minsize()
        self.header_shown = bool(self.header_var.get())
        self._update_header_menu()

    def _update_header_menu(self) -> None:
        if self.header_menu is None:
            return
        if self.header_src is None:
            label, state = "Title banner (image missing)", "disabled"
        else:
            label = "Hide title banner" if self.header_var.get() else "Show title banner"
            state = "normal"
        try:
            self.header_menu.entryconfig(self.header_menu_index, label=label, state=state)
        except tk.TclError:
            pass

    def _on_left_canvas_configure(self, event) -> None:
        """The form always fills the whole width of its column. Whether its scrollbar
        is needed at all is re-checked whenever the column changes its height."""
        try:
            self.left_canvas.itemconfig(self.left_win, width=event.width)
        except tk.TclError:
            pass
        if event.height != self.left_canvas_height:
            self.left_canvas_height = event.height
            if self.left_bar_job is not None:
                try:
                    self.root.after_cancel(self.left_bar_job)
                except ValueError:
                    pass
            self.left_bar_job = self.root.after(120, self._update_left_scrollbar)

    def _update_left_scrollbar(self) -> None:
        """Show the scrollbar of the form only when the form really is too tall for
        the window - and always on the left side, so it clearly belongs to the form."""
        if self.left_bar is None or self.left_canvas is None or self.left_form is None:
            return
        try:
            if self.left_bar_job is not None:
                try:
                    self.root.after_cancel(self.left_bar_job)
                except ValueError:
                    pass
                self.left_bar_job = None
            height = int(self.left_canvas.winfo_height())
            if height <= 1:                       # window not mapped yet
                return
            too_tall = int(self.left_form.winfo_reqheight()) > height + 2
            if too_tall and not self.left_bar_shown:
                self.left_bar.pack(side="left", fill="y", padx=(6, 2), before=self.left_canvas)
                self.left_bar_shown = True
            elif not too_tall and self.left_bar_shown:
                self.left_bar.pack_forget()
                self.left_bar_shown = False
                self.left_canvas.configure(yscrollcommand=lambda f, l: None)
        except tk.TclError:
            pass

    def _window_size(self) -> str:
        """Current window size without the position, e.g. '1220x970'.

        Only the real, visible size is recorded: the size that Tk reports for a
        window which was never mapped is just the sum of the widget requests and
        would be a nonsense value to restore."""
        try:
            if int(self.root.winfo_ismapped()) == 1:
                return f"{int(self.root.winfo_width())}x{int(self.root.winfo_height())}"
        except (tk.TclError, ValueError):
            pass
        return ""

    def _update_minsize(self) -> None:
        """Keep the form usable: the banner takes a strip off the window height."""
        extra = self.header_height + 10 if (self.header_var.get() and self.header_src is not None) else 0
        self.root.minsize(1050, 700 + max(0, extra))

    def _fit_window_to_content(self) -> None:
        """First start: the window is made as tall as the form really needs, so the
        'Run analysis' button is visible without scrolling. Never bigger than the
        screen - on a small screen the form simply stays scrollable.
        A window size the user chose himself (saved in the preferences) wins."""
        if self.left_form is None:
            return
        try:
            self.root.update_idletasks()
            screen_w = int(self.root.winfo_screenwidth())
            screen_h = int(self.root.winfo_screenheight())

            saved = str(self.saved_geometry or "").split("+")[0]
            if saved.lower().count("x") == 1:
                try:
                    width, height = (int(part) for part in saved.lower().split("x"))
                except ValueError:
                    width = height = 0
                if 1050 <= width and 700 <= height:
                    # Never bigger than the screen, whatever the file says.
                    width = min(width, screen_w - 60)
                    height = min(height, screen_h - 110)
                    self.startup_width = width
                    self.root.geometry(f"{width}x{height}")
                    self._refresh_header()
                    return

            form_h = int(self.left_form.winfo_reqheight())
            header_h = self.header_height if (self.header_var.get() and self.header_src is not None) else 0
            wanted_h = form_h + header_h + 78      # banner strip + status line + spare
            width = max(1050, min(1220, screen_w - 60))
            height = max(700, min(wanted_h, screen_h - 110))
            self.startup_width = width             # first banner draw uses this width
            self.root.geometry(f"{width}x{height}")
        except (tk.TclError, ValueError):
            return
        self._refresh_header()

    # --- Form state ---------------------------------------------------

    def _on_chain_change(self) -> None:
        key = self.chain_var.get()
        if key != "none":
            variants = [""]
            for ckey, _display, vars_ in self.chain_choices:
                if ckey == key:
                    variants = vars_
                    break
            self.chain_variant_choice.setdefault(key, variants[0])
        self._refresh_variant_ui()
        # A chain takes over the calibration, so nuclides that were not set by
        # hand fall back to overlay. Roles the user ticked stay as they are.
        for role_key in list(self.nuclide_roles):
            if role_key not in self.nuclide_roles_touched:
                self.nuclide_roles[role_key] = self._default_nuclide_role()
        self._refresh_nuclide_role_rows()

    def _refresh_variant_ui(self) -> None:
        for child in self.variant_frame.winfo_children():
            child.destroy()
        key = self.chain_var.get()
        variants: List[str] = []
        for ckey, _display, vars_ in self.chain_choices:
            if ckey == key:
                variants = vars_
                break
        if not variants or variants == [""]:
            self.variant_var.set("")
            self._refresh_chain_extra()
            return
        ttk.Label(self.variant_frame, text="Variant:").pack(side="left")
        current = self._resolve_variant(key, self.chain_variant_choice.get(key, variants[0]), variants)
        self.variant_var.set(current)
        self.chain_variant_choice[key] = current
        variants_en = getattr(self.engine, "CHAIN_VARIANT_LABELS_EN", {}) or {}
        short_of = getattr(self.engine, "chain_variant_short", None)
        for variant in variants:
            # English in the window; the key ('chemsptd', 'sec', 'default') is what the engine gets.
            label = variants_en.get(variant) or self.engine.CHAIN_VARIANT_LABELS.get(variant, variant)
            shown = short_of(variant) if callable(short_of) else variant
            name = shown if shown == label else f"{shown} - {label}"
            ttk.Radiobutton(self.variant_frame, text=name, value=variant,
                            variable=self.variant_var,
                            command=self._on_variant_change).pack(anchor="w")
        self._refresh_chain_extra()

    def _on_variant_change(self) -> None:
        key = self.chain_var.get()
        if key != "none":
            self.chain_variant_choice[key] = self.variant_var.get()
        self._refresh_chain_extra()

    def _resolve_variant(self, key: str, stored: object, allowed: List[str]) -> str:
        """Variant key behind a stored setting - old spellings map to today's key.

        A saved '20y' names the same chain variant as today's chem-sptd, so such a
        setting is carried over instead of quietly dropping to the standard variant."""
        value = str(stored or "")
        if value in allowed:
            return value
        resolve = getattr(self.engine, "known_chain_variant", None)
        if callable(resolve):
            try:
                mapped = resolve(key, value)
            except Exception:
                mapped = None
            if mapped in allowed:
                self.chain_variant_choice[key] = mapped
                return mapped
        return str(allowed[0] if allowed else "")

    def _current_chain_variant(self) -> str:
        """Variant that belongs to the chain selected in section 2."""
        key = self.chain_var.get()
        if key == "none":
            return ""
        variants_map = {ckey: vars_ for ckey, _display, vars_ in self.chain_choices}
        allowed = variants_map.get(key) or [""]
        chosen = self.variant_var.get()
        if chosen in allowed:
            return chosen
        return self._resolve_variant(key, self.chain_variant_choice.get(key, ""), allowed)

    def _chain_extra_key(self) -> str:
        """The other uranium chain that may be added on top, '' when not possible.

        Offered only for the two chem-sptd variants: an old separated sample keeps
        both series, and their lines together anchor the axis. The secular
        variants are left out on purpose (they overlap almost completely)."""
        key = self.chain_var.get()
        if key not in COMBINABLE_CHAINS:
            return ""
        if self._current_chain_variant() != COMBINE_VARIANT:
            return ""
        variants_map = {ckey: vars_ for ckey, _display, vars_ in self.chain_choices}
        other = "u235" if key == "u238" else "u238"
        if COMBINE_VARIANT not in (variants_map.get(other) or []):
            return ""
        return other

    def _refresh_chain_extra(self) -> None:
        """Label, note and on/off state of the 'second chain' check button."""
        if self.chain_extra_box is None or self.chain_extra_note is None:
            return
        other = self._chain_extra_key()
        if not other:
            if self.chain_extra_var.get():
                self.chain_extra_var.set(False)
            # 22.12.: tk.Checkbutton (wraplength) - State via configure, nicht ttk-state().
            self.chain_extra_box.configure(state="disabled")
            self.chain_extra_box.configure(
                text="second chain: needs U238 or U235 [chem-sptd] in 2")
            self.chain_extra_note.configure(text="")
            return
        self.chain_extra_box.configure(state="normal")
        names_en = getattr(self.engine, "CHAIN_DISPLAY_NAMES_EN", {}) or {}
        display = names_en.get(other) or self.engine.CHAIN_DISPLAY_NAMES.get(other, other)
        self.chain_extra_box.configure(
            text=f"also show {self._symbol(other)} [chem-sptd] - {str(display).capitalize()}")
        if self.chain_extra_var.get():
            self.chain_extra_note.configure(
                text=(f"Both series are analysed together: their lines are calibrated as one "
                      f"(report line 'U238+U235 [chemically separated ...]')."))
        else:
            self.chain_extra_note.configure(
                text=("Optional: adds the chem-sptd variant of the other uranium series, "
                      "with its own overlay colour and a calibration over both series."))

    def _on_chain_extra_change(self) -> None:
        self._refresh_chain_extra()
        self._refresh_nuclide_role_status()

    def _default_nuclide_role(self) -> str:
        """Role of a newly selected nuclide: full without a chain, overlay with one."""
        return "full" if self.chain_var.get() == "none" else "overlay"

    def _nuclide_role(self, key: str) -> str:
        role = self.nuclide_roles.get(key)
        if role in NUCLIDE_ROLE_CHOICES:
            return str(role)
        return self._default_nuclide_role()

    def _set_all_nuclide_roles(self, role: str) -> None:
        if role not in NUCLIDE_ROLE_CHOICES:
            return
        for key in self.nuclide_selected:
            self.nuclide_roles[key] = role
            self.nuclide_roles_touched.add(key)
        self._refresh_nuclide_role_rows()
        self._save_settings()

    def _on_nuclide_role_toggle(self, key: str, which: str) -> None:
        pair = self.nuc_role_vars.get(key)
        if pair is None:
            return
        calib_var, roi_var = pair
        # 'calibrate' and 'ROI/FWHM' are independent (user request 11.12.2026):
        # calibrate alone = engine role 'anchor' (peaks feed the axis fit, but no
        # ROI/FWHM evaluation); calibrate + ROI = 'full'; ROI alone = 'roi';
        # neither = 'overlay'.
        if bool(calib_var.get()) and bool(roi_var.get()):
            role = "full"
        elif bool(calib_var.get()):
            role = "anchor"
        elif bool(roi_var.get()):
            role = "roi"
        else:
            role = "overlay"
        self.nuclide_roles[key] = role
        self.nuclide_roles_touched.add(key)
        self._refresh_nuclide_role_status()

    def _refresh_nuclide_role_rows(self) -> None:
        """Rebuild the rows of section 3b (one per selected nuclide)."""
        if self.nuc_role_frame is None:
            return
        for child in self.nuc_role_frame.winfo_children():
            child.destroy()
        self.nuc_role_vars = {}
        keys = sorted(self.nuclide_selected)
        for key in keys:
            if key not in self.nuclide_roles:
                self.nuclide_roles[key] = self._default_nuclide_role()
        for key in sorted(set(self.nuclide_roles) - set(keys)):
            del self.nuclide_roles[key]
            self.nuclide_roles_touched.discard(key)
        for key in keys:
            role = self.nuclide_roles[key]
            calib_var = tk.BooleanVar(value=(role in ("full", "anchor")))
            roi_var = tk.BooleanVar(value=(role in ("full", "roi")))
            self.nuc_role_vars[key] = (calib_var, roi_var)
            row = ttk.Frame(self.nuc_role_frame)
            row.pack(fill="x", pady=1)
            ttk.Label(row, text=f"{self._symbol(key):8s}", font=("Menlo", 10)).pack(side="left")
            ttk.Checkbutton(row, text="calibrate", variable=calib_var,
                            command=lambda k=key: self._on_nuclide_role_toggle(k, "calib")).pack(
                side="left", padx=(0, 12))
            ttk.Checkbutton(row, text="ROI/FWHM", variable=roi_var,
                            command=lambda k=key: self._on_nuclide_role_toggle(k, "roi")).pack(
                side="left")
            # Short label: the button sits in the row of its own nuclide.
            GNButton(row, text="remove", width=8,
                       command=lambda k=key: self._remove_nuclide(k)).pack(side="right")
        if not keys:
            ttk.Label(self.nuc_role_frame,
                      text="nothing selected in 3 - no overlay, no calibration",
                      foreground="#555555").pack(anchor="w")
        self._refresh_nuclide_role_status()

    def _remove_nuclide(self, key: str) -> None:
        """One nuclide out of the selection (button 'remove' in section 3b)."""
        self._drop_nuclides({key})

    def _remove_highlighted_nuclides(self, _event=None) -> str:
        """Delete key in the list of section 3: every highlighted nuclide is dropped."""
        chosen = {self.nuclide_visible[int(i)] for i in self.nuc_listbox.curselection()
                  if int(i) < len(self.nuclide_visible)}
        self._drop_nuclides(chosen)
        return "break"

    def _drop_nuclides(self, keys: set) -> None:
        if not keys:
            return
        for key in keys:
            self.nuclide_selected.discard(key)
            self.nuclide_roles.pop(key, None)
            self.nuclide_roles_touched.discard(key)
            self.nuc_role_vars.pop(key, None)
        # The rows are rebuilt after this click has finished (a row may destroy
        # the very button that was pressed).
        self.root.after(0, self._refresh_nuclide_list)
        self._save_settings()

    def _refresh_nuclide_role_status(self) -> None:
        if self.nuc_role_status is None:
            return
        keys = sorted(self.nuclide_selected)
        if not keys:
            self.nuc_role_status.configure(text="")
            return
        groups: Dict[str, List[str]] = {}
        for key in keys:
            groups.setdefault(self._nuclide_role(key), []).append(self._symbol(key))
        parts = [f"{NUCLIDE_ROLE_LABELS_EN[role]}: " + ", ".join(groups[role])
                 for role in NUCLIDE_ROLE_CHOICES if role in groups]
        text = "   |   ".join(parts)
        calibrates = ("full" in groups) or ("anchor" in groups)
        if self.chain_var.get() == "none" and not calibrates:
            text += ("\nNo calibration: the spectrum keeps its energy axis exactly as it is "
                     "(peaks and overlays sit on the uncalibrated axis).")
        if self.chain_var.get() != "none" and not calibrates:
            text += "\nCalibration comes from the decay chain alone; the nuclides add no anchor."
        self.nuc_role_status.configure(text=text)

    def _refresh_nuclide_list(self) -> None:
        needle = self.nuc_filter_var.get().strip().lower()
        self.nuc_listbox.delete(0, tk.END)
        self.nuclide_visible = []
        for key, label in self.nuclide_master:
            if needle and needle not in label.lower():
                continue
            index = self.nuc_listbox.index(tk.END)
            self.nuc_listbox.insert(tk.END, label)
            self.nuclide_visible.append(key)
            if key in self.nuclide_selected:
                self.nuc_listbox.selection_set(index)
        count = len(self.nuclide_selected)
        text = ("Selected: none" if count == 0 else
                f"Selected: {count} nuclide(s): " + ", ".join(sorted(self._symbol(n) for n in self.nuclide_selected)[:8])
                + (" ..." if count > 8 else ""))
        if count == 1:
            text += "\n" + self._scheme_text(next(iter(self.nuclide_selected)))
        self.nuc_info.configure(text=text, justify="left")
        self._refresh_nuclide_role_rows()

    def _scheme_text(self, key: str) -> str:
        """Herkunft / Vorlaeufer / was das Schema zeigt (BIPM-Angaben)."""
        mod = getattr(self.engine, "NUCLIDE_SCHEMES_MODULE", None)
        if mod is None:
            return ""
        try:
            if hasattr(mod, "scheme_page_text"):
                return str(mod.scheme_page_text(key))
            return str(mod.nuclide_scheme_note(key) or "")
        except Exception:
            return ""

    def _on_nuclide_select(self, _event=None) -> None:
        chosen = {self.nuclide_visible[int(i)] for i in self.nuc_listbox.curselection()
                  if int(i) < len(self.nuclide_visible)}
        self.nuclide_selected -= set(self.nuclide_visible)
        self.nuclide_selected |= chosen
        self._refresh_nuclide_list()

    def _clear_nuclide_selection(self) -> None:
        self.nuclide_selected.clear()
        self.nuc_listbox.selection_clear(0, tk.END)
        self._refresh_nuclide_list()

    def _refresh_range_list(self) -> None:
        self.range_listbox.delete(0, tk.END)
        for lo, hi in self.ranges:
            self.range_listbox.insert(tk.END, f"{lo:g} - {hi:g} keV")

    def _add_range(self) -> None:
        raw = self.range_entry.get()
        parsed = self.engine.parse_range_spec(raw)
        if parsed is None:
            messagebox.showwarning("Invalid range", "Please use the format 'lo-hi', e.g. 30-700.", parent=self.root)
            return
        if parsed in self.ranges:
            return
        self.ranges.append(parsed)
        self._refresh_range_list()
        self.range_entry.delete(0, tk.END)

    def _remove_range(self) -> None:
        selection = self.range_listbox.curselection()
        if not selection:
            messagebox.showinfo("No selection", "Select a range in the list first.", parent=self.root)
            return
        for index in reversed(sorted(int(i) for i in selection)):
            if 0 <= index < len(self.ranges):
                self.ranges.pop(index)
        self._refresh_range_list()

    def _reset_ranges(self) -> None:
        self.ranges = list(DEFAULT_RANGES)
        self._refresh_range_list()

    def _refresh_input_labels(self) -> None:
        pal = self._palette()
        sample, background, source = self._input_pair()
        self.input_sample_path = sample
        self.input_background_path = background
        self.sample_label.configure(
            text=self._input_text("sample", sample),
            foreground=pal["ok_text"] if sample else pal["warn_text"])
        single = bool(sample) and not background
        self.background_label.configure(
            text=(self._input_text("background", background) if background
                  else ("background: none (single-spectrum mode)" if sample
                        else "background: MISSING")),
            foreground=pal["ok_text"] if background else pal["warn_text"])
        try:
            # 'Swap roles' (Nutzer-Regel 15.12.: IMMER moeglich, solange zwei
            # Spektren im INPUT-Ordner liegen - auch bei festen Namen, dann als
            # manuelle Uebersteuerung; frueher war der Button nach dem ersten
            # Druck fuer immer ausgegraut).
            self.swap_button.configure(
                state="normal" if (sample and background) else "disabled")
        except tk.TclError:
            pass
        # the red warning rides below section 1 while a single spectrum is in use
        try:
            if single:
                self.no_bg_warning.configure(foreground=pal["warn_text"])
                self.no_bg_warning.pack(after=self.input_note,
                                        anchor="w", padx=6, pady=(0, 6))
            else:
                self.no_bg_warning.pack_forget()
        except tk.TclError:
            pass
        if sample and background:
            self.status_var.set(f"INPUT folder: {INPUT_DIR}   (roles: from {source})")
        elif sample:
            self.status_var.set(
                f"INPUT folder: {INPUT_DIR}   -   single spectrum, no background "
                "(see the red warning)")
        else:
            found = ", ".join(os.path.basename(p) for p in self._input_candidates()) or "no CSV file"
            self.status_var.set(f"INPUT folder: {INPUT_DIR}   -   two spectra needed, found: {found}")

    def _input_text(self, role: str, path: Optional[str]) -> str:
        if not path:
            return f"{role}: MISSING"
        total = self._total_counts(path)
        counts = f"   -   total counts {total:,.0f}" if total is not None else ""
        return f"{role}: {os.path.basename(path)}{counts}"

    def _input_pair(self) -> Tuple[Optional[str], Optional[str], str]:
        """Which spectrum is the sample and which is the background - same rule as
        the engine: the known names (sample.csv / background.csv) decide, otherwise
        exactly two spectra in INPUT are sorted by total counts (more = sample).
        A single CSV in INPUT is the sample with no background (single-spectrum
        mode). The 'Swap roles' button reverses an automatic decision."""
        named_sample = self._find_input_file("sample.csv")
        if not named_sample:
            # 30.12.2026 (Nutzer-Wunsch, "Backgr. Cal."): das Kalibrierungs-
            # Werkzeug benennt die kalibrierte Sample-Datei auf
            # bgCal_<name>.csv um - ein solcher File uebernimmt die Sample-
            # Rolle, solange keine sample.csv existiert.
            try:
                for _entry in sorted(os.listdir(INPUT_DIR), key=str.lower):
                    if (_entry.lower().startswith("bgcal_")
                            and _entry.lower().endswith(".csv")
                            and os.path.isfile(os.path.join(INPUT_DIR, _entry))):
                        named_sample = os.path.join(INPUT_DIR, _entry)
                        break
            except OSError:
                pass
        named_background = self._find_input_file("background.csv")
        fixed = {os.path.realpath(p) for p in (named_sample, named_background) if p}
        rest = [p for p in self._input_candidates() if os.path.realpath(p) not in fixed]
        pair: Optional[Tuple[str, str]] = None
        if named_sample and named_background:
            pair = (named_sample, named_background)
        elif (named_sample or named_background) and len(rest) == 1:
            other = rest[0]
            pair = (named_sample, other) if named_sample else (other, named_background)
        elif not fixed and len(rest) == 2:
            totals = {os.path.realpath(p): (self._total_counts(p) or 0.0) for p in rest}
            ranked = sorted(rest, key=lambda p: totals[os.path.realpath(p)], reverse=True)
            pair = (ranked[0], ranked[1])
        if pair is None:
            if not fixed and len(rest) == 1:
                # Single-spectrum mode (Nutzer-Wunsch 10.12.2026): the one CSV
                # in INPUT is the sample and there is no background - the run
                # builds a zero background from it (_zero_background_for).
                # Before this branch the app answered "Missing files" for any
                # single file that was not named sample.csv/background.csv.
                return rest[0], None, "single"
            return named_sample, named_background, "names"
        # 15.12. (Nutzer-Regel "IMMER"): der Swap uebersteuert JEDE automatische
        # Entscheidung - auch die der festen Namen. Es gibt zwei Spektren im
        # INPUT-Ordner, dann kann der Nutzer die Rollen frei tauschen.
        by_counts = not fixed
        sample, background = pair
        swapped = bool(self.input_swap_var.get())
        if swapped:
            sample, background = background, sample
        if swapped:
            source = "swapped counts" if by_counts else "swapped names"
        else:
            source = "counts" if by_counts else "names"
        return sample, background, source

    def _swap_input_roles(self) -> None:
        self.input_swap_var.set(not self.input_swap_var.get())
        self._refresh_input_labels()
        self._save_settings()

    def _zero_background_for(self, sample: str) -> Optional[str]:
        """Single-spectrum runs (no background file in INPUT): a zero-count file
        on the sample's energy axis - the engine's subtraction then yields the
        sample itself, so manual/auto/interactive all work unchanged. The file
        lives in the system temp folder (the repo stays clean) and is cached
        per sample path."""
        cache = getattr(self, "_zero_bg_cache", None)
        if cache and cache[0] == os.path.realpath(sample):
            return cache[1]
        try:
            rows = self.engine.load_two_columns(sample, 0)
            if not rows:
                return None
            import tempfile
            path = os.path.join(tempfile.gettempdir(),
                                "gamma_ninja_zero_background.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("Energy,Counts\n")
                for e, _c in rows:
                    fh.write(f"{e!r},0\n")
            self._zero_bg_cache = (os.path.realpath(sample), path)
            return path
        except BaseException:
            return None

    def _input_candidates(self) -> List[str]:
        """All .csv files in INPUT that could be a spectrum (net.csv / roi.csv are output)."""
        fn = getattr(self.engine, "input_candidates", None)
        if callable(fn):
            try:
                return list(fn(INPUT_DIR))
            except BaseException:
                pass
        out: List[str] = []
        try:
            for entry in sorted(os.listdir(INPUT_DIR), key=str.lower):
                if entry.lower() in ("net.csv", "roi.csv"):
                    continue
                if entry.lower().endswith(".csv") and os.path.isfile(os.path.join(INPUT_DIR, entry)):
                    out.append(os.path.join(INPUT_DIR, entry))
        except OSError:
            return []
        return out

    def _total_counts(self, path: str) -> Optional[float]:
        fn = getattr(self.engine, "spectrum_total", None)
        if not callable(fn):
            return None
        try:
            return float(fn(path))
        except BaseException:          # the engine reports a broken file with SystemExit
            return None

    def _find_input_file(self, name: str) -> Optional[str]:
        want = name.lower()
        try:
            for entry in sorted(os.listdir(INPUT_DIR)):
                if entry.lower() == want and os.path.isfile(os.path.join(INPUT_DIR, entry)):
                    return os.path.join(INPUT_DIR, entry)
        except OSError:
            return None
        return None

    # --- Run ---------------------------------------------------------------

    def _build_argv(self, sample: str, background: str,
                     auto_mode: bool = False) -> Optional[List[str]]:
        # The two spectra are passed explicitly, so the window decides which file
        # is the sample and which is the background (see _input_pair / 'Swap roles').
        argv: List[str] = [f"INPUT/{os.path.basename(sample)}"]
        # the single-spectrum mode passes a zero-background file from the temp
        # folder - absolute paths go through unchanged
        argv.append(background if os.path.isabs(background)
                    else f"INPUT/{os.path.basename(background)}")
        if auto_mode:
            # Auto mode: the engine gets no selection at all - it reads the peak
            # list, ranks the candidates and we keep the suggestions in the panel.
            argv += ["--auto-suggest", "--no-auto-apply",
                     "--auto-variants", str(AUTO_VARIANT_COUNT)]
            if self.auto_fresh_var.get():
                # Fresh sample: I-131, Tc-99m, Ir-192 and the like are expected,
                # so the engine also lists nuclides with a short half-life.
                argv += ["--auto-all-half-lives"]
        chain = self.chain_var.get()
        if not auto_mode and chain != "none":
            variant = self.chain_variant_choice.get(chain) or ""
            argv += ["--chain", f"{chain}:{variant}" if variant else chain]
            extra = self._chain_extra_key() if self.chain_extra_var.get() else ""
            if extra:
                # Second --chain: the engine then calibrates over both series.
                argv += ["--chain", f"{extra}:{COMBINE_VARIANT}"]
        nuclides = ([] if auto_mode else
                    sorted(k for k in self.nuclide_selected if k not in SINGLE_NUCLIDE_EXCLUDE))
        if nuclides:
            # Role per nuclide, as chosen in 3b: 'k40:full', 'cs137:roi', 'bi214:overlay'.
            argv += ["--nuclide", ",".join(f"{k}:{self._nuclide_role(k)}" for k in nuclides)]
        if not auto_mode:
            # Manual Overlay: the plot shows exactly what sections 2/3/3b define
            # (plus the range/smoothing/Compton settings) - no automatic 'NA1 - ...'
            # foreign-peak marks on top (user report 11.12.2026: they read as
            # auto-detect running along with the manual run).
            argv.append("--no-foreign-report")
        smooth = self.smooth_var.get()
        if smooth != "none":
            argv += ["--smooth", smooth]
        for lo, hi in self.ranges:
            argv += ["--plot-range", f"{lo:g}-{hi:g}"]
        argv.append("--no-range-prompt")
        if self.log_plot_var.get():
            argv.append("--log-plot")
        if not self.chain_scheme_var.get():
            argv.append("--no-chain-scheme")
        if not self.nuclide_scheme_var.get():
            argv.append("--no-nuclide-scheme")
        if self.compton_var.get():
            argv.append("--compton-force")
            if str(self.compton_mode_var.get()).strip().lower().startswith("sens"):
                argv += ["--compton-min-peak-snr", "4.0",
                         "--compton-min-snr", "2.2",
                         "--compton-backscatter-min-snr", "2.0"]
        else:
            argv.append("--no-compton-pattern")
        argv += ["--clip", "negative" if self.clip_neg_var.get() else "none"]
        if self.matrix_var.get():
            argv.append("--matrix")
        elif self.dark_var.get():
            argv.append("--dark")
        return argv

    def _start_auto_run(self) -> None:
        """Auto Detect: skip every manual entry and let the engine report peaks."""
        self._start_run(auto_mode=True)

    # --- V0.23 Interactive Mode -------------------------------------------

    def _start_interactive(self) -> None:
        """Open the mouse window on the net spectrum (worker prepares the data)."""
        if self.worker is not None and self.worker.is_alive():
            messagebox.showinfo("Already running",
                                "Please wait until the current run has finished.", parent=self.root)
            return
        sample, background, _source = self._input_pair()
        if not sample:
            found = ", ".join(os.path.basename(p) for p in self._input_candidates()) or "no CSV file"
            messagebox.showerror(
                "Missing files",
                "INPUT needs the sample spectrum.\n"
                "Any .csv file works; a background spectrum is recommended "
                "(see the red warning).\n\n"
                f"Folder: {INPUT_DIR}\nFound: {found}", parent=self.root)
            self.open_input_dir()
            return
        if not background:
            # single-spectrum mode: net = sample, see _zero_background_for
            background = self._zero_background_for(sample) or ""
            if not background:
                messagebox.showerror(
                    "Missing files",
                    f"The sample '{os.path.basename(sample)}' could not be read - "
                    "no zero background could be built.", parent=self.root)
                return
        self.status_var.set("Interactive mode: preparing the net spectrum ...")
        self.interactive_button.configure(state="disabled")
        # 25.12.2026: die Clip-Choice des Interactive Mode kommt aus der
        # EIGENEN Checkbox (Menüband des Fensters, gespeicherte Wahl) - nicht
        # mehr aus Sektion 1. Der Wert wird hier im Main-Thread geholt und
        # mitgegeben (sauberer als ein Tk-Var-Zugriff aus dem Worker).
        clip = bool(self.interactive_clip_var.get())
        self._prepare_worker = threading.Thread(
            target=self._prepare_interactive, args=(sample, background, clip),
            daemon=True)
        self._prepare_worker.start()

    def _prepare_interactive(self, sample: str, background: str,
                             clip: bool = True) -> None:
        """Worker thread: net spectrum, census smoothing, peak inventory,
        resolution model and the chain fingerprints of the inventory - the
        hover window answers everything from these numbers."""
        engine = self.engine
        try:
            s_rows = engine.load_two_columns(sample, 0)
            if background:
                b_rows = engine.load_two_columns(background, 0)
            else:
                b_rows = []
            n = min(len(s_rows), len(b_rows)) if b_rows else len(s_rows)
            energies = [float(s_rows[i][0]) for i in range(n)]
            # 25.12.2026: clip = die Wahl der Fenster-Checkbox (s. oben); in
            # single-spectrum mode is the sample IS the net spectrum
            if b_rows:
                nets = [(max(0.0, float(s_rows[i][1]) - float(b_rows[i][1]))
                         if clip else float(s_rows[i][1]) - float(b_rows[i][1]))
                        for i in range(n)]
            else:
                nets = [(max(0.0, float(s_rows[i][1])) if clip
                         else float(s_rows[i][1])) for i in range(n)]
            energies, nets = engine._sorted_series(energies, nets)
            if not energies:
                raise ValueError("the spectra hold no data")
            disp = engine.smooth_counts(nets, engine.INTERACTIVE_SMOOTH_WINDOW)
            # The inventory smooths on its own (auto_detect_smoothing) - once,
            # exactly like the auto path. Pre-smoothing smoothed twice and ate
            # the weak U238 lines.
            peaks, _sigma = engine.auto_detect_peak_inventory(
                energies, nets, smooth_window=engine.INTERACTIVE_SMOOTH_WINDOW)
            model = engine.ResolutionModel(
                engine.DEFAULT_FWHM_AT_REF, engine.DEFAULT_E_REF,
                engine.DEFAULT_FWHM_EXPONENT)
            hints = engine.interactive_chain_hints(
                peaks, model, energies[0], energies[-1])
            # 25.12.2026: die Rohreihen + die verwendete Clip-Wahl kommen mit,
            # damit das Fenster die Clip-Checkbox live umschalten kann (Netto
            # aus den Rohdaten neu berechnen, ohne die CSV erneut zu laden).
            self._queue_put(("interactive", {
                "sample": sample, "background": background,
                "energies": energies, "nets": nets, "disp": disp,
                "peaks": peaks, "model": model, "hints": hints,
                "s_rows": s_rows, "b_rows": b_rows, "clip_used": clip,
            }))
        except Exception:
            self._queue_put(("log", traceback.format_exc()))
            self._queue_put(("interactive_fail", None))

    def _open_interactive_window(self, data: Dict[str, object]) -> None:
        self.interactive_button.configure(state="normal")
        self.status_var.set("Interactive mode open - mark signals with the mouse.")
        self.interactive_window = InteractiveModeWindow(self, data)

    def _start_interactive_pdf(self, spec_path: str) -> None:
        """Run the engine on the interactive spec - the same worker/preview
        machinery as the other modes; the PDF opens like any other when written."""
        argv = ["--interactive", spec_path]
        if self.matrix_var.get():
            argv.append("--matrix")
        elif self.dark_var.get():
            argv.append("--dark")
        self._clear_pages()
        self.pdf_path = None
        self.net_csv_path = None
        self.roi_csv_path = None
        self.start_button.configure(state="disabled")
        self.auto_button.configure(state="disabled")
        self.status_var.set("Interactive report writing ...")
        self.run_started = time.time()
        self._append_log("Run: " + " ".join(argv))
        self.worker = threading.Thread(target=self._run_engine, args=(argv,),
                                       daemon=True)
        self.worker.start()

    def _start_run(self, auto_mode: bool = False) -> None:
        if self.worker is not None and self.worker.is_alive():
            messagebox.showinfo("Already running", "Please wait until the current run has finished.", parent=self.root)
            return
        sample, background, source = self._input_pair()
        if not sample:
            found = ", ".join(os.path.basename(p) for p in self._input_candidates()) or "no CSV file"
            messagebox.showerror(
                "Missing files",
                "INPUT needs the sample spectrum.\n"
                "Any .csv file works; a background spectrum is recommended "
                "(see the red warning).\n\n"
                f"Folder: {INPUT_DIR}\nFound: {found}", parent=self.root)
            self.open_input_dir()
            return
        if not background:
            # single-spectrum mode: net = sample via a zero-background file
            background = self._zero_background_for(sample) or ""
            if not background:
                messagebox.showerror(
                    "Missing files",
                    f"The sample '{os.path.basename(sample)}' could not be read - "
                    "no zero background could be built.", parent=self.root)
                return
        if not self.ranges:
            messagebox.showwarning("No plot range", "Please add at least one plot range.", parent=self.root)
            return
        argv = self._build_argv(sample, background, auto_mode=auto_mode) or []
        if auto_mode:
            self.auto_csv_path = None
        self.preview_target_px = max(600, self.preview_frame.winfo_width(),
                                     int(self.root.winfo_screenwidth() * 0.95))
        self._save_settings()
        self._clear_pages()
        self.pdf_path = None
        self.net_csv_path = None
        self.roi_csv_path = None
        self.start_button.configure(state="disabled")
        self.auto_button.configure(state="disabled")
        self.status_var.set("Auto Detect running ..." if auto_mode else "Analysis running ...")
        self.run_started = time.time()
        self._append_log(("Auto Detect run: " if auto_mode else "Run: ") + " ".join(argv))
        self._append_log(
            f"Roles: sample = {os.path.basename(sample)}  |  "
            f"background = {os.path.basename(background)}  ({source})")
        self.worker = threading.Thread(target=self._run_engine, args=(argv,), daemon=True)
        self.worker.start()

    def _run_engine(self, argv: List[str]) -> None:
        engine = self.engine
        shutil.rmtree(PREVIEW_DIR, ignore_errors=True)
        os.makedirs(PREVIEW_DIR, exist_ok=True)

        real_pdf_pages = engine.PdfPages
        put = self._queue_put
        preview_px = self.preview_target_px     # copied in _start_run (no Tk in a thread)

        class PreviewPdfPages:
            """Also writes every PDF page as PNG for the window preview."""

            def __init__(self, path: str) -> None:
                self.real = real_pdf_pages(path) if real_pdf_pages is not None else None
                self.path = path
                self.count = 0

            def savefig(self, fig, **_kwargs) -> None:
                self.count += 1
                try:
                    png = os.path.join(PREVIEW_DIR, f"page_{self.count:02d}.png")
                    fig.savefig(png, dpi=preview_dpi_for(fig, preview_px))
                    put(("page", (png, page_label(fig, self.count))))
                except Exception as exc:
                    put(("log", f"Preview page {self.count} failed: {exc}"))
                if self.real is not None:
                    # The pages are pure vector graphics (the SNE page seal was
                    # removed); PDF_PAGE_DPI only fixes the writing resolution.
                    self.real.savefig(fig, dpi=PDF_PAGE_DPI)

            def close(self) -> None:
                if self.real is not None:
                    self.real.close()

        engine.PdfPages = PreviewPdfPages

        old_stdin, old_stdout = sys.stdin, sys.stdout
        old_stderr, old_argv = sys.stderr, list(sys.argv)
        old_print = builtins.print
        stream = QueueStream(self._queue_put)
        sys.stdin = io.StringIO("")          # no console prompts
        sys.stdout = stream
        sys.stderr = stream
        sys.argv = ["hard_subtract.py"] + argv
        code = 0
        try:
            engine.main()
        except SystemExit as exc:
            code = exc.code if isinstance(exc.code, int) else 1
        except BaseException:
            self._queue_put(("log", traceback.format_exc()))
            code = 1
        finally:
            stream.flush()
            sys.stdin, sys.stdout, sys.stderr = old_stdin, old_stdout, old_stderr
            sys.argv = old_argv
            builtins.print = old_print
            engine.PdfPages = real_pdf_pages
            self._queue_put(("done", code))

    # --- Queue / display ----------------------------------------------------

    def _queue_put(self, item: Tuple[str, object]) -> None:
        self.queue.put(item)

    def _drain_queue(self) -> None:
        try:
            for _ in range(200):
                if self.queue.empty():
                    break
                kind, payload = self.queue.get_nowait()
                if kind == "log":
                    self._handle_log_line(str(payload))
                elif kind == "page":
                    path, title = payload  # type: ignore[misc]
                    self.pages.append((str(path), str(title)))
                    self._refresh_page_box()
                elif kind == "interactive":
                    self._open_interactive_window(dict(payload))  # type: ignore
                elif kind == "interactive_fail":
                    self.interactive_button.configure(state="normal")
                    self.status_var.set(
                        "Interactive mode: preparation failed - see the log.")
                elif kind == "done":
                    self._finish_run(int(payload))  # type: ignore[arg-type]
        finally:
            self.root.after(80, self._drain_queue)

    def _handle_log_line(self, line: str) -> None:
        text = line.rstrip("\n")
        if text.startswith("AUTOVAR\t") or text.startswith("AUTODETECT\t"):
            # Machine lines of the engine (peak inventory, candidate ranking). The
            # human-readable Auto Detect block above them stays in the log; the
            # tables themselves are in the PDF and in OUTPUT/auto_detect.csv.
            return
        if text.startswith("PDF with all plot pages written: "):
            self.pdf_path = text.split(": ", 1)[1].strip()
        elif text.startswith("Writing ") and " to " in text:
            self.net_csv_path = text.split(" to ", 1)[1].strip()
        elif text.startswith("ROI file written: "):
            self.roi_csv_path = text.split(": ", 1)[1].strip()
        elif text.startswith("Auto Detect table written: "):
            self.auto_csv_path = text.split(": ", 1)[1].strip()
        self._append_log(text, from_engine=True)

    def _append_log(self, line: str, from_engine: bool = False) -> None:
        self.raw_log.append((line, from_engine))
        if len(self.raw_log) > 4000:
            del self.raw_log[:2000]
            self._rebuild_log()
            return
        self._log_insert(line)

    def _log_insert(self, text: str) -> None:
        self.log_text.insert("end", text + "\n")
        self.log_text.see("end")

    def _rebuild_log(self) -> None:
        """Rebuild the log - used when toggling German/English."""
        self.log_text.delete("1.0", "end")
        for line, from_engine in self.raw_log:
            self.log_text.insert("end", line + "\n")
        self.log_text.see("end")

    def _clear_log(self) -> None:
        self.raw_log = []
        self.log_text.delete("1.0", "end")

    def _block_log_keys(self, event) -> Optional[str]:
        """The log is read-only; Ctrl/Cmd + C and Ctrl/Cmd + A stay allowed."""
        if event.state & 0x4 and str(event.keysym).lower() in {"c", "a"}:
            return None
        return "break"

    def _clear_pages(self) -> None:
        self.pages = []
        self.current_page = 0
        self.photo = None
        self.src_img = None
        self.src_path = None
        self.preview_label.configure(image="")
        self.page_box.configure(values=[])
        self.page_box.set("")
        for view in self._preview_views():
            view["cx"] = 0.5
            view["cy"] = 0.5
            view["photo"] = None
            view["label"].configure(image="", text="")

    def _refresh_page_box(self) -> None:
        values = [f"{i + 1}. {title}" for i, (_p, title) in enumerate(self.pages)]
        self.page_box.configure(values=values)
        if self.pages:
            self.page_box.current(self.current_page)
            self._show_current_page()

    def _select_page_index(self) -> None:
        index = self.page_box.current()
        if 0 <= index < len(self.pages):
            self.current_page = index
            self._show_current_page()

    def _step_page(self, delta: int) -> None:
        if not self.pages:
            return
        self.current_page = max(0, min(len(self.pages) - 1, self.current_page + delta))
        self.page_box.current(self.current_page)
        self._show_current_page()

    # --- Preview: field, zoom, pan and the full size window -------------------

    def _preview_views(self) -> List[Dict[str, object]]:
        """All preview fields that are currently alive."""
        views: List[Dict[str, object]] = []
        dock = getattr(self, "dock_view", None)
        if dock is not None:
            views.append(dock)
        full = self.full_view
        if full is not None and self._alive(full["top"]):
            views.append(full)
        return views

    @staticmethod
    def _alive(widget) -> bool:
        """Is this Tk widget still there? winfo_exists raises instead of answering."""
        try:
            return bool(widget.winfo_exists())
        except tk.TclError:
            return False

    def _make_preview_area(self, parent: tk.Misc) -> Dict[str, object]:
        """One preview field: picture plus the two scrollbars for panning.

        grid (and not pack) is used on purpose: it keeps the place of every
        part, so showing and hiding the scrollbars never takes width or height
        away from the picture in a surprising way.
        """
        pal = self._palette()
        frame = ttk.Frame(parent, relief="groove", borderwidth=1)
        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)
        view: Dict[str, object] = {"frame": frame, "zoom": 0.0, "cx": 0.5, "cy": 0.5,
                                   "span_x": 1.0, "span_y": 1.0, "photo": None,
                                   "title": None, "top": None}
        label = tk.Label(frame, background=pal["preview"])
        label.grid(row=0, column=0, sticky="nsew")
        vbar = ttk.Scrollbar(frame, orient="vertical",
                             command=lambda first, last: self._pan_preview(view, "y", first, last))
        vbar.grid(row=0, column=1, sticky="ns")
        hbar = ttk.Scrollbar(frame, orient="horizontal",
                             command=lambda first, last: self._pan_preview(view, "x", first, last))
        hbar.grid(row=1, column=0, sticky="ew")
        vbar.grid_remove()
        hbar.grid_remove()
        view["label"] = label
        view["vbar"] = vbar
        view["hbar"] = hbar

        # Das Mausrad gehoert jetzt zum zentralen Handler (_on_wheel): der erkennt
        # an der Mausposition, ob dieses Vorschau-Feld gemeint ist. Ein eigenes
        # Enter/Leave-Rate um globale Bindungen war nicht noetig und hat das
        # Scrollen im Auswahlbereich blockiert.
        def drag(event) -> Optional[str]:
            if float(view["zoom"]) <= 0.0:
                return None
            self._move_preview(
                view,
                -event.dx * float(view["span_x"]) / max(60, frame.winfo_width()),
                -event.dy * float(view["span_y"]) / max(60, frame.winfo_height()))
            return "break"

        label.bind("<Button-1>", lambda e: None)      # needed so B1-Motion arrives
        label.bind("<B1-Motion>", drag)
        try:
            frame.configure(background=pal["preview_frame"])
        except tk.TclError:
            pass
        return view

    def _set_preview_zoom(self, view: Dict[str, object], value: str) -> None:
        """Zoom of one preview field; the centre of the view stays where it is."""
        view["zoom"] = float(PREVIEW_ZOOM_FACTORS.get(value, 0.0))
        if view is self.dock_view:
            self.preview_zoom_choice = value
        else:
            self.preview_zoom_choice_full = value
        self._render_preview(view)
        self._sync_preview_title()
        self._save_settings()

    def _pan_preview(self, view: Dict[str, object], axis: str, first: float, last: float) -> None:
        """Scrollbar of a preview field was moved."""
        view["cx" if axis == "x" else "cy"] = max(0.0, min(1.0, (first + last) / 2.0))
        self._render_preview(view)

    def _move_preview(self, view: Dict[str, object], fx: float, fy: float) -> None:
        """Move the shown part of the page by fractions of the page."""
        if float(view["zoom"]) <= 0.0:
            return
        view["cx"] = max(0.0, min(1.0, float(view["cx"]) + fx))
        view["cy"] = max(0.0, min(1.0, float(view["cy"]) + fy))
        self._render_preview(view)

    def _open_full_preview(self) -> None:
        """Preview field over the whole screen.

        A preview can only hold one picture point per screen point, so the way
        to more picture points is a bigger field: the full screen gives around
        1.7 times as many points as the field in the window. Zoom and scrollbars
        then show parts of the page in the full resolution of the export.
        """
        if not self.pages:
            return
        full = self.full_view
        if full is not None and self._alive(full["top"]):
            full["top"].lift()
            self._render_preview(full)
            self._sync_preview_title()
            return
        pal = self._palette()
        top = tk.Toplevel(self.root)
        top.title("Page preview - full size")
        try:
            top.configure(background=pal["panel"])
        except tk.TclError:
            pass
        view = self._make_preview_area(top)
        view["top"] = top
        # eigenes Fenster = eigene globale Mausrad-Bindung (siehe _install_wheel_dispatch)
        self._bind_wheel_to_toplevel(top)

        controls = ttk.Frame(top)
        controls.pack(side="top", fill="x", padx=6, pady=(4, 2))
        GNButton(controls, text="◀", width=4,
                   command=lambda: self._step_page(-1)).pack(side="left")
        title = ttk.Label(controls, text="", font=("Helvetica", 10))
        title.pack(side="left", padx=6)
        GNButton(controls, text="▶", width=4,
                   command=lambda: self._step_page(1)).pack(side="left")
        GNButton(controls, text="Close", command=top.destroy).pack(side="right")
        zoom_box = ttk.Combobox(controls, state="readonly", width=8,
                                values=list(PREVIEW_ZOOM_STEPS), font=("Helvetica", 10))
        zoom_box.set(self.preview_zoom_choice_full)
        zoom_box.pack(side="right", padx=(0, 8))
        zoom_box.bind("<<ComboboxSelected>>", lambda e: self._set_preview_zoom(view, zoom_box.get()))
        ttk.Label(controls, text="Preview zoom", foreground="#777777").pack(side="right",
                                                                            padx=(0, 3))
        ttk.Label(controls, text="drag / wheel / arrow keys = pan",
                  foreground="#777777").pack(side="right", padx=(0, 10))
        view["title"] = title
        view["zoom"] = float(PREVIEW_ZOOM_FACTORS.get(self.preview_zoom_choice_full, 0.0))
        view["frame"].pack(fill="both", expand=True, padx=6, pady=(0, 6))

        def close() -> None:
            top.destroy()
            if self.full_view is not None and self.full_view.get("top") is top:
                self.full_view = None

        top.protocol("WM_DELETE_WINDOW", close)
        top.bind("<Escape>", lambda e: close())

        def pan_key(event, fx: float, fy: float) -> str:
            self._move_preview(view, fx * PREVIEW_PAN_STEP * float(view["span_x"]),
                               fy * PREVIEW_PAN_STEP * float(view["span_y"]))
            return "break"

        for arrow, fx, fy in (("<Left>", -1.0, 0.0), ("<Right>", 1.0, 0.0),
                              ("<Up>", 0.0, -1.0), ("<Down>", 0.0, 1.0)):
            top.bind(arrow, lambda e, fx=fx, fy=fy: pan_key(e, fx, fy))
        top.bind("<Configure>", lambda e: self._on_preview_resize())

        top.geometry(f"{self.root.winfo_screenwidth()}x"
                     f"{max(420, self.root.winfo_screenheight() - 34)}+0+0")
        self.full_view = view
        self._render_preview(view)
        self._sync_preview_title()

        def settle() -> None:
            """The window only has its real size a moment after it was created."""
            if self.full_view is view:
                self._render_preview(view)
                self._sync_preview_title()

        top.after(90, settle)
        top.after(280, settle)

    def _sync_preview_title(self) -> None:
        """Page name and preview size in the control row of the full window."""
        full = self.full_view
        if full is None or not full["top"].winfo_exists():
            return
        title = full.get("title")
        if title is None or not self.pages:
            return
        label = full["label"]
        title.configure(
            text=f"{self.current_page + 1}. {self.pages[self.current_page][1]}"
                 f"   -   preview {label.winfo_width()} x {label.winfo_height()} points")

    def _show_current_page(self) -> None:
        if not self.pages:
            return
        for view in self._preview_views():
            self._render_preview(view)
        self._sync_preview_title()

    def _free_height(self, frame) -> int:
        """Height a field may ask for without squeezing the parts above and below it.

        A Tk picture also determines how much space its widget asks for in the
        layout. Without this ceiling the preview would ask for a little more at
        every render and would end up squeezing the log out of the window.
        """
        parent = frame.master
        if parent is None or not self._alive(parent):
            return 100000
        try:
            others = sum(w.winfo_reqheight() for w in parent.winfo_children() if w is not frame)
            available = parent.winfo_height()
        except tk.TclError:
            return 100000
        return max(120, available - others - PREVIEW_FIELD_MARGIN)

    def _render_preview(self, view: Dict[str, object]) -> None:
        """Current page into one preview field, at the size of that field."""
        if not self.pages or not self._alive(view["frame"]):
            return
        frame = view["frame"]
        label = view["label"]
        path = self.pages[self.current_page][0]
        if not os.path.isfile(path):
            return
        zoom = float(view["zoom"])
        bars = 0 if zoom <= 0.0 else PREVIEW_SCROLL_BAR
        width = max(160, frame.winfo_width() - bars - PREVIEW_FIELD_MARGIN)
        height = max(120, frame.winfo_height() - bars - PREVIEW_FIELD_MARGIN)
        height = min(height, self._free_height(frame))
        try:
            if self.src_path != path or self.src_img is None:   # read a page only once
                with Image.open(path) as image:
                    self.src_img = image.convert("RGB")
                self.src_path = path
            out, (left, top, right, bottom) = _preview_view(
                self.src_img, width, height, zoom, float(view["cx"]), float(view["cy"]))
            view["photo"] = ImageTk.PhotoImage(out)
        except Exception as exc:
            view["photo"] = None
            label.configure(text=f"Preview unavailable: {exc}")
            return
        view["span_x"] = max(0.01, right - left)
        view["span_y"] = max(0.01, bottom - top)
        label.configure(image=view["photo"], text="")
        if zoom > 0.0:
            view["vbar"].grid()
            view["hbar"].grid()
            view["vbar"].set(top, bottom)
            view["hbar"].set(left, right)
        else:
            view["vbar"].grid_remove()
            view["hbar"].grid_remove()
        if view is self.dock_view:
            self.photo = view["photo"]        # keep a reference: Tk images are GC'd

    def _on_preview_resize(self, _event=None) -> None:
        if self.fit_job is not None:
            self.root.after_cancel(self.fit_job)
        self.fit_job = self.root.after(140, self._show_current_page)

    def _finish_run(self, code: int) -> None:
        self.start_button.configure(state="normal")
        self.auto_button.configure(state="normal")
        self.interactive_button.configure(state="normal")
        elapsed = time.time() - self.run_started
        if code == 0:
            pages = len(self.pages)
            self.status_var.set(
                f"Done in {elapsed:.1f} s - {pages} page(s); PDF: "
                f"{self.pdf_path or OUTPUT_DIR}")
            if self.pdf_path and self.open_pdf_var.get():
                self._open_path(self.pdf_path)
        else:
            self.status_var.set(f"Aborted/failed (code {code}) after {elapsed:.1f} s - see the log.")
            messagebox.showerror(
                "Run failed",
                "The analysis was aborted. Details are in the log.", parent=self.root)

    # --- Actions -------------------------------------------------------------

    def open_input_dir(self) -> None:
        try:
            os.makedirs(INPUT_DIR, exist_ok=True)
        except OSError as exc:
            messagebox.showerror("Folder", f"INPUT could not be created: {exc}", parent=self.root)
            return
        self._open_path(INPUT_DIR)
        self._refresh_input_labels()

    def open_output_dir(self) -> None:
        self._open_path(OUTPUT_DIR)

    def _open_path(self, path: Optional[str]) -> None:
        """Open a file or folder with the program the system uses for it.

        "open" is a macOS command and exists on no other system; calling it on
        Windows answers [WinError 2] "Das System kann die angegebene Datei nicht
        finden" - which looked like a wrong OUTPUT/INPUT path although the path
        was right. Windows gets os.startfile, Linux gets xdg-open, macOS keeps
        "open". These are the same three branches the engine uses in
        hard_subtract.py: open_path(), so the window and the engine now behave
        alike on every system.
        """
        target = str(path or "")
        if not target or not os.path.exists(target):
            messagebox.showinfo("Not found", "This file/folder does not exist (yet).", parent=self.root)
            return
        try:
            if sys.platform.startswith("win"):
                os.startfile(target)
            elif sys.platform.startswith("darwin"):
                subprocess.Popen(["open", target])
            else:
                subprocess.Popen(["xdg-open", target])
        except Exception as exc:
            messagebox.showerror("Open failed", f"{exc}\n\n{target}", parent=self.root)

    def _open_help_menu(self, _event=None) -> None:
        """Pop the small Help menu under the Help button: the ReadMe and the link
        to the GitHub repository (updates)."""
        menu = tk.Menu(self.root, tearoff=0)
        menu.add_command(label="ReadMe (README.txt)", command=self._show_readme)
        menu.add_separator()
        menu.add_command(label="GitHub repository (updates)",
                         command=lambda: webbrowser.open(GITHUB_URL))
        x = self.help_button.winfo_rootx()
        y = self.help_button.winfo_rooty() + self.help_button.winfo_height() + 2
        try:
            menu.tk_popup(x, y)      # grabs the pointer, releases itself on dismiss
        except Exception:
            menu.post(x, y)

    # --- Activity calculator (V0.25) ----------------------------------------

    def _open_calculator(self) -> None:
        """Opens the Bq/kg activity calculator in its own window (File menu).
        The math lives in calculator_window.py (next to this file); the
        reference values and the measurement history are kept in
        gui/calculator.json."""
        if self.calculator is not None:
            try:
                top = self.calculator.top
                if top is not None and top.winfo_exists():
                    top.lift()
                    top.focus_force()
                    return
            except tk.TclError:
                pass
            self.calculator = None
        try:
            if HERE not in sys.path:
                sys.path.insert(0, HERE)
            from calculator_window import ActivityCalculatorWindow
        except Exception as exc:
            messagebox.showerror("Activity calculator",
                                 f"calculator_window.py could not be loaded:\n{exc}", parent=self.root)
            return
        # the app's own nuclide table fills the nuclide dropdown
        try:
            nuclides = [(key, self._symbol(key))
                        for key, _label in self._nuclide_master()]
        except Exception:
            nuclides = None
        self.calculator = ActivityCalculatorWindow(
            self.root, palette=self._palette(), nuclides=nuclides,
            on_close=self._calculator_closed,
            # V0.33: the PDF export follows the window's display mode -
            # light / dark / matrix, asked at save time (the mode can
            # change while the calculator is open).
            get_mode=lambda: ("matrix" if self.matrix_var.get()
                              else ("dark" if self.dark_var.get() else "light")))

    def _calculator_closed(self) -> None:
        self.calculator = None

    # --- ReadMe (README.txt from the project folder) -------------------------

    README_WIDTH = 86      # characters of the text field (Menlo 10)
    README_LINES = 30      # visible lines, less on a small screen
    # Keys the ReadMe field must keep: scrolling (Tk's own Text bindings) plus
    # Cmd/Ctrl + C and Cmd/Ctrl + A for copy and select-all.
    README_NAV_KEYS = {"Up", "Down", "Left", "Right", "Home", "End",
                       "Prior", "Next", "Page_Up", "Page_Down"}

    def _readme_key_filter(self, event) -> Optional[str]:
        """Typing into the ReadMe is blocked, copy and scrolling keys are not."""
        keysym = str(getattr(event, "keysym", ""))
        if getattr(event, "state", 0) & 0x4 and keysym.lower() in {"c", "a"}:
            return None
        if keysym in self.README_NAV_KEYS:
            return None
        return "break"

    def _readme_text(self) -> Optional[str]:
        """Reads README.txt. None if the file is missing or unreadable."""
        try:
            with open(README_PATH, "r", encoding="utf-8", errors="replace") as handle:
                return handle.read()
        except OSError as exc:
            messagebox.showerror(
                "ReadMe", f"README.txt could not be read:\n{README_PATH}\n{exc}", parent=self.root)
            return None

    def _show_readme(self) -> None:
        """Opens README.txt in its own window: plain text, monospace, read-only,
        scrollable with the wheel or the scroll bar, selection and copy work as
        usual. Nothing is handed to an external editor."""
        if self.readme_view is not None and self._alive(self.readme_view["top"]):
            self.readme_view["top"].lift()
            return
        text = self._readme_text()
        if text is None:
            return
        pal = self._palette()
        top = tk.Toplevel(self.root)
        top.title(f"ReadMe - Gamma-Ninja {APP_VERSION_LABEL}")
        try:
            top.configure(background=pal["panel"])
        except tk.TclError:
            pass
        view: Dict[str, object] = {"top": top, "text": None, "muted": None}

        def close() -> None:
            top.destroy()
            if self.readme_view is not None and self.readme_view.get("top") is top:
                self.readme_view = None

        head = ttk.Frame(top)
        head.pack(side="top", fill="x", padx=6, pady=(4, 2))
        ttk.Label(head, text=os.path.basename(README_PATH),
                  font=("Helvetica", 10)).pack(side="left")
        hint = ttk.Label(head, text="read-only - select and copy as usual",
                         font=("Helvetica", 9), foreground=pal["muted"])
        hint.pack(side="left", padx=8)
        view["muted"] = hint
        GNButton(head, text="Close", command=close).pack(side="right")
        GNButton(head, text="Copy all",
                   command=lambda: top.clipboard_append(text)).pack(side="right", padx=(0, 6))

        body_frame = ttk.Frame(top)
        body_frame.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        lines = max(12, min(self.README_LINES,
                            (top.winfo_screenheight() - 220) // 15))
        body = tk.Text(body_frame, width=self.README_WIDTH, height=lines,
                       font=MONO_FONT, wrap="word",
                       background=pal["log_bg"], foreground=pal["log_fg"],
                       insertbackground=pal["log_fg"],
                       selectbackground=pal["select"], selectforeground=pal["log_fg"],
                       relief="flat", padx=6, pady=4)
        bar = ttk.Scrollbar(body_frame, orient="vertical", command=body.yview)
        body.configure(yscrollcommand=bar.set)
        body.pack(side="left", fill="both", expand=True)
        bar.pack(side="right", fill="y")
        body.insert("1.0", text)
        body.see("1.0")
        view["text"] = body

        # Read-only like the log: typing is blocked, copy/select-all and the
        # scrolling keys keep working.
        body.bind("<Key>", self._readme_key_filter)

        # The wheel in this window moves the text itself. A binding on the widget
        # runs before the window-wide wheel handler, and "break" ends it there -
        # so a wheel over the ReadMe never scrolls the form on the left, and the
        # form keeps its own wheel behaviour when the ReadMe is open.
        def wheel(event, direction=None) -> str:
            notches = self._wheel_notches(event, direction)
            if not notches:
                return "break"
            body.yview_scroll(int(round(notches * 3.0)), "units")
            return "break"

        body.bind("<MouseWheel>", wheel)
        body.bind("<Shift-MouseWheel>", lambda e: "break")
        body.bind("<Button-4>", lambda e: wheel(e, direction=-1.0))
        body.bind("<Button-5>", lambda e: wheel(e, direction=1.0))
        top.bind("<Escape>", lambda e: close())
        top.protocol("WM_DELETE_WINDOW", close)

        width = max(520, body.winfo_reqwidth() + 40)
        height = max(340, body.winfo_reqheight() + 60)
        pos_x = max(0, (top.winfo_screenwidth() - width) // 2)
        pos_y = max(0, (top.winfo_screenheight() - height) // 2 - 20)
        top.geometry(f"{width}x{height}+{pos_x}+{pos_y}")

        self.readme_view = view

    # --- Preferences -----------------------------------------------------

    def _save_settings(self) -> None:
        # 25.12.2026 (Nutzer-Bug): die PDF-Preferences duerfen NICHT mit
        # {} ueberschrieben werden, nur weil gerade kein interaktives Fenster
        # offen ist (das passierte bei jedem _save_settings aus der Haupt-
        # GUI und loeschte die gespeicherten prefs der letzten Session).
        # Stattdessen: wenn ein Fenster offen ist, dessen aktuelle Werte
        # nehmen und als Zwischenstand merken; sonst den gemerkten Stand
        # weiterreiben.
        _iw = getattr(self, "interactive_window", None)
        _pp = self._pdf_prefs_loaded or {}
        if _iw is not None:
            try:
                _pp = _iw._pdf_prefs_dict()
                self._pdf_prefs_loaded = _pp
            except Exception:
                pass
        data = {
            "chain": self.chain_var.get(),
            "chain_variants": self.chain_variant_choice,
            "chain_extra": bool(self.chain_extra_var.get()),
            "nuclides": sorted(self.nuclide_selected),
            "nuclide_roles": {k: self._nuclide_role(k) for k in sorted(self.nuclide_selected)},
            "smooth": self.smooth_var.get(),
            "ranges": [[lo, hi] for lo, hi in self.ranges],
            "log_plot": bool(self.log_plot_var.get()),
            "open_pdf": bool(self.open_pdf_var.get()),
            "compton": bool(self.compton_var.get()),
            "compton_mode": str(self.compton_mode_var.get()),
            "dark": bool(self.dark_var.get()),
            "matrix": bool(self.matrix_var.get()),
            "clip_neg": bool(self.clip_neg_var.get()),
            # 25.12.2026: eigene Wahl des Interactive Mode (Fenster-Menüband)
            "interactive_clip": bool(self.interactive_clip_var.get()),
            # 25.12.2026 (Nutzer-Wunsch): PDF-Preferences des interaktiven
            # Fensters mit-speichern (Ranges, Log, Schemata, Sample/Bg-,
            # History-Seite) - die naechste Session erbt sie. Siehe oben:
            # _iw / _pp verhindern das Ueberschreiben mit {} ohne offenes
            # Fenster.
            "pdf_prefs": _pp,
            "chain_scheme": bool(self.chain_scheme_var.get()),
            "nuclide_scheme": bool(self.nuclide_scheme_var.get()),
            "header": bool(self.header_var.get()),
            "input_swap": bool(self.input_swap_var.get()),
            "auto_fresh": bool(self.auto_fresh_var.get()),
            "preview_zoom": str(self.preview_zoom_choice),
            "preview_zoom_full": str(self.preview_zoom_choice_full),
            # Ein Fenster ohne Karte (zum Beispiel ein Testlauf ohne Anzeige) nennt
            # keine Groesse - dann bleibt die zuletzt gespeicherte Groesse erhalten,
            # statt dass die bevorzugte Fenster groesse verloren geht.
            "geometry": self._window_size() or str(self.saved_geometry or ""),
        }
        try:
            with open(SETTINGS_PATH, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=2)
        except OSError:
            pass

    def _load_settings(self) -> None:
        if not os.path.isfile(SETTINGS_PATH):
            return
        try:
            with open(SETTINGS_PATH, "r", encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError):
            return
        chain = str(data.get("chain") or "none")
        if chain == "none" or any(chain == key for key, _d, _v in self.chain_choices):
            self.chain_var.set(chain)
        variants = data.get("chain_variants") or {}
        if isinstance(variants, dict):
            self.chain_variant_choice = {str(k): str(v) for k, v in variants.items()}
        self.chain_extra_var.set(bool(data.get("chain_extra", False)))
        self.auto_fresh_var.set(bool(data.get("auto_fresh", False)))
        nuclides = data.get("nuclides") or []
        known = {key for key, _label in self.nuclide_master}
        self.nuclide_selected = {str(n).lower() for n in nuclides if str(n).lower() in known}
        roles = data.get("nuclide_roles")
        if isinstance(roles, dict):
            for raw_key, raw_role in roles.items():
                role_key = str(raw_key).lower()
                role_value = str(raw_role).strip().lower()
                if role_key in self.nuclide_selected and role_value in NUCLIDE_ROLE_CHOICES:
                    self.nuclide_roles[role_key] = role_value
                    self.nuclide_roles_touched.add(role_key)
        smooth = str(data.get("smooth") or "")
        if smooth == "none" or smooth in [str(c) for c in SMOOTH_CHOICES if c is not None]:
            self.smooth_var.set(smooth)
        ranges = data.get("ranges")
        if isinstance(ranges, list) and ranges:
            parsed: List[Tuple[float, float]] = []
            for item in ranges:
                if isinstance(item, (list, tuple)) and len(item) == 2:
                    try:
                        lo, hi = float(item[0]), float(item[1])
                        if hi > lo >= 0:
                            parsed.append((lo, hi))
                    except (TypeError, ValueError):
                        continue
            if parsed:
                self.ranges = parsed
        self.log_plot_var.set(bool(data.get("log_plot", False)))
        self.open_pdf_var.set(bool(data.get("open_pdf", True)))
        self.compton_var.set(bool(data.get("compton", False)))
        mode = str(data.get("compton_mode") or COMPTON_MODES[0]).strip().lower()
        self.compton_mode_var.set(mode if mode in COMPTON_MODES else COMPTON_MODES[0])
        self.dark_var.set(bool(data.get("dark", False)))
        self.matrix_var.set(bool(data.get("matrix", False)))
        self.clip_neg_var.set(bool(data.get("clip_neg", True)))
        # 25.12.2026: eigene, gespeicherte Wahl des Interactive Mode
        self.interactive_clip_var.set(bool(data.get("interactive_clip", True)))
        # 25.12.2026 (Nutzer-Wunsch): gespeicherte PDF-Preferences des
        # interaktiven Fensters - werden beim Oeffnen dort abgerufen
        _pp = data.get("pdf_prefs")
        self._pdf_prefs_loaded = _pp if isinstance(_pp, dict) else {}
        self.chain_scheme_var.set(bool(data.get("chain_scheme", True)))
        self.nuclide_scheme_var.set(bool(data.get("nuclide_scheme", True)))
        self.header_var.set(bool(data.get("header", True)))
        self.input_swap_var.set(bool(data.get("input_swap", False)))
        self.saved_geometry = str(data.get("geometry") or "")
        zoom = str(data.get("preview_zoom") or "Fit")
        self.preview_zoom_choice = zoom if zoom in PREVIEW_ZOOM_STEPS else "Fit"
        zoom_full = str(data.get("preview_zoom_full") or "Fit")
        self.preview_zoom_choice_full = zoom_full if zoom_full in PREVIEW_ZOOM_STEPS else "Fit"
        if hasattr(self, "preview_zoom_box"):
            self.preview_zoom_box.set(self.preview_zoom_choice)
        if hasattr(self, "dock_view"):
            self.dock_view["zoom"] = float(PREVIEW_ZOOM_FACTORS.get(self.preview_zoom_choice, 0.0))
        self._append_log("Preferences loaded: " + SETTINGS_PATH)

    # --- Look (light / dark) ------------------------------------------------

    def _on_matrix_toggle(self) -> None:
        """Matrix mode re-colours the whole window, the interactive window
        and the preview; it is saved like the other looks."""
        self._apply_theme()
        win = getattr(self, "interactive_window", None)
        if win is not None:
            try:
                win.redraw()
            except tk.TclError:
                pass
        self._save_settings()

    def _palette(self) -> Dict[str, str]:
        """Colours for the current look.
        22.12. (Nutzer-Wunsch): Die GUI-Fenster sind jetzt in ALLEN Modus
        dunkel (dunkelgrauer Hintergrund wie im Dark-Mode, unabhaengig von
        der macOS-System-Darstellung); der helle Modus gilt allein noch fuer
        das Vorschau-Bild und die PDF-Ausgabe. Matrix-Modus unveraendert."""
        if self.matrix_var.get():
            return dict(THEME_MATRIX)
        if self.dark_var.get():
            return dict(THEME_DARK)
        # Heller Modus: GUI-Chrome = Dark-Mode-Farben, Vorschau-Schluessel
        # bleiben hell (Preview-Bild/PDF wie bisher definiert).
        pal = dict(THEME_DARK)
        pal["preview"] = THEME_LIGHT["preview"]
        pal["preview_frame"] = THEME_LIGHT["preview_frame"]
        return pal

    def _button_colors(self) -> Dict[str, str]:
        """Button colours for dark output - the look the buttons have in light mode.

        In light mode the buttons are drawn by macOS itself, so they follow the
        appearance of the window: grey with white text on a dark window, bright
        with dark text on a light window. "auto" picks the matching variant.
        """
        name = DARK_BUTTON_STYLE
        if name == "auto":
            # 22.12. (Nutzer-Wunsch): Die GUI ist jetzt in allen Modus dunkel
            # - die Buttons sind immer unsere eigenen grauen Buttons mit
            # weisser Schrift, nicht die macOS-abhaengige helle Variante.
            name = "native"
        return DARK_BUTTON_COLORS.get(name) or DARK_BUTTON_COLORS["native"]

    def _wrap_checkbutton(self, parent, text: str = "", **kw):
        """Checkbox, deren Text im Spaltenbreiten-Bereich umbricht statt zu
        kuerzen.
        22.12. (Nutzer, Windows-Meldung): tk.Checkbutton (wraplength kann
        ttk nicht) zeichnet unter Windows in den System-Farben - heller
        grauer Kasten plus Rahmen um Checkbox und Text, auf der dunklen GUI
        schlimm. Jetzt: eigene Farben aus der aktuellen Palette + flacher
        Look (kein 3D-Rand, kein Highlight-Rahmen)."""
        pal = self._palette()
        kw.setdefault("wraplength", CHECK_WRAP_WIDTH)
        kw.setdefault("justify", "left")
        kw.setdefault("anchor", "w")
        kw.setdefault("borderwidth", 0)
        kw.setdefault("highlightthickness", 0)
        kw.setdefault("relief", "flat")
        kw.setdefault("bg", pal["panel"])
        kw.setdefault("fg", pal["fg"])
        kw.setdefault("activebackground", "#2a2a2a")
        kw.setdefault("activeforeground", pal["fg"])
        kw.setdefault("disabledforeground", pal["muted"])
        return tk.Checkbutton(parent, text=text, **kw)

    def _apply_theme(self) -> None:
        """Mirrors the whole window.
        22.12. (Nutzer-Wunsch): Die GUI wird in ALLEN Modus mit clam und der
        Palette aus _palette() gezeichnet - dunkelgrau im hellen/dunklen
        Modus, Gruen-auf-Schwarz im Matrix-Modus. Das native aqua-Theme
        (es folgt der macOS-System-Darstellung) wird nicht mehr benutzt."""
        dark = bool(self.dark_var.get()) or bool(self.matrix_var.get())
        pal = self._palette()
        # 26.12.2026 (Nutzer-Bug): die GNButtons bekommen die Panel-Farbe als
        # Hintergrund - sonst malt der Canvas seinen Tk-Standard (auf Windows
        # weis, auf macOS dunkelgrau) und liess einen viereckigen Rand um die
        # runden Buttons entstehen. Gilt fuer ALLE Fenster (auch Kalkulator
        # und Dialoge) und alle Modi (hell/dunkel/matrix).
        gn_set_theme_background(pal["panel"])
        style = self.style
        try:
            style.theme_use("clam")
        except tk.TclError:
            pass
        # Ein Konfigurationspfad fuer alle Modi: die Palette liefert
        # _palette() (hell/dunkel: GUI dunkelgrau, Matrix: gruen auf schwarz).
        style.configure(".", background=pal["panel"], foreground=pal["fg"],
                        fieldbackground=pal["field"], bordercolor=pal["border"],
                        lightcolor=pal["border"], darkcolor=pal["border"],
                        troughcolor=pal["trough"], relief="flat")
        for name in ("TLabel", "TFrame", "TCheckbutton", "TRadiobutton",
                     "TEntry", "TCombobox", "TScrollbar", "TSpinbox", "TLabelframe"):
            style.configure(name, background=pal["panel"], foreground=pal["fg"],
                            fieldbackground=pal["field"], bordercolor=pal["border"],
                            lightcolor=pal["border"], darkcolor=pal["border"],
                            troughcolor=pal["trough"])
        style.configure("TLabelframe.Label", background=pal["panel"],
                        foreground=pal["accent"])
        style.map("TCombobox",
                  fieldbackground=[("readonly", pal["field"])],
                  foreground=[("readonly", pal["fg"])],
                  selectbackground=[("readonly", pal["field"])],
                  selectforeground=[("readonly", pal["fg"])])
        # 22.12. (Nutzer): KEINE helle Hover-Hervorhebung - der clam-Standard
        # hebt Check-/Radiobuttons beim Hovern mit heller Flaeche hervor, und
        # darauf ist weisse Schrift unlesbar. Hover/Pressed nur leicht
        # aufhellen (dunkel), Focus-Ring aus.
        hover_dark = "#2a2a2a"
        for _cb in ("TCheckbutton", "TRadiobutton"):
            style.map(_cb,
                      background=[("active", hover_dark), ("pressed", hover_dark)],
                      foreground=[("active", pal["fg"]), ("pressed", pal["fg"])],
                      focuscolor=[("focus", pal["panel"])])
        # Buttons: unsere eigenen grauen Buttons mit weisser Schrift
        # (Nutzer-Wunsch 22.12.) - 1 px Umrandung statt des clam-Bevels und
        # die innere Polsterung der nativen Buttons.
        btn = self._button_colors()
        style.configure("TButton", background=btn["face"], foreground=btn["text"],
                        bordercolor=btn["edge"], lightcolor=btn["face"],
                        darkcolor=btn["face"], focuscolor=btn["face"],
                        relief="flat", borderwidth=1, padding=DARK_BUTTON_PADDING)
        style.map("TButton",
                  background=[("active", btn["hover"]), ("pressed", btn["pressed"]),
                              ("disabled", btn["off_face"])],
                  foreground=[("disabled", btn["off_text"])])
        self.root.configure(bg=pal["panel"])
        # 15.12.: der rote Auto-Detect-Disclaimer folgt dem Theme (dunkel ist
        # Default-Look; beim ersten Build existiert das Label noch nicht).
        _disc = getattr(self, "auto_disclaimer", None)
        if _disc is not None:
            _disc.configure(foreground=pal["warn_text"])
        self.left_canvas.configure(bg=pal["bg"])
        if self.header_frame is not None:
            self.header_frame.configure(bg=pal["panel"])
            if self.header_label is not None:
                self.header_label.configure(bg=pal["panel"])
        if self.header_caption is not None:
            # The description text right of the banner follows the palette.
            self.header_caption.configure(bg=pal["panel"])
            if self.header_caption_title is not None:
                self.header_caption_title.configure(bg=pal["panel"], foreground=pal["fg"])
            if self.header_caption_body is not None:
                self.header_caption_body.configure(bg=pal["panel"], foreground=pal["muted"])
        for box in (self.nuc_listbox, self.range_listbox):
            box.configure(bg=pal["field"], fg=pal["fg"], selectbackground=pal["select"],
                          selectforeground=pal["fg"], highlightbackground=pal["border"],
                          disabledforeground=pal["muted"])
        self.preview_label.configure(bg=pal["preview"])
        try:
            self.preview_frame.configure(background=pal["preview_frame"])
        except tk.TclError:
            pass
        full = self.full_view
        if full is not None and self._alive(full["top"]):
            full["label"].configure(bg=pal["preview"])
            try:
                full["frame"].configure(background=pal["preview_frame"])
                full["top"].configure(background=pal["panel"])
            except tk.TclError:
                pass
        # The log follows the window: white on dark grey, black on white in a
        # light window - unless dark output is selected.
        self.log_text.configure(bg=pal["log_bg"], fg=pal["log_fg"],
                                insertbackground=pal["log_fg"],
                                selectbackground=pal["select"],
                                selectforeground=pal["log_fg"])
        readme = self.readme_view
        if readme is not None and self._alive(readme["top"]):
            # The ReadMe window follows the look too (it may stay open while
            # 'Dark output' is switched).
            try:
                readme["top"].configure(background=pal["panel"])
                if readme.get("text") is not None:
                    readme["text"].configure(bg=pal["log_bg"], fg=pal["log_fg"],
                                             insertbackground=pal["log_fg"],
                                             selectbackground=pal["select"],
                                             selectforeground=pal["log_fg"])
                if readme.get("muted") is not None:
                    readme["muted"].configure(foreground=pal["muted"])
            except (tk.TclError, TypeError, AttributeError):
                pass
        for label in (self.sample_label, self.background_label, self.nuc_note,
                      self.nuc_info, self.output_note, self.compton_note, self.input_note,
                      self.log_hint, self.status_label, self.version_label):
            if not self._label_fg:
                try:
                    self._label_fg[id(label)] = str(label.cget("foreground"))
                except tk.TclError:
                    pass
            try:
                # 22.12.: Die GUI ist in allen Modus dunkel - die Labels
                # bekommen immer die muted-Farbe der aktuellen Palette.
                label.configure(foreground=pal["muted"])
            except tk.TclError:
                pass
        if not dark:
            self._refresh_input_labels()   # keeps the sample/background status colours

    def _on_close(self) -> None:
        self._save_settings()
        self.root.destroy()

    def run(self) -> None:
        self.root.mainloop()


class _SpectrumSelector(tk.Frame):
    """25.12.2026 (Nutzer-Wunsch): Dropdown, um das AKTIVE Spektrum auszuwaehlen
    (Farb-Swatch + Name). Eigens gezeichnet, weil eine tk-Combobox keine
    Farben pro Eintrag zeigen kann: jedes geladene Spektrum hat seine eigene
    Farbe; hier wird die Farbe und damit das Spektrum gewaehlt, an dem
    gearbeitet wird (Markierungen + Kalibrierung)."""

    def __init__(self, master, on_select, get_items, bg: str, fg: str,
                 width: int = 200) -> None:
        super().__init__(master, bg=bg)
        self._on_select = on_select
        self._get_items = get_items
        self._bg = bg
        self._fg = fg
        self._width = width
        self._row_h = 22
        self._popup: Optional[tk.Toplevel] = None
        self.btn = tk.Canvas(self, highlightthickness=0, bd=0,
                             width=width, height=24, bg=bg)
        self.btn.pack()
        self.btn.bind("<Button-1>", self._toggle)
        self.refresh()

    def refresh(self) -> None:
        items = self._get_items() or []
        act = [it for it in items if it[3]] or items[:1]
        c = self.btn
        c.delete("all")
        if not act:
            c.create_text(self._width // 2, 12, text="no spectra",
                          fill=self._fg, font=("Helvetica", 9))
            return
        _k, label, color, _a = act[0]
        c.create_rectangle(6, 7, 18, 17, fill=color, outline="")
        t = label if len(label) <= 22 else label[:21] + "…"
        c.create_text(24, 12, text=t, anchor="w", fill=self._fg,
                      font=("Helvetica", 9))
        c.create_text(self._width - 8, 12, text="v", anchor="e",
                      fill=self._fg, font=("Helvetica", 9))

    def _toggle(self, _ev) -> None:
        if self._popup is not None:
            self._close()
            return
        items = self._get_items() or []
        if not items:
            return
        top = tk.Toplevel(self)
        top.overrideredirect(True)
        top.configure(bg=self._bg)
        h = self._row_h * len(items) + 8
        cv = tk.Canvas(top, highlightthickness=0, bd=0, width=self._width,
                       height=h, bg=self._bg)
        cv.pack()
        for i, (key, label, color, act) in enumerate(items):
            y = 4 + i * self._row_h
            if act:
                cv.create_rectangle(2, y, self._width - 2, y + self._row_h - 2,
                                    fill="#4c4c4c", outline="")
            cv.create_rectangle(6, y + 6, 16, y + 16, fill=color, outline="")
            t = label if len(label) <= 26 else label[:25] + "…"
            cv.create_text(22, y + self._row_h // 2, text=t, anchor="w",
                           fill=self._fg,
                           font=("Helvetica", 9, "bold" if act else "normal"))

        def _cv_click(e) -> None:
            idx = (e.y - 4) // self._row_h
            if 0 <= idx < len(items):
                self._on_select(str(items[idx][0]))
                self._close()

        def _esc(_e) -> None:
            self._close()

        cv.bind("<Button-1>", _cv_click)
        top.bind("<Escape>", _esc)
        top.bind("<FocusOut>", lambda e: self._close())
        self._popup = top
        self.btn.update_idletasks()
        x = self.btn.winfo_rootx()
        y = self.btn.winfo_rooty() + self.btn.winfo_height() + 2
        top.geometry(f"+{x}+{y}")
        top.lift()

    def _close(self) -> None:
        if self._popup is not None:
            try:
                self._popup.destroy()
            except tk.TclError:
                pass
            self._popup = None
        self.refresh()


class InteractiveModeWindow:
    """V0.23 - the net spectrum with the mouse.

    Hover: an info box travels with the cursor and shows the likely nuclides
    with their score (the Auto Detect match window and line strength as a light
    single-peak score); when the hovered signal belongs to a decay chain, the
    other signals of the series are marked temporarily and the box says
    "NA1, NA2, NA3 match to Th232 chain: score 80".
    Left click: the signal is marked ("NA1", "NA2", ...) and the selection box
    opens - pick a proposed nuclide, type one in as an override (its line list
    appears), then optionally "calibrate" (crowbar method: 1 anchor = offset,
    2 = linear, 3+ = polynomial). "keep NA / no selection" leaves the mark
    unassigned. Existing marks can be clicked again: assign, delete, or
    calibrate. Right-drag pans, the wheel zooms.
    "To PDF report" packs the session into OUTPUT/interactive_spec.json, ends
    the mode and lets the engine write the report PDF (it opens when written).
    """

    def __init__(self, gui, data: Dict[str, object]) -> None:
        self.gui = gui
        self.engine = gui.engine
        self.sample = str(data["sample"])
        self.background = str(data["background"])
        self.energies: List[float] = list(data["energies"])   # type: ignore
        self.nets: List[float] = list(data["nets"])           # type: ignore
        self.disp: List[float] = list(data["disp"])           # type: ignore
        self.peaks: List[Dict[str, float]] = list(data["peaks"])  # type: ignore
        self.model = data["model"]
        self.hints = data["hints"]
        # 25.12.2026: Rohreihen + Clip-Choice (fuer die "Clip negatives"-
        # Checkbox im Menueband des Fensters). s_rows/b_rows sind die
        # geladenen (Energie, Counts)-Paare; clip_used = die Wahl beim Oeffnen.
        self._s_rows: List[Any] = list(data.get("s_rows") or [])   # type: ignore
        self._b_rows: List[Any] = list(data.get("b_rows") or [])   # type: ignore
        self.clip_ib_var = tk.BooleanVar(value=bool(data.get("clip_used", True)))
        # 25.12.2026 (Nutzer-Wunsch): Checkbox "Sample + background" - blendet
        # die ROH-Spektren (Sample + Hintergrund, ohne Subtraktion) zusaetzlich
        # in die interaktive Vorschau ein. _rp = gecachte (Energie, Sample,
        # Background)-Reihen (kalibriert, sortiert, geglaettet) fuer den Draw.
        self.show_raw_pair = tk.BooleanVar(value=False)
        self._rp: Optional[Tuple[List[float], List[float], List[float]]] = None
        self.marks: List[Dict[str, object]] = []
        self.fit: Optional[Dict[str, object]] = None
        self.corrected: List[float] = list(self.energies)
        self.peak_corr: List[float] = []
        self.na_pos: Dict[str, float] = {}
        self.temp_chain: List[Tuple[float, str]] = []
        self.manual_y = False
        self.log_y = False          # V0.23: symlog y-axis checkbox
        # 24.12.2026 (Nutzer-Wunsch): "Stretch"-Slider = visueller Display-Gain
        # (nur interaktives Fenster, nur linearer Modus). Exponent p<1 hebt
        # kleine Signale sichtbar an; 1.0 = aus. Rein visuell.
        self.stretch_p = 1.0
        self.y0 = 0.0
        self.y1 = 1.0
        self._ytop = 1.0          # visible max counts (set by _y_bounds)
        self.x0 = self.energies[0] if self.energies else 0.0
        self.x1 = self.energies[-1] if self.energies else 1.0
        self.ibox: Optional[tk.Frame] = None      # V0.23.3: embedded panel
        self.box: Optional[tk.Frame] = None       # (place over the plot)
        # Nutzer-Regel 12.12.2026: Geschwister-Linien-Hinweis (key + gewaehlte
        # Linie); None = keine Hinweise. Leben nur solange das Auswahlfenster
        # offen ist (pick setzt, close_panel/_open_selectbox loeschen).
        self._hint: Optional[Dict[str, object]] = None
        # Nutzer-Regel 12.12.2026: Griff-Offset fuer das verschiebbare
        # Auswahlfenster (None = nicht am Ziehen).
        self._panel_drag: Optional[Tuple[int, int]] = None
        # Nutzer-Regel 12.12.2026: Drag-Griff (Linkstaste) auf Markierung und
        # die Markierung des offenen Auswahlfensters (Pfeiltasten).
        self._drag_mark: Optional[Dict[str, object]] = None
        self._drag_start: Tuple[float, float] = (0.0, 0.0)
        self._drag_moved = False
        self._panel_mark: Optional[Dict[str, object]] = None
        # Nutzer-Regel 12.12.2026: rubber-band-Auswahl: _pending armiert den
        # Press auf freier Flaeche, _box das Auf-Zieh-Rechteck, _selected_marks
        # die Auswahl (orangener Ring in redraw).
        self._pending: Optional[Tuple[float, float, float]] = None
        self._box: Optional[Tuple[float, float, float, float]] = None
        self._box_origin: Optional[Tuple[float, float]] = None
        self._selected_marks: List[Dict[str, object]] = []
        # Nutzer-Regel 12.12.2026: Info-Fenster der Mehrfachauswahl.
        # 22.12. (Nutzer-Wunsch): eigene PDF-Einstellungen dieses Fensters
        # (PDF-preferences-Button) - unabhaengig von Sektion 5: Ranges,
        # Log-Ansichten und zusaetzliche Zerfallsschemata.
        # 25.12.2026 (Nutzer-Wunsch): DIESE Einstellungen werden jetzt
        # gespeichert (gui_settings.json "pdf_prefs") und beim Oeffnen des
        # Fensters der vorherigen Session zurueckgegeben.
        _prefs = getattr(self.gui, "_pdf_prefs_loaded", None) or {}
        _rngs: List[Tuple[float, float]] = []
        for _r in (_prefs.get("ranges") or []):
            try:
                _lo, _hi = float(_r[0]), float(_r[1])
            except (TypeError, ValueError, IndexError):
                continue
            if _hi > _lo >= 0:
                _rngs.append((_lo, _hi))
        self.pdf_ranges: List[Tuple[float, float]] = _rngs or list(DEFAULT_RANGES)
        self.pdf_log_view = tk.BooleanVar(value=bool(_prefs.get("log_view", False)))
        # 25.12.2026 (Nutzer-Wunsch): zusaetzliche PDF-Seite mit Sample- UND
        # Hintergrund-Spektrum OHNE Subtraktion (Checkbox in den PDF-prefs).
        self.pdf_raw_pair = tk.BooleanVar(value=bool(_prefs.get("raw_pair", False)))
        # 25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): geladene
        # historische Spektren auch in die PDF-Ausgabe (eigene Seite).
        self.pdf_hist_page = tk.BooleanVar(value=bool(_prefs.get("hist_page", False)))
        # 25.12.2026 (Nutzer-Wunsch): die beiden Ueberlagerungs-Optionen
        # schliessen sich AUS (entweder "Sample + background" ODER "all
        # historic spectra" - beides zusammen geht nicht). Aeltere Settings
        # mit beiden auf True werden hier normalisiert (Sample+Background
        # bleibt, historische fallt raus).
        if bool(self.pdf_raw_pair.get()) and bool(self.pdf_hist_page.get()):
            self.pdf_hist_page.set(False)
        self.pdf_scheme_nucs: List[str] = [str(k) for k in (_prefs.get("scheme_nucs") or [])]
        self.pdf_scheme_chains: List[Tuple[str, str]] = [
            (str(ck), str(cv)) for ck, cv in (_prefs.get("scheme_chains") or [])
            if isinstance((ck, cv), (list, tuple)) and len((ck, cv)) == 2]
        self._pdf_prefs_win: Optional[tk.Frame] = None
        self._pdf_scheme_rows: List[Tuple[str, str, str]] = []  # (Label, Typ, Key)
        # 25.12.2026 (Nutzer-Wunsch): Spektrum-Modell - JEDES geladene Spektrum
        # (INPUT-Netto + historische) liegt als Eintrag in self._spectra mit
        # eigener Farbe, Anzeige-Reihe, Markierungen und Kalibrierung.
        # self.energies/nets/disp/corrected/peaks/hints/marks/fit sind die
        # LIVE-Ansicht des AKTIVEN Spektrums; _switch_spectrum tauscht die
        # Eintraege ein/aus. (Ersetzt die fruehere _hist_loaded-Liste und die
        # Checkbox "Evaluate only historic data".)
        self._spectra: Dict[str, Dict[str, object]] = {}
        self._spectra["input"] = {
            "label": "Net (INPUT)",
            "color": "",              # leer = Palettenfarbe (Netto-Blau)
            "e": list(self.energies), "ys": list(self.nets),
            "disp_ys": list(self.disp),
            "corrected": list(self.corrected),
            "peaks": list(self.peaks), "hints": self.hints,
            "marks": [], "fit": None,
        }
        self._active_key = "input"
        self._hist_combo: Optional[ttk.Combobox] = None
        self._spectrum_selector: Optional[_SpectrumSelector] = None
        # V0.26: Decay-Scheme-Schnellansicht - Dropdown-Panel + Viewer-Fenster
        self._scheme_drop: Optional[tk.Frame] = None
        self._scheme_view_wins: List[tk.Toplevel] = []
        self.multi_win: Optional[tk.Frame] = None
        self._multi_marks: List[Dict[str, object]] = []
        self._pan = None
        self._cross: List[int] = []
        self._mark_items: Dict[int, Dict[str, object]] = {}
        # 29.12. (Nutzer-Wunsch): "Compton lines"-Werkzeug fuer das interaktive
        # Fenster. Zwei per Klick gesetzte gestrichelte Senkrechte (links =
        # Backscatter Peak, rechts = Compton Edge), dazwischen die Flaeche
        # unter der Kurve gefuellt + schraffiert = "Compton Continuum".
        # Gespeichert pro Spektrum in self._spectra[key]["compton"] =
        # {"x0": .., "x1": ..}; _compton_pending = gerade geklickte Energien;
        # _compton_lbl = Label-Anker (setzt _compton_draw_fill).
        self._compton_tool = False
        self._compton_pending: List[float] = []
        self._compton_btn = None
        self._compton_clear_btn = None
        self._compton_lbl = None

        self.top = tk.Toplevel(gui.root)
        # 22.12. (Nutzer-Wunsch): Die GUI ist in allen Modus dunkel - eigene
        # Fenster-Hintergrundfarbe, damit das Fenster nicht der hellen/
        # dunklen macOS-System-Darstellung folgt.
        try:
            panel_bg = gui._palette()["panel"]
            self.top.configure(bg=panel_bg)
        except (tk.TclError, KeyError):
            panel_bg = None
        self.top.title(f"Gamma-Ninja - Interactive Mode (V{APP_VERSION})")
        self.top.geometry("1180x660")
        self.top.protocol("WM_DELETE_WINDOW", self._on_close)

        # 25.12.2026 (Nutzer-Wunsch): das Menueband des interaktiven Fensters
        # ZWEIZEIGIG - die einzeilige Leiste war zu voll, "To PDF report" war
        # nicht mehr sichtbar. Reihe 1 (bar) = Ansicht, Reihe 2 (bar2) =
        # Daten / Auswertung / Report. Die Breitenmessung unten misst den
        # aeusseren Container (beide Reihen).
        bar_outer = ttk.Frame(self.top)
        bar_outer.pack(fill="x", padx=6, pady=(6, 2))
        bar = ttk.Frame(bar_outer)      # Reihe 1: Ansicht
        bar.pack(fill="x")
        bar2 = ttk.Frame(bar_outer)     # Reihe 2: Daten / Auswertung / Report
        bar2.pack(fill="x", pady=(2, 0))
        # 24.12. (Nutzer-Wunsch): Referenz fuer die Mindest-Fensterbreite -
        # beim ersten Oeffnen muss die ganze Leiste (inkl. "To PDF report")
        # sichtbar sein (siehe _apply_fullscreen).
        self._toolbar = bar_outer
        GNButton(bar, text="Reset view", width=10,
                   command=self._reset_view).pack(side="left")
        GNButton(bar, text="Reset calibration", width=16,
                   command=self._reset_calibration).pack(side="left", padx=(8, 0))
        self.log_y_var = tk.BooleanVar(value=False)
        ttk.Checkbutton(bar, text="Log y-axis", variable=self.log_y_var,
                        command=self._toggle_log_y).pack(side="left", padx=(8, 0))
        # 25.12.2026 (Nutzer-Wunsch): "Clip negatives" kommt hier ins Menueband -
        # vorher hing diese Wahl an der Sektion-1-Checkbox der GUI und wurde
        # beim Interactive Mode nicht sauber beachtet (die Anzeige klemmte die
        # Netto-Kurve zusaetzlich immer auf 0). Die Checkbox steuert jetzt DIESES
        # Fenster: Netto aus den Rohdaten neu berechnen (negative Werte auf 0
        # setzen oder behalten) und speichern. Sektion 1 betrifft nur noch
        # Manual Overlay / Auto Detect.
        ttk.Checkbutton(bar, text="Clip negatives", variable=self.clip_ib_var,
                        command=self._toggle_clip).pack(side="left", padx=(8, 0))
        # 25.12.2026 (Nutzer-Wunsch): "Sample + background" - blendet die
        # Roh-Spektren (Sample + Hintergrund, ohne Subtraktion) zusaetzlich in
        # die Vorschau ein (zwei Farben + Legende), analog zur PDF-Seite.
        ttk.Checkbutton(bar, text="Sample + background",
                        variable=self.show_raw_pair,
                        command=self._toggle_show_raw_pair).pack(
            side="left", padx=(8, 0))
        # 25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): Dropdown, um
        # historische Netto-Spektren aus 'Net Spectra History' zusaetzlich in
        # die Vorschau zu laden (je eigene Farbe + Legende, max. 30).
        # "Clear hist." entfernt alle geladenen Zusatzspektren wieder.
        self._hist_combo = ttk.Combobox(bar2, values=[], state="readonly",
                                        width=20)
        self._hist_combo.set("Load Historic Data")
        self._hist_combo.bind("<<ComboboxSelected>>",
                              self._on_historic_selected)
        # Liste beim Oeffnen des Dropdowns frisch einlesen (Dateien können
        # zwischen den Sessions dazugekommen sein)
        self._hist_combo.bind("<Button-1>",
                              lambda e: self._refresh_historic_combo())
        self._hist_combo.bind("<FocusIn>",
                              lambda e: self._refresh_historic_combo())
        self._hist_combo.pack(side="left")
        GNButton(bar2, text="Clear hist.", width=10,
                   command=self._clear_historic).pack(side="left", padx=(4, 0))
        # 25.12.2026 (Nutzer-Wunsch): Spektrum-Dropdown - waehlt per Farbe das
        # geladene Spektrum, an dem gearbeitet wird (Markierungen +
        # Kalibrierung). Alle geladenen Spektren bleiben sichtbar; nur die
        # Markierungen des AKTIVEN Spektrums werden angezeigt und in die PDF
        # gegeben. (Ersetzt die Checkbox "Evaluate only historic data".)
        _pp0 = self._panel_pal()
        self._spectrum_selector = _SpectrumSelector(
            bar2, self._on_spectrum_selected, self._spectrum_items,
            bg=_pp0["box"], fg=_pp0["fg"])
        self._spectrum_selector.pack(side="left", padx=(8, 0))
        # 29.12. (Nutzer-Wunsch): "Compton lines"-Werkzeug - wirkt auf das
        # AKTIVE Spektrum, zwei gestrichelte Linien per Klick setzen.
        self._compton_btn = GNButton(bar2, text="Compton lines", width=13,
                                     command=self._toggle_compton_tool)
        self._compton_btn.pack(side="left", padx=(8, 0))
        # 29.12. (Nutzer-Wunsch): "Clear Compton" - loescht Linien +
        # schraffierte Flaeche wieder fuer das AKTIVE Spektrum.
        self._compton_clear_btn = GNButton(
            bar2, text="Clear Compton", width=13, command=self._clear_compton)
        self._compton_clear_btn.pack(side="left", padx=(8, 0))
        # 30.12.2026 (Nutzer-Wunsch): "Backgr. Cal." - oeffnet das
        # Hintergrund-Kalibrierungs-Werkzeug (richtet das Sample-Spektrum
        # vor der Subtraktion auf das Background-Spektrum aus).
        GNButton(bar2, text="Backgr. Cal.", width=11,
                 command=self._bgcal_open).pack(side="left", padx=(8, 0))
        # 24.12.2026 (Nutzer-Wunsch): "Stretch"-Slider - visueller Gain NUR im
        # interaktiven Fenster. Nichtlinearer Lift: kleine Signale werden
        # sichtbar groesser, grosse bleiben oben; die Y-Achsen-Teilstriche
        # wandern mit dem Lift mit und tragen weiter die WAHREN Counts. Im
        # Log-Modus deaktiviert (Nutzer-Regel). Rein visuell - Daten, Peaks,
        # Statistik und Exporte bleiben unangetastet.
        # 24.12.2026 (Nutzer-Wunsch): Label + Slider + Hinweis in eine
        # umrandete Gruppe fassen, damit klar ist, wozu der Hinweistext
        # gehoert (highlight-Rahmen funktioniert auch im dunklen Modus).
        # 24.12. (Nutzer-Wunsch, Windows): ein normales tk.Frame folgt nicht
        # dem clam-Style und zeigte im dunklen Fenster den hellen System-
        # Hintergrund - jetzt die Panel-Farbe wie ueberall (einheitlich
        # dunkelgrau; im Matrix-Modus entsprechend schwarz).
        _grp_bg = panel_bg if panel_bg else self.top.cget("bg")
        stretch_grp = tk.Frame(
            bar, bg=_grp_bg, highlightthickness=1,
            highlightbackground="#8a8a8a", highlightcolor="#8a8a8a",
            bd=0, padx=5, pady=2)
        stretch_grp.pack(side="left", padx=(8, 0))
        ttk.Label(stretch_grp, text="Stretch").pack(side="left")
        self.stretch_var = tk.DoubleVar(value=1.0)
        self._stretch_scale = ttk.Scale(
            stretch_grp, from_=1.0, to=100.0, variable=self.stretch_var,
            command=self._on_stretch, length=110)
        self._stretch_scale.pack(side="left", padx=(2, 0))
        self._stretch_lbl = ttk.Label(stretch_grp, text="1x", width=4)
        self._stretch_lbl.pack(side="left")
        self._stretch_note = ttk.Label(
            stretch_grp, text="visual only - data unchanged",
            foreground="#777777")
        self._stretch_note.pack(side="left", padx=(4, 0))
        self.fs_var = tk.BooleanVar(value=False)  # normal window at start; checkbox enables full screen
        ttk.Checkbutton(bar, text="Full screen", variable=self.fs_var,
                        command=self._apply_fullscreen).pack(side="left", padx=(8, 0))
        # smoothing of the displayed curve - the same list as section 4, but
        # the choice lives HERE; section 4 only serves the other modes
        ttk.Label(bar, text="Smooth").pack(side="left", padx=(8, 0))
        self.smooth_var_ib = tk.StringVar(value=str(DEFAULT_SMOOTH))
        self._smooth_combo = ttk.Combobox(
            bar, textvariable=self.smooth_var_ib,
            values=["none"] + [str(c) for c in SMOOTH_CHOICES],
            state="readonly", width=6)
        self._smooth_combo.pack(side="left", padx=(2, 0))
        self._smooth_combo.bind("<<ComboboxSelected>>",
                                lambda e: self._apply_smooth())
        # 22.12. (Nutzer-Wunsch): PDF-Einstellungen dieses Fensters (Ranges,
        # Log-Ansichten, zusaetzliche Schemata) - ersetzt die Abhaengigkeit
        # von Sektion 5.
        # V0.26 (Nutzer-Wunsch): Decay-Schemes kurz ansehen - Button oeffnet
        # ein Dropdown (Ketten + Nuklide mit Schema); die Auswahl erscheint
        # in einem eigenen viewer Fenster mit Close-Button. Rein zum Ansehen,
        # ohne Einfluss auf den PDF-Report.
        GNButton(bar2, text="Decay schemes",
                   command=self._open_scheme_dropdown).pack(side="left", padx=(8, 0))
        GNButton(bar2, text="PDF-preferences",
                   command=self._open_pdf_prefs).pack(side="left", padx=(8, 0))
        GNButton(bar2, text="To PDF report",
                   command=self._to_pdf).pack(side="left", padx=(8, 0))
        # 24.12. (Nutzer-Wunsch): Der Hinweistext ist Dekoration und darf bei
        # schmalem Fenster als Erstes wegfallen - die Knöpfe vorher müssen
        # immer rein passen (siehe _apply_fullscreen / Mindestbreite).
        _hint_lbl = ttk.Label(
            bar2,
            text="left click: mark / edit · right-drag: pan · wheel: zoom · "
                 "hover: candidates · green ring = calibration anchor",
            foreground="#777777")
        _hint_lbl.pack(side="left", padx=(12, 0))
        self._toolbar_hint = _hint_lbl
        # 24.12. (Nutzer-Wunsch): Breiten einmal vermessen - mit und ohne
        # Hinweistext. _apply_fullscreen vergroessert das Fenster auf die
        # Knopfzeile, damit "To PDF report" beim ersten Oeffnen sichtbar ist;
        # der Hinweistext (Dekoration) darf wegfallen, wenn er nicht voll
        # Platz hat. Gemessen wird hier, weil winfo_reqwidth() direkt nach
        # pack/pack_forget veraltet zurueckgibt.
        try:
            self.top.update_idletasks()
            self._toolbar_w_hint = self._toolbar.winfo_reqwidth()
            _hint_lbl.pack_forget()
            self.top.update_idletasks()
            self._toolbar_w_btns = self._toolbar.winfo_reqwidth()
            _hint_lbl.pack(side="left", padx=(12, 0))
            self.top.update_idletasks()
        except tk.TclError:
            self._toolbar_w_hint = 0
            self._toolbar_w_btns = 0

        self.canvas = tk.Canvas(self.top, highlightthickness=0, cursor="crosshair")
        self.canvas.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        # Nutzer-Regel 12.12.2026: Canvas fokussierbar, damit ein Klick auf
        # das Spektrum die Pfeiltasten-Justierung traeft (Tastaturen laufen
        # ueber die Bindtags bis zum Top-Level).
        self.canvas.configure(takefocus=True)
        self.canvas.bind("<Configure>", self._on_configure)
        self.canvas.bind("<Motion>", self._on_motion)
        self.canvas.bind("<Leave>", self._on_leave)
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<Double-Button-1>", self._on_double)
        self._apply_fullscreen()   # starts as a normal (2/3-of-screen) window; full screen only via the checkbox
        for btn in ("<ButtonPress-2>", "<ButtonPress-3>"):
            self.canvas.bind(btn, self._pan_press)
        for btn in ("<B2-Motion>", "<B3-Motion>"):
            self.canvas.bind(btn, self._pan_move)
        for btn in ("<ButtonRelease-2>", "<ButtonRelease-3>"):
            self.canvas.bind(btn, self._pan_release)
        # Nutzer-Regel 12.12.2026: Markierung per Linkstaste-Drag verschieben
        # (Schwelle 4 px: darunter oeffnet Release das Auswahlfenster wie
        # bisher, darueber wandert die Markierung); Pfeiltasten justieren die
        # Markierung des offenen Panels (Shift = 10x). Die Top-Level-Bindtags
        # fangen die Tasten bei Fokus auf Knopf/Canvas; Entry und Listbox
        # behalten ihre eigenen Pfeiltasten (Vorrang vor dem Top-Level).
        self.canvas.bind("<B1-Motion>", self._mark_drag_move)
        self.canvas.bind("<ButtonRelease-1>", self._mark_drag_release)
        for _keys, _d in (("<Key-Left>", -1.0), ("<Key-Right>", 1.0),
                          ("<Shift-Key-Left>", -10.0),
                          ("<Shift-Key-Right>", 10.0)):
            self.top.bind(_keys, lambda ev, d=_d: self._nudge_mark(d))
        self.canvas.bind("<MouseWheel>", self._on_wheel)
        self.canvas.bind("<Button-4>", lambda e: self._on_wheel(e, up=True))
        self.canvas.bind("<Button-5>", lambda e: self._on_wheel(e, up=False))

        self._recalc()
        self._draw_infobox()

    # --- colours ----------------------------------------------------------

    def _colors(self) -> Dict[str, str]:
        if bool(self.gui.matrix_var.get()):
            # matrix mode: structure in black/green, the functional colours
            # (NA, chain, calibration ring) keep the dark palette - the
            # legend stays meaningful
            return {"bg": "#000000", "fg": "#00ff66", "grid": "#005522",
                    "line": "#00ff66", "dim": "#00aa44", "na": "#f59e0b",
                    "cal": "#22c55e", "chain": "#38bdf8", "box": "#000000",
                    # faint background grid, hue of the spectrum line;
                    # "micro" = the 10x finer subdivision inside a cell
                    "faint": "#0b3a22", "micro": "#062b17",
                    # 25.12.2026: Sample-/Hintergrund-Einblendung (Vorschau) -
                    # violett + rose, klar unterscheidbar von Netto-Linie,
                    # Marken (amber) und Kette (sky)
                    "sample": "#c084fc", "rawbg": "#fb7185"}
        if bool(self.gui.dark_var.get()):
            return {"bg": "#101010", "fg": "#e8e8e8", "grid": "#3a3a3a",
                    "line": "#7dd3fc", "dim": "#6b7280", "na": "#f59e0b",
                    "cal": "#22c55e", "chain": "#38bdf8", "box": "#1d1d1d",
                    "faint": "#1c3844", "micro": "#142b34",
                    "sample": "#c084fc", "rawbg": "#fb7185"}
        return {"bg": "#ffffff", "fg": "#111111", "grid": "#cccccc",
                "line": "#0369a1", "dim": "#9ca3af", "na": "#b45309",
                "cal": "#15803d", "chain": "#0284c7", "box": "#f4f4f4",
                "faint": "#d9e7f4", "micro": "#eaf3fb",
                "sample": "#7c3aed", "rawbg": "#be123c"}

    def _panel_pal(self) -> Dict[str, str]:
        """Palette fuer die Panel-Chrome (Auswahlfenster, Mehrfach-Info).
        22.12. (Nutzer-Wunsch): Heller Modus = GUI dunkel (wie Dark-Mode) -
        Canvas/Plot bleiben hell (Vorschau-Bild). Matrix-Modus unveraendert."""
        pal = self._colors()
        if not bool(self.gui.matrix_var.get()) and not bool(self.gui.dark_var.get()):
            gp = self.gui._palette()
            pal = dict(pal)
            pal["box"] = gp["panel"]
            pal["fg"] = gp["fg"]
            pal["grid"] = gp["border"]
        return pal

    # --- axis / view ------------------------------------------------------

    def _reset_view(self) -> None:
        self.x0 = self.energies[0] if self.energies else 0.0
        self.x1 = self.energies[-1] if self.energies else 1.0
        self.manual_y = False
        self.redraw()

    def _reset_calibration(self) -> None:
        """V0.23: drop the axis fit and all calibration anchors (the green
        rings); the marks themselves stay, the axis is the raw one again."""
        if self.fit and not messagebox.askyesno(
                "Reset calibration?",
                "Drop the current axis fit and all calibration anchors?\n"
                "The marks stay; the axis is the raw one again.", parent=self.top):
            return
        for m in self.marks:
            m["calibrate"] = False
        self.fit = None
        self._recalc()

    def _refit_from_anchors(self) -> None:
        """Axis fit from all calibration anchors currently in the marks."""
        anchors = [(float(x["x_raw"]), float(x["line"]))
                   for x in self.marks
                   if x.get("calibrate") and x.get("line") is not None]
        self.fit = self.engine.interactive_fit_calibration(anchors)
        self._recalc()

    def _chain_auto_assign(self, m: Dict[str, object],
                           with_calib: bool = True) -> int:
        """V0.23 chain auto-mode: the picked nuclide is a chain member - ask
        whether the dominant signals of its chain (rel. strength >= 0.2) shall
        be assigned to the inventory peaks that carry them and the axis be
        calibrated over all of them (with_calib) - or only annotated, no
        calibration (with_calib=False, the "chain auto, no calib" button).
        Signals without a peak are skipped; already-marked positions are not
        doubled. Returns the number of marks added (0 = declined or no chain).
        """
        key = str(m.get("nuclide") or "")
        members = self.engine.auto_detect_chain_member_of().get(key) or []
        if not members:
            return 0
        ck, cv = members[0]
        variants = self.engine.chain_variants(ck)
        choice = self.gui.chain_variant_choice.get(ck, "")
        if choice in variants:
            cv = choice
        elif cv not in variants:
            cv = variants[0]
        chain_lbl = self.engine.CHAIN_DISPLAY_NAMES_EN.get(ck, ck)
        dominant = [(n, e, a) for (n, e, a)
                    in self.engine.chain_lines(ck, cv)
                    if float(a) >= 0.2]
        if not dominant:
            return 0
        if not messagebox.askyesno(
                "Chain auto-assign?",
                f"Assign the dominant signals of the {chain_lbl} chain\n"
                f"({len(dominant)} lines with rel. strength >= 0.2) to the\n"
                f"peaks that carry them"
                + (", and calibrate over all of them?" if with_calib
                   else " as annotations - no calibration?")
                + "\nSignals without a peak in the spectrum are skipped.", parent=self.top):
            return 0
        added = 0
        m["calibrate"] = with_calib
        for _n, e, _a in dominant:
            nk = self.engine.normalize_nuclide(str(_n))
            if not nk:
                continue
            w = self.engine.interactive_window_keV(float(e), self.model)
            e_raw = self.engine.interactive_invert_fit(
                self.fit, float(e), self.energies[0], self.energies[-1])
            best_i = None
            best_d = w
            for i, p in enumerate(self.peaks):
                d = abs(float(p.get("x_centroid") or 0.0) - e_raw)
                if d <= best_d:
                    best_d = d
                    best_i = i
            if best_i is None:
                continue      # no signal for this line - skipped
            px = float(self.peaks[best_i].get("x_centroid") or 0.0)
            if any(abs(float(x["x_raw"]) - px) <= w for x in self.marks):
                continue      # already marked (this mark included)
            self.marks.append({
                "na": self._next_na(), "x_raw": px, "nuclide": nk,
                "line": float(e), "calibrate": with_calib,
                "centroid": px, "fwhm": 0.0, "roi": 0.0})
            added += 1
        self._refit_from_anchors()
        return added

    def _ysym(self, v: float) -> float:
        """symlog-style y transform for the log view: linear near zero,
        logarithmic above (matplotlib's symlog with linthresh = 1 count)."""
        import math
        lt = 1.0
        if v >= lt:
            return math.log10(v) + 1.0
        if v <= -lt:
            return -(math.log10(-v) + 1.0)
        return v / lt

    def _yview(self, v: float) -> float:
        """24.12.2026 (Nutzer-Wunsch): Y-Wert im Anzeigeraum fuer Counts v.
        Log-Modus: symlog (wie bisher). Linearer Modus: either die Counts
        unveraendert (Stretch aus), oder der nichtlineare Lift
        d(v) = v^p * top^(1-p) (Stretch an, p<1): das sichtbare Maximum
        bleibt oben, kleine Signale wandern sichtbar nach oben. Normalisiert
        am sichtbaren Maximum, damit d(top) = top - die Achse bleibt ehrlich:
        die Teilstriche wandern mit dem Lift mit, tragen aber weiter die
        WAHREN Counts. REIN visuell: _y_bounds, _value_at, Peak-Suche, Areas
        und Exporte rechnen weiter mit den Rohdaten."""
        if self.log_y:
            return self._ysym(v)
        p = self.stretch_p
        if p >= 1.0:
            return v
        if v <= 0.0:
            return 0.0
        top = max(1.0, float(self._ytop))
        return (v ** p) * (top ** (1.0 - p))

    def _on_stretch(self, _val=None) -> None:
        """24.12.2026 (Nutzer-Wunsch): 'Stretch'-Slider = visueller Gain.
        Faktor 1x = aus; 100x = Exponent 0.2 (starker, aber noch sanfter
        Lift). Der Regler wirkt NUR auf die Anzeige des interaktiven
        Fensters: Daten, Peaks, Statistik und Exporte bleiben unangetastet;
        die Y-Achse skaliert mit (Teilstriche wandern mit, echte Counts)."""
        try:
            f = float(self.stretch_var.get())
        except (tk.TclError, ValueError):
            f = 1.0
        f = max(1.0, min(100.0, f))
        # 1x -> p=1.0 (aus); 100x -> p=0.2 (linear dazwischen)
        self.stretch_p = 1.0 if f <= 1.0 else 1.0 - 0.8 * (f - 1.0) / 99.0
        try:
            self._stretch_lbl.configure(text=f"{f:.0f}x")
        except (tk.TclError, AttributeError):
            pass
        self.manual_y = False     # bounds im neuen Anzeigeraum neu bestimmen
        self.redraw()

    def _toggle_log_y(self) -> None:
        self.log_y = bool(self.log_y_var.get())
        self.manual_y = False     # bounds recomputed in the new space
        # 24.12.2026 (Nutzer-Regel): Stretch greift NUR im linearen Modus -
        # im Log-Modus den Slider deaktivieren und den Hinweis umschalten
        try:
            self._stretch_scale.configure(
                state="disabled" if self.log_y else "normal")
            self._stretch_note.configure(
                text="Log mode - stretch off" if self.log_y
                else "visual only - data unchanged")
        except (tk.TclError, AttributeError):
            pass
        self.redraw()

    def _toggle_clip(self) -> None:
        """25.12.2026 (Nutzer-Wunsch + Bug): die "Clip negatives"-Checkbox
        dieses Fensters. Vorher haengte die Wahl an der Sektion-1-Checkbox der
        GUI und wurde im Interactive Mode nicht beachtet - die Anzeige klemmte
        die Netto-Kurve zusaetzlich immer auf 0 ("cut off immer an"). Jetzt:
        Netto aus den ROHDATEN neu berechnen (negative Werte auf 0 setzen oder
        behalten), die Anzeige neu zeichnen und die Wahl speichern. Sektion 1
        steuert nur noch Manual Overlay / Auto Detect."""
        clip = bool(self.clip_ib_var.get())
        # Wahl fuer die naechste Session mit-speichern
        try:
            self.gui.interactive_clip_var.set(clip)
            self.gui._save_settings()
        except Exception:
            pass
        # 25.12.2026 (Nutzer-Bug + Spektrum-Modell): "Clip negatives" gilt
        # fuer ALLE angezeigten Netto-Kurven: der INPUT-Eintrag (aus den
        # Rohdaten neu gerechnet), jeder historische Eintrag (Anzeige-Reihe)
        # und - falls aktiv - die Live-Analyse-Reihe. So greift der Button in
        # jeder Konfiguration sichtbar.
        engine = self.engine
        if self._s_rows:
            try:
                n = (min(len(self._s_rows), len(self._b_rows))
                     if self._b_rows else len(self._s_rows))
                energies = [float(self._s_rows[i][0]) for i in range(n)]
                if self._b_rows:
                    nets = [(max(0.0, float(self._s_rows[i][1])
                                 - float(self._b_rows[i][1])) if clip
                             else float(self._s_rows[i][1])
                             - float(self._b_rows[i][1])) for i in range(n)]
                else:
                    nets = [(max(0.0, float(self._s_rows[i][1])) if clip
                             else float(self._s_rows[i][1])) for i in range(n)]
                energies, nets = engine._sorted_series(energies, nets)
                if energies:
                    inp = self._spectra.get("input")
                    if inp is not None:
                        inp["e"] = energies
                        inp["ys"] = nets
                        inp["disp_ys"] = self._smooth_series(nets)
                        inp["corrected"] = [
                            engine.interactive_apply_fit(inp["fit"], e)
                            for e in energies]
                    if self._active_key == "input":
                        self.energies = energies
                        self.nets = nets
                        self.disp = self._smooth_series(nets)
                        try:
                            peaks, _sigma = engine.auto_detect_peak_inventory(
                                energies, nets,
                                smooth_window=
                                engine.INTERACTIVE_SMOOTH_WINDOW)
                            self.peaks = peaks
                            self.hints = engine.interactive_chain_hints(
                                peaks, self.model,
                                energies[0], energies[-1])
                        except Exception:
                            pass
            except Exception:
                self._append_log_safe(
                    "Clip negatives: the net spectrum could not be "
                    "recomputed.")
        # historische Eintraege: Anzeige-Reihen mit dem clip-Flag
        for key, ent in self._spectra.items():
            if key == "input":
                continue
            base = list(ent["ys"])                  # type: ignore
            disp_base = [max(0.0, v) for v in base] if clip else base
            ent["disp_ys"] = self._smooth_series(disp_base)  # type: ignore
            if key == self._active_key:
                ys = ([max(0.0, v) for v in base] if clip
                      else base)
                self.nets = ys
                self.disp = self._smooth_series(ys)
                try:
                    peaks, _sigma = engine.auto_detect_peak_inventory(
                        self.energies, self.nets,
                        smooth_window=engine.INTERACTIVE_SMOOTH_WINDOW)
                    self.peaks = peaks
                    self.hints = engine.interactive_chain_hints(
                        peaks, self.model,
                        self.energies[0], self.energies[-1])
                except Exception:
                    pass
        # Markierungen + Ansichten nachziehen (recalc zeichnet neu + sync)
        self._recalc()

    def _append_log_safe(self, text: str) -> None:
        try:
            self.gui._append_log(text)
        except Exception:
            pass

    def _toggle_show_raw_pair(self) -> None:
        """25.12.2026 (Nutzer-Wunsch): Checkbox "Sample + background" - die
        Roh-Spektren (Sample + Hintergrund, ohne Subtraktion) zusaetzlich in
        die Vorschau ein-/ausblenden."""
        self._refresh_raw_pair()
        self.redraw()

    def _refresh_raw_pair(self) -> None:
        """(Re)chnet die Anzeige-Reihen fuer die Sample-/Background-Einblendung:
        aus den Rohdaten sortiert + kalibriert + mit dem aktuellen Smooth-
        Fenster geglaettet. Ergebnis in self._rp (None = aus / keine Rohdaten).
        Wird beim Einschalten, bei Kalibrieraenderung (_recalc) und beim
        Glattungswechsel (_apply_smooth) aufgerufen."""
        self._rp = None
        if not bool(self.show_raw_pair.get()) or not self._s_rows:
            return
        engine = self.engine
        n = (min(len(self._s_rows), len(self._b_rows))
             if self._b_rows else len(self._s_rows))
        trip = sorted(
            ((float(self._s_rows[i][0]), float(self._s_rows[i][1]),
              float(self._b_rows[i][1]) if self._b_rows else 0.0)
             for i in range(n) if math.isfinite(float(self._s_rows[i][0]))),
            key=lambda t: t[0])
        e = [t[0] for t in trip]
        sc = [t[1] for t in trip]
        bc = [t[2] for t in trip]
        if self.fit:
            e = [engine.interactive_apply_fit(self.fit, x) for x in e]
        try:
            w = int(float(self.smooth_var_ib.get()))
        except (ValueError, tk.TclError):
            w = 0
        if w > 1:
            sc = engine.smooth_counts(sc, w)
            bc = engine.smooth_counts(bc, w)
        self._rp = (e, sc, bc)

    # --- 25.12.2026 (Nutzer-Wunsch): Net-Spectra-History -------------------

    @staticmethod
    def _hist_short_name(stem: str) -> str:
        """Anzeigename: den Zeitstempel-Suffix (_JJJJ-MM-TT_SS-MM-SS)
        abschneiden, damit die Legende kurz bleibt."""
        import re as _re
        return _re.sub(r"_\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}$", "", stem) \
            or stem

    def _refresh_historic_combo(self) -> None:
        """Die Combo mit den Spektren aus 'Net Spectra History' fuellen
        (neueste zuerst); laedt sie bei jedem Oeffnen frisch."""
        try:
            files = [f for f in os.listdir(HISTORY_DIR)
                     if f.lower().endswith(".csv")]
        except OSError:
            files = []
        try:
            files.sort(key=lambda f: os.path.getmtime(
                os.path.join(HISTORY_DIR, f)), reverse=True)
        except OSError:
            files.sort(reverse=True)
        stems = [os.path.splitext(f)[0] for f in files]
        if self._hist_combo is not None:
            self._hist_combo["values"] = stems
            # aktuellen Text behalten, falls er noch in der Liste steht
            cur = self._hist_combo.get()
            if cur not in stems:
                self._hist_combo.set("Load Historic Data")

    def _on_historic_selected(self, _event=None) -> None:
        """Dropdown-Auswahl: das gewaehlte Spektrum zusaetzlich laden."""
        if self._hist_combo is None:
            return
        stem = str(self._hist_combo.get() or "").strip()
        if not stem or stem == "Load Historic Data":
            return
        self._load_historic(stem)
        # Combo zuruecksetzen, damit dasselbe Spektrum erneut waehlbar ist
        self._hist_combo.set("Load Historic Data")

    def _smooth_series(self, ys: List[float]) -> List[float]:
        """Eine Reihe mit dem aktuellen Smooth-Fenster des Fensters glatten
        (25.12.2026: historische Spektren laufen mit denselben Smoothing-
        Einstellungen wie die Netto-Kurve)."""
        try:
            w = int(float(self.smooth_var_ib.get()))
        except (ValueError, tk.TclError):
            w = 0
        if w > 1:
            return self.engine.smooth_counts(list(ys), w)
        return list(ys)

    def _hist_color_for(self, idx: int) -> str:
        """Linienfarbe fuer das historische Spektrum idx - aus einem Pool,
        der die Fixfarben (Netto/Sample/Hintergrund) meidet und die Farben
        gleichmaessig streut (25.12.2026: nie dieselbe Farbe fuer zwei
        Spektren). Der Pool wird pro Fenster einmal gebildet und bleibt
        stabil."""
        cached = getattr(self, "_hist_pool_cache", None)
        if cached is None:
            dark = (bool(self.gui.matrix_var.get())
                    or bool(self.gui.dark_var.get()))
            pal = self._colors()
            fixed = [pal["line"], pal["sample"], pal["rawbg"]]
            # 25.12.2026 (Nutzer-Bug): auch die Farbe meiden, die die PDF-
            # Seite fuer das AKTUELLE Netto waehlt (plot_color("#1f77b4"); im
            # Dark-/Matrix-Modus hellgruen). Sonst kollidiert eine History-
            # Kurve mit der Netto-Kurve auf der PDF-Seite - z. B. zwei sich
            # nur leicht unterscheidende Gruentoene.
            try:
                if dark:
                    pdf_base = self.engine.PLOT_DARK_COLORS.get(
                        "#1f77b4", "#1f77b4")
                else:
                    pdf_base = "#1f77b4"
                if pdf_base and pdf_base not in fixed:
                    fixed.append(pdf_base)
            except Exception:
                pass
            self._hist_pool_cache = self.engine.overlay_color_pool(
                MAX_OVERLAY_SPECTRA, fixed, bright=dark)
            cached = self._hist_pool_cache
        return cached[idx % len(cached)]

    def _panel_y(self) -> int:
        """y-Position fuer die ueber dem Canvas platzierten Panels
        (Auswahlfenster, PDF-preferences) - unter dem seit 25.12. zweizeiligen
        Menueband."""
        try:
            h = int(self._toolbar.winfo_height())
        except (tk.TclError, AttributeError):
            h = 36
        return max(42, h + 6)

    def _load_historic(self, stem: str) -> None:
        """Load one historic spectrum as its own spectrum entry (own colour,
        own marks, own calibration). Duplicates are ignored; above
        MAX_OVERLAY_SPECTRA the load is refused. 25.12.2026: the curve
        follows the window's Smooth setting and never reuses a fixed
        spectrum colour."""
        path = os.path.join(HISTORY_DIR, stem + ".csv")
        if not os.path.isfile(path):
            self._append_log_safe(
                f"Load Historic Data: '{stem}' not found.")
            return
        real = os.path.realpath(path)
        if real in self._spectra:
            self.gui.status_var.set(
                f"'{self._hist_short_name(stem)}' is already loaded.")
            return
        n_hist = sum(1 for k in self._spectra if k != "input")
        if n_hist >= MAX_OVERLAY_SPECTRA:
            messagebox.showwarning(
                "Maximum reached",
                f"At most {MAX_OVERLAY_SPECTRA} historic spectra can be "
                "shown on top of each other.\n"
                "Please press 'Clear hist.' first.", parent=self.top)
            return
        try:
            rows = self.engine.load_two_columns(path, 0)
        except Exception as exc:
            self._append_log_safe(
                f"Load Historic Data: '{stem}' not readable: {exc}")
            return
        if not rows:
            self._append_log_safe(
                f"Load Historic Data: '{stem}' holds no data.")
            return
        # nach Energie sortieren (Dateien sind meist schon sortiert)
        trip = sorted(((float(r[0]), float(r[1])) for r in rows
                       if math.isfinite(float(r[0]))), key=lambda t: t[0])
        e = [t[0] for t in trip]
        ys = [t[1] for t in trip]
        # Peak-Inventar fuer Hover etc., sobald das Spektrum aktiv wird:
        peaks: List[Dict[str, float]] = []
        hints: object = []
        try:
            peaks, _sigma = self.engine.auto_detect_peak_inventory(
                e, ys, smooth_window=self.engine.INTERACTIVE_SMOOTH_WINDOW)
            hints = self.engine.interactive_chain_hints(
                peaks, self.model, e[0], e[-1])
        except Exception:
            pass
        self._spectra[real] = {
            "label": self._hist_short_name(stem),
            "path": path,
            "realpath": real,
            "color": self._hist_color_for(n_hist),
            "e": e, "ys": ys,
            "disp_ys": self._smooth_series(ys),
            "corrected": list(e),
            "peaks": peaks, "hints": hints,
            "marks": [], "fit": None,
        }
        if self._spectrum_selector is not None:
            self._spectrum_selector.refresh()
        self.gui.status_var.set(
            f"'{self._hist_short_name(stem)}' loaded "
            f"({n_hist + 1}/{MAX_OVERLAY_SPECTRA}).")
        self.redraw()

    def _clear_historic(self) -> None:
        """Remove all loaded historic spectra."""
        self._sync_active()
        for key in [k for k in self._spectra if k != "input"]:
            del self._spectra[key]
        self.gui.status_var.set("Historic spectra cleared.")
        # war das aktive Spektrum weg -> zurueck zum INPUT-Spektrum
        if self._active_key != "input":
            self._active_key = "input"
            ent = self._spectra["input"]
            self.energies = list(ent["e"])            # type: ignore
            self.nets = list(ent["ys"])               # type: ignore
            self.disp = list(ent["disp_ys"])          # type: ignore
            self.corrected = list(ent["corrected"])   # type: ignore
            self.peaks = list(ent["peaks"])           # type: ignore
            self.hints = ent["hints"]                 # type: ignore
            self.marks = list(ent["marks"])           # type: ignore
            self.fit = ent["fit"]                     # type: ignore
            self._sync_active()
        if self._spectrum_selector is not None:
            self._spectrum_selector.refresh()
        self.redraw()

    # --- 25.12.2026 (Nutzer-Wunsch): Spektrum-Dropdown / aktives Spektrum --

    # --- 29.12. (Nutzer-Wunsch): "Compton lines"-Werkzeug ------------------
    # Zwei per Klick gesetzte gestrichelte Senkrechte (links = Backscatter
    # Peak, rechts = Compton Edge), dazwischen die Flaeche unter der Kurve
    # gefuellt + schraffiert = "Compton Continuum". Optik angelehnt ans
    # manuelle Overlay; pro Spektrum in _spectra[key]["compton"] gespeichert
    # und auf die Spektrum-Seiten des interaktiven PDFs gegeben.
    _COMPTON_COLOR = "#17becf"          # wie im manuellen Overlay

    @staticmethod
    def _compton_fill_color(bg: str) -> str:
        """Zurueckhaltende Compton-Flaeche: ~22 % #17becf ueber dem Canvas-
        Hintergrund (Tk-Canvas kennt kein Alpha; im Overlay alpha=0.15)."""
        def _rgb(h):
            h = (h or "#0a0a0a").lstrip("#")
            if len(h) == 3:
                h = "".join(ch * 2 for ch in h)
            try:
                return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
            except ValueError:
                return (10, 10, 10)
        r1, g1, b1 = _rgb("#17becf")
        r2, g2, b2 = _rgb(bg)
        t = 0.22
        return "#%02x%02x%02x" % (int(r1 * t + r2 * (1 - t)),
                                  int(g1 * t + g2 * (1 - t)),
                                  int(b1 * t + b2 * (1 - t)))

    def _compton_entry(self) -> Optional[Dict[str, float]]:
        """Gespeicherter Compton-Bereich des AKTIVEN Spektrums (oder None)."""
        ent = self._spectra.get(self._active_key)
        if not ent:
            return None
        cp = ent.get("compton")
        if isinstance(cp, dict) and cp.get("x0") is not None \
                and cp.get("x1") is not None:
            return {"x0": float(cp["x0"]), "x1": float(cp["x1"])}
        return None

    def _compton_paint(self) -> None:
        """Menueband-Button: Aktiv-Hervorhebung (cyan), solange das Werkzeug
        scharf ist."""
        b = self._compton_btn
        if b is None:
            return
        try:
            if self._compton_tool:
                b._FACE = "#155e6b"            # dunkles Cyan = aktiv
                b._BORDER = self._COMPTON_COLOR
            else:
                b._FACE = "#3a3a3a"
                b._BORDER = "#6a6a6a"
            b._draw()
        except Exception:
            pass

    def _toggle_compton_tool(self) -> None:
        self._compton_tool = not self._compton_tool
        self._compton_pending = []
        self._compton_paint()
        try:
            self.gui.status_var.set(
                "Compton lines: click the spectrum twice - left = Backscatter, "
                "right = Compton edge" if self._compton_tool
                else "Compton lines tool off")
        except tk.TclError:
            pass
        self.redraw()

    def _clear_compton(self) -> None:
        """29.12. (Nutzer-Wunsch): "Clear Compton" - loescht Linien +
        schraffierte Flaeche des AKTIVEN Spektrums; das Werkzeug geht dabei
        ebenfalls aus. Der PDF-Spec haengt danach nicht mehr am Spektrum."""
        ent = self._spectra.get(self._active_key)
        had = bool(ent and isinstance(ent.get("compton"), dict))
        if ent is not None:
            ent.pop("compton", None)
        self._compton_pending = []
        self._compton_lbl = None
        self._compton_tool = False
        self._compton_paint()
        try:
            self.gui.status_var.set(
                "Compton lines cleared" if had
                else "No Compton lines for this spectrum")
        except tk.TclError:
            pass
        self.redraw()

    def _compton_place(self, px: float) -> None:
        """Klick bei scharfem Werkzeug: 1. / 2. Linie setzen. Nach der zweiten
        wird gespeichert (links = Backscatter, rechts = Compton-Kante) und das
        Werkzeug wieder ausgeschaltet."""
        e = self._px_to_x(px)
        if not (self.x0 <= e <= self.x1):
            return
        self._compton_pending.append(e)
        if len(self._compton_pending) >= 2:
            a, b = sorted(self._compton_pending[:2])
            ent = self._spectra.get(self._active_key)
            if ent is not None:
                ent["compton"] = {"x0": float(a), "x1": float(b)}
            self._compton_pending = []
            self._compton_tool = False
            self._compton_paint()
            self.gui.status_var.set(
                f"Compton lines set: Backscatter {a:.1f} keV, "
                f"Compton edge {b:.1f} keV")
        else:
            self.gui.status_var.set(
                "Compton lines: 1st line set - now click the 2nd one")
        self.redraw()

    def _compton_draw_fill(self) -> None:
        """Gefuellte + schraffierte Flaeche unter der Kurve (VOR der Kurve
        gezeichnet, damit die Kurve oben liegt wie im Overlay)."""
        self._compton_lbl = None
        cp = self._compton_entry()
        if cp is None:
            return
        c = self.canvas
        X, Y = self._X, self._Y
        if X is None or Y is None:
            return
        vx0, vx1 = self.x0, self.x1
        if cp["x1"] < vx0 or cp["x0"] > vx1:
            return
        pxL, pxR = X(max(cp["x0"], vx0)), X(min(cp["x1"], vx1))
        if pxR - pxL < 2:
            return
        ybot = Y(0.0)
        n = 90
        cols = []
        for i in range(n + 1):
            px = pxL + (pxR - pxL) * i / n
            cols.append((px, Y(self._value_at(self._px_to_x(px)))))
        poly = [pxL, ybot]
        for px, py in cols:
            poly.extend((px, py))
        poly.extend((pxR, ybot))
        try:
            c.create_polygon(poly, fill=self._compton_fill_color(
                str(c.cget("bg"))), outline="")
        except tk.TclError:
            return
        # Schraffur: 45-Grad-Linien (px + py = const), auf die Flaeche unter
        # der Kurve begrenzt (wie das "///"-Hatch im Overlay).
        col = self._COMPTON_COLOR
        cc = min(px + py for px, py in cols)
        while cc <= pxR + ybot:
            run: List[Tuple[float, float]] = []
            for px, cpy in cols:
                py = cc - px
                if cpy - 0.6 <= py <= ybot + 0.6:
                    run.append((px, py))
                else:
                    if len(run) >= 2:
                        c.create_line(run[0][0], run[0][1],
                                      run[-1][0], run[-1][1], fill=col, width=1)
                    run = []
            if len(run) >= 2:
                c.create_line(run[0][0], run[0][1],
                              run[-1][0], run[-1][1], fill=col, width=1)
            cc += 10.0
        # Label-Anker "Compton Continuum": Mitte des Bands, halbhoch zwischen
        # Kurve und Boden (gesetzt in _compton_draw_lines, ueber der Kurve).
        mids = sorted(py for _px, py in cols)
        self._compton_lbl = (0.5 * (pxL + pxR),
                             0.5 * (mids[len(mids) // 2] + ybot))

    def _compton_draw_lines(self) -> None:
        """Die beiden gestrichelten Linien + Labels + Vorschau-Linie des
        gerade geklickten 1. Lines (NACH der Kurve, damit sie oben liegen)."""
        c = self.canvas
        X, Y = self._X, self._Y
        if X is None or Y is None:
            return
        col = self._COMPTON_COLOR
        H = max(240, int(c.winfo_height()))
        top, bot = 26, H - 44
        cp = self._compton_entry()
        if cp is not None:
            W = max(320, int(c.winfo_width()))
            ml, mr = 64, 16
            # Labels bei ~2/3 der Fensterhoehe (oben kollidierte es mit der
            # Legende) + horizontale Leader-Linie an der gestrichelten Linie
            # (aehnlich dem PDF-Label); zeigen nach aussen, an den Raendern
            # nach innen geklappt.
            y_lab = min(max((2.0 / 3.0) * H, top + 12.0), bot - 12.0)
            for _i, (e, lab) in enumerate(((cp["x0"], "Backscatter Peak"),
                                           (cp["x1"], "Compton Edge"))):
                if not (self.x0 - 1e-9 <= e <= self.x1 + 1e-9):
                    continue
                px = X(e)
                c.create_line(px, top, px, bot, fill=col, width=1, dash=(5, 3))
                if _i == 0:
                    side = -1 if px > ml + 95 else 1
                else:
                    side = 1 if px < W - mr - 95 else -1
                lx2 = px + side * 15.0
                c.create_line(px, y_lab, lx2, y_lab, fill=col, width=1)
                c.create_text(lx2 + side * 3.0, y_lab, text=lab, fill=col,
                              anchor=("e" if side < 0 else "w"),
                              font=("Helvetica", 8, "bold"))
            if self._compton_lbl is not None:
                lx, ly = self._compton_lbl
                c.create_text(lx, max(top + 26.0, ly), text="Compton Continuum",
                              fill=col, anchor="center",
                              font=("Helvetica", 8, "bold"))
        if self._compton_tool:
            for e in self._compton_pending:
                if not (self.x0 - 1e-9 <= e <= self.x1 + 1e-9):
                    continue
                px = X(e)
                c.create_line(px, top, px, bot, fill=col, width=1, dash=(2, 3))

    def _spectrum_items(self) -> List[Tuple[str, str, str, bool]]:
        """Dropdown-Inhalt: (key, Label, Farbe, aktiv) je geladenem Spektrum -
        INPUT zuerst, dann die historischen in Lader-Reihenfolge."""
        pal = self._colors()
        items: List[Tuple[str, str, str, bool]] = []
        for key, ent in self._spectra.items():
            col = str(ent.get("color") or "") or pal["line"]
            items.append((key, str(ent.get("label")), col,
                          key == self._active_key))
        return items

    def _on_spectrum_selected(self, key: str) -> None:
        """Dropdown-Auswahl: das aktive Spektrum wechseln."""
        self._switch_spectrum(str(key))

    def _sync_active(self) -> None:
        """Die Live-Felder in den Eintrag des aktiven Spektrums zurueck-
        schreiben (Markierungen, Kalibrierung, Anzeige-Reihen)."""
        spectra = getattr(self, "_spectra", None)
        if not spectra:
            return
        ent = spectra.get(self._active_key)
        if ent is None:
            return
        ent["e"] = list(self.energies)
        ent["ys"] = list(self.nets)
        ent["disp_ys"] = list(self.disp)
        ent["corrected"] = list(self.corrected)
        ent["peaks"] = list(self.peaks)
        ent["hints"] = self.hints
        ent["marks"] = list(self.marks)
        ent["fit"] = self.fit

    def _switch_spectrum(self, key: str) -> None:
        """Das Spektrum `key` zum aktiven Spektrum machen: die Live-Felder in
        den alten Eintrag schreiben, den neuen Eintrag in die Live-Felder
        laden. Nur die Markierungen des aktiven Spektrums sind sichtbar/
        werden in die PDF gegeben; alle bleiben als Kurven sichtbar."""
        ent = self._spectra.get(key)
        if ent is None or key == self._active_key:
            return
        self._sync_active()
        self._active_key = key
        # 29.12.: eine noch ausstehende Compton-Linie (Werkzeug scharf, erst
        # 1 Klick) gehoert nicht zum neuen Spektrum - verwerfen.
        self._compton_pending = []
        self.energies = list(ent["e"])            # type: ignore
        self.nets = list(ent["ys"])               # type: ignore
        self.disp = list(ent["disp_ys"])          # type: ignore
        self.corrected = list(ent["corrected"])   # type: ignore
        self.peaks = list(ent["peaks"])           # type: ignore
        self.hints = ent["hints"]                 # type: ignore
        self.marks = list(ent["marks"])           # type: ignore
        self.fit = ent["fit"]                     # type: ignore
        if self._spectrum_selector is not None:
            self._spectrum_selector.refresh()
        self.gui.status_var.set(f"Working on: {ent.get('label')}")
        self._recalc()

    def _apply_smooth(self) -> None:
        """Re-smooth the DISPLAYED curve (same choices as section 4). Marks
        and stats keep the raw net numbers; the peak inventory stays on its
        fixed census window - only the picture follows the choice."""
        try:
            w = int(float(self.smooth_var_ib.get()))
        except ValueError:
            w = 0
        self.disp = self.engine.smooth_counts(self.nets, w)
        # 25.12.2026: laeuft die Sample-/Background-Einblendung, auch diese
        # mit dem neuen Fenster glatten (Angleichung an die Netto-Ansicht)
        if bool(self.show_raw_pair.get()):
            self._refresh_raw_pair()
        # 25.12.2026 (Nutzer-Wunsch + Spektrum-Modell): ALLE Spektrum-
        # Eintraege mit dem neuen Fenster glatten (derselbe Lauf wie die
        # Netto-Kurve). Der INPUT-Eintrag nutzt seine (clip-behafteten) ys,
        # die historischen Eintraege ihre rohen ys mit dem clip-Flag.
        _clip = bool(self.clip_ib_var.get())
        for _key, _ent in self._spectra.items():
            if _key == "input":
                _ent["disp_ys"] = self._smooth_series(list(_ent["ys"]))
            else:
                _base = list(_ent["ys"])
                _db = [max(0.0, v) for v in _base] if _clip else _base
                _ent["disp_ys"] = self._smooth_series(_db)
        self.redraw()

    def _apply_fullscreen(self) -> None:
        """The window starts as a normal window; the checkbox toggles full
        screen (Win11: -fullscreen; fallback: zoomed)."""
        on = bool(getattr(self, "fs_var", tk.BooleanVar(value=False)).get())
        try:
            self.top.attributes("-fullscreen", on)
        except tk.TclError:
            try:
                self.top.state("zoomed" if on else "normal")
            except tk.TclError:
                pass
        if not on:
            # leaving full screen must not collapse the window to a sliver:
            # a comfortable 2/3-of-screen size, centred
            try:
                sw = self.top.winfo_screenwidth()
                sh = self.top.winfo_screenheight()
                w = max(640, int(sw * 2 / 3))
                h = max(480, int(sh * 2 / 3))
                # 24.12. (Nutzer-Wunsch): beim ersten Oeffnen muss die ganze
                # Werkzeugleiste - inklusive "To PDF report" - sichtbar sein.
                # Unter Windows sind die Fonts breiter, die Leiste war im
                # 2/3-Fenster zu eng und die rechten Knöpfe wurden abgeschnitten.
                # Fenster also mindestens so breit wie die Leiste es verlangt
                # (auf die Bildschirmbreite begrenzt; wird es dann noch zu
                # eng, trifft es zuerst den Hinweistext ganz rechts, die
                # Knöpfe bleiben sichtbar).
                # 24.12. (Nutzer-Wunsch): die ganze Knopfzeile - inklusive
                # "To PDF report" - muss beim Oeffnen sichtbar sein. Die
                # Breiten wurden einmal gemessen (self._toolbar_w_hint /
                # _toolbar_w_btns, siehe __init__). Der Hinweistext ist
                # Dekoration: passt er nicht vollstaendig dazu, faellt er weg
                # (statt halbiert); ist wieder Platz da, kommt er zurueck.
                w_hint = getattr(self, "_toolbar_w_hint", 0)
                w_btns = getattr(self, "_toolbar_w_btns", 0)
                hint = getattr(self, "_toolbar_hint", None)
                try:
                    if w_hint and w_hint + 24 <= sw - 20:
                        need = w_hint + 24
                        if hint is not None:
                            hint.pack(side="left", padx=(12, 0))
                    elif w_btns:
                        need = w_btns + 24
                        if hint is not None:
                            hint.pack_forget()
                    else:
                        need = 0
                    if need > w:
                        w = min(need, sw - 20)
                except tk.TclError:
                    pass
                self.top.geometry(f"{w}x{h}+{(sw - w) // 2}+{(sh - h) // 2}")
            except tk.TclError:
                self.top.geometry("1180x660")
        if getattr(self, "canvas", None) is not None:
            self.redraw()

    # --- background grid helpers (white room) -------------------------------

    @staticmethod
    def _nice_step(raw: float) -> float:
        """1-2-5 ladder around raw - the 'nice' step for the energy grid, so
        the vertical lines land on round keV values at every zoom level."""
        if raw <= 0 or not math.isfinite(raw):
            return 1.0
        mag = 10.0 ** math.floor(math.log10(raw))
        for m in (1.0, 2.0, 5.0, 10.0):
            if mag * m >= raw:
                return mag * m
        return mag * 10.0

    def _y_grid_step(self, top: float) -> float:
        """Horizontal grid step in counts, the agreed ladder: <=100 -> 10,
        100-500 -> 100, 500-1000 -> 200; above 1000 the same pattern keeps
        going (500, 1000, 2000, 5000), then a 1-2-5 step of top/5."""
        for lim, step in ((100.0, 10.0), (500.0, 100.0), (1000.0, 200.0),
                          (2000.0, 500.0), (5000.0, 1000.0),
                          (10000.0, 2000.0), (20000.0, 5000.0)):
            if top <= lim:
                return step
        return self._nice_step(top / 5.0)

    def _visible_extents(self, lo: float, hi: float) -> Tuple[float, float]:
        """(top, bot) counts of ALL drawn series inside the energy window
        [lo, hi] - the SAME set the drawing uses: the active spectrum
        (corrected/disp), the raw Sample/Background pair (when shown) and
        every other loaded spectrum entry (own calibration, decimated like
        the drawing). Basis for the auto y-fit (_y_bounds) AND for the pan
        "pull peaks back" rule (_pan_move): both must look at the same
        series, otherwise extra spectra (background, historic) can be drawn
        outside the plot box. Bug-Fix 28.12.2026 (Nutzer): the pan rule
        only saw the active spectrum, so a loaded background or historic
        spectrum could stick out of the box while panning."""
        top = 1.0
        # 25.12.2026 (Bug-Fix): auch das MINIMUM beachten - bei abgeschalteter
        # "Clip negatives"-Checkbox sind negative Netto-Werte erlaubt und
        # muessen unter die Null in den Blickbereich (vorher: Untergrenze hart
        # 0.0, Negative liefen ausserhalb der Achse).
        bot = 0.0
        for e, v in zip(self.corrected, self.disp):
            if lo <= e <= hi:
                if v > top:
                    top = v
                if v < bot:
                    bot = v
        # 25.12.2026: laeuft die Sample-/Background-Einblendung, auch deren
        # Werte in den Bereich einbeziehen (sonst liefen sie ausserhalb).
        if self._rp:
            re_, rs_, rb_ = self._rp
            for e, v in zip(re_, rs_):
                if lo <= e <= hi and v > top:
                    top = v
            for e, v in zip(re_, rb_):
                if lo <= e <= hi and v > top:
                    top = v
        # 25.12.2026 (Spektrum-Modell): auch die NICHT-aktiven Spektrum-
        # Eintraege in den Bereich einbeziehen (Max UND Min - ihre Netto-
        # Werte koennen negativ sein, wenn damals clip aus war); gezeichnet
        # wird die geglaettete Ansicht (disp_ys) auf JEWEILS eigener
        # kalibrierter Achse, dezimiert wie die Zeichnung. Das aktive
        # Spektrum steht schon oben in der Schleife (corrected/disp).
        for _key, _ent in self._spectra.items():
            if _key == self._active_key:
                continue
            he = _ent["e"]                    # type: ignore
            hy = _ent["disp_ys"]              # type: ignore
            hstride = max(1, len(he) // 1500)
            for i in range(0, len(he), hstride):
                e = self.engine.interactive_apply_fit(_ent["fit"], he[i])
                v = hy[i]
                if lo <= e <= hi:
                    if v > top:
                        top = v
                    if v < bot:
                        bot = v
        return top, bot

    def _y_bounds(self) -> Tuple[float, float]:
        # 28.12.2026 (Bug-Fix): die Bereichssuche liegt jetzt in
        # _visible_extents - dieselben Reihen wie die Zeichnung, damit
        # Auto-Fit UND Pan-Regel ("Peaks zurueckholen") nie auseinanderlaufen.
        top, bot = self._visible_extents(self.x0, self.x1)
        self._ytop = top
        if self.manual_y:
            return self.y0, self.y1
        if self.log_y:
            # headroom above the strongest signal: the old *1.02 acted on the
            # whole transformed value (which already carries the log offset),
            # so the curve nearly touched the plot top - an additive buffer
            # in view space instead (>= 0.35, ~12 % of the value)
            hi = max(1.0, self._ysym(top))
            # im Log-Modus traegt symlog auch negative Werte; liegt eine
            # Untergrenze unter Null, reicht die Ansicht bis dorthin (sonst
            # liefen Negative ausserhalb der Achse).
            lo_view = self._ysym(bot) if bot < 0.0 else 0.0
            return lo_view, hi + max(0.35, 0.12 * hi)
        if bot < 0.0:
            # lineare Ansicht mit negativen Werten: Untergrenze mit Margin
            return bot * 1.08, top * 1.08
        return 0.0, top * 1.08

    def _fmt_y(self, v: float) -> str:
        if abs(v) >= 1000.0:
            return f"{v / 1000.0:.1f}k"
        return f"{v:.0f}"

    def _recalc(self) -> None:
        """Axis correction, corrected peak positions and the numbers of every
        mark - called after every calibration change."""
        eng = self.engine
        self.corrected = [eng.interactive_apply_fit(self.fit, e)
                          for e in self.energies]
        self.peak_corr = [eng.interactive_apply_fit(
            self.fit, float(p.get("x_centroid") or p.get("x") or 0.0))
            for p in self.peaks]
        self.na_pos = {}
        for i, p in enumerate(self.peaks):
            nid = str(p.get("na_id") or f"NA{i + 1}")
            self.na_pos[nid] = self.peak_corr[i]
        for m in self.marks:
            cx = eng.interactive_apply_fit(self.fit, float(m["x_raw"]))
            radius = max(8.0, 1.5 * (self.model.fwhm(cx) or 8.0))
            st = eng.interactive_peak_stats(self.corrected, self.nets, cx, radius)
            # V0.23.1: no snap - the mark stays exactly where the user clicked;
            # the stats only fill FWHM and ROI counts around that position.
            m["centroid"] = cx
            if st is not None:
                m["fwhm"], m["roi"] = float(st[1]), float(st[2])
            else:
                m["fwhm"], m["roi"] = 0.0, 0.0
        # 25.12.2026: laeuft die Sample-/Background-Einblendung, die Rohreihen
        # auf die neue Kalibrierung umrechnen (sonst sitzt sie auf der alten
        # Achse)
        if bool(self.show_raw_pair.get()):
            self._refresh_raw_pair()
        # 25.12.2026 (Spektrum-Modell): die Live-Felder in den Eintrag des
        # aktiven Spektrums zurueckspiegeln (Markierungen/Kalibrierung/
        # Anzeige-Reihen bleiben so auch nach dem Wechsel erhalten)
        self._sync_active()
        self.redraw()

    def _next_na(self) -> str:
        n = 0
        for m in self.marks:
            try:
                n = max(n, int(str(m["na"]).replace("NA", "")))
            except ValueError:
                pass
        return f"NA{n + 1}"

    # --- drawing ----------------------------------------------------------

    def _on_configure(self, _e=None) -> None:
        self.redraw()

    def redraw(self) -> None:
        c = self.canvas
        pal = self._colors()
        c.configure(bg=pal["bg"])
        c.delete("all")
        W = max(320, int(self.canvas.winfo_width()))
        H = max(240, int(self.canvas.winfo_height()))
        ml, mr, mt, mb = 64, 16, 26, 44
        x0, x1 = self.x0, self.x1
        y0, y1 = self._y_bounds()
        sx = max(1e-9, x1 - x0)
        sy = max(1e-9, y1 - y0)

        def X(e: float) -> float:
            return ml + (e - x0) / sx * (W - ml - mr)

        def Y(v: float) -> float:
            tv = self._yview(v)   # symlog (Log) / Stretch-Lift / linear
            return H - mb - (tv - y0) / sy * (H - mt - mb)

        self._X, self._Y = X, Y
        c.create_rectangle(ml, mt, W - mr, H - mb, outline=pal["grid"])

        # Nutzer-Regel 12.12.2026: Geschwister-Linien-Hinweise - die uebrigen
        # Linien des gewaehlten Nuklids in eigener Farbe (gestrichelt, mit
        # Energielabel), nur im aktuellen Blickfenster; verschwinden mit dem
        # Auswahlfenster (self._hint wird dann zurueckgesetzt).
        _hint = self._hint
        if _hint:
            _hk = str(_hint.get("key") or "")
            _hl = _hint.get("line")
            for _le, _amp in (self.engine.interactive_nuclide_lines(_hk) or []):
                _le = float(_le)
                if _hl is not None and abs(_le - float(_hl)) <= 0.01:
                    continue
                if not (x0 - 1e-9 <= _le <= x1 + 1e-9):
                    continue
                _hx = X(_le)
                c.create_line(_hx, mt, _hx, H - mb,
                              fill=INTERACTIVE_HINT_COLOR, width=1, dash=(4, 3))
                c.create_text(_hx + 4, mt + 10, text=f"{_le:.1f} keV",
                              fill=INTERACTIVE_HINT_COLOR, anchor="w",
                              font=("Helvetica", 8))

        # faint background grid (white room): nice steps that follow pan and
        # zoom. Horizontal: the counts ladder from the visible maximum
        # (<=100 -> 10er, 100-500 -> 100er, 500-1000 -> 200er, ...); vertical:
        # a 1-2-5 step of the visible energy span. In the log view the lines
        # sit at their symlog-transformed positions. Axis labels ride on the
        # same steps, so label and grid line always match.
        step_y = self._y_grid_step(self._ytop)
        micro_y = step_y / 10.0
        k = 1
        while True:
            v = k * micro_y
            tv = self._yview(v)   # Achsen-Teilstriche wandern mit dem Stretch mit
            if tv > y1 or v > self._ytop * 10.0:
                break
            py = Y(v)
            if k % 10:
                # micro subdivision inside a major cell - even fainter
                c.create_line(ml, py, W - mr, py, fill=pal["micro"])
            else:
                c.create_line(ml, py, W - mr, py, fill=pal["faint"])
                c.create_text(ml - 6, py, text=self._fmt_y(v), fill=pal["fg"],
                              font=("Helvetica", 8), anchor="e")
            k += 1
        # 25.12.2026 (Bug-Fix): werden negative Werte gezeigt (Clip negatives
        # aus), laeuft dieselbe Teilstrich-Leiter auch unter die Null - sonst
        # haette der Negativ-Bereich keine Skala. Bei Clip AN (y0=0) bleibt
        # die Schleife sofort leer (tv < y0 bei den ersten Schritten).
        k = 1
        while True:
            v = -k * micro_y
            tv = self._yview(v)
            if tv < y0 or -v > self._ytop * 10.0:
                break
            py = Y(v)
            if k % 10:
                c.create_line(ml, py, W - mr, py, fill=pal["micro"])
            else:
                c.create_line(ml, py, W - mr, py, fill=pal["faint"])
                c.create_text(ml - 6, py, text=self._fmt_y(v), fill=pal["fg"],
                              font=("Helvetica", 8), anchor="e")
            k += 1
        c.create_text(ml - 6, Y(0.0), text="0", fill=pal["fg"],
                      font=("Helvetica", 8), anchor="e")
        step_x = self._nice_step(sx / 7.0)
        if step_x >= 1.0:
            fmt_x = lambda e: f"{e:.0f}"
        elif step_x >= 0.1:
            fmt_x = lambda e: f"{e:.1f}"
        else:
            fmt_x = lambda e: f"{e:.2f}"
        micro_x = step_x / 10.0
        k = math.ceil(x0 / micro_x)
        while k * micro_x <= x1:
            px = X(k * micro_x)
            if k % 10:
                c.create_line(px, mt, px, H - mb, fill=pal["micro"])
            else:
                c.create_line(px, mt, px, H - mb, fill=pal["faint"])
                c.create_line(px, H - mb, px, H - mb + 4, fill=pal["fg"])
                c.create_text(px, H - mb + 14, text=fmt_x(k * micro_x),
                              fill=pal["fg"], font=("Helvetica", 8))
            k += 1
        c.create_text(W // 2, H - 10, text="Energy [keV]", fill=pal["fg"],
                      font=("Helvetica", 9))

        # 25.12.2026 (Nutzer-Wunsch): Sample-/Hintergrund-Einblendung - die
        # Roh-Spektren (ohne Subtraktion, zwei Farben) UNTER der Netto-Kurve.
        # Wird vor der Netto-Kurve gezeichnet, damit diese oben liegt.
        # 25.12.2026: im Modus "Evaluate only historic data" wird INPUT
        # ignoriert - dann entfaellt die Einblendung (und die Netto-Kurve).
        if self._rp:
            re_, rs_, rb_ = self._rp
            rp_stride = max(1, len(re_) // 1500)
            for series, col in ((rs_, pal["sample"]), (rb_, pal["rawbg"])):
                rpts: List[float] = []
                for i in range(0, len(re_), rp_stride):
                    e = re_[i]
                    if e < x0 or e > x1:
                        continue
                    rpts.extend((X(e), Y(series[i])))
                if len(rpts) >= 4:
                    c.create_line(*rpts, fill=col, width=1)

        # 29.12. (Nutzer-Wunsch): Compton-Flaeche (gefuellt + schraffiert)
        # UNTER den Kurven gezeichnet (wie im manuellen Overlay).
        self._compton_draw_fill()

        # 25.12.2026 (Spektrum-Modell): ALLE geladenen Spektren als Kurven in
        # ihrer eigenen Farbe zeichnen - jedes auf seiner eigenen
        # kalibrierten Achse, geglaettet wie disp_ys. Das aktive Spektrum
        # nutzt die Live-Reihen (corrected/disp), die uebrigen ihre Entries.
        # (Bug-Fix alt: kein max(0.0, ...) mehr - der wahre Wert wird
        # gezeichnet; bei aktiver Clip-Checkbox sind die Daten >= 0.)
        for _key, _ent in self._spectra.items():
            if _key == self._active_key:
                _ce, _cd = self.corrected, self.disp
            else:
                _ce = _ent["corrected"]          # type: ignore
                _cd = _ent["disp_ys"]            # type: ignore
            _col = str(_ent.get("color") or "") or pal["line"]
            n = len(_ce)
            stride = max(1, n // 1500)
            pts: List[float] = []
            for i in range(0, n, stride):
                e = _ce[i]
                if e < x0 or e > x1:
                    continue
                pts.extend((X(e), Y(_cd[i])))
            if len(pts) >= 4:
                c.create_line(*pts, fill=_col, width=1)

        # 29.12. (Nutzer-Wunsch): Compton-Linien + Labels UEBER den Kurven.
        self._compton_draw_lines()

        # 25.12.2026: kleine Legende oben rechts (je eine Zeile pro Eintrag):
        # alle geladenen Spektren (Farbe + Name, das aktive mit "*"), dazu
        # Sample/Background falls eingeblendet.
        # Bug-Fix (Nutzer): zuerst die Linie, dann SCHMALSPALTIG ABSEITIG die
        # Schrift (anchor="w") - vorher stand der Text mit anchor="e" ueber
        # der Linie und war unlesbar.
        # Achtung: lokale Variable NICHT x0 nennen - x0 ist die linke
        # Blickkante und wird weiter unten noch gebraucht!
        # 25.12.2026 (Nutzer-Wunsch): der Kalibrierungs-Name ("interactive:
        # linear (gain + offset)") bekommt eine EIGENE Zeile oben rechts; die
        # Spektrum-Legende folgt als eine Einheit darunter (je eine Zeile pro
        # Eintrag). Vorher ueberlagerte sich der Name mit der Legende.
        cal_y = mt + 10
        if self.fit:
            c.create_text(W - mr - 8, cal_y, text=str(self.fit.get("model")),
                          anchor="e", fill=pal["fg"], font=("Helvetica", 8))
            cal_y += 13
        if self._rp or len(self._spectra) > 1:
            leg_entries: List[Tuple[str, str]] = []
            for _key, _ent in self._spectra.items():
                _col = str(_ent.get("color") or "") or pal["line"]
                _t = str(_ent.get("label"))
                if _key == self._active_key:
                    _t += " *"
                if len(_t) > 26:
                    _t = _t[:25] + "…"
                leg_entries.append((_col, _t))
            if self._rp:
                leg_entries.append((pal["sample"], "Sample"))
                leg_entries.append((pal["rawbg"], "Background"))
            leg_x = W - mr - 12          # rechtes Ende des Legende-Blocks
            lx0 = leg_x - 150            # Linie + Luecke + Text
            ly = cal_y                   # unter der Kalibrierungs-Zeile
            for col, txt in leg_entries:
                c.create_line(lx0, ly, lx0 + 16, ly, fill=col, width=2)
                c.create_text(lx0 + 22, ly, text=txt, fill=col, anchor="w",
                              font=("Helvetica", 8))
                ly += 13

        # chain matches of the hovered signal (temporary marks)
        for px_e, nid in self.temp_chain:
            if not (x0 <= px_e <= x1):
                continue
            px = X(px_e)
            c.create_line(px, mt + 6, px, H - mb - 6, fill=pal["chain"])
            c.create_text(px, mt - 8, text=nid, fill=pal["chain"],
                          font=("Helvetica", 8))

        # the user's marks - the dot sits ON the spectrum line at the marked
        # position (interpolated), never clamped to the box edge. Every dot /
        # ring / label item is registered in _mark_items so a click on the
        # DRAWN mark edits it, whatever the geometry says
        self._mark_items = {}
        for m in self.marks:
            cx = float(m["centroid"])
            if not (x0 <= cx <= x1):
                continue
            y_at = self._value_at(cx)
            # the bounds live in the view space (symlog when log_y is on,
            # stretched when the slider is on), so the mark value has to go
            # through the same transform first - otherwise marks get culled
            # that are inside the (transformed) view
            y_at_view = self._yview(y_at)
            if not (y0 <= y_at_view <= y1):
                continue          # outside the current view: not drawn
            px = X(cx)
            py = Y(y_at)          # Y() applies the transform itself
            it_dot = c.create_oval(px - 4, py - 4, px + 4, py + 4,
                                   outline=pal["na"], fill=pal["na"])
            self._mark_items[it_dot] = m
            if m.get("calibrate"):
                it_ring = c.create_oval(px - 8, py - 8, px + 8, py + 8,
                                        outline=pal["cal"], width=2)
                self._mark_items[it_ring] = m
            # Nutzer-Regel 12.12.2026: orangener Ring um den orangenen Punkt =
            # Markierung ist ausgewaehlt (Auswahlfenster offen oder Auswahl-Box)
            if (m is self._panel_mark
                    or any(s is m for s in self._selected_marks)):
                c.create_oval(px - 11, py - 11, px + 11, py + 11,
                              outline=pal["na"], width=2)
            lbl = (self.engine.nuclide_label(str(m["nuclide"]))
                   if m.get("nuclide") else str(m["na"]))
            it_txt = c.create_text(px, max(mt + 8, py - 16), text=f"{lbl}",
                                   fill=pal["na"], font=("Helvetica", 9, "bold"))
            self._mark_items[it_txt] = m

        if self._box is not None:
            # Nutzer-Regel 12.12.2026: das Auf-Zieh-Rechteck der Mehrfachauswahl
            bx0, by0, bx1, by1 = self._box
            c.create_rectangle(min(bx0, bx1), min(by0, by1),
                               max(bx0, bx1), max(by0, by1),
                               outline=pal["na"], width=1, dash=(4, 3))

        # legend
        c.create_text(ml + 8, mt + 10, text="NA mark", anchor="w",
                      fill=pal["na"], font=("Helvetica", 8))
        c.create_text(ml + 70, mt + 10, text="green ring = calibration anchor",
                      anchor="w", fill=pal["cal"], font=("Helvetica", 8))
        c.create_text(ml + 240, mt + 10, text="blue tick = chain match (hover)",
                      anchor="w", fill=pal["chain"], font=("Helvetica", 8))
        # 25.12.2026: der Kalibrierungs-Name wird jetzt oben rechts in der
        # Legende-Einheit gezeichnet (eigene Zeile) - nicht mehr hier.
        self._draw_cross()
        # flush the canvas right away - on some Windows/Tk setups the new
        # items would otherwise only appear on the next event (mouse motion)
        try:
            c.update_idletasks()
        except tk.TclError:
            pass

    def _draw_cross(self) -> None:
        c = self.canvas
        for it in self._cross:
            c.delete(it)
        self._cross = []
        pal = self._colors()
        W = max(320, int(self.canvas.winfo_width()))
        H = max(240, int(self.canvas.winfo_height()))
        if self._hover_px is None:
            return
        px = self._hover_px
        self._cross.append(c.create_line(px, 26, px, H - 44, fill=pal["dim"]))
        self._cross.append(c.create_text(px, 18, text=f"{self._hover_e:.1f} keV",
                                         fill=pal["fg"], font=("Helvetica", 8)))

    _hover_px: Optional[float] = None
    _hover_e: Optional[float] = None

    # --- mouse: hover ------------------------------------------------------

    def _on_motion(self, ev) -> None:
        self._hover_px = float(ev.x)
        e = self._px_to_x(ev.x)
        self._hover_e = e
        self._draw_cross()
        if self._over_mark(ev.x, ev.y):
            # the hover box hangs above the cursor - exactly where a mark's
            # label sits; it would swallow the click, so step aside while
            # the pointer is on a mark
            self._hide_infobox()
        else:
            self._update_infobox(e, ev.x_root, ev.y_root)
        self._update_temp_chain(e)

    def _over_mark(self, px: float, py: float) -> bool:
        """True when the pointer sits on a mark's dot, ring or label - the
        same zone _on_click edits in."""
        if self._X is None or self._Y is None:
            return False
        for m in self.marks:
            mx = self._X(float(m["centroid"]))
            my = self._Y(self._value_at(float(m["centroid"])))
            if abs(mx - px) <= 40 and (abs(my - py) <= 10
                                       or abs(max(34.0, my - 16.0)
                                              - py) <= 10):
                return True
        return False

    def _on_leave(self, _e) -> None:
        self._hover_px = None
        self._hide_infobox()
        if self.temp_chain:
            self.temp_chain = []
            self.redraw()

    def _value_at(self, x: float) -> float:
        """Smoothed spectrum value at energy x, linearly interpolated - the
        height the NA dot is drawn at (V0.23.1: on the line, not at the local
        maximum of a wide neighbourhood)."""
        xs, ys = self.corrected, self.disp
        n = len(xs)
        if n == 0:
            return 0.0
        if x <= xs[0]:
            return float(ys[0])
        if x >= xs[-1]:
            return float(ys[-1])
        i = bisect.bisect_left(xs, x)
        if i == 0:
            return float(ys[0])
        x0, x1 = xs[i - 1], xs[i]
        if x1 == x0:
            return float(ys[i - 1])
        t = (x - x0) / (x1 - x0)
        return float(ys[i - 1]) * (1.0 - t) + float(ys[i]) * t

    def _px_to_x(self, px: float) -> float:
        W = max(320, int(self.canvas.winfo_width()))
        ml, mr = 64, 16
        x0, x1 = self.x0, self.x1
        return x0 + (px - ml) / max(1e-9, (W - ml - mr)) * (x1 - x0)

    def _update_temp_chain(self, e: float) -> None:
        """While hovering a signal of a chain, mark its fellow signals."""
        w = self.engine.interactive_window_keV(e, self.model)
        best_i = None
        best_d = w
        for i, pc in enumerate(self.peak_corr):
            d = abs(pc - e)
            if d <= best_d:
                best_d = d
                best_i = i
        new: List[Tuple[float, str]] = []
        entries = self.hints.get(best_i) if best_i is not None else None
        if entries:
            # the engine keeps the best (highest-score) series first - the
            # blue marks and the box text follow that one series only
            nid = str(self.peaks[best_i].get("na_id") or "")
            entry = entries[0]
            label, score, ids = entry[0], entry[1], entry[2]
            new = [(self.na_pos[o], o) for o in ids
                   if o != nid and o in self.na_pos]
            txt = (f"{', '.join(ids)} match to {label}: score {score:.0f}")
            # the WHOLE chain, line by line: ✓ where a peak stands, – where
            # the line has no peak in this spectrum (U238_weak shows only a
            # few, the box now names them all)
            # the line list stays structured - the hover box renders it as
            # wrapped lines with BOLD check marks
            self._temp_chain_head = txt
            self._temp_chain_st = entry[4] if len(entry) > 4 else []
        else:
            self._temp_chain_head = ""
            self._temp_chain_st = []
        if new != self.temp_chain:
            self.temp_chain = new
            self.redraw()
            self._draw_cross()

    # --- mouse: click / pan / zoom -----------------------------------------

    def _mark_hit_xy(self, x: float, y: float) -> Optional[Dict[str, object]]:
        """Hit-Test gegen gezeichnete Marken: Punkt/Ring und Labelzone."""
        m0 = self._mark_at(x, y)
        if m0 is not None:
            return m0
        for m in self.marks:
            cx = float(m["centroid"])
            px = self._X(cx)
            if abs(px - x) <= 10 and abs(self._Y(self._value_at(cx)) - y) <= 10:
                return m
            if self._Y is not None:
                py = self._Y(self._value_at(cx))
                lbl_y = max(34.0, py - 16.0)   # label row above the dot
                if abs(px - x) <= 40 and abs(lbl_y - y) <= 10:
                    return m
        return None

    def _on_double(self, ev) -> None:
        """Nutzer-Regel 12.12.2026 (Gesten-Umbau): der DOPPELKLICK setzt eine
        neue Markierung (auf freier Flaeche) oder oeffnet das Auswahlfenster
        einer vorhandenen (bearbeiten). Der einfache Press-and-Hold zieht
        stattdessen das Auswahl-Rechteck (-> _on_click/_mark_drag_*)."""
        if self._X is None:
            return
        m0 = self._mark_hit_xy(ev.x, ev.y)
        self._drag_mark = None
        self._pending = None
        if m0 is not None:
            self._selected_marks = [m0]
            self._open_selectbox(m0, ev.x_root, ev.y_root)
            return
        e = self._px_to_x(ev.x)
        x_raw = self.engine.interactive_invert_fit(
            self.fit, e, self.energies[0], self.energies[-1])
        m = {"na": self._next_na(), "x_raw": x_raw, "nuclide": None,
             "line": None, "calibrate": False, "centroid": e,
             "fwhm": 0.0, "roi": 0.0}
        self.marks.append(m)
        self._recalc()
        self._selected_marks = [m]
        self._open_selectbox(m, ev.x_root, ev.y_root)

    def _on_click(self, ev) -> None:
        if self._X is None:
            return
        # 29.12. (Nutzer-Wunsch): Compton-Werkzeug scharf -> dieser Klick
        # setzt eine der beiden gestrichelten Linien; die normale
        # Mark-/Auswahl-Logik bleibt in diesem Modus unberuehrt.
        if self._compton_tool:
            self._compton_place(ev.x)
            return
        # Press-Handler: auf Marke = Drag-Griff (Verschieben), auf freier
        # Flaeche = Armierung fuer das Auswahl-Rechteck (Drag > 5 px).
        m0 = self._mark_hit_xy(ev.x, ev.y)
        if m0 is not None:
            # Nutzer-Regel 12.12.2026: Linkstaste auf Markierung = Drag-Griff;
            # ohne Bewegung oeffnet der Release das Auswahlfenster wie bisher,
            # mit Bewegung (>4 px) wandert die Markierung mit dem Cursor.
            self._drag_mark = m0
            self._drag_start = (float(ev.x), float(ev.y))
            self._drag_moved = False
            self._pending = None   # kein Altzustand als Box-Ausloeser
            _ibox_trace(f"press: drag-mark {m0.get('na')} @ {ev.x:.0f},{ev.y:.0f}")
            return
        # Freie Flaeche: der Press armiert nur - Release ohne Bewegung setzt
        # die Markierung wie bisher, Bewegung ueber 5 px oeffnet das
        # Auswahl-Rechteck (Nutzer-Regel 12.12.2026: unter Windows wie macOS
        # identisch, ohne Doppelklick und ohne rechte Maustaste - die bleibt
        # dem Pan gehoeren).
        self._hide_infobox()   # sonst verschattet die Hover-Box die Leinwand
        self._pending = (float(ev.x), float(ev.y), self._px_to_x(ev.x))
        _ibox_trace(f"press: pending arm @ {ev.x:.0f},{ev.y:.0f}")

    # --- Nutzer-Regel 12.12.2026: Markierung händisch verschieben ----------
    def _mark_drag_move(self, ev) -> None:
        if self._X is None:
            return
        if self._pending is not None and self._box is None:
            sx, sy, _e = self._pending
            if max(abs(ev.x - sx), abs(ev.y - sy)) > 5.0:
                self._box = (sx, sy, float(ev.x), float(ev.y))
                self._box_origin = (sx, sy)
                self._pending = None
                _ibox_trace(f"motion: BOX START {self._box}")
        if self._box is not None:
            # Die Box waechst mit dem Cursor mit (Ecke bleibt am Press-Punkt)
            ox, oy = self._box_origin or (self._box[0], self._box[1])
            self._box = (ox, oy, float(ev.x), float(ev.y))
            self.redraw()
            return
        if self._drag_mark is None:
            return
        sx, sy = self._drag_start
        if (not self._drag_moved
                and max(abs(ev.x - sx), abs(ev.y - sy)) > 4.0):
            self._drag_moved = True
        if not self._drag_moved:
            return
        e = self._px_to_x(ev.x)
        self._drag_mark["x_raw"] = self.engine.interactive_invert_fit(
            self.fit, e, self.energies[0], self.energies[-1])
        # Nutzer-Regel 12.12.2026: die Zeichnung folgt dem Cursor - centroid
        # (die Zeichen-Energie) wird beim Drag live mitgesetzt, sonst wandert
        # die Markierung erst beim Loslassen sichtbar.
        self._drag_mark["centroid"] = e
        self.redraw()

    def _mark_drag_release(self, ev) -> None:
        if self._drag_mark is not None:
            m = self._drag_mark
            self._drag_mark = None
            if self._drag_moved:
                self._recalc()   # Centroid/FWHM/ROI an neuer Stelle nachziehen
            # Ruhe-Release auf Marke: nichts - das Bearbeiten kommt per
            # Doppelklick (Nutzer-Regel 12.12.2026).
            return
        if self._box is not None:
            # Nutzer-Regel 12.12.2026: Auswahl-Box = Mehrfachauswahl aller
            # Markierungen, deren Punkt im Rechteck sitzt.
            bx0, by0, bx1, by1 = self._box
            self._box = None
            self._box_origin = None
            lo_x, hi_x = min(bx0, bx1), max(bx0, bx1)
            lo_y, hi_y = min(by0, by1), max(by0, by1)
            sel = []
            for m in self.marks:
                cx = float(m["centroid"])
                if not (self.x0 <= cx <= self.x1):
                    continue
                if (lo_x <= self._X(cx) <= hi_x
                        and lo_y <= self._Y(self._value_at(cx)) <= hi_y):
                    sel.append(m)
            self._selected_marks = sel
            _ibox_trace(f"release: box -> {len(sel)} selected")
            try:
                self.gui.status_var.set(f"{len(sel)} marks selected")
            except tk.TclError:
                pass
            if sel:
                # Nutzer-Regel 12.12.2026: Mehrfachauswahl oeffnet das
                # Info-Fenster (Liste + Done/Delete); ein offenes
                # Auswahlfenster schliesst dabei.
                if self.box is not None:
                    try:
                        self.box.destroy()
                    except tk.TclError:
                        pass
                    self.box = None
                    self._panel_mark = None
                    self._hint = None
                self._open_multiinfo(sel, (lo_x, lo_y, hi_x, hi_y))
            self.redraw()
            return
        if self._pending is not None:
            # Einzelklick ohne Bewegung setzt keine Markierung mehr - das
            # uebernimmt der Doppelklick (Nutzer-Regel 12.12.2026).
            self._pending = None
            _ibox_trace("release: pending cancel (kein Drag)")

    def _nudge_mark(self, d_px: float) -> None:
        m = self._panel_mark
        if m is None or self._X is None:
            return "break"
        e = self._px_to_x(self._X(float(m["centroid"])) + d_px)
        m["x_raw"] = self.engine.interactive_invert_fit(
            self.fit, e, self.energies[0], self.energies[-1])
        self._recalc()
        return "break"

    def _pan_press(self, ev) -> None:
        self._pan = (ev.x, ev.y, self.x0, self.x1, *self._y_bounds())

    def _pan_move(self, ev) -> None:
        if self._pan is None or self._X is None:
            return
        px, py, x0, x1, y0, y1 = self._pan
        W = max(320, int(self.canvas.winfo_width()))
        ml, mr = 64, 16
        H = max(240, int(self.canvas.winfo_height()))
        mt, mb = 26, 44
        dx = (ev.x - px) / max(1e-9, (W - ml - mr)) * (x1 - x0)
        span = x1 - x0
        nx0 = x0 - dx
        nx1 = nx0 + span
        # stay near the spectrum: +/- 25 % of the full span
        full = max(1e-9, (self.energies[-1] - self.energies[0]))
        pad = 0.25 * full
        lo, hi = self.energies[0] - pad, self.energies[-1] + pad
        if nx0 < lo:
            nx0, nx1 = lo, lo + span
        if nx1 > hi:
            nx0, nx1 = hi - span, hi
        self.x0, self.x1 = nx0, nx1
        dy = (ev.y - py) / max(1e-9, (H - mt - mb)) * (y1 - y0)
        self.y0, self.y1 = y0 + dy, y1 + dy
        self.manual_y = True
        # Nutzer-Regel 12.12.2026: beim Pan bleibt der Inhalt im Fenster -
        # ragt ein starkes Signal ueber die Y-Grenze, wird die Grenze soweit
        # erweitert, dass es sichtbar bleibt ("Peaks zurueckholen"). X-Pan
        # bleibt frei; die Y-Erweiterung greift nur, wenn sonst etwas
        # abgeschnitten waere.
        # Bug-Fix 28.12.2026 (Nutzer): die Pruefung sieht jetzt ALLE
        # gezeichneten Reihen (aktives Spektrum + Sample-/Background-
        # Einblendung + geladene Zusatz-/Historische-Spektren) - vorher
        # zaehlte nur das aktive Spektrum; ein geladener Hintergrund oder
        # ein anderes Spektrum konnte beim Pan ueber die Box hinausragen.
        top, bot = self._visible_extents(self.x0, self.x1)
        if self.log_y:
            t = max(1.0, self._ysym(top))
            self.y1 = max(self.y1, t + max(0.35, 0.12 * t))
        else:
            self.y1 = max(self.y1, top * 1.08)
            if bot < 0.0:
                self.y0 = min(self.y0, bot * 1.08)
        self.redraw()

    def _pan_release(self, _e) -> None:
        self._pan = None

    def _on_wheel(self, ev, up: Optional[bool] = None) -> None:
        if self._X is None:
            return
        if up is None:
            up = ev.delta > 0
        factor = 0.85 if up else 1.18
        e = self._px_to_x(ev.x)
        x0, x1 = self.x0, self.x1
        span = (x1 - x0) * factor
        span = max(5.0, min(span, (self.energies[-1] - self.energies[0]) * 1.5))
        frac = (e - x0) / max(1e-9, (x1 - x0))
        nx0 = e - frac * span
        full = max(1e-9, (self.energies[-1] - self.energies[0]))
        pad = 0.25 * full
        lo, hi = self.energies[0] - pad, self.energies[-1] + pad
        if nx0 < lo:
            nx0 = lo
        if nx0 + span > hi:
            nx0 = hi - span
        self.x0, self.x1 = nx0, nx0 + span
        # Nutzer-Regel 12.12.2026: der Rad-Zoom wirkt frei auf der X-Achse;
        # die Y-Achse wird beim Zoomen auf den Inhalt des aktuellen
        # Ausschnitts zurueckgesetzt (Auto-Fit ueber _y_bounds), damit keine
        # Signale abgeschnitten oder aus dem Bild ragen. Die manuelle Y-Lage
        # (Y-Pan per Mittel-/Rechtstaste) bleibt dazwischen erhalten, bis
        # wieder gzoomt wird.
        self.manual_y = False
        self.redraw()

    # --- info box (follows the cursor) -------------------------------------

    def _draw_infobox(self) -> None:
        if self.ibox is not None:
            try:
                self.ibox.destroy()
            except tk.TclError:
                pass
        pal = self._colors()
        # V0.23.3: an embedded panel placed OVER the plot (place()), not an
        # OS window - on some Windows setups a Toplevel here inherited the
        # full-screen state of the plot; a panel inside the window can
        # never do that, and it is always above the spectrum
        self.ibox = tk.Frame(self.top, bg=pal["box"],
                             highlightthickness=1,
                             highlightbackground=pal["grid"])
        # one Text widget instead of fixed Labels: it wraps long lines (the
        # chain line list no longer blows the box width up) and grows with
        # the content; tags give the chain its colour and the check marks
        # their BOLD face
        # NB: the Text widget takes SCALAR padx/pady (a tuple like (2, 2)
        # raises "bad screen distance" and would kill the whole hover box).
        # height=1 at start: a Text reserves its -height lines (default 24!)
        # even with less content - that empty block was the unused vertical
        # space; _update_infobox shrinks it to the rendered lines.
        self._ib_text = tk.Text(self.ibox, bg=pal["box"], fg=pal["fg"],
                                font=("Helvetica", 9), wrap="word",
                                width=58, relief="flat", padx=4, pady=1,
                                highlightthickness=0, height=1)
        self._ib_text.pack(fill="x", padx=6, pady=1)
        self._ib_text.tag_configure("base", foreground=pal["fg"])
        self._ib_text.tag_configure("chain", foreground=pal["chain"])
        self._ib_text.tag_configure("pos", foreground=pal["fg"],
                                    font=("Helvetica", 9, "bold"))
        self._ib_text.tag_configure(
            "chk", foreground=pal["chain"], font=("Helvetica", 9, "bold"))
        self._ib_text.configure(state="disabled")
        # The hover box lies over the plot: its widgets must not swallow the
        # clicks/motions that belong to the plot underneath (e.g. editing a
        # mark under the box) - forward them to the canvas logic
        for w in [self.ibox] + list(self.ibox.winfo_children()):
            w.bind("<Button-1>", self._ibox_click, add="+")
            w.bind("<Motion>", self._ibox_motion, add="+")

    def _hide_infobox(self) -> None:
        if self.ibox is not None:
            try:
                self.ibox.place_forget()
            except tk.TclError:
                pass

    @staticmethod
    def _cand_text(cnd: Dict[str, object], indent: str = "  ",
                   show_delta: bool = True) -> str:
        """One candidate row; a chain member is named as such (V0.23:
        Pb212 in a Th232 spectrum shows its chain). The listbox drops the
        (d...) delta - the compact rows keep the panel narrow; the hover box
        still shows it."""
        parts = [f"{indent}{cnd['label']}",
                 f"{float(cnd['line']):.1f} keV",
                 f"score {float(cnd['score']):.0f}"]
        if show_delta:
            parts.append(f"(d{float(cnd['delta']):+.1f})")
        if cnd.get("chain"):
            parts.append(f"[{cnd['chain']}]")
        return "  ".join(parts)

    @classmethod
    def _cand_line(cls, cnd: Dict[str, object]) -> str:
        return cls._cand_text(cnd, "  ")

    def _mark_at(self, px: float, py: float) -> Optional[Dict[str, object]]:
        """The mark whose drawn dot/ring/label item sits at (px, py)."""
        try:
            for it in self.canvas.find_overlapping(px - 3, py - 3,
                                                   px + 3, py + 3):
                m = getattr(self, "_mark_items", {}).get(it)
                if m is not None:
                    return m
        except tk.TclError:
            pass
        return None

    def _canvas_xy(self, ev) -> Tuple[float, float]:
        """Screen (root) coordinates -> canvas coordinates."""
        return (ev.x_root - self.canvas.winfo_rootx(),
                ev.y_root - self.canvas.winfo_rooty())

    def _ibox_click(self, ev) -> str:
        # a click on the hover box must still edit the mark underneath
        x, y = self._canvas_xy(ev)
        m0 = self._mark_hit_xy(x, y)
        if m0 is not None:
            # Nutzer-Regel 12.12.2026: Klick auf die Hover-Box oeffnet das
            # Auswahlfenster der Marke unter dem Cursor direkt (der Press/
            # Release-Weg gilt nur fuer die Leinwand selbst).
            self._selected_marks = [m0]
            self._open_selectbox(m0, ev.x_root, ev.y_root)
        return "break"

    def _ibox_motion(self, ev) -> None:
        # motion over the hover box: when the pointer is on a mark, the box
        # steps aside so the click reaches the canvas
        x, y = self._canvas_xy(ev)
        if self._over_mark(x, y):
            self._hide_infobox()

    def _update_infobox(self, e: float, root_x: int, root_y: int) -> None:
        if (self._pending is not None or self._box is not None
                or self._drag_mark is not None):
            # Nutzer-Regel 12.12.2026: waehrend Press/Box/Drag darf die Hover-
            # Box die Leinwand NICHT wieder aufbauen - sie sitzt sonst direkt
            # unter dem Cursor und verschluckt die B1-Motion-Ereignisse, an
            # denen das Auswahl-Rechteck haengt ("steht auf einem Punkt").
            if self.ibox is not None:
                self._hide_infobox()
            return
        if self.ibox is None:
            return
        if self.box is not None:
            # the selection panel is open: the hover box would sit on top of
            # it near the cursor and fight for the same spot - stay hidden
            # while the panel is open
            self._hide_infobox()
            return
        try:
            pal = self._colors()
            # V0.23: while an OFFSET calibration is active the box shows the
            # old suggestions (raw axis) next to the new ones (offset applied),
            # both with their score - the user picks either. After a linear or
            # polynomial fit only the plain list of the calibrated axis.
            offset_only = bool(self.fit) and int(self.fit.get("degree", 0)) == 0
            lines: List[List[Tuple[str, str]]] = []
            if offset_only:
                raw_e = self.engine.interactive_invert_fit(
                    self.fit, e, self.energies[0], self.energies[-1])
                lines.append([(f"{e:.1f} keV", "pos"),
                              (f" (calibrated)   [raw {raw_e:.1f}]",
                               "base")])
                lines.append([("raw axis:", "base")])
                cands = self.engine.interactive_candidates_at(
                    raw_e, self.model, 3)
                lines += [[(self._cand_line(c), "base")] for c in cands] \
                    or [[("  -", "base")]]
                lines.append([("offset axis:", "base")])
                cands = self.engine.interactive_candidates_at(
                    e, self.model, 3)
                lines += [[(self._cand_line(c), "base")] for c in cands] \
                    or [[("  -", "base")]]
            else:
                lines.append([(f"{e:.1f} keV", "pos")])   # position in BOLD
                cands = self.engine.interactive_candidates_at(e, self.model, 6)
                lines += [[(self._cand_line(c), "base")] for c in cands]
                if not cands:
                    lines.append([("no line in the match window", "base")])
            head = getattr(self, "_temp_chain_head", "")
            st = getattr(self, "_temp_chain_st", [])
            if head:
                lines.append([(head, "chain")])
            if st:
                seg = [(" · lines ", "chain")]
                for i2, (le, na) in enumerate(st):
                    if i2:
                        seg.append(("  ", "chain"))
                    seg.append((f"{float(le):.0f}", "chain"))
                    # the tick where a peak stands is BOLD, the dash stays plain
                    seg.append(("✓" if na else "–",
                                "chk" if na else "chain"))
                lines.append(seg)
            t = self._ib_text
            t.configure(state="normal")
            t.delete("1.0", "end")
            for n2, line in enumerate(lines):
                for s, tag in line:
                    t.insert("end", s, tag)
                if n2 < len(lines) - 1:   # no trailing blank line
                    t.insert("end", "\n")
            t.configure(state="disabled")
            self.ibox.update_idletasks()
            w = self.ibox.winfo_reqwidth()
            h = self.ibox.winfo_reqheight()
            # place() coordinates are relative to the interactive window; the
            # cursor is the BOTTOM-LEFT corner of the panel - it hangs above
            # the cursor and never covers the mark under it; near the top of
            # the window it flips below the cursor
            ox = self.top.winfo_rootx()
            oy = self.top.winfo_rooty()
            tw = max(320, self.top.winfo_width())
            th = max(240, self.top.winfo_height())
            cx = root_x - ox
            cy = root_y - oy
            px = min(max(4, cx + 2), max(4, tw - w - 4))
            py = cy - h - 8
            if py < 4:
                py = min(cy + 20, max(4, th - h - 4))
            self.ibox.place(x=px, y=py)
            self.ibox.lift()
            self.ibox.update_idletasks()   # flush right away (see panel note)
            # second pass - the box hugs the text: now that it is laid out at
            # its real width, "displaylines" counts the visual lines AFTER
            # wrapping correctly (unlaid-out it wraps at ~0 width and would
            # report a huge count). Shrink to exactly those lines and place
            # once more at the hugged size - no empty block below the text.
            try:
                res = t.count("1.0", "end", "displaylines")
                vals = res if isinstance(res, (tuple, list)) else (res,)
                nums = [x for x in vals if isinstance(x, (int, float))]
                n = int(nums[0]) if nums else len(lines)
            except tk.TclError:
                n = len(lines)
            t.configure(height=max(1, n))
            self.ibox.update_idletasks()
            h = self.ibox.winfo_reqheight()
            py = cy - h - 8
            if py < 4:
                py = min(cy + 20, max(4, th - h - 4))
            self.ibox.place(x=px, y=py)
            self.ibox.update_idletasks()
        except tk.TclError:
            pass

    # --- selection box ------------------------------------------------------

    def _bind_panel_drag(self, box: tk.Frame) -> None:
        """Nutzer-Regel 12.12.2026: Panels (Auswahlfenster, Info-Fenster)
        lassen sich ueber das ganze Overall verschieben - interaktive Kinder
        (Liste, Knoepfe, Felder) behalten ihre eigene Funktion. Hit-Test ueber
        winfo_containing; place ist parent-relativ -> Fenster-Ursprung ab."""
        classes = ("Label", "TLabel", "Frame", "TFrame")

        def draggable(ev) -> bool:
            try:
                w = box.winfo_containing(ev.x_root, ev.y_root)
            except tk.TclError:
                return False
            if w is None:
                return False
            try:
                path, cls = str(w), w.winfo_class()
            except tk.TclError:
                return False
            if not (path == str(box) or path.startswith(str(box) + ".")):
                return False
            return cls in classes

        def start(ev) -> None:
            if draggable(ev):
                self._panel_drag = (ev.x_root - box.winfo_rootx(),
                                    ev.y_root - box.winfo_rooty())

        def move(ev) -> None:
            off = self._panel_drag
            if off is None:
                return
            ox, oy = self.top.winfo_rootx(), self.top.winfo_rooty()
            nw = self.top.winfo_width()
            nh = self.top.winfo_height()
            nx = max(0, min(ev.x_root - off[0] - ox, nw - 24))
            ny = max(0, min(ev.y_root - off[1] - oy, nh - 20))
            try:
                box.place(x=nx, y=ny)
            except tk.TclError:
                self._panel_drag = None

        def end(_e) -> None:
            self._panel_drag = None

        def top_move(ev) -> None:
            # Catch-all: laeuft das Drag-Motion-Ereignis auch ueber schattende
            # Kind-Widgets (Hover-Box, Panel-Raender), erreicht die Box-Logik
            # die Leinwand-Bindung sonst nicht.
            if self._panel_drag is not None:
                move(ev)
            else:
                self._mark_drag_move(ev)

        self.top.bind("<ButtonPress-1>", start)
        self.top.bind("<B1-Motion>", top_move)
        self.top.bind("<ButtonRelease-1>", end)

    def _open_multiinfo(self, sel: List[Dict[str, object]],
                        rect: Tuple[float, float, float, float]) -> None:
        """Nutzer-Regel 12.12.2026: Info-Fenster der Mehrfachauswahl - Liste
        der gewaehlten Markierungen (Nuklid, Delta zu den Literaturwerten,
        Position) mit 'Done' (schliessen) und 'Delete' (alle auf einmal
        loeschen). Platz an der Box-Mitte, verschiebbar wie die anderen Panels."""
        if self.multi_win is not None:
            try:
                self.multi_win.destroy()
            except tk.TclError:
                pass
            self.multi_win = None
        pal = self._panel_pal()
        win = tk.Frame(self.top, bg=pal["box"], highlightthickness=1,
                       highlightbackground=pal["grid"])
        self.multi_win = win
        self._multi_marks = list(sel)
        head = tk.Label(win, bg=pal["box"], fg=pal["fg"],
                        font=("Helvetica", 10, "bold"))
        head.pack(anchor="w", padx=8, pady=(6, 2))
        head.configure(text=f"{len(sel)} mark(s) selected")
        for m in sel:
            cx = float(m["centroid"])
            if m.get("nuclide") and m.get("line") is not None:
                delta = float(m["line"]) - cx
                txt = (f"{self.engine.nuclide_label(str(m['nuclide']))}  "
                       f"{float(m['line']):.1f} keV  @ {cx:.1f} keV  "
                       f"(delta {delta:+.2f})")
                col = pal["na"]
            elif m.get("nuclide"):
                txt = (f"{self.engine.nuclide_label(str(m['nuclide']))}"
                       f"  @ {cx:.1f} keV")
                col = pal["na"]
            else:
                txt = f"{m['na']} (unassigned)  @ {cx:.1f} keV"
                col = pal["dim"]
            tk.Label(win, text=txt, bg=pal["box"], fg=col, anchor="w",
                     font=("Helvetica", 9)).pack(fill="x", padx=8, pady=1)
        row = tk.Frame(win, bg=pal["box"])
        row.pack(fill="x", padx=8, pady=(4, 6))

        def done() -> None:
            win.destroy()
            self.multi_win = None
            self._panel_drag = None
            self._multi_marks = []
            self._selected_marks = []
            self.redraw()

        def delete() -> None:
            before = len(self.marks)
            self.marks = [x for x in self.marks
                          if not any(s is x for s in self._multi_marks)]
            n = before - len(self.marks)
            self._multi_marks = []
            self._selected_marks = []
            if any(x.get("calibrate") and x.get("line") is not None
                   for x in self.marks):
                self._refit_from_anchors()
            else:
                self.fit = None
                self._recalc()
            win.destroy()
            self.multi_win = None
            self._panel_drag = None
            self.redraw()
            try:
                self.gui.status_var.set(f"{n} mark(s) deleted")
            except tk.TclError:
                pass

        def copy_clip() -> None:
            # Nutzer-Wunsch 13.12.: "Copy"-Button im Info-Fenster - die
            # gewaehlten Signale als Text in die Zwischenablage (gleiche
            # Zeilen wie das Fenster), damit die Liste direkt geteilt werden
            # kann (Ground Truth fuer die Testsuite).
            lines = []
            for m in self._multi_marks:
                cx = float(m["centroid"])
                if m.get("nuclide") and m.get("line") is not None:
                    delta = float(m["line"]) - cx
                    lines.append(f"{self.engine.nuclide_label(str(m['nuclide']))}  "
                                 f"{float(m['line']):.1f} keV  @ {cx:.1f} keV  "
                                 f"(delta {delta:+.2f})")
                elif m.get("nuclide"):
                    lines.append(f"{self.engine.nuclide_label(str(m['nuclide']))}"
                                 f"  @ {cx:.1f} keV")
                else:
                    lines.append(f"{m['na']} (unassigned)  @ {cx:.1f} keV")
            text = "\n".join(lines)
            try:
                self.gui.root.clipboard_clear()
                self.gui.root.clipboard_append(text)
                self.gui.root.update()   # Inhalt halten, auch wenn das Fenster zu geht
                try:
                    self.gui.status_var.set("Signals copied to the clipboard")
                except tk.TclError:
                    pass
            except tk.TclError:
                pass

        GNButton(row, text="Copy", command=copy_clip).pack(side="left", padx=(0, 6))
        GNButton(row, text="Done", command=done).pack(side="left", padx=(0, 6))
        GNButton(row, text="Delete", command=delete).pack(side="left")
        ox, oy = self.top.winfo_rootx(), self.top.winfo_rooty()
        px = int((rect[0] + rect[2]) / 2 - ox)
        py = int((rect[1] + rect[3]) / 2 - oy)
        px = max(4, min(px, max(4, self.top.winfo_width() - 340)))
        py = max(4, min(py, max(4, self.top.winfo_height() - 60)))
        win.place(x=px, y=py)
        self._bind_panel_drag(win)

    def _open_selectbox(self, m: Dict[str, object], root_x: int, root_y: int) -> None:
        if self.box is not None:
            try:
                self.box.destroy()
            except tk.TclError:
                pass
        self._hint = None   # neues Panel = alte Hinweise verschwinden
        if self.multi_win is not None:
            # Nutzer-Regel 12.12.2026: ein Fenster rueckt dem anderen nicht ins
            # Weg - das Info-Fenster schliesst beim Oeffnen des Panels mit.
            try:
                self.multi_win.destroy()
            except tk.TclError:
                pass
            self.multi_win = None
            self._multi_marks = []
            self._selected_marks = []
        # 22.12. (Nutzer-Wunsch): Panel-Chrome folgt der GUI-Palette - im
        # hellen Modus dunkelgrau wie der Dark-Mode, Canvas/Plot bleibt
        # hell (siehe _panel_pal). Die Controls bleiben ttk: clam zeichnet
        # sie in den GUI-Farben (graue Buttons, weisse Schrift) - kein
        # nativer Look, unabhaengig von den OS-Einstellungen.
        pal = self._panel_pal()

        # V0.23.3: an embedded panel placed OVER the plot (place()), not an
        # OS window - on some Windows setups a Toplevel here inherited the
        # full-screen state of the plot; a panel inside the window can never
        # do that, and it is always above the spectrum ("window in window")
        box = tk.Frame(self.top, bg=pal["box"],
                       highlightthickness=1,
                       highlightbackground=pal["grid"])
        self.box = box
        self._panel_mark = m   # Nutzer: Pfeiltasten justieren diese Markierung

        def close_panel() -> None:
            try:
                box.destroy()
            except tk.TclError:
                pass
            self.box = None
            self._hint = None   # Fenster zu -> Hinweise verschwinden
            self._panel_mark = None
            self._panel_drag = None   # kein Alt-Offset im Catch-all
            self.redraw()   # the spectrum shows the final state right away
        head = tk.Label(box, bg=pal["box"], fg=pal["fg"],
                        font=("Helvetica", 10, "bold"))
        head.pack(anchor="w", padx=8, pady=(6, 2))
        fit_lbl = tk.Label(box, bg=pal["box"], fg=pal["fg"], font=("Helvetica", 8))
        fit_lbl.pack(anchor="w", padx=8, pady=(0, 2))

        # Nutzer-Regel 12.12.2026: das Auswahlfenster laesst sich an der
        # Kopfzeile (und der Fit-Zeile) mit der Maus verschieben, damit es dem
        # Blick nicht im Weg steht; Griff-Erkennung ueber Fleur-Cursor.
        for _w in (head, fit_lbl):
            _w.configure(cursor="fleur")   # Griff-Hinweis
        self._bind_panel_drag(box)

        def refresh_head() -> None:
            sel = (f" = {self.engine.nuclide_label(str(m['nuclide']))} "
                   f"({float(m['line']):.1f} keV)" if m.get("line") is not None
                   and m.get("nuclide") else " (no selection)")
            head.configure(text=f"{m['na']} @ {float(m['centroid']):.1f} keV{sel}")
            fit_lbl.configure(text=str(self.fit.get("model")) if self.fit
                              else "axis: raw (no calibration)")

        cand_frame = ttk.Frame(box)
        cand_frame.pack(fill="x", padx=8, pady=2)

        def clear_frame() -> None:
            for w in cand_frame.winfo_children():
                w.destroy()

        # V0.23: the data/display mode of this mark in the report PDF -
        # simple dashed annotation, or the ROI + FWHM representation of the
        # manual overlay mode (red area + triangles). Enabled once a single
        # nuclide was picked.
        mode_row = ttk.Frame(box)
        mode_row.pack(fill="x", padx=8, pady=(2, 0))
        tk.Label(mode_row, text="PDF display:", bg=pal["box"], fg=pal["fg"],
                 font=("Helvetica", 9)).pack(side="left")
        mode_var = tk.StringVar(value="roi" if m.get("roi_mode") else "simple")

        def set_mode() -> None:
            m["roi_mode"] = (mode_var.get() == "roi")

        mode_rb1 = ttk.Radiobutton(mode_row, text="simple annotation",
                                   value="simple", variable=mode_var,
                                   command=set_mode, state="disabled")
        mode_rb1.pack(side="left", padx=(6, 0))
        mode_rb2 = ttk.Radiobutton(mode_row, text="ROI + FWHM", value="roi",
                                   variable=mode_var, command=set_mode,
                                   state="disabled")
        mode_rb2.pack(side="left", padx=(6, 0))
        if m.get("nuclide") is not None:
            mode_rb1.configure(state="normal")
            mode_rb2.configure(state="normal")

        # Nutzer-Regel 12.12.2026: "mark all lines" - ein Klick setzt fuer das
        # gewaehlte Nuklid eine Markierung an jeder seiner Linien, fuer die im
        # Spektrum ein Signal sitzt (Peak-Liste, Toleranz halbe FWHM); Linien
        # ohne Signal bleiben unmarkiert, der Zaehler meldet das Ergebnis.
        mark_row = ttk.Frame(box)
        mark_row.pack(fill="x", padx=8, pady=(2, 0))
        mark_lbl = tk.Label(
            mark_row,
            text=("one mark per line of the selected nuclide: where a signal "
                  "sits the mark lands on the signal, otherwise at the line "
                  "position - every line gets a mark"),
            bg=pal["box"], fg=pal["fg"], font=("Helvetica", 8),
            wraplength=280, justify="left")

        def mark_all_lines() -> None:
            key = str(m.get("nuclide") or "")
            if not key:
                mark_lbl.configure(text="pick a nuclide first")
                return
            lo, hi = self.energies[0], self.energies[-1]
            lines = [float(le) for le, _amp
                     in self.engine.interactive_nuclide_lines(key)
                     if lo <= float(le) <= hi]
            n = 0
            for le in lines:
                if any(str(e2.get("nuclide") or "") == key
                       and e2.get("line") is not None
                       and abs(float(e2["line"]) - le) <= 0.01
                       for e2 in self.marks):
                    n += 1   # schon markiert
                    continue
                tol = max(2.0, 0.5 * float(self.model.fwhm(le) or 0.0))
                hit = None
                for i, pc in enumerate(self.peak_corr):
                    if abs(pc - le) <= tol:
                        hit = i
                        break
                # Nutzer-Regel 12.12.2026: JEDER Linie im Spektrum eine
                # Markierung - sitzt ein Signal in der Toleranz, landet der
                # Marker darauf, sonst auf die Literaturposition der Linie.
                target = float(self.peak_corr[hit]) if hit is not None else le
                raw = self.engine.interactive_invert_fit(self.fit, target, lo, hi)
                self.marks.append({
                    "na": self._next_na(), "x_raw": raw, "nuclide": key,
                    "line": le, "calibrate": False, "centroid": target,
                    "fwhm": 0.0, "roi": 0.0})
                n += 1
            self._recalc()
            mark_lbl.configure(text=f"{n} of {len(lines)} lines marked")

        GNButton(mark_row, text="Mark all nuclide line positions",
                   command=mark_all_lines).pack(side="left")
        mark_lbl.pack(side="left", padx=(6, 0))

        def pick(key: Optional[str], line: Optional[float],
                 chain: str = "") -> None:
            m["nuclide"] = key
            m["line"] = line
            cal_btn.configure(state="normal" if key and line is not None
                              else "disabled")
            chain_btn.configure(state="normal" if key and chain
                                else "disabled")
            chain_nc_btn.configure(state="normal" if key and chain
                                   else "disabled")
            st = "normal" if key else "disabled"
            mode_rb1.configure(state=st)
            mode_rb2.configure(state=st)
            refresh_head()
            # Nutzer-Regel 12.12.2026: mehrzeiliges Nuklid -> Geschwister-
            # Linien als zeitweisen Hinweis im Spektrum (eigene Farbe), nur
            # solange dieses Auswahlfenster offen bleibt.
            if key and len(self.engine.interactive_nuclide_lines(str(key))) > 1:
                self._hint = {"key": str(key), "line": line}
                # Nutzer-Regel 12.12.2026: bei Mehrzeilen-Nukliden die Ansicht
                # auf den Standard zuruecksetzen (Reset View), damit die eigene
                # und die Hinweis-Linien auf einen Blick sichtbar sind.
                self._reset_view()
            else:
                self._hint = None
            self.redraw()   # label/ring update in the spectrum at once

        def show_candidates() -> None:
            clear_frame()
            # V0.23: ALL nuclides whose line falls inside the match window -
            # a scrollable list, every row with its score. The window bounds
            # keep the list sensible: far-away nuclides never appear.
            cands = self.engine.interactive_candidates_at(
                float(m["centroid"]), self.model, 100)
            if not cands:
                tk.Label(cand_frame, text="no line in the match window",
                         bg=pal["box"], fg=pal["fg"],
                         font=("Helvetica", 9)).pack(anchor="w")
                return
            lb = tk.Listbox(cand_frame, height=10, exportselection=False,
                            bg=pal["box"], fg=pal["fg"],
                            selectbackground=pal["grid"],
                            font=("Helvetica", 9))
            sb = ttk.Scrollbar(cand_frame, orient="vertical", command=lb.yview)
            lb.configure(yscrollcommand=sb.set)
            lb.pack(side="left", fill="both", expand=True)
            sb.pack(side="right", fill="y")
            for cnd in cands:
                lb.insert("end", self._cand_text(cnd, " ", show_delta=False))

            def on_row(e) -> None:
                idx = lb.nearest(e.y)
                bb = lb.bbox(idx)
                if bb and bb[1] < e.y and 0 <= idx < len(cands):
                    c = cands[idx]
                    pick(str(c["nuclide"]), float(c["line"]),
                         str(c.get("chain") or ""))

            lb.bind("<ButtonRelease-1>", on_row)

        def show_override() -> None:
            name = ov_entry.get().strip()
            key = self.engine.known_nuclide_key(name) if name else None
            head_alias = ""
            if not key and name:
                # "Ba" / "Ba-X" / "Barium" style names: the X-ray lines of a
                # decay are named after the element whose shell radiates
                # (NUCLIDE_XRAY_LINE_NAMES) - resolve them to their nuclide
                low = name.lower().replace(" ", "").replace("-", "")
                for _k, _nm in self.engine.NUCLIDE_XRAY_LINE_NAMES.items():
                    el = _nm.lower().replace("-x", "")
                    if low == el or low == _nm.lower().replace("-", ""):
                        key = _k
                        head_alias = _nm
                        break
            if not key:
                clear_frame()
                tk.Label(cand_frame, text=f"'{name}' is not in the database",
                         bg=pal["box"], fg="#dc2626",
                         font=("Helvetica", 9)).pack(anchor="w")
                return
            clear_frame()
            mem = self.engine.interactive_chain_labels(key)
            head_txt = head_alias or self.engine.nuclide_label(key)
            if mem:
                head_txt += f"  [{mem} chain]"
            head_txt += " - pick a line:"
            tk.Label(cand_frame, text=head_txt,
                     bg=pal["box"], fg=pal["fg"], font=("Helvetica", 9)).pack(anchor="w")
            xr = tuple(self.engine.NUCLIDE_XRAY_COMPLEMENTS.get(key) or ())
            xnm = str(self.engine.NUCLIDE_XRAY_LINE_NAMES.get(key) or "")
            for le, amp in self.engine.interactive_nuclide_lines(key)[:8]:
                tname = xnm if (xnm and any(abs(float(le) - float(x)) <= 1.0
                                            for x in xr)) else ""
                GNButton(
                    cand_frame,
                    text=((f"{tname}  " if tname else "")
                          + f"{le:.1f} keV  (rel {amp:.2f})"),
                    command=lambda k=key, e=le, ch=mem: pick(k, e, ch)).pack(
                    fill="x", pady=1)

        ov_row = ttk.Frame(box)
        ov_row.pack(fill="x", padx=8, pady=2)
        tk.Label(ov_row, text="override:", bg=pal["box"], fg=pal["fg"],
                 font=("Helvetica", 9)).pack(side="left")
        ov_entry = ttk.Entry(ov_row, width=12)
        ov_entry.pack(side="left", padx=(4, 0))
        GNButton(ov_row, text="show lines", width=10,
                   command=show_override).pack(side="left", padx=(4, 0))

        # two rows of three buttons (the old single row of six stretched the
        # panel as wide as the spectrum): the right three sit under the left
        btn_row = ttk.Frame(box)
        btn_row.pack(fill="x", padx=8, pady=(2, 0))
        # no forced button widths: they size to their text, the panel stays
        # as narrow as the longest row needs (the fixed 22-char columns of
        # the first attempt made it as wide as before)
        cal_btn = GNButton(btn_row, text="calibrate", state="disabled")
        cal_btn.pack(side="left")
        # V0.23 chain auto-mode: only enabled once a chain member was picked
        chain_btn = GNButton(btn_row, text="chain auto + calibrate",
                               state="disabled")
        chain_btn.pack(side="left", padx=(6, 0))
        # V0.23: the same assignment as pure annotations - no calibration
        chain_nc_btn = GNButton(btn_row, text="chain auto (no calib)",
                                  state="disabled")
        chain_nc_btn.pack(side="left", padx=(6, 0))
        btn_row2 = ttk.Frame(box)
        btn_row2.pack(fill="x", padx=8, pady=(4, 6))

        def do_calibrate() -> None:
            m["calibrate"] = True
            self._refit_from_anchors()
            refresh_head()

        def do_chain_auto() -> None:
            if self._chain_auto_assign(m):
                close_panel()

        def do_chain_auto_nocal() -> None:
            if self._chain_auto_assign(m, with_calib=False):
                close_panel()

        cal_btn.configure(command=do_calibrate)
        chain_btn.configure(command=do_chain_auto)
        chain_nc_btn.configure(command=do_chain_auto_nocal)
        GNButton(btn_row2, text="keep NA / no selection",
                   command=close_panel).pack(side="left")
        # the candidate list is ALWAYS shown - also when editing an existing
        # mark, so a new nuclide can be re-assigned right away (the old code
        # restored the selection WITHOUT the list: the mask had nothing to
        # pick from - that was the "re-edit does not work" bug)
        show_candidates()
        if m.get("nuclide") is not None or m.get("line") is not None:
            pick(m.get("nuclide"), m.get("line"),
                 self.engine.interactive_chain_labels(str(m.get("nuclide"))))

        def do_delete() -> None:
            try:
                self.marks.remove(m)
            except ValueError:
                pass
            self._refit_from_anchors()
            close_panel()

        GNButton(btn_row2, text="delete mark",
                   command=do_delete).pack(side="left", padx=(6, 0))
        GNButton(btn_row2, text="Done",
                   command=close_panel).pack(side="left", padx=(6, 0))
        refresh_head()
        box.update_idletasks()
        w = box.winfo_reqwidth()
        h = box.winfo_reqheight()
        # place() coordinates are relative to the interactive window; the
        # cursor is the BOTTOM-LEFT corner of the panel, so it opens ABOVE
        # the click and never covers the mark being edited; near the window
        # top it flips below
        ox = self.top.winfo_rootx()
        oy = self.top.winfo_rooty()
        tw = max(320, self.top.winfo_width())
        th = max(240, self.top.winfo_height())
        cx = root_x - ox
        cy = root_y - oy
        px = min(max(4, cx + 2), max(4, tw - w - 4))
        py = cy - h - 8
        if py < 4:
            py = min(cy + 20, max(4, th - h - 4))
        box.place(x=px, y=py)
        box.lift()
        # flush the geometry of the placed children at once - without this
        # pass the panel can show up empty until the next event (mouse
        # motion) on some Windows/Tk setups
        box.update_idletasks()

    # --- end of session ------------------------------------------------------

    # --- PDF-Einstellungen (22.12. Nutzer-Wunsch) ----------------------------

    def _pdf_scheme_choices(self) -> List[Tuple[str, str, str]]:
        """(Label, Typ, Key) fuer das Schemata-Dropdown: Ketten (mit der
        Varianten-Wahl aus Sektion 2, falls vorhanden) + Einzelnuklide mit
        Zerfallsschema-Seite. Ketten zuerst."""
        items: List[Tuple[str, str, str]] = []
        try:
            choices = getattr(self.gui, "_chain_choices", None)
            if callable(choices):
                for key, display, _variants in choices():
                    items.append((f"Chain: {display}", "chain", str(key)))
        except Exception:
            pass
        mod = getattr(self.engine, "NUCLIDE_SCHEMES_MODULE", None)
        if mod is not None:
            try:
                for key in sorted(getattr(mod, "NUCLIDE_SCHEMES", {}) or {}):
                    try:
                        label = self.engine.nuclide_label(str(key))
                    except Exception:
                        label = str(key)
                    items.append((f"Nuclide: {label}", "nuclide", str(key)))
            except Exception:
                pass
        return items

    def _chain_variant_for(self, key: str) -> str:
        """Variante einer Kette: die Wahl aus Sektion 2, wenn gueltig,
        sonst die erste Variante der Kette."""
        variants = [str(v) for v in (self.engine.chain_variants(key) or ["default"])]
        pref = str((getattr(self.gui, "chain_variant_choice", {}) or {}).get(key) or "")
        return pref if pref in variants else variants[0]

    # --- Decay-Scheme-Schnellansicht (V0.26, Nutzer-Wunsch) -----------------

    def _scheme_entries(self) -> List[Tuple[str, str, str]]:
        """(Label, Art, Key) fuer das Scheme-Dropdown: zuerst die
        Zerfallsketten, dann die Einzelnuclide mit gespeichertem Schema."""
        eng = self.gui.engine
        entries: List[Tuple[str, str, str]] = []
        chain_mod = getattr(eng, "CHAIN_SCHEMES_MODULE", None)
        chains = (getattr(chain_mod, "CHAIN_SCHEMES", None) or {}) \
            if chain_mod is not None else {}
        for key in chains:
            entries.append((f"{self.gui._symbol(key)} series", "chain",
                            str(key)))
        nuc_mod = getattr(eng, "NUCLIDE_SCHEMES_MODULE", None)
        if nuc_mod is not None and hasattr(nuc_mod, "has_nuclide_scheme"):
            label_fn = getattr(eng, "nuclide_label", None)
            for key in sorted(eng.NUCLIDES.keys(), key=str.lower):
                try:
                    if not nuc_mod.has_nuclide_scheme(str(key)):
                        continue
                except Exception:
                    continue
                if callable(label_fn):
                    try:
                        label = str(label_fn(key))
                    except Exception:
                        label = self.gui._symbol(key)
                else:
                    label = self.gui._symbol(key)
                entries.append((label, "nuclide", str(key)))
        return entries

    def _open_scheme_dropdown(self) -> None:
        """'Decay schemes'-Button: Dropdown-Liste mit den Zerfallsketten und
        den Einzel nucliden, fuer die ein Schema gespeichert ist.
        Doppelklick (oder Enter) zeigt die Auswahl in einem eigenen
        Viewer-Fenster mit Close-Button - rein zum Ansehen, ohne Einfluss
        auf den PDF-Report. (Nutzer-Wunsch 23.12.)"""
        if self._scheme_drop is not None:
            try:
                self._scheme_drop.destroy()
            except tk.TclError:
                pass
            self._scheme_drop = None
            return
        entries = self._scheme_entries()
        if not entries:
            messagebox.showinfo(
                "Decay schemes",
                "No decay schemes are stored (nuclide_schemes.py /"
                " chain_schemes.py missing?).", parent=self.top)
            return
        pal = self._panel_pal()
        box = tk.Frame(self.top, bg=pal["box"], highlightthickness=1,
                       highlightbackground=pal["grid"])
        self._scheme_drop = box
        tk.Label(box, text="Decay schemes - double-click to show",
                 bg=pal["box"], fg=pal["fg"],
                 font=("Helvetica", 10, "bold")).pack(anchor="w", padx=8,
                                                      pady=(6, 2))
        body = tk.Frame(box, bg=pal["box"])
        body.pack(fill="both", expand=True, padx=8, pady=(2, 4))
        lst = tk.Listbox(body, height=14, width=24, exportselection=False,
                         bg=pal["box"], fg=pal["fg"], font=("Helvetica", 10),
                         selectbackground=pal["grid"],
                         highlightthickness=0)
        sb = tk.Scrollbar(body, orient="vertical", command=lst.yview)
        lst.configure(yscrollcommand=sb.set)
        lst.pack(side="left", fill="both", expand=True)
        sb.pack(side="right", fill="y")
        for label, _kind, _key in entries:
            lst.insert("end", label)

        def _open_sel(_e=None) -> None:
            sel = lst.curselection()
            if not sel:
                return
            label, kind, key = entries[sel[0]]
            self._show_scheme_window(kind, key, label)

        lst.bind("<Double-Button-1>", _open_sel)
        lst.bind("<Return>", _open_sel)

        def _close() -> None:
            try:
                box.destroy()
            except tk.TclError:
                pass
            self._scheme_drop = None

        GNButton(box, text="Close", width=8, command=_close).pack(
            anchor="e", padx=8, pady=(0, 6))
        box.place(x=12, y=self._panel_y())   # unter dem Top-Leiste (wie PDF-prefs)
        box.lift()

    def _show_scheme_window(self, kind: str, key: str, label: str) -> None:
        """Zeichnet ein Decay-Schema als PNG (ueber die Scheme-Module der
        Engine - dieselben wie fuer die PDF-Seiten, hier aber nur als
        Datei) und zeigt es in einem eigenen Fenster mit Close-Button.
        Rein zum Ansehen: es entsteht KEINE PDF-Seite."""
        eng = self.gui.engine
        dark = bool(self.gui.dark_var.get()) or bool(self.gui.matrix_var.get())
        # Dropdown schliessen; Viewer-Fenster bleibt offen
        if self._scheme_drop is not None:
            try:
                self._scheme_drop.destroy()
            except tk.TclError:
                pass
            self._scheme_drop = None
        self._scheme_view_wins = [w for w in self._scheme_view_wins
                                  if w.winfo_exists()]
        try:
            os.makedirs(SCHEME_VIEW_DIR, exist_ok=True)
            png = os.path.join(SCHEME_VIEW_DIR, f"{kind}_{key}.png")
            ok = 0
            # V0.26 (Nutzer-Wuensche): (a) hoehere Aufloesung - dpi 110 ->
            # 200, 1600x900 (3200x1800 px), das Scheme-Modul skaliert Text/
            # Linien mit dem dpi mit; (b) bei Ketten: Gold-Umrandung fuer
            # die Nuklide, die in DIESEM Fenster identifiziert wurden
            # (self.marks) - wie die leuchtende Markierung im Overlay-Modus.
            highlight: Optional[Dict[str, bool]] = None
            if kind == "chain":
                hl: Dict[str, bool] = {}
                for m in (getattr(self, "marks", None) or []):
                    nu = str(m.get("nuclide") or "").strip().lower()
                    if nu:
                        hl[nu] = True
                highlight = hl or None
                mod = getattr(eng, "CHAIN_SCHEMES_MODULE", None)
                if mod is not None:
                    ok = int(mod.save_chain_scheme_page(
                        key, "", out_path=png,
                        width=1600, height=900, dpi=200, dark=dark,
                        highlight=highlight) or 0)
            else:
                mod = getattr(eng, "NUCLIDE_SCHEMES_MODULE", None)
                if mod is not None:
                    lines = {key: list(eng.NUCLIDES.get(key, []))}
                    ok = int(mod.save_nuclide_scheme_pages(
                        [key], out_path=png,
                        width=1600, height=900, dpi=200, dark=dark,
                        engine_lines=lines) or 0)
        except Exception as exc:
            messagebox.showerror("Decay scheme",
                                 f"Could not draw the scheme:\n{exc}", parent=self.top)
            return
        if not ok or not os.path.isfile(png):
            messagebox.showinfo("Decay scheme",
                                "No scheme stored for this entry.", parent=self.top)
            return
        # Viewer-Fenster (eigenes Toplevel, dunkel wie die GUI)
        top = tk.Toplevel(self.top)
        top.title(f"Decay scheme - {label} (view only)")
        pal = self.gui._palette()
        try:
            top.configure(bg=pal["panel"])
        except (tk.TclError, KeyError):
            pass
        head = ttk.Frame(top)
        head.pack(fill="x", padx=8, pady=(6, 2))
        head_txt = f"{label} - decay scheme (view only, not in the PDF)"
        if highlight:
            head_txt += "  ·  gold = identified in this spectrum"
        ttk.Label(head, text=head_txt,
                  font=("Helvetica", 10, "bold")).pack(side="left")
        GNButton(head, text="Close", width=8,
                   command=lambda t=top: t.destroy()).pack(side="right")
        try:
            img = Image.open(png)
            img.load()
            img = img.convert("RGBA")
            max_w = max(600, min(1500, top.winfo_screenwidth() - 120))
            max_h = max(400, min(900, top.winfo_screenheight() - 160))
            img.thumbnail((max_w, max_h), Image.LANCZOS)
            # gleiche leichte Schaerfung wie die PDF-Vorschau im Hauptfenster
            img = img.filter(ImageFilter.UnsharpMask(
                radius=PREVIEW_SHARPEN_RADIUS, percent=PREVIEW_SHARPEN_PERCENT,
                threshold=PREVIEW_SHARPEN_THRESHOLD))
            photo = ImageTk.PhotoImage(img)
        except Exception as exc:
            messagebox.showerror("Decay scheme",
                                 f"Could not show the image:\n{exc}", parent=self.top)
            return
        holder = tk.Label(top, image=photo, bg=pal["bg"])
        holder.image = photo          # Referenz halten, sonst GC
        holder.pack(padx=8, pady=(2, 8))
        top.protocol("WM_DELETE_WINDOW", lambda t=top: t.destroy())
        self._scheme_view_wins.append(top)
        top.lift()

    def _open_pdf_prefs(self) -> None:
        """Panel ueber dem Plot (wie das Auswahlfenster) mit den PDF-
        Einstellungen dieses Fensters: Plot-Ranges, zusaetzliche Log-
        Ansichten, zusaetzliche Zerfallsschemata. Sektion 5 speist dieses
        Fenster nicht mehr (Nutzer-Wunsch 22.12.)."""
        if self._pdf_prefs_win is not None:
            try:
                self._pdf_prefs_win.destroy()
            except tk.TclError:
                pass
            self._pdf_prefs_win = None
        pal = self._panel_pal()
        win = tk.Frame(self.top, bg=pal["box"], highlightthickness=1,
                       highlightbackground=pal["grid"])
        self._pdf_prefs_win = win
        self._bind_panel_drag(win)

        head = tk.Label(win, text="PDF-preferences (report of this window)",
                        bg=pal["box"], fg=pal["fg"],
                        font=("Helvetica", 10, "bold"))
        head.pack(anchor="w", padx=8, pady=(6, 2))

        # --- Plot-Ranges (Zoom-Seiten im PDF) ---
        tk.Label(win, text="Plot ranges (zoom pages in the PDF):",
                 bg=pal["box"], fg=pal["fg"], font=("Helvetica", 9)).pack(
            anchor="w", padx=8, pady=(4, 0))
        rlb = tk.Listbox(win, height=4, exportselection=False,
                         bg=pal["box"], fg=pal["fg"], font=("Menlo", 10),
                         selectbackground=pal["grid"])
        rlb.pack(fill="x", padx=8, pady=2)

        def _refresh_ranges() -> None:
            rlb.delete(0, "end")
            for lo, hi in self.pdf_ranges:
                rlb.insert("end", f"{lo:g} - {hi:g} keV")

        _refresh_ranges()
        nrow = ttk.Frame(win)
        nrow.pack(fill="x", padx=8, pady=2)
        tk.Label(nrow, text="new:", bg=pal["box"], fg=pal["fg"],
                 font=("Helvetica", 9)).pack(side="left")
        rent = ttk.Entry(nrow, width=10)
        rent.pack(side="left", padx=(4, 4))
        rent.insert(0, "30-700")

        def _add_range(_e=None) -> None:
            txt = rent.get().strip().replace(" ", "")
            try:
                lo_s, hi_s = txt.split("-", 1)
                lo, hi = float(lo_s), float(hi_s)
            except ValueError:
                return
            if hi > lo:
                self.pdf_ranges.append((lo, hi))
                _refresh_ranges()
                self._persist_pdf_prefs()

        rent.bind("<Return>", _add_range)
        GNButton(nrow, text="Add", width=6, command=_add_range).pack(side="left")

        def _del_range() -> None:
            sel = rlb.curselection()
            if not sel:
                return
            idx = int(sel[0])
            if 0 <= idx < len(self.pdf_ranges):
                self.pdf_ranges.pop(idx)
                _refresh_ranges()
                self._persist_pdf_prefs()

        GNButton(nrow, text="Remove", width=7,
                   command=_del_range).pack(side="left", padx=(4, 0))

        def _default_ranges() -> None:
            self.pdf_ranges[:] = list(DEFAULT_RANGES)
            _refresh_ranges()
            self._persist_pdf_prefs()

        GNButton(win, text="Default ranges",
                   command=_default_ranges).pack(anchor="w", padx=8, pady=(0, 2))

        # --- zusaetzliche Log-Ansichten (wie einst Sektion 5) ---
        ttk.Checkbutton(
            win,
            text="Log-scale views (extra pages, full range and every range above)",
            variable=self.pdf_log_view,
            command=self._persist_pdf_prefs).pack(anchor="w", padx=8,
                                                  pady=(4, 0))

        # 25.12.2026 (Nutzer-Wunsch): zusaetzliche Seite mit Sample- UND
        # Hintergrund-Spektrum OHNE Subtraktion - zwei Farben, annotiert.
        # (ttk.Checkbutton kann nicht umbrechen - Text kurz halten wie bei
        # der Log-scale-Checkbox ueber.)
        ttk.Checkbutton(
            win,
            text="Sample + background on all pages (raw spectra, "
                 "no subtraction)",
            variable=self.pdf_raw_pair,
            command=self._on_overlay_raw_toggle).pack(anchor="w", padx=8,
                                                      pady=(4, 0))

        # 25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): die per Dropdown
        # geladenen historischen Spektren mit in die PDF-Ausgabe geben - als
        # zusaetzliche Kurven auf ALLEN Spektrum-Seiten (je eigene Farbe).
        ttk.Checkbutton(
            win,
            text="Include loaded historic spectra on all pages",
            variable=self.pdf_hist_page,
            command=self._on_overlay_hist_toggle).pack(anchor="w", padx=8,
                                                       pady=(4, 0))

        # --- Zerfallsschemata (einzige Quelle; keine automatische Auswahl) ---
        tk.Label(win,
                 text="Decay schemes in the PDF (only what you select here - "
                      "nothing is added automatically):",
                 bg=pal["box"], fg=pal["fg"], font=("Helvetica", 9),
                 wraplength=300, justify="left").pack(anchor="w", padx=8, pady=(6, 0))
        srow = ttk.Frame(win)
        srow.pack(fill="x", padx=8, pady=2)
        choices = self._pdf_scheme_choices()
        combo = ttk.Combobox(srow, values=[lab for lab, _t, _k in choices],
                             state="readonly", width=28)
        combo.pack(side="left", fill="x", expand=True)
        if choices:
            combo.current(0)

        slb = tk.Listbox(win, height=4, exportselection=False,
                         bg=pal["box"], fg=pal["fg"], font=("Menlo", 10),
                         selectbackground=pal["grid"])
        slb.pack(fill="x", padx=8, pady=2)

        _chain_disp_map: Dict[str, str] = {}
        try:
            for key, display, _vars in self.gui._chain_choices():
                _chain_disp_map[str(key)] = str(display)
        except Exception:
            pass

        def _scheme_label(typ: str, key: str) -> str:
            if typ == "chain":
                disp = _chain_disp_map.get(str(key), str(key))
                return f"Chain: {disp} ({self._chain_variant_for(str(key))})"
            try:
                return f"Nuclide: {self.engine.nuclide_label(key)}"
            except Exception:
                return f"Nuclide: {key}"

        def _refresh_schemes() -> None:
            slb.delete(0, "end")
            self._pdf_scheme_rows = []
            for ck, _cv in self.pdf_scheme_chains:
                lab = _scheme_label("chain", ck)
                slb.insert("end", lab)
                self._pdf_scheme_rows.append((lab, "chain", str(ck)))
            for nk in self.pdf_scheme_nucs:
                lab = _scheme_label("nuclide", nk)
                slb.insert("end", lab)
                self._pdf_scheme_rows.append((lab, "nuclide", str(nk)))

        _refresh_schemes()

        def _add_scheme() -> None:
            lab = combo.get()
            match = None
            for _l, typ, key in choices:
                if _l == lab:
                    match = (typ, key)
                    break
            if match is None:
                return
            typ, key = match
            if typ == "chain":
                if any(str(ck) == key for ck, _cv in self.pdf_scheme_chains):
                    return
                self.pdf_scheme_chains.append((key, self._chain_variant_for(key)))
            else:
                if key in self.pdf_scheme_nucs:
                    return
                self.pdf_scheme_nucs.append(key)
            _refresh_schemes()
            self._persist_pdf_prefs()

        def _del_scheme() -> None:
            sel = slb.curselection()
            if not sel:
                return
            idx = int(sel[0])
            if not (0 <= idx < len(self._pdf_scheme_rows)):
                return
            _lab, typ, key = self._pdf_scheme_rows[idx]
            if typ == "chain":
                self.pdf_scheme_chains = [
                    (ck, cv) for ck, cv in self.pdf_scheme_chains
                    if str(ck) != key]
            else:
                self.pdf_scheme_nucs = [k for k in self.pdf_scheme_nucs if k != key]
            _refresh_schemes()
            self._persist_pdf_prefs()

        xrow = ttk.Frame(win)
        xrow.pack(fill="x", padx=8, pady=(0, 2))
        GNButton(xrow, text="Add", width=6,
                   command=_add_scheme).pack(side="left")
        GNButton(xrow, text="Remove", width=7,
                   command=_del_scheme).pack(side="left", padx=(4, 0))

        GNButton(win, text="Done",
                   command=self._close_pdf_prefs).pack(anchor="e", padx=8, pady=(4, 6))

        win.place(x=12, y=self._panel_y())   # unter dem Top-Leiste, linksbuendig
        win.lift()
        win.update_idletasks()

    def _close_pdf_prefs(self) -> None:
        # 25.12.2026: beim Zumachen des Panels die Einstellungen sichern
        self._persist_pdf_prefs()
        if self._pdf_prefs_win is not None:
            try:
                self._pdf_prefs_win.destroy()
            except tk.TclError:
                pass
            self._pdf_prefs_win = None

    def _pdf_prefs_dict(self) -> Dict[str, object]:
        """25.12.2026 (Nutzer-Wunsch): die PDF-Preferences dieses Fensters
        als Dict fuer gui_settings.json ("pdf_prefs") - die naechste Session
        erbt Ranges, Log-Ansichten, Schemata, Sample/Background- und
        History-Seite."""
        return {
            "ranges": [[float(r[0]), float(r[1])] for r in self.pdf_ranges],
            "log_view": bool(self.pdf_log_view.get()),
            "scheme_nucs": list(self.pdf_scheme_nucs),
            "scheme_chains": [[str(ck), str(cv)]
                              for ck, cv in self.pdf_scheme_chains],
            "raw_pair": bool(self.pdf_raw_pair.get()),
            "hist_page": bool(self.pdf_hist_page.get()),
        }

    def _persist_pdf_prefs(self) -> None:
        """Die PDF-Preferences sofort in gui_settings.json schreiben (bei
        jeder Aenderung im Panel + beim Schliessen des Fensters)."""
        try:
            self.gui._save_settings()
        except Exception:
            pass

    def _on_overlay_raw_toggle(self) -> None:
        """25.12.2026 (Nutzer-Wunsch): die beiden Ueberlagerungs-Optionen in
        den PDF-preferences SCHLIESSEN SICH AUS - wird "Sample + background"
        eingeschaltet, fallt "Include loaded historic spectra" raus (und
        umgekehrt); beides zusammen ist nicht moeglich."""
        if bool(self.pdf_raw_pair.get()):
            self.pdf_hist_page.set(False)
        self._persist_pdf_prefs()

    def _on_overlay_hist_toggle(self) -> None:
        """Gegenstueck zu _on_overlay_raw_toggle (siehe dort)."""
        if bool(self.pdf_hist_page.get()):
            self.pdf_raw_pair.set(False)
        self._persist_pdf_prefs()

    def _pdf_spec(self) -> Dict[str, object]:
        """Report-Spec dieses Fensters (22.12. refaktoriert: ohne Engine-
        Start testbar). Ranges/Log-Ansichten/zusaetzliche Schemata kommen
        aus dem PDF-preferences-Panel - NICHT aus Sektion 5 (Nutzer-Wunsch)."""
        smooth = str(self.smooth_var_ib.get())
        smooth_w = 0
        try:
            smooth_w = 0 if smooth.strip().lower() in ("", "none") else int(float(smooth))
        except ValueError:
            smooth_w = 0
        # 25.12.2026 (Spektrum-Modell): der Report wertet das AKTIVE Spektrum
        # aus. Bei INPUT: sample/background-Dateien wie gewohnt. Bei einem
        # historischen Spektrum: temporaere CSV seiner Reihen + Null-
        # Hintergrund; clip aus, damit die gespeicherten Werte (auch negative)
        # unveraendert in den Report gehen.
        spec_sample = self.sample
        spec_background = self.background
        spec_clip = bool(self.clip_ib_var.get())
        if self._active_key != "input":
            import tempfile
            h = self._spectra[self._active_key]
            tmp = os.path.join(tempfile.gettempdir(),
                               "gamma_ninja_active_spec.csv")
            ztmp = os.path.join(tempfile.gettempdir(),
                                "gamma_ninja_active_spec_zero.csv")
            try:
                with open(tmp, "w", encoding="utf-8") as fh:
                    fh.write("energy,net_counts\n")
                    for e, v in zip(h["e"], h["ys"]):   # type: ignore
                        fh.write(f"{e:.4f},{v:.4f}\n")
                with open(ztmp, "w", encoding="utf-8") as fh:
                    fh.write("energy,net_counts\n")
                    for e in h["e"]:                   # type: ignore
                        fh.write(f"{e:.4f},0\n")
                spec_sample = tmp
                spec_background = ztmp
                spec_clip = False
            except OSError:
                pass
        return {
            "sample": spec_sample,
            "background": spec_background,
            "scale": 1.0,
            "smooth": smooth_w,
            # 25.12.2026 (Bug-Fix): die Clip-Wahl kommt aus der EIGENEN
            # Checkbox dieses Fensters ("Clip negatives" im Menueband) - nicht
            # mehr aus der Sektion-1-Checkbox der GUI.
            "clip": spec_clip,
            # 22.12. (Nutzer-Wunsch): eigene PDF-Einstellungen dieses Fensters
            "log_plot": bool(self.pdf_log_view.get()),
            # 25.12.2026 (Nutzer-Wunsch): die Ueberlagerungen kommen auf ALLEN
            # Spektrum-Seiten vor (Hauptseite, Ranges, Log-Views) - die
            # frueheren Extra-Seiten dafuer gibt es nicht mehr:
            # Rohspektren (Sample+Background) ohne Subtraktion und/oder die
            # geladenen historischen Spektren, je als zusaetzliche Kurven.
            "overlay_raw": bool(self.pdf_raw_pair.get()),
            "overlay_hist": bool(self.pdf_hist_page.get()),
            # nur Referenzen (die Engine laedt die Pfade selbst), damit der
            # Spec klein bleibt; die Linienfarben kommen aus der Vorschau mit
            # (PDF == Vorschau). 25.12.2026 (Nutzer-Wunsch): zusaetzlich die
            # JEWEILS eigene Kalibrierung des Spektrums (fit) mitgeben - die
            # Engine legt jede Ueberlagerungskurve auf ihre eigene Achse,
            # soweit im interaktiven Fenster kalibriert ("soweit durch-
            # gefuehrt"; ohne Kalibrierung = Roh-Achse). Die Annotation
            # (Marken) bleibt beim letzten aktiven Spektrum.
            "raw_fit": (self._spectra.get("input") or {}).get("fit"),
            "hist_spectra": [{"path": str(_ent.get("path")),
                              "name": str(_ent.get("label")),
                              "color": str(_ent.get("color") or ""),
                              "fit": _ent.get("fit")}
                             for _k, _ent in self._spectra.items()
                             if _k != "input" and _ent.get("path")],
            "ranges": [[float(r[0]), float(r[1])] for r in self.pdf_ranges],
            "scheme_nuclides": list(self.pdf_scheme_nucs),
            "scheme_chains": [[str(ck), str(cv)]
                              for ck, cv in self.pdf_scheme_chains],
            # V0.23: the variant the window uses per chain, so the report's
            # chain scheme page matches the chain the user evaluated
            "chain_variants": dict(getattr(self.gui, "chain_variant_choice", {})
                                   or {}),
            "marks": [{"na": str(m["na"]), "x": float(m["x_raw"]),
                       "nuclide": m.get("nuclide"), "line": m.get("line"),
                       "calibrate": bool(m.get("calibrate")),
                       "roi_mode": bool(m.get("roi_mode"))}
                      for m in self.marks],
            # 29.12. (Nutzer-Wunsch): Compton-Linien des AKTIVEN Spektrums
            # ({"x0","x1"} oder None) - die Engine zeichnet Backscatter-Peak /
            # Compton-Kante + schraffiertes Continuum auf die Spektrum-Seiten.
            "compton": self._compton_entry(),
        }

    def _save_history_entry(self) -> None:
        """25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): beim 'To PDF
        report' fragt das Fenster, wie der History-Eintrag heissen soll
        (z. B. 'Cs137_Maronen'); das kalibrierte Netto-Spektrum landet mit
        Datum+Uhrzeit-Stempel als CSV in 'Net Spectra History'. Leerer Name
        oder Abbruch = nicht speichern - der Report laeuft trotzdem."""
        # 25.12.2026 (Nutzer-Wunsch): alle Abfragen auf Englisch
        try:
            name = simpledialog.askstring(
                "Save to 'Net Spectra History'",
                "Name for this net spectrum (e.g. Cs137_Maronen)\n"
                "- leave empty = do not save:",
                parent=self.top)
        except Exception:
            name = None
        if not name or not name.strip():
            return
        import datetime as _dt
        import re as _re
        safe = _re.sub(r"[^A-Za-z0-9_-]+", "_", name.strip()).strip("_")
        if not safe:
            safe = "net_spectrum"
        stamp = _dt.datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
        try:
            os.makedirs(HISTORY_DIR, exist_ok=True)
            path = os.path.join(HISTORY_DIR, f"{safe}_{stamp}.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("energy,net_counts\n")
                for e, v in zip(self.corrected, self.nets):
                    fh.write(f"{e:.4f},{v:.4f}\n")
            self.gui._append_log(
                f"Net Spectra History: saved "
                f"{os.path.basename(path)}")
            self.gui.status_var.set(f"Saved to history: {safe}")
        except Exception as exc:
            self.gui._append_log(
                f"Net Spectra History: save failed: {exc}")

    def _to_pdf(self) -> None:
        # 25.12.2026 (Nutzer-Wunsch, Net-Spectra-History): vor dem Report
        # das (kalibrierte) Netto-Spektrum unter Wuenschnamen + Zeitstempel
        # in 'Net Spectra History' sichern
        self._save_history_entry()
        # 25.12.2026 (Nutzer-Bug): die PDF-Preferences auch auf diesem Pfad
        # sichern (vorher nur bei "Done" im Panel / Schliessen per X)
        self._persist_pdf_prefs()
        # the report takes the WINDOW's smoothing (top bar), not section 4 -
        # section 4 only serves the other modes
        spec = self._pdf_spec()
        os.makedirs(OUTPUT_DIR, exist_ok=True)
        path = os.path.join(OUTPUT_DIR, "interactive_spec.json")
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(spec, fh, indent=1)
        for w in (self.box, self.ibox, self.multi_win):
            if w is not None:
                try:
                    w.destroy()
                except tk.TclError:
                    pass
        self.top.destroy()
        self.gui.interactive_button.configure(state="disabled")
        self.gui._start_interactive_pdf(path)

    # --- 30.12.2026 (Nutzer-Wunsch): "Backgr. Cal." ------------------------

    def _bgcal_open(self) -> None:
        """Oeffnet das Hintergrund-Kalibrierungs-Werkzeug mit dem aktuellen
        INPUT-Paar (Sample + Background, Rollen wie in der Start-GUI). Mit
        nur einem Spektrum im INPUT-Ordner ist das Werkzeug nicht
        verfuegbar (Nutzer-Wunsch) - dann nur ein Hinweis."""
        sample, background, _src = self.gui._input_pair()
        if not sample or not background:
            found = (", ".join(os.path.basename(p)
                               for p in self.gui._input_candidates())
                     or "no CSV file")
            messagebox.showinfo(
                "Background calibration",
                "Background calibration is not available with a single\n"
                "spectrum - it needs a sample AND a background measurement\n"
                "in the INPUT folder.\n\n"
                f"Folder: INPUT\nFound: {found}",
                parent=self.top)
            return
        BackgroundCalWindow(self, sample, background)

    def _bgcal_reload(self, sample: str, background: str) -> None:
        """30.12.2026: Aufruf des "Backgr. Cal."-Werkzeugs nach dem
        Schreiben der ausgerichteten Sample-Datei - das Net-Spektrum wird
        aus den neuen Dateien neu gerechnet (gleicher Rechenweg wie beim
        Oeffnen des Fensters). Die Markierungen/Kalibrierung des INPUT-
        Eintrags entfallen (die Rohdaten darunter haben sich geaendert);
        historische Spektren bleiben unangetastet."""
        engine = self.engine
        try:
            s_rows = engine.load_two_columns(sample, 0)
            b_rows = engine.load_two_columns(background, 0)
            n = min(len(s_rows), len(b_rows)) if b_rows else len(s_rows)
            energies = [float(s_rows[i][0]) for i in range(n)]
            clip = bool(self.clip_ib_var.get())
            if b_rows:
                nets = [(max(0.0, float(s_rows[i][1]) - float(b_rows[i][1]))
                         if clip else float(s_rows[i][1]) - float(b_rows[i][1]))
                        for i in range(n)]
            else:
                nets = [(max(0.0, float(s_rows[i][1])) if clip
                         else float(s_rows[i][1])) for i in range(n)]
            energies, nets = engine._sorted_series(energies, nets)
            if not energies:
                raise ValueError("the spectra hold no data")
            disp = self._smooth_series(nets)
            peaks, hints = self.peaks, self.hints
            try:
                peaks, _sigma = engine.auto_detect_peak_inventory(
                    energies, nets,
                    smooth_window=engine.INTERACTIVE_SMOOTH_WINDOW)
                hints = engine.interactive_chain_hints(
                    peaks, self.model, energies[0], energies[-1])
            except Exception:
                pass
            self.sample = str(sample)
            self.background = str(background)
            self._s_rows = s_rows
            self._b_rows = b_rows
            ent = self._spectra["input"]
            ent["e"] = energies
            ent["ys"] = nets
            ent["disp_ys"] = disp
            ent["peaks"] = peaks
            ent["hints"] = hints
            ent["marks"] = []
            ent["fit"] = None
            ent["corrected"] = [engine.interactive_apply_fit(None, e)
                                for e in energies]
            if self._active_key == "input":
                self.energies = energies
                self.nets = nets
                self.disp = disp
                self.peaks = peaks
                self.hints = hints
                self.marks = []
                self.fit = None
            self._recalc()      # korrigierte Reihen + Sync + Neuzeichnen
            self.gui._append_log(
                f"Background calibration: sample aligned to background "
                f"({os.path.basename(sample)}) - net spectrum reloaded.")
        except Exception:
            self._append_log_safe(
                "Background calibration: the net spectrum could not be "
                "reloaded.\n" + traceback.format_exc())

    def _on_close(self) -> None:
        # closing with X is a deliberate cancel - no "are you sure?" dialog
        # 25.12.2026: PDF-Preferences beim Schliessen sichern (die naechste
        # Session erbt sie), solange das Fenster noch lebt
        self._persist_pdf_prefs()
        for w in (self.box, self.ibox, self.multi_win):
            if w is not None:
                try:
                    w.destroy()
                except tk.TclError:
                    pass
        self.top.destroy()
        self.gui.interactive_window = None


# ---------------------------------------------------------------------------
# 30.12.2026 (Nutzer-Wunsch): "Backgr. Cal." - Hintergrund-Kalibrierung
# ---------------------------------------------------------------------------
# Richtet das Sample-Spektrum VOR der Subtraktion auf das Background-
# Spektrum aus (bei langen Messzeiten kann das Spektrum driften - nicht
# der Detektor - dann passen Sample und Background nicht mehr zusammen
# und der Hard-Subtract hinterlaesst Artefakte an scharfen Linien).
# 30.12.2026 (Nutzer-Wunsch): 2, 3 oder 4 Markierungen pro Spektrum
# waehlbar - 2 = lineare Ausrichtung, 3/4 = Polynom (Grad n-1) EXAKT
# durch die Anker (Monotonie wird geprueft). Background = Referenz -
# das ist KEINE echte
# Energiekalibrierung (die passiert spaeter am Net-Spektrum), sondern
# reine Achsen-Ausrichtung. Die ausgerichteteten ROHDATEN werden nach
# INPUT/bgCal_<name>.csv geschrieben (Original-Datei wird umbenannt).

def bgcal_linear_map(bg_marks: List[float],
                     smp_marks: List[float]) -> Optional[Tuple[float, float]]:
    """(a, b) der linearen Ausrichtung E_bg = a * E_smp + b, die die zwei
    Sample-Markierungen auf die zwei Background-Markierungen abbildet
    (Background = Referenz). None, wenn die beiden Sample-Markierungen
    zu dicht beieinander liegen."""
    b1, b2 = sorted(float(v) for v in bg_marks)
    s1, s2 = sorted(float(v) for v in smp_marks)
    if s2 - s1 < 1e-9:
        return None
    a = (b2 - b1) / (s2 - s1)
    return a, b1 - a * s1


def bgcal_poly_map(bg_marks: List[float],
                   smp_marks: List[float]) -> Optional[List[float]]:
    """30.12.2026 (Nutzer-Wunsch): Koeffizienten (hoechste Potenz zuerst,
    wie np.polyval) des Polynoms E_bg = P(E_smp), das die sortierten
    Markierungspaare EXAKT interpoliert (Grad = Anzahl Paare - 1; 2 Paare
    = linear wie bgcal_linear_map). None, wenn das System singulaer ist
    (Markierungen zu dicht beieinander). Pure Python (Gauss mit
    partieller Pivotwahl) - die GUI hat keine numpy-Abhaengigkeit."""
    bg = sorted(float(v) for v in bg_marks)
    smp = sorted(float(v) for v in smp_marks)
    n = len(smp)
    # Vandermonde-System: c_0*s^(n-1) + c_1*s^(n-2) + ... + c_(n-1) = b
    A = [[float(s) ** (n - 1 - k) for k in range(n)] for s in smp]
    y = list(bg)
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-12:
            return None
        A[col], A[piv] = A[piv], A[col]
        y[col], y[piv] = y[piv], y[col]
        d = A[col][col]
        A[col] = [v / d for v in A[col]]
        y[col] = y[col] / d
        for r in range(n):
            if r != col and A[r][col] != 0.0:
                f = A[r][col]
                A[r] = [vr - f * vc for vr, vc in zip(A[r], A[col])]
                y[r] = y[r] - f * y[col]
    return y


def bgcal_poly_eval(coeffs: List[float], e: float) -> float:
    """P(e) via Horner-Schema (coeffs: hoechste Potenz zuerst)."""
    v = 0.0
    for c in coeffs:
        v = v * e + c
    return v


def bgcal_poly_monotonic(coeffs: List[float], lo: float, hi: float,
                         samples: int = 400) -> bool:
    """30.12.2026 (Nutzer-Wunsch, Sicherheit): True, wenn P auf [lo, hi]
    streng monoton waechst. Ein Polynom kann innerhalb des Spektrums
    'zurueckknicken' - dann wuerde die ausgerichtete Energieachse
    Energien ueberlagern; das Werkzeug lehnt so ein Mapping ab."""
    prev: Optional[float] = None
    for i in range(samples + 1):
        e = lo + (hi - lo) * i / float(samples)
        v = bgcal_poly_eval(coeffs, e)
        if prev is not None and v <= prev:
            return False
        prev = v
    return True


def bgcal_poly_str(coeffs: List[float]) -> str:
    """Lesbarer Term fuer den Bestaetigungs-Dialog, z. B.
    'P(E) = -1.2e-05*E^2 + 1.004*E + 2.1'."""
    deg = len(coeffs) - 1
    parts: List[str] = []
    for i, c in enumerate(coeffs):
        p = deg - i
        if p == 0:
            parts.append(f"{c:+.6g}")
        elif p == 1:
            parts.append(f"{c:+.6g}*E")
        else:
            parts.append(f"{c:+.6g}*E^{p}")
    return "P(E) = " + " ".join(parts).lstrip("+").lstrip()


def bgcal_write_aligned(rows: List[Tuple[float, float]], dst: str,
                        coeffs: List[float]) -> None:
    """Schreibt das ausgerichtete Sample-Spektrum (E' = P(E), coeffs
    hoechste Potenz zuerst - fuer die lineare Faellung [a, b]; Counts
    UNVERAENDERT) als CSV mit dem ueblichen 'Energy,Counts'-Kopf. Rohe
    Daten ohne Glattung - geglaettet wird in diesem Werkzeug nur die
    Anzeige."""
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        fh.write("Energy,Counts\n")
        for e, c in rows:
            fh.write(f"{bgcal_poly_eval(coeffs, float(e)):.5f},"
                     f"{float(c):.10g}\n")


class BackgroundCalWindow:
    """30.12.2026 (Nutzer-Wunsch): das "Backgr. Cal."-Werkzeug.

    Zeigt Sample- und Background-Spektrum (geglaettet NUR zur Anzeige -
    wie im interaktiven Fenster an) und laesst abwechselnd auf dem einen
    und dem anderen Spektrum je zwei Markierungen setzen. Nach
    "Calibrate" wird die Sample-Achse linear auf die Background-Achse
    abgebildet (Background = Referenz), die ausgerichteten ROHDaten nach
    INPUT/bgCal_<name>.csv geschrieben (Original-Datei umbenannt) und das
    interaktive Fenster laedt das Net-Spektrum automatisch neu. "Cancel"
    bricht ab, ohne etwas zu aendern. CAUTION: hier werden echte
    Rohdaten angepasst - der Hinweis-Text oben im Fenster warnt davor.
    """

    BG = "bg"
    SMP = "smp"

    def __init__(self, parent_win, sample: str, background: str) -> None:
        self.parent = parent_win
        self.engine = parent_win.engine
        self.gui = parent_win.gui
        self.sample = str(sample)
        self.background = str(background)
        self._pal = dict(parent_win._colors())

        # --- Rohdaten laden (KEINE Glattung fuer die Daten!) --------------
        s_rows = sorted(self.engine.load_two_columns(self.sample, 0),
                        key=lambda t: t[0])
        b_rows = sorted(self.engine.load_two_columns(self.background, 0),
                        key=lambda t: t[0])
        if not s_rows or not b_rows:
            messagebox.showerror(
                "Background calibration",
                "One of the two spectra could not be read.",
                parent=parent_win.top)
            return
        self._s_rows: List[Tuple[float, float]] = [
            (float(e), float(c)) for e, c in s_rows]
        self._b_rows: List[Tuple[float, float]] = [
            (float(e), float(c)) for e, c in b_rows]
        self._s_e = [e for e, _ in self._s_rows]
        self._b_e = [e for e, _ in self._b_rows]
        self._s_c = [c for _, c in self._s_rows]
        self._b_c = [c for _, c in self._b_rows]
        # Glattung NUR visuell (Nutzer-Wunsch: "Soothing" bleibt an) -
        # gespeichert werden jederzeit die Rohdaten.
        try:
            w = int(float(parent_win.smooth_var_ib.get()))
        except (ValueError, tk.TclError):
            w = int(DEFAULT_SMOOTH or 0)
        self._s_disp = (self.engine.smooth_counts(self._s_c, w)
                        if w > 1 else list(self._s_c))
        self._b_disp = (self.engine.smooth_counts(self._b_c, w)
                        if w > 1 else list(self._b_c))

        self.marks: Dict[str, List[float]] = {self.BG: [], self.SMP: []}
        # 30.12.2026 (Nutzer-Wunsch): "Stretch"-Slider wie im interaktiven
        # Fenster - visueller Display-Gain (Exponent p<1 hebt kleine
        # Signale sichtbar an; 1x = aus). Rein visuell: Markierungen,
        # Calibrate und gespeicherte Rohdaten bleiben unberuehrt.
        self.stretch_p = 1.0
        self._stretch_var = tk.DoubleVar(value=1.0)
        # 30.12.2026 (Nutzer-Wunsch): Anzahl der Markierungen pro Spektrum
        # (2 = linear, 3/4 = Polynom exakt durch die Anker).
        self.n_marks = 2
        # 30.12. (Nutzer-Wunsch): Start OHNE Auswahl -> beide Spektren
        # sichtbar; "" = nichts gewaehlt.
        self.sel = tk.StringVar(value="")
        self.x0 = min(self._s_e[0], self._b_e[0])
        self.x1 = max(self._s_e[-1], self._b_e[-1])
        self._x_full: Tuple[float, float] = (self.x0, self.x1)
        _top = max(max(self._b_disp, default=0.0),
                   max(self._s_disp, default=0.0))
        self._ymax = _top * 1.08 if _top > 0 else 1.0
        self._pan: Optional[Tuple[float, float, float]] = None
        self._X = None
        self._W, self._H = 800, 480
        self._ml, self._mr, self._sx = 60, 14, 1.0

        self.top = tk.Toplevel(parent_win.top)
        try:
            self.top.configure(bg=self.gui._palette()["panel"])
        except (tk.TclError, KeyError):
            pass
        self.top.title("Gamma-Ninja - Background Calibration")
        self.top.geometry("1050x700")
        self.top.minsize(780, 500)

        # --- Hinweis-Text (Nutzer-Wunsch: CAUTION, Rohdaten; 30.12.
        #     NACHMITTAG kompakter gefasst + "the spectrum drifts" -
        #     nicht der Detektor driftet, das Spektrum) ----------------------
        ttk.Label(
            self.top, justify="left", foreground="#fbbf24",
            text=("CAUTION - this tool REWRITES the sample raw data.\n"
                  "Over long counting runs the spectrum can drift, so sample and "
                  "background\nno longer match line by line - the subtraction "
                  "then leaves artifacts on sharp\npeaks. This tool aligns the "
                  "sample to the background: the chosen number of marks "
                  "per spectrum (2-4),\n"
                  "background = reference - exact fit, linear for 2 marks, "
                  "polynomial beyond (alignment\nonly - the real "
                  "energy\ncalibration happens on the net spectrum). "
                  "'Calibrate' saves the aligned sample\nas "
                  "INPUT/bgCal_<name>.csv (the original is renamed) and reloads "
                  "the net\nspectrum. Helpful for very weak samples; usually not "
                  "needed for strong\nones. Good anchors: Pb fluorescence "
                  "(~72-88 keV), K40 (1460 keV).")
        ).pack(fill="x", padx=10, pady=(8, 2))

        # --- Auswahl: auf welchem Spektrum wird markiert -------------------
        # 30.12.2026 (Nutzer-Wunsch): UMSCHALTER statt Radiobuttons - beim
        # Oeffnen ist KEINE Auswahl gesetzt und BEIDE Spektren sind sichtbar;
        # Klick auf "Background"/"Sample" blendet NUR dieses Spektrum ein,
        # nochmaliger Klick auf dasselbe hebt die Auswahl wieder auf (dann
        # sind beide sichtbar). Aktive Auswahl: dunkel-cyan wie der
        # Compton-Button (gleiche Aktiv-Hervorhebung wie im Menueband).
        row = ttk.Frame(self.top)
        row.pack(fill="x", padx=8, pady=(2, 0))
        ttk.Label(row, text="Show / mark:").pack(side="left")
        self._sel_btns: Dict[str, GNButton] = {}
        for _key, _label in ((self.BG, "Background"), (self.SMP, "Sample")):
            _btn = GNButton(row, text=_label, width=11,
                            command=lambda k=_key: self._toggle_selection(k))
            _btn.pack(side="left", padx=(8, 0))
            self._sel_btns[_key] = _btn
        GNButton(row, text="Clear marks", width=10,
                 command=self._clear_marks).pack(side="left", padx=(16, 0))
        GNButton(row, text="Reset view", width=10,
                 command=self._reset_view).pack(side="left", padx=(6, 0))
        # 30.12.2026 (Nutzer-Wunsch): Stretch-Slider (wie im interaktiven
        # Fenster) - nur visuelle Sichtbarkeit, Daten unveraendert.
        ttk.Label(row, text="Stretch").pack(side="left", padx=(24, 0))
        ttk.Scale(row, from_=1.0, to=100.0, variable=self._stretch_var,
                  command=self._on_stretch, length=110).pack(side="left",
                                                             padx=(4, 0))
        self._stretch_lbl = ttk.Label(row, text="1x", width=4)
        self._stretch_lbl.pack(side="left")
        ttk.Label(row, text="visual only - data unchanged",
                  foreground="#8a8a8a").pack(side="left", padx=(4, 0))

        # --- Auswahl: wie viele Markierungen pro Spektrum -------------------
        # 30.12.2026 (Nutzer-Wunsch): 2 / 3 / 4 Linien waehlbar. 2 =
        # lineare Ausrichtung (bisher); 3/4 = Polynom (Grad n-1) EXAKT
        # durch die Anker. Zu viele gesetzte Markierungen werden bei der
        # Verkleinerung verworfen. Gleiche Aktiv-Hervorhebung (dunkel-
        # cyan) wie bei den Umschalt-Buttons oben.
        row2 = ttk.Frame(self.top)
        row2.pack(fill="x", padx=8, pady=(2, 0))
        ttk.Label(row2, text="Marks per spectrum:").pack(side="left")
        self._n_btns: Dict[int, GNButton] = {}
        for _n in (2, 3, 4):
            _btn = GNButton(row2, text=str(_n), width=3,
                            command=lambda v=_n: self._set_n_marks(v))
            _btn.pack(side="left", padx=(8, 0))
            self._n_btns[_n] = _btn
        ttk.Label(row2, text="2 = linear   -   3 / 4 = polynomial through "
                             "the anchors (exact)",
                  foreground="#8a8a8a").pack(side="left", padx=(12, 0))
        self._set_n_marks(2, _init=True)

        # --- Plot -----------------------------------------------------------
        self.canvas = tk.Canvas(self.top, highlightthickness=0,
                                cursor="crosshair")
        self.canvas.pack(fill="both", expand=True, padx=8, pady=4)
        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.canvas.bind("<Button-1>", self._on_click)
        self.canvas.bind("<MouseWheel>", self._on_wheel)    # macOS/Windows
        self.canvas.bind("<Button-4>", self._on_wheel)      # Linux hoch
        self.canvas.bind("<Button-5>", self._on_wheel)      # Linux runter
        for btn in ("<ButtonPress-2>", "<ButtonPress-3>"):
            self.canvas.bind(btn, self._pan_press)
        for btn in ("<B2-Motion>", "<B3-Motion>"):
            self.canvas.bind(btn, self._pan_move)
        for btn in ("<ButtonRelease-2>", "<ButtonRelease-3>"):
            self.canvas.bind(btn, self._pan_release)

        # --- Untere Leiste: Status + Cancel + Calibrate ---------------------
        bottom = ttk.Frame(self.top)
        bottom.pack(fill="x", padx=8, pady=(0, 8))
        GNButton(bottom, text="Cancel", width=9,
                 command=self.top.destroy).pack(side="right")
        GNButton(bottom, text="Calibrate", width=10,
                 command=self._calibrate).pack(side="right", padx=(0, 8))
        self.status_var = tk.StringVar(value="")
        ttk.Label(bottom, textvariable=self.status_var,
                  anchor="w").pack(side="left", fill="x", expand=True)
        self._update_status()
        self.redraw()

    # --- Anzeige -----------------------------------------------------------

    def _toggle_selection(self, key: str) -> None:
        """30.12.2026 (Nutzer-Wunsch): Auswahl umschalten - dieselbe Auswahl
        nochmal klicken hebt sie auf (dann sind wieder BEIDE Spektren
        sichtbar); eine andere Auswahl schaltet direkt um. Die aktive
        Auswahl leuchtet dunkel-cyan (wie der Compton-Button)."""
        self.sel.set("" if self.sel.get() == key else key)
        for k, btn in self._sel_btns.items():
            try:
                if self.sel.get() == k:
                    btn._FACE = "#155e6b"          # dunkles Cyan = aktiv
                    btn._BORDER = "#17becf"
                else:
                    btn._FACE = "#3a3a3a"
                    btn._BORDER = "#6a6a6a"
                btn._draw()
            except Exception:
                pass
        self._update_status()
        self.redraw()

    def _set_n_marks(self, n: int, _init: bool = False) -> None:
        """30.12.2026 (Nutzer-Wunsch): Anzahl der Markierungen pro Spektrum
        waehlbar (2/3/4). 2 = lineare Ausrichtung; 3/4 = Polynom (Grad n-1)
        EXAKT durch die Anker. Markierungen ueber der neuen Anzahl werden
        auf BEIDEN Spektren verworfen. _init: nur beim ersten Aufbau
        (Statusleiste/Canvas existieren da noch nicht)."""
        self.n_marks = n
        for _k in (self.BG, self.SMP):
            del self.marks[_k][n:]
        for _v, _btn in self._n_btns.items():
            try:
                if _v == n:
                    _btn._FACE = "#155e6b"          # dunkles Cyan = aktiv
                    _btn._BORDER = "#17becf"
                else:
                    _btn._FACE = "#3a3a3a"
                    _btn._BORDER = "#6a6a6a"
                _btn._draw()
            except Exception:
                pass
        if _init:
            return
        self._update_status()
        self.redraw()

    def _update_status(self) -> None:
        key = self.sel.get()
        if key:
            name = "Background" if key == self.BG else "Sample"
            self.status_var.set(
                f"Showing + marking: {name} - "
                f"{len(self.marks[key])}/{self.n_marks} marks set   |   "
                "click = set / remove a mark, wheel = zoom, right-drag = pan   |   "
                "click the same button again to show both spectra")
        else:
            self.status_var.set(
                "Both spectra visible - choose 'Background' or 'Sample' to "
                "isolate one spectrum and set its marks "
                f"({self.n_marks} per spectrum)")

    def _on_stretch(self, _val=None) -> None:
        """30.12.2026 (Nutzer-Wunsch): 'Stretch'-Slider wie im interaktiven
        Fenster - visueller Gain NUR in diesem Werkzeug. Faktor 1x = aus;
        100x = Exponent 0.2. Die Y-Achsen-Teilstriche wandern mit dem Lift
        mit, tragen aber weiter die WAHREN Counts. Daten, Markierungen und
        der Calibrate-Export rechnen unveraendert mit den Rohdaten."""
        try:
            f = float(self._stretch_var.get())
        except (tk.TclError, ValueError):
            f = 1.0
        f = max(1.0, min(100.0, f))
        # 1x -> p=1.0 (aus); 100x -> p=0.2 (linear dazwischen)
        self.stretch_p = 1.0 if f <= 1.0 else 1.0 - 0.8 * (f - 1.0) / 99.0
        try:
            self._stretch_lbl.configure(text=f"{f:.0f}x")
        except (tk.TclError, AttributeError):
            pass
        self.redraw()

    def redraw(self) -> None:
        c = self.canvas
        pal = self._pal
        c.configure(bg=pal["bg"])
        c.delete("all")
        W = max(320, int(c.winfo_width()))
        H = max(240, int(c.winfo_height()))
        ml, mr, mt, mb = 64, 14, 16, 34
        x0, x1 = self.x0, self.x1
        y1 = self._ymax
        sx = max(1e-9, x1 - x0)
        self._W, self._H, self._ml, self._mr = W, H, ml, mr
        self._sx = sx

        # 30.12.2026 (Nutzer-Wunsch): Stretch-Lift wie _yview() im
        # interaktiven Fenster: d(v) = v^p * top^(1-p) (p<1). Das sichtbare
        # Maximum bleibt oben, kleine Signale wandern sichtbar nach oben;
        # normalisiert am sichtbaren Maximum, damit d(top) = top. Rein
        # visuell - Achsenlabels tragen weiterhin die echten Counts.
        _p = self.stretch_p
        _top = max(1.0, y1)

        def _lift(v: float) -> float:
            if _p >= 1.0 or v <= 0.0:
                return v
            return (v ** _p) * (_top ** (1.0 - _p))

        def X(e: float) -> float:
            return ml + (e - x0) / sx * (W - ml - mr)

        def Y(v: float) -> float:
            return H - mb - _lift(max(0.0, v)) / y1 * (H - mt - mb)

        self._X = X
        c.create_rectangle(ml, mt, W - mr, H - mb, outline=pal["grid"])

        # senkrechtes Grid + Energielabels (1-2-5-Leiter wie im Hauptfenster)
        step = InteractiveModeWindow._nice_step(sx / 7.0)
        if step >= 1.0:
            fmt_x = lambda e: f"{e:.0f}"          # noqa: E731
        elif step >= 0.1:
            fmt_x = lambda e: f"{e:.1f}"          # noqa: E731
        else:
            fmt_x = lambda e: f"{e:.2f}"          # noqa: E731
        k = math.ceil(x0 / step)
        while k * step <= x1:
            px = X(k * step)
            c.create_line(px, mt, px, H - mb, fill=pal["faint"])
            c.create_line(px, H - mb, px, H - mb + 4, fill=pal["fg"])
            c.create_text(px, H - mb + 13, text=fmt_x(k * step),
                          fill=pal["fg"], font=("Helvetica", 8))
            k += 1
        # waagerechtes Grid: vier Teile der sichtbaren Maximal Hoehe
        for i in (1, 2, 3, 4):
            v = y1 * i / 4.0
            py = Y(v)
            c.create_line(ml, py, W - mr, py, fill=pal["faint"])
            c.create_text(ml - 6, py, text=f"{v:,.0f}", fill=pal["fg"],
                          font=("Helvetica", 8), anchor="e")
        c.create_text(ml - 6, Y(0.0), text="0", fill=pal["fg"],
                      font=("Helvetica", 8), anchor="e")
        c.create_text(W // 2, H - 8, text="Energy [keV]", fill=pal["fg"],
                      font=("Helvetica", 9))

        # die Kurven (geglaettet - NUR Anzeige). 30.12. (Nutzer-Wunsch):
        # ohne Auswahl sind BEIDE Spektren sichtbar; mit Auswahl nur das
        # gewaehlte (Legende + Markierungen folgen derselben Auswahl).
        _sel = self.sel.get()
        _shown = (self.BG, self.SMP) if not _sel else (_sel,)
        _series = {self.BG: (self._b_e, self._b_disp, pal["rawbg"], "B"),
                   self.SMP: (self._s_e, self._s_disp, pal["sample"], "S")}
        for _key in _shown:
            e_ser, y_ser, col, _tag = _series[_key]
            stride = max(1, len(e_ser) // 1500)
            pts: List[float] = []
            for i in range(0, len(e_ser), stride):
                e = e_ser[i]
                if e < x0 or e > x1:
                    continue
                pts.extend((X(e), Y(y_ser[i])))
            if len(pts) >= 4:
                c.create_line(*pts, fill=col, width=1)

        # Legende oben rechts (nur die sichtbaren Spektren)
        lx = W - mr - 10
        _ly = mt + 8
        for _key in _shown:
            _e_ser, _y_ser, col, _tag = _series[_key]
            c.create_line(lx - 110, _ly, lx - 86, _ly, fill=col)
            c.create_text(lx - 82, _ly,
                          text=("Background" if _key == self.BG else "Sample"),
                          anchor="w", fill=pal["fg"], font=("Helvetica", 8))
            _ly += 14

        # Markierungen: gestrichelte Senkrechte + Label ueber der Achse
        # (nur die des sichtbaren Spektrums)
        for _key in _shown:
            _e_ser, _y_ser, col, tag = _series[_key]
            for i, e in enumerate(self.marks[_key]):
                if e < x0 or e > x1:
                    continue
                px = X(e)
                c.create_line(px, mt, px, H - mb, fill=col, width=1,
                              dash=(5, 3))
                c.create_text(px + 4, H - mb - 8, text=f"{tag}{i + 1}",
                              anchor="w", fill=col, font=("Helvetica", 8,
                                                          "bold"))

    # --- Maus ---------------------------------------------------------------

    def _x_at(self, px: float) -> float:
        """Energie unter einem Canvas-Pixel (auf den Blickbereich geklemmt)."""
        e = self.x0 + (px - self._ml) / max(1.0, self._W - self._ml
                                            - self._mr) * self._sx
        return min(max(e, self.x0), self.x1)

    def _on_click(self, ev) -> None:
        key = self.sel.get()
        if not key:
            # 30.12. (Nutzer-Wunsch): ohne Auswahl ist beides sichtbar -
            # zum Setzen von Markierungen zuerst eins waehlen.
            self.status_var.set(
                "Choose 'Background' or 'Sample' first - then click the "
                "spectrum to set a mark.")
            return
        # Klick auf eine vorhandene Markierung des gewaehlten Spektrums
        # -> Markierung loeschen (Korrektur).
        for i, e in enumerate(self.marks[key]):
            if self._X is not None and abs(self._X(e) - ev.x) <= 6:
                self.marks[key].pop(i)
                self._update_status()
                self.redraw()
                return
        if len(self.marks[key]) >= self.n_marks:
            self.status_var.set(
                f"{self.n_marks} marks set on this spectrum - click a mark "
                "to remove it, press 'Clear marks', or 'Calibrate'.")
            return
        self.marks[key].append(self._x_at(ev.x))
        self._update_status()
        self.redraw()

    def _on_wheel(self, ev) -> None:
        if getattr(ev, "num", None) == 4:
            factor = 0.85
        elif getattr(ev, "num", None) == 5:
            factor = 1.0 / 0.85
        else:
            factor = 0.85 if int(getattr(ev, "delta", 0)) > 0 else 1.0 / 0.85
        span = self.x1 - self.x0
        new_span = span * factor
        full = self._x_full[1] - self._x_full[0]
        if new_span > full or new_span < 2.0:
            return                     # nicht weiter raus als die Daten / rein
        center = self._x_at(ev.x)
        self.x0 = center - (center - self.x0) * factor
        self.x1 = center + (self.x1 - center) * factor
        if self.x0 < self._x_full[0]:
            self.x1 += self._x_full[0] - self.x0
            self.x0 = self._x_full[0]
        if self.x1 > self._x_full[1]:
            self.x0 -= self.x1 - self._x_full[1]
            self.x1 = self._x_full[1]
        self.redraw()

    def _pan_press(self, ev) -> None:
        self._pan = (float(ev.x), self.x0, self.x1)

    def _pan_move(self, ev) -> None:
        if self._pan is None:
            return
        span = self._pan[2] - self._pan[1]
        de = -(float(ev.x) - self._pan[0]) / max(
            1.0, self._W - self._ml - self._mr) * span
        x0, x1 = self._pan[1] + de, self._pan[2] + de
        if x0 < self._x_full[0]:
            x1 += self._x_full[0] - x0
            x0 = self._x_full[0]
        if x1 > self._x_full[1]:
            x0 -= x1 - self._x_full[1]
            x1 = self._x_full[1]
        self.x0, self.x1 = x0, x1
        self.redraw()

    def _pan_release(self, _ev) -> None:
        self._pan = None

    def _reset_view(self) -> None:
        self.x0, self.x1 = self._x_full
        self.redraw()

    def _clear_marks(self) -> None:
        self.marks = {self.BG: [], self.SMP: []}
        self._update_status()
        self.redraw()

    # --- Kalibrieren ----------------------------------------------------------

    def _new_name(self) -> str:
        base = os.path.basename(self.sample)
        if base.lower().startswith("bgcal_"):
            return base              # schon einmal kalibriert - im Platz ueberschreiben
        return "bgCal_" + base

    def _calibrate(self) -> None:
        bg = sorted(self.marks[self.BG])
        smp = sorted(self.marks[self.SMP])
        n = self.n_marks
        if len(bg) != n or len(smp) != n:
            messagebox.showwarning(
                "Background calibration",
                f"Set {n} marks on EACH spectrum first:\n"
                "select 'Background' or 'Sample' above, then\n"
                "click the sharp anchor lines (e.g. K40 at 1460 keV or\n"
                "the Pb fluorescence around 72-88 keV).",
                parent=self.top)
            return
        if n == 2:
            m = bgcal_linear_map(bg, smp)
            if m is None:
                messagebox.showwarning(
                    "Background calibration",
                    "The two sample marks are too close together -\n"
                    "pick two lines further apart.", parent=self.top)
                return
            a, b = m
            if (not math.isfinite(a)) or (not math.isfinite(b)) or a <= 0:
                messagebox.showerror(
                    "Background calibration",
                    "The marks do not give a valid alignment\n"
                    "(check that each pair sits on one sharp line).",
                    parent=self.top)
                return
            coeffs: List[float] = [a, b]
            fit_desc = (f"Linear alignment of the sample axis:\n"
                        f"  E' = {a:.6f} * E {b:+.4f}")
        else:
            # 30.12.2026 (Nutzer-Wunsch): 3/4 Anker -> Polynom (Grad n-1)
            # EXAKT durch die Paare; Monotonie ueber den gesamten Sample-
            # Bereich pruefen (kein Zurueckknicken der Energieachse).
            coeffs = bgcal_poly_map(bg, smp)
            if coeffs is None or not all(math.isfinite(c) for c in coeffs):
                messagebox.showwarning(
                    "Background calibration",
                    "The sample marks are too close together -\n"
                    "pick lines further apart.", parent=self.top)
                return
            if not bgcal_poly_monotonic(coeffs, self._s_e[0], self._s_e[-1]):
                messagebox.showerror(
                    "Background calibration",
                    "This polynomial turns around inside the spectrum "
                    "range -\nthe energy axis would fold onto itself.\n"
                    "Pick anchors further apart, or use fewer marks.",
                    parent=self.top)
                return
            fit_desc = (f"Polynomial alignment of the sample axis "
                        f"(degree {n - 1}, exact through {n} anchors):\n"
                        f"  {bgcal_poly_str(coeffs)}")
        new_path = os.path.join(INPUT_DIR, self._new_name())
        if not messagebox.askyesno(
                "Calibrate sample -> background?",
                f"{fit_desc}\n\n"
                "CAUTION: the sample RAW DATA is rewritten.\n"
                f"The aligned file will be saved as:\n"
                f"  {os.path.basename(new_path)}\n"
                "(the original sample file is renamed).\n\n"
                "Continue?",
                parent=self.top):
            return
        try:
            bgcal_write_aligned(self._s_rows, new_path, coeffs)
        except OSError as exc:
            messagebox.showerror(
                "Background calibration",
                f"The aligned file could not be written:\n{exc}",
                parent=self.top)
            return
        if os.path.realpath(new_path) != os.path.realpath(self.sample):
            try:
                # Umbenennen-Bediutung: das Original gibt die Sample-Rolle ab.
                os.remove(self.sample)
            except OSError as exc:
                messagebox.showwarning(
                    "Background calibration",
                    f"The aligned file was written, but the original\n"
                    f"'{os.path.basename(self.sample)}' could not be "
                    f"removed:\n{exc}\n"
                    "Please delete it manually so the app uses the "
                    "new file.", parent=self.top)
        self.top.destroy()
        try:
            self.parent._bgcal_reload(new_path, self.background)
        except Exception:
            messagebox.showinfo(
                "Background calibration",
                "The aligned sample was written, but the open\n"
                "interactive window could not reload the net spectrum.",
                parent=self.gui.root)


def main() -> None:
    app = GammaGui()
    app.run()


if __name__ == "__main__":
    main()
