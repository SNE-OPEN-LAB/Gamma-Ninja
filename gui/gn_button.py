"""gn_button.py - the app's rounded button (GNButton).

25.12.2026: aus hard_subtract_gui.py extrahiert, damit das
Kalkulator-Fenster (calculator_window.py) denselben Button nutzen kann,
ohne einen Zirkel-Import zu bekommen. Theme-unabhaengig (macOS und
Windows gleich), runde Ecken, Breite koppelt exakt an die gemessene
Textlaenge (fett), Form global 15 % groesser als die alten ttk-Buttons.
"""
from __future__ import annotations

import math
import tkinter as tk
import weakref
from typing import List, Optional


_GN_FONT = None
# 25.12.2026 (Nutzer-Wunsch): Buttons global 15 % groesser (Polster 12*1.15
# ~= 14) und die Umrandung etwas dicker.
_GN_PAD_X = 14      # horizontaler Polster pro Seite (Textpolster)
_GN_SCALE = 1.15    # Gesamtgroesse der Button-Form

# 26.12.2026 (Nutzer-Bug, Windows + macOS): Ein tk.Canvas malt seinen
# EIGENEN Hintergrund um die runde Kontur herum. Der Tk-Standard ist
# "systemWindowBody" - auf Windows weislich, auf macOS (Dark Mode)
# dunkelgrau: das Ergebnis war ein viereckiger, haesslicher Rand um jeden
# runden Button. Fix: Der Button-Hintergrund folgt der GUI-Palette
# (gn_set_theme_background, aufgerufen aus _apply_theme); Fallback ohne
# Theme-Hook: die Farbe des naechsten Vorfahren mit eigener Hintergrund-
# farbe. Live-Buttons werden beim Theme-Wechsel nachgefaerbt.
_GN_THEME_BG: Optional[str] = None
_GN_LIVE: "weakref.WeakSet[GNButton]" = weakref.WeakSet()


def gn_set_theme_background(color: Optional[str]) -> None:
    """Theme-Hook: setzt die Hintergrundfarbe ALLER GNButtons (bestehende
    und kuenftige) auf die aktuelle Panel-Farbe. Wird vom GUI-Theme
    (_apply_theme) und vom Kalkulator-Fenster aufgerufen - damit bleibt
    der Bereich um den runden Button in jedem Modus (hell/dunkel/matrix)
    und in jedem Fenster randlos."""
    global _GN_THEME_BG
    _GN_THEME_BG = str(color) if color else None
    for _b in list(_GN_LIVE):
        try:
            if _GN_THEME_BG:
                _b.configure(background=_GN_THEME_BG)
            _b._draw()
        except Exception:
            pass


def _gn_master_bg(master) -> str:
    """Fallback ohne Theme-Hook: sucht den naechsten Vorfahren mit eigener
    Hintergrundfarbe. tk-Widgets haben "bg"; ttk-Frames kennen die Option
    nicht (TclError) - dann laeuft die Suche weiter nach oben."""
    _m = master
    while _m is not None:
        for _opt in ("bg", "background"):
            try:
                _v = _m.cget(_opt)
            except tk.TclError:
                continue
            if _v:
                return str(_v)
        _m = getattr(_m, "master", None)
    return ""


def _gn_font():
    """Font fuer die gemessenen GNButton-Textbreiten (lazy, weil Tk erst mit
    dem Root-Widget bereit ist). 25.12.2026 (Nutzer-Wunsch): FETT - die
    Messung muss die Fettschrift abbilden, damit die Breite weiter exakt am
    Text koppelt."""
    global _GN_FONT
    if _GN_FONT is None:
        import tkinter.font as _tkfont
        _GN_FONT = _tkfont.Font(family="Helvetica", size=9, weight="bold")
    return _GN_FONT


class GNButton(tk.Canvas):
    """25.12.2026 (Nutzer-Wunsch): eigener Button mit ABGERUNDETEN Ecken -
    unabhaengig vom OS-Theme (auf macOS und Windows gleiches Aussehen). Die
    ttk-Buttons sind viereckig und wirken klobig; dieser Button zeichnet
    runde Kontur + Label selbst (Canvas), mit Hover- und Disabled-Zustand."""

    GN_BUTTON = True

    _FACE = "#3a3a3a"
    _FACE_HOVER = "#4c4c4c"
    _FACE_DISABLED = "#2d2d2d"
    _TEXT = "#e8e8e8"
    _TEXT_DISABLED = "#8a8a8a"
    _BORDER = "#6a6a6a"
    _RADIUS = 9
    _H = 30          # 26 * 1.15 (Nutzer-Wunsch: Buttons 15 % groesser)

    def __init__(self, master, text: str = "", command=None, width=None,
                 state: str = "normal", **kw) -> None:
        # 26.12.2026 (Nutzer-Bug): Hintergrund = Theme-Farbe (gn_set_theme_
        # background) oder die Farbe des Vorfahren - NIE der Tk-Standard
        # (systemWindowBody), der als rechteckiger Rand um den runden
        # Button auffiel (weiss auf Windows, dunkelgrau auf macOS).
        self._bg = _GN_THEME_BG or _gn_master_bg(master)
        _init_kw = {"highlightthickness": 0, "bd": 0}
        if self._bg:
            _init_kw["background"] = self._bg
        _init_kw.update(kw)
        super().__init__(master, **_init_kw)
        _GN_LIVE.add(self)
        self._cmd = command
        self._text = text
        self._state = state
        self._w_chars = width
        self._hover = False
        self.configure(width=self._calc_w(), height=self._H)
        self.bind("<Button-1>", self._on_click)
        self.bind("<Enter>", self._on_enter)
        self.bind("<Leave>", self._on_leave)
        self._draw()

    # -- helpers ----------------------------------------------------------
    def _calc_w(self) -> int:
        # 25.12.2026 (Nutzer-Wunsch): die horizontale Laenge koppelt GENAU an
        # die gemessene Textlaenge (Font-Metriken) plus kurzen Polster -
        # nicht mehr an das width=-Parameter-Zeichenmass (das sprengte das
        # Verhaeltnis, z. B. "Add" mit width=6 wurde doppelt so breit wie
        # sein Text). 25.12.2026 (Nutzer-Wunsch): die Form ist global 15 %
        # groesser - der Text-Anteil wird mit demselben Faktor skaliert
        # (die Schrift selbst bleibt Groesse 9, nur die Flaeche waechst).
        return (int(_gn_font().measure(self._text) * _GN_SCALE)
                + 2 * _GN_PAD_X)

    def _rounded_pts(self, x0, y0, x1, y1, r):
        pts: List[float] = []
        corners = ((x1 - r, y0 + r, -90), (x1 - r, y1 - r, 0),
                   (x0 + r, y1 - r, 90), (x0 + r, y0 + r, 180))
        for cx, cy, a0 in corners:
            for i in range(9):
                a = math.radians(a0 + i * 90.0 / 8.0)
                pts.extend((cx + r * math.cos(a), cy + r * math.sin(a)))
        return pts

    def _draw(self) -> None:
        c = self
        c.delete("all")
        w = int(c.winfo_width() or 0)
        h = int(c.winfo_height() or 0)
        if w <= 2 or h <= 2:
            w, h = self._calc_w(), self._H
        if self._state == "disabled":
            face, txt = self._FACE_DISABLED, self._TEXT_DISABLED
        else:
            face = self._FACE_HOVER if self._hover else self._FACE
            txt = self._TEXT
        # 25.12.2026 (Nutzer-Wunsch): Umrandung etwas dicker (width 2).
        c.create_polygon(self._rounded_pts(1, 1, w - 1, h - 1, self._RADIUS),
                         fill=face, outline=self._BORDER, width=2)
        # 25.12.2026 (Nutzer-Wunsch): die Buttonschrift FETT
        c.create_text(w / 2.0, h / 2.0, text=self._text, fill=txt,
                      font=("Helvetica", 9, "bold"))

    def _on_click(self, _ev) -> None:
        if self._state == "normal" and self._cmd is not None:
            self._cmd()

    def _on_enter(self, _ev) -> None:
        if self._state == "normal":
            self._hover = True
            self._draw()

    def _on_leave(self, _ev) -> None:
        self._hover = False
        self._draw()

    # -- kleine ttk.Button-API (fuer die bestehenden Aufrufer) ------------
    def configure(self, cnf=None, **kw):
        cnf = dict(cnf or {})
        cnf.update(kw)
        rest = {}
        changed = False
        for k in ("text", "state", "command", "width"):
            if k in cnf:
                v = cnf.pop(k)
                if k == "command":
                    self._cmd = v
                elif k == "text":
                    self._text = str(v)
                    changed = True
                elif k == "state":
                    self._state = str(v)
                    changed = True
                elif k == "width":
                    # Breite koppelt an den Text (siehe _calc_w) - das
                    # Zeichenmass des Aufrufers ist nur noch Deko.
                    self._w_chars = v
        if cnf:
            rest = cnf
        if rest:
            super().configure(**rest)
        # Breite koppelt exakt an die (ggf. neue) Textlaenge - immer, damit
        # auch der erste configure(width=...) im __init__ wirkt.
        super().configure(width=self._calc_w())
        if changed:
            self._draw()

    def cget(self, key: str):
        if key == "text":
            return self._text
        if key == "state":
            return self._state
        if key == "command":
            return self._cmd
        return super().cget(key)
