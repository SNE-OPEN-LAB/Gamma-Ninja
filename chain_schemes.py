#!/usr/bin/env python3
"""Zerfallsreihen-Schema als PDF-Seite fuer Gamma-Ninja (net.pdf).

Eine Seite pro gewaehlter Zerfallsreihe, direkt nach den Spektrum-Seiten:
der DOMINANTE Weg der Kette (auch die Nuklide ohne eigene Gamma-Linien), als Kaesten
mit Name und Halbwertszeit. Pfeile wie in den Vorlagen aus Schemes/:

  alpha     = diagonaler Pfeil nach rechts unten  (A -4, Z -2)
  beta-     = senkrechter Pfeil nach oben         (Z +1, A gleich)
  IT        = Isomerie-Uebergang (rot gestrichelt)
  selten    = grauer gestrichelter Pfeil mit Prozentangabe am Ast

In den Kaesten steht NUR der Nuklidname und die Halbwertszeit - keine
Gamma-Energien und kein Wort 'gamma'. Das Schema zeigt ausschliesslich den
Weg von der Mutter bis zum stabilen Endglied.

Markierung der Gamma-aktiven Nuklide ('leuchtende' Umrandung):
  goldener Kasten mit Halo  -> genau die Nuklide, deren Gamma-Linien die
      Auswertung in der gewaehlten Variante verwendet (Engine: DECAY_CHAINS).
  duenne turquoise Umrandung -> Kettenglied strahlt Gammas, aber die Linien-
      liste der gewaehlten Variante enthaelt sie nicht.
  grauer gestrichelter Kasten -> in dieser Probenvariante nicht vorhanden
      (nur bei 'chem-sptd').

Pfeile werden selbst gezeichnet (Schaft + gefuellter Kopf), damit auch die
kurzen senkrechten beta-Pfeile eindeutig als Pfeile zu sehen sind.

Der Datenbestand der Ketten (Nuklide, Halbwertszeiten, Zerfallsarten,
Zweigungsverhaeltnisse) steht in diesem Modul und beruht auf ausgewerteten
NuDat/NNDC-Werten; die Gamma-Linien selbst kommen von hard_subtract.py, damit
Diagramm und Auswertung garantiert dieselben Linien zeigen.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Ketten-Daten: Name -> (Massenzahl A, Kernladungszahl Z, Halbwertszeit,
# Gamma-Emission ja/nein, stabil). Reihenfolge = Hauptast, dann Nebenaeste.
# ---------------------------------------------------------------------------

CHAIN_SCHEMES: Dict[str, Dict[str, object]] = {
    # Uran-Radium-Reihe (4n+2)
    "u238": {
        "series_en": "uranium-radium series (U-238, 4n+2)",
        "head": "U238",
        "end_en": "stable end member: Pb-206",
        "nodes": {
            "U238": (238, 92, "4.47e+9 y", False, False),
            "Th234": (234, 90, "24.10 d", True, False),
            "Pa234m": (234, 91, "1.17 min", True, False),
            "Pa234": (234, 91, "6.70 h", True, False),
            "U234": (234, 92, "2.46e+5 y", False, False),
            "Th230": (230, 90, "7.54e+4 y", False, False),
            "Ra226": (226, 88, "1600 y", True, False),
            "Rn222": (222, 86, "3.82 d", False, False),
            "Po218": (218, 84, "3.10 min", False, False),
            "At218": (218, 85, "1.50 s", False, False),
            "Rn218": (218, 86, "35 ms", False, False),
            "Pb214": (214, 82, "26.8 min", True, False),
            "Bi214": (214, 83, "19.9 min", True, False),
            "Po214": (214, 84, "164 us", False, False),
            "Pb210": (210, 82, "22.20 y", True, False),
            "Bi210": (210, 83, "5.01 d", True, False),
            "Po210": (210, 84, "138.4 d", False, False),
            "Tl210": (210, 81, "1.30 min", False, False),
            "Tl206": (206, 81, "4.20 min", False, False),
            "Pb206": (206, 82, "stable", False, True),
        },
        "links": [
            ("U238", "Th234", "alpha", None, False),
            ("Th234", "Pa234m", "beta", None, False),
            ("Pa234m", "U234", "beta", "99.8 %", False),
            ("Pa234m", "Pa234", "it", "0.16 %", True),
            ("Pa234", "U234", "beta", None, False),
            ("U234", "Th230", "alpha", None, False),
            ("Th230", "Ra226", "alpha", None, False),
            ("Ra226", "Rn222", "alpha", None, False),
            ("Rn222", "Po218", "alpha", None, False),
            ("Po218", "Pb214", "alpha", "99.98 %", False),
            ("Po218", "At218", "beta", "0.02 %", True),
            ("At218", "Bi214", "alpha", "99.9 %", False),
            ("At218", "Rn218", "beta", "0.1 %", True),
            ("Rn218", "Po214", "alpha", None, False),
            ("Pb214", "Bi214", "beta", None, False),
            ("Bi214", "Po214", "beta", "99.998 %", False),
            ("Bi214", "Tl210", "alpha", "0.002 %", True),
            ("Po214", "Pb210", "alpha", None, False),
            ("Tl210", "Pb210", "beta", None, False),
            ("Pb210", "Bi210", "beta", None, False),
            ("Bi210", "Po210", "beta", "99.9999 %", False),
            ("Bi210", "Tl206", "alpha", "1e-4 %", True),
            ("Po210", "Pb206", "alpha", None, False),
            ("Tl206", "Pb206", "beta", None, False),
        ],
        "variant_notes": {
            "sec": ("secular equilibrium: every member of the chain is present "
                    "with the activity of U-238 (parent far longer-lived than "
                    "each daughter)"),
            "chemsptd": ("chemically separated uranium: only the direct "
                    "daughters of U-238 have grown back - dimmed members are "
                    "absent from the sample"),
        },
        "variant_absent": {
            "chemsptd": ["Th230", "Ra226", "Rn222", "Po218", "At218", "Rn218",
                    "Pb214", "Bi214", "Po214", "Pb210", "Bi210", "Po210",
                    "Tl210", "Tl206"],
        },
        # Muss-Linien der Variante (Auto Detect, V0.19). Eine Kette ist ihre
        # Linien-Serie: fehlt eine dieser Linien im Spektrum KOMPLETT (kein
        # Maximum des Inventars in ihrer Nachbarschaft), kann diese Variante die
        # Reihe nicht sein - sie wird mit Note 0 ausgeschlossen. Bewusst eine
        # Anwesenheits-Pruefung und kein Intensitaets-Vergleich: die relativen
        # Amplituden der Schemata sind relativ, in NaI- und CsI-Detektoren faellt
        # die gezeigte Intensitaet mit der Energie. Das gemeinsame U-238+U-235-
        # Muster ueberimmt die Muss-Linien beider Haelften (Engine: chain_must_lines).
        "variant_must": {
            "sec": [("Pb214", 242.00), ("Pb214", 295.24), ("Bi214", 609.31)],
            "chemsptd": [("Th234", 63.29), ("Th234", 92.38)],
        },
    },
    # Actinium-Reihe (4n+3)
    "u235": {
        "series_en": "actinium series (U-235, 4n+3)",
        "head": "U235",
        "end_en": "stable end member: Pb-207",
        "nodes": {
            "U235": (235, 92, "7.04e+8 y", True, False),
            "Th231": (231, 90, "25.52 h", True, False),   # A=231 (alpha-Tochter von U-235): die Spalte von Pa231, nicht die von U235
            "Pa231": (231, 91, "3.28e+4 y", True, False),
            "Ac227": (227, 89, "21.77 y", True, False),
            "Th227": (227, 90, "18.72 d", True, False),
            "Fr223": (223, 87, "22.0 min", False, False),
            "Ra223": (223, 88, "11.43 d", True, False),
            "Rn219": (219, 86, "3.96 s", True, False),
            "Po215": (215, 84, "1.78 ms", False, False),
            "Pb211": (211, 82, "36.1 min", True, False),
            "Bi211": (211, 83, "2.14 min", True, False),
            "Po211": (211, 84, "0.52 s", False, False),
            "Tl207": (207, 81, "4.77 min", False, False),
            "Pb207": (207, 82, "stable", False, True),
        },
        "links": [
            ("U235", "Th231", "alpha", None, False),
            ("Th231", "Pa231", "beta", None, False),
            ("Pa231", "Ac227", "alpha", None, False),
            ("Ac227", "Th227", "beta", "98.6 %", False),
            ("Ac227", "Fr223", "alpha", "1.4 %", True),
            ("Th227", "Ra223", "alpha", None, False),
            ("Fr223", "Ra223", "beta", None, False),
            ("Ra223", "Rn219", "alpha", None, False),
            ("Rn219", "Po215", "alpha", None, False),
            ("Po215", "Pb211", "alpha", None, False),
            ("Pb211", "Bi211", "beta", None, False),
            ("Bi211", "Tl207", "alpha", "99.7 %", False),
            ("Bi211", "Po211", "beta", "0.28 %", True),
            ("Po211", "Pb207", "alpha", None, False),
            ("Tl207", "Pb207", "beta", None, False),
        ],
        "variant_notes": {
            "sec": ("secular equilibrium: every member of the chain is present "
                    "with the activity of U-235"),
            "chemsptd": ("chemically separated uranium: U-235 and its "
                    "direct daughter Th-231 appear - dimmed members are absent "
                    "from the sample"),
        },
        "variant_absent": {
            "chemsptd": ["Ac227", "Th227", "Fr223", "Ra223", "Rn219", "Po215",
                    "Pb211", "Bi211", "Po211", "Tl207"],
        },
        # Muss-Linien (siehe u238 oben): Ra-223 83,8 keV ist die starke Linie des
        # Anfangs dieser Serie, U-235 185,7 keV ihre eigene - beide müssen da sein.
        "variant_must": {
            "sec": [("Ra223", 83.79), ("U235", 185.71)],
            "chemsptd": [("U235", 185.71)],
        },
    },
    # Thorium-Reihe (4n)
    "th232": {
        "series_en": "thorium series (Th-232, 4n)",
        "head": "Th232",
        "end_en": "stable end member: Pb-208",
        "nodes": {
            "Th232": (232, 90, "1.40e+10 y", False, False),
            "Ra228": (228, 88, "5.75 y", True, False),
            "Ac228": (228, 89, "6.15 h", True, False),
            "Th228": (228, 90, "1.91 y", True, False),
            "Ra224": (224, 88, "3.63 d", True, False),
            "Rn220": (220, 86, "55.3 s", False, False),
            "Po216": (216, 84, "0.145 s", False, False),
            "Pb212": (212, 82, "10.64 h", True, False),
            "Bi212": (212, 83, "60.6 min", True, False),
            "Po212": (212, 84, "0.30 us", False, False),
            "Tl208": (208, 81, "3.05 min", True, False),
            "Pb208": (208, 82, "stable", False, True),
        },
        "links": [
            ("Th232", "Ra228", "alpha", None, False),
            ("Ra228", "Ac228", "beta", None, False),
            ("Ac228", "Th228", "beta", None, False),
            ("Th228", "Ra224", "alpha", None, False),
            ("Ra224", "Rn220", "alpha", None, False),
            ("Rn220", "Po216", "alpha", None, False),
            ("Po216", "Pb212", "alpha", None, False),
            ("Pb212", "Bi212", "beta", None, False),
            ("Bi212", "Po212", "beta", "64 %", False),
            ("Bi212", "Tl208", "alpha", "36 %", False),
            ("Po212", "Pb208", "alpha", None, False),
            ("Tl208", "Pb208", "beta", None, False),
        ],
        "variant_notes": {
            "default": ("thorium series in natural thorium: Th-232 and all "
                        "daughters are in secular equilibrium, so Ac-228, Pb-212, "
                        "Bi-212 and Tl-208 all show up at once"),
        },
        "variant_absent": {},
        # Muss-Linien (siehe u238 oben): Pb-212 238,6 keV und Tl-208 583,2 keV sind
        # die beiden starken Linien, die eine NatTh-Probe nie verbergen kann.
        "variant_must": {
            "default": [("Pb212", 238.63), ("Tl208", 583.19)],
        },
    },
}


# ---------------------------------------------------------------------------
# Farben (hell / dunkel, passend zu hard_subtract.py --dark)
# ---------------------------------------------------------------------------

PALETTE_LIGHT: Dict[str, object] = {
    "title": "#111111",
    "sub": "#444444",
    "axis": "#333333",
    "box_fill": "#f5f5f7",
    "box_edge": "#3d3d3d",
    "text": "#111111",
    "sub_text": "#4a4a4a",
    "alpha_arrow": "#1f1f1f",
    "beta_arrow": "#1a4a8a",
    "it_arrow": "#8a1c1c",
    "rare_arrow": "#6e6e6e",
    "rare_label": "#111111",
    "gamma_text": "#8a4b00",
    "fit_fill": "#fff1d6",
    "fit_edge": "#c07f10",
    "fit_halo": ["#ffd9a0", "#ffcf86", "#ffc772"],
    "fit_halo_alpha": [0.34, 0.22, 0.12],
    "gamma_only_edge": "#2f7d68",
    "gamma_only_fill": "#f2faf7",
    "absent_edge": "#a8a8a8",
    "absent_fill": "#fbfbfb",
    "absent_text": "#9a9a9a",
    "legend": "#555555",
}

PALETTE_DARK: Dict[str, object] = {
    "title": "#ffffff",
    "sub": "#cfcfcf",
    "axis": "#d0d0d0",
    "box_fill": "#191919",
    "box_edge": "#c8c8c8",
    "text": "#ffffff",
    "sub_text": "#c6c6c6",
    "alpha_arrow": "#e8e8e8",
    "beta_arrow": "#8ab4ff",
    "it_arrow": "#ff8a8a",
    "rare_arrow": "#a8a8a8",
    "rare_label": "#ffffff",
    "gamma_text": "#ffb066",
    "fit_fill": "#2b2008",
    "fit_edge": "#ffcf7a",
    "fit_halo": ["#ffcf7a", "#ffcf7a", "#ffcf7a"],
    "fit_halo_alpha": [0.30, 0.20, 0.11],
    "gamma_only_edge": "#6fd6c0",
    "gamma_only_fill": "#10201c",
    "absent_edge": "#5a5a5a",
    "absent_fill": "#101010",
    "absent_text": "#7c7c7c",
    "legend": "#c8c8c8",
}

MODE_GLYPH = {"alpha": "\u03b1", "beta": "beta-", "it": "IT"}


def has_scheme(chain_key: str) -> bool:
    """True, wenn fuer diese Engine-Kette ein Schema gezeichnet werden kann."""
    return str(chain_key or "").strip().lower() in CHAIN_SCHEMES


def scheme_series_label(chain_key: str) -> str:
    scheme = CHAIN_SCHEMES.get(str(chain_key or "").strip().lower())
    return str(scheme["series_en"]) if scheme else ""


def _est_width(text: str, fontsize: float, bold: bool = False) -> float:
    """Grobe Textbreite in pt (matplotlib DejaVu Sans, mittlere Breite)."""
    factor = 0.66 if bold else 0.58
    return len(str(text)) * fontsize * factor


def _fit_text(text: str, max_w: float, base_fs: float,
              min_fs: float = 4.8, bold: bool = False) -> Tuple[str, float]:
    """Text in max_w bringen: erst Schrift kleiner, dann mit '...' kuerzen."""
    fs = base_fs
    while fs > min_fs and _est_width(text, fs, bold) > max_w:
        fs -= 0.2
    if _est_width(text, fs, bold) <= max_w:
        return str(text), fs
    keep = max(4, int(max_w / (fs * (0.66 if bold else 0.58))) - 1)
    return str(text)[:keep] + "...", fs


# ---------------------------------------------------------------------------
# Schema-Seite zeichnen
# ---------------------------------------------------------------------------



def save_chain_scheme_page(
    chain_key: str,
    variant: str = "",
    *,
    pdf_pages: Optional[object] = None,
    out_path: Optional[str] = None,
    width: int = 1200,
    height: int = 650,
    dpi: int = 100,
    dark: bool = False,
    highlight: Optional[Dict[str, object]] = None,
    strongest_lines: Optional[Dict[str, Tuple[float, float]]] = None,
    series_label: str = "",
    variant_label: str = "",
) -> int:
    """Zeichnet den dominanten Weg der Zerfallsreihe als eine Seite.

    pdf_pages       matplotlib-PdfPages -> Seite haengt sich ans PDF.
    out_path        sonst: PNG-/SVG-Datei.
    highlight       {Nuklidname klein: True} = Nuklide, deren Gamma-Linien die
                    Auswertung verwendet (leuchtende Umrandung).
    strongest_lines wird angenommen, aber NICHT mehr dargestellt (nur zur
                    Kompatibilitaet mit den Aufrufern; die Kaesten zeigen
                    ausschliesslich Name + Halbwertszeit).
    Gibt 1 zurueck, wenn eine Seite geschrieben wurde, sonst 0.
    """
    scheme = CHAIN_SCHEMES.get(str(chain_key or "").strip().lower())
    if scheme is None:
        return 0
    if pdf_pages is None and not out_path:
        return 0
    try:
        from matplotlib.figure import Figure
        from matplotlib.lines import Line2D
        from matplotlib.patches import FancyBboxPatch, Polygon
    except Exception:
        return 0

    pal: Dict[str, object] = dict(PALETTE_DARK if dark else PALETTE_LIGHT)
    nodes: Dict[str, Tuple[int, int, str, bool, bool]] = dict(scheme["nodes"])  # type: ignore[arg-type]
    links: List[Tuple[str, str, str, Optional[str], bool]] = list(scheme["links"])  # type: ignore[arg-type]
    variant_notes: Dict[str, str] = dict(scheme["variant_notes"])  # type: ignore[arg-type]
    variant_absent: Dict[str, List[str]] = {
        str(k): [str(n) for n in v]
        for k, v in dict(scheme["variant_absent"]).items()  # type: ignore[union-attr]
    }
    fitted = {str(k).lower(): True for k in dict(highlight or {})}
    absent = {n.lower() for n in variant_absent.get(str(variant or ""), [])}

    fig_w = max(6.0, float(width) / 100.0)
    fig_h = max(4.0, float(height) / 100.0)
    W = fig_w * 72.0
    H = fig_h * 72.0
    fig = Figure(figsize=(fig_w, fig_h), dpi=int(dpi))
    page_bg = "#000000" if dark else "#ffffff"
    fig.patch.set_facecolor(page_bg)
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W)
    ax.set_ylim(0.0, H)
    ax.axis("off")

    # --- Kopf -------------------------------------------------------------
    series = str(series_label or scheme["series_en"])
    vlabel = str(variant_label or "")
    note = str(variant_notes.get(str(variant or ""), "")) or ""
    title = f"Decay chain scheme: {series}" + (f"  [{vlabel}]" if vlabel else "")
    title, title_fs = _fit_text(title, W - 40.0, 10.5, min_fs=8.0, bold=True)
    sub = ("dominant chain, also nuclides without own gamma lines  |  name and "
           "half-life in the box  |  " + str(scheme["end_en"]))
    sub, sub_fs = _fit_text(sub, W - 44.0, 7.6, min_fs=5.8)
    note_fs = 7.2
    note_txt = ""
    if note:
        note_txt = note if len(note) < 165 else note[:162] + "..."

    # Kopf = mittiger Block aus Titel, Unterzeile und Varianten-Notiz. Die
    # Kopfhohe head_h bestimmt, wo die oberste Kaestenreihe beginnt
    # (grid_top = H - head_h); head_clear ist die Luft zur untersten Kopfzeile.
    # Der Titel ist bewusst eine Stufe kleiner (10.5 statt 12.5 pt): so bleibt der
    # Block kompakt und die lange U238-/U235-Kette ragt nicht mehr in ihn hinein.
    head_clear = 16.0                     # Luft zwischen Kopfzeile und erstem Kaesten
    note_fs_w = note_fs if note_txt else 0.0
    note_gap = 3.0 if note_txt else 0.0
    head_top = H - 12.0
    sub_y = head_top - (title_fs + 3.5)
    note_y = sub_y - (sub_fs + 3.0)
    head_h = 12.0 + title_fs + 3.5 + sub_fs + note_gap + note_fs_w + head_clear + 2.0
    grid_top = H - head_h

    # --- Gitter: Spalte = Massenzahl (alpha = eine Spalte weiter), Zeile = Z --
    a_max = max(v[0] for v in nodes.values())
    z_min = min(v[1] for v in nodes.values())
    col_of = {n: (a_max - nodes[n][0]) // 4 for n in nodes}
    row_of = {n: nodes[n][1] - z_min for n in nodes}
    cols = sorted(set(col_of.values()))
    rows = sorted(set(row_of.values()))
    n_cols = max(1, len(cols))
    n_rows = max(1, len(rows))

    cell_members: Dict[Tuple[int, int], List[str]] = {}
    for n in nodes:
        cell_members.setdefault((col_of[n], row_of[n]), []).append(n)
    row_cells: Dict[int, List[int]] = {}
    for (col, row) in cell_members:
        row_cells.setdefault(row, []).append(col)

    # --- Flaelche einteilen ----------------------------------------------
    left_res, right_res = 58.0, 26.0
    axis_h = 28.0                       # Achsenpfeile + Achsenbeschriftung
    legend_h = 14.0 + 10.5 * 2         # bis zu zwei Legendenzeilen
    avail_w = max(140.0, W - left_res - right_res)
    avail_h = max(140.0, H - head_h - axis_h - legend_h)

    row_span = max(1, rows[-1] - rows[0])
    col_span = max(1, cols[-1] - cols[0])

    # Zeilenabstand: die Kette spannt (row_span + 1) Zeilen including Kaestenhoehe.
    # arrow_gap = freier Lauf zwischen zwei Kaesten -> dort sitzt der Pfeil
    # (senkrechte beta-Pfeile brauchen diesen Platz, sonst bleibt nur ein Dreieck).
    arrow_gap = 13.0
    row_pitch = min(36.0, (avail_h + arrow_gap) / float(row_span + 1))
    row_pitch = max(18.0, row_pitch)
    box_h = max(14.0, min(row_pitch - arrow_gap, 26.0))

    # Spaltenabstand: erst ohne, dann mit dem Platzbedarf der Isomer-Zellen
    # (Isomer + Grundzustand stehen nebeneinander in derselben Zelle).
    col_pitch = min(avail_w / float(col_span), 2.6 * row_pitch, 94.0)
    box_w = max(34.0, min(col_pitch - 8.0, 84.0))
    pair_w = box_w
    pair_extra = 0.0
    for _round in range(4):
        new_pair_w, new_pair_extra = box_w, 0.0
        for (col, row), members in cell_members.items():
            if len(members) < 2:
                continue
            left_cols = [c for c in row_cells[row] if c < col]
            right_cols = [c for c in row_cells[row] if c > col]
            room_left = ((col - max(left_cols)) * col_pitch - box_w / 2.0 - 10.0
                         if left_cols else 0.6 * col_pitch)
            room_right = ((min(right_cols) - col) * col_pitch - box_w / 2.0 - 10.0
                          if right_cols else 0.6 * col_pitch)
            span_pair = max(56.0, room_left + room_right)
            new_pair_w = max(new_pair_w, min(span_pair / float(len(members)) - 6.0,
                                             box_w * 1.45))
            new_pair_extra = max(new_pair_extra, new_pair_w / 2.0 + 8.0)
        if abs(new_pair_extra - pair_extra) < 0.5:
            pair_w, pair_extra = new_pair_w, new_pair_extra
            break
        pair_w, pair_extra = new_pair_w, new_pair_extra
        col_pitch = max(34.0, min(col_pitch,
                                  (avail_w - box_w - 2.0 * pair_extra) / float(col_span)))
        box_w = max(34.0, min(col_pitch - 8.0, 84.0))
    if pair_extra == 0.0:
        pair_w = box_w

    span_x = col_span * col_pitch + box_w + 2.0 * pair_extra
    span_y = row_span * row_pitch + box_h
    origin_x = left_res + pair_extra + (avail_w - span_x) / 2.0 + box_w / 2.0
    origin_x = max(origin_x, left_res + pair_extra + box_w / 2.0)
    floor_y = legend_h + axis_h + box_h / 2.0 + 4.0
    origin_y = max(floor_y,
                   (H - head_h - box_h / 2.0) - row_span * row_pitch
                   - max(0.0, (avail_h - span_y) / 2.0))

    # --- Kopf zeichnen: Titel, Unterzeile und Notiz als mittiger Block -----------
    ax.text(W / 2.0, head_top, title, ha="center", va="top",
            fontsize=title_fs, fontweight="bold", color=str(pal["title"]))
    ax.text(W / 2.0, sub_y, sub, ha="center", va="top", fontsize=sub_fs,
            color=str(pal["sub"]))
    if note_txt:
        ax.text(W / 2.0, note_y, note_txt, ha="center", va="top",
                fontsize=note_fs, style="italic", color=str(pal["gamma_text"]))

    def center_of(name: str) -> Tuple[float, float]:
        col, row = col_of[name], row_of[name]
        x = origin_x + (col - cols[0]) * col_pitch
        members = cell_members[(col, row)]
        if len(members) > 1:
            idx = members.index(name)
            x += (idx - (len(members) - 1) / 2.0) * (pair_w + 14.0)
        y = origin_y + (row - rows[0]) * row_pitch
        return float(x), float(y)

    def edge_point(cx: float, cy: float, dx: float, dy: float,
                   w: float, h: float) -> Tuple[float, float]:
        """Schnittpunkt Strahl (cx,cy)+t*(dx,dy) mit Rand des Kastens."""
        norm = max(1e-6, (dx * dx + dy * dy) ** 0.5)
        ux, uy = dx / norm, dy / norm
        ts: List[float] = []
        if abs(ux) > 1e-9:
            ts.append((w / 2.0) / abs(ux))
        if abs(uy) > 1e-9:
            ts.append((h / 2.0) / abs(uy))
        t = min(ts) if ts else 0.0
        return cx + ux * t, cy + uy * t

    # Kaesten (zuerst rechnen, dann zeichnen: Pfeile brauchen die Groessen)
    box_size: Dict[str, Tuple[float, float]] = {}
    for name in nodes:
        members = cell_members[(col_of[name], row_of[name])]
        box_size[name] = (pair_w if len(members) > 1 else box_w, box_h)
    centers = {n: center_of(n) for n in nodes}

    def rect_of(name: str, pad: float = 2.0) -> Tuple[float, float, float, float]:
        cx, cy = centers[name]
        w, h = box_size[name]
        return cx - w / 2.0 - pad, cy - h / 2.0 - pad, cx + w / 2.0 + pad, cy + h / 2.0 + pad

    # --- Kaesten zeichnen --------------------------------------------------
    for name, (a_num, z_num, t_half, gamma_own, stable) in nodes.items():
        key = name.lower()
        cx, cy = centers[name]
        w, h = box_size[name]
        if key in fitted:
            for halo_col, halo_a, pad in zip(pal["fit_halo"], pal["fit_halo_alpha"],
                                             (11.0, 6.5, 2.5)):
                ax.add_patch(FancyBboxPatch(
                    (cx - w / 2.0 - pad, cy - h / 2.0 - pad), w + 2.0 * pad, h + 2.0 * pad,
                    boxstyle="round,pad=0,rounding_size=7",
                    facecolor=str(halo_col), edgecolor="none",
                    alpha=float(halo_a), zorder=2))
            ax.add_patch(FancyBboxPatch(
                (cx - w / 2.0, cy - h / 2.0), w, h,
                boxstyle="round,pad=0,rounding_size=4",
                facecolor=str(pal["fit_fill"]), edgecolor=str(pal["fit_edge"]),
                linewidth=1.5, zorder=4))
            tcol, scol = str(pal["text"]), str(pal["sub_text"])
        elif key in absent:
            ax.add_patch(FancyBboxPatch(
                (cx - w / 2.0, cy - h / 2.0), w, h,
                boxstyle="round,pad=0,rounding_size=4",
                facecolor=str(pal["absent_fill"]), edgecolor=str(pal["absent_edge"]),
                linewidth=0.9, linestyle=(0, (3.0, 2.5)), zorder=3))
            tcol, scol = str(pal["absent_text"]), str(pal["absent_text"])
        else:
            if gamma_own:
                fill, edge, lw = str(pal["gamma_only_fill"]), str(pal["gamma_only_edge"]), 1.2
            else:
                fill, edge, lw = str(pal["box_fill"]), str(pal["box_edge"]), 1.0
            ax.add_patch(FancyBboxPatch(
                (cx - w / 2.0, cy - h / 2.0), w, h,
                boxstyle="round,pad=0,rounding_size=4",
                facecolor=fill, edgecolor=edge, linewidth=lw, zorder=3))
            tcol, scol = str(pal["text"]), str(pal["sub_text"])

        label_txt, label_fs = _fit_text(name, w - 6.0, 9.0, min_fs=6.0, bold=True)
        info = "stable" if stable else t_half      # nur Name + Halbwertszeit
        info_txt, info_fs = _fit_text(info, w - 5.0, 6.4, min_fs=4.8)
        ax.text(cx, cy + h * 0.20, label_txt, ha="center", va="center",
                fontsize=label_fs, fontweight="bold", color=tcol, zorder=6)
        ax.text(cx, cy - h * 0.26, info_txt, ha="center", va="center",
                fontsize=info_fs, color=scol, zorder=6)

    # --- Pfeile -------------------------------------------------------------
    outgoing: Dict[str, int] = {}
    for parent, _c, _m, _b, _r in links:
        outgoing[parent] = outgoing.get(parent, 0) + 1

    def segment_blocks(parent: str, child: str) -> bool:
        """True, wenn die gerade Linie ein anderes Nuklid-Kaesten schneidet."""
        x1, y1 = centers[parent]
        x2, y2 = centers[child]
        rects = [rect_of(n, 1.0) for n in nodes if n not in (parent, child)]
        steps = 26
        for i in range(1, steps):
            t = i / float(steps)
            px, py = x1 + (x2 - x1) * t, y1 + (y2 - y1) * t
            for rx1, ry1, rx2, ry2 in rects:
                if rx1 <= px <= rx2 and ry1 <= py <= ry2:
                    return True
        return False

    # gesetzte Annotationsboxen: (l1, b1, l2, b2, pfeilberuehrungen)
    placed_labels: List[Tuple[float, float, float, float, int]] = []
    arrow_segments: List[Tuple[float, float, float, float]] = []
    # gezeichnete Pfeile mitsamt ihrem Lauf (Schaft + Spitze als Punktzug) -
    # die Fuehrungsstriche der Beschriftungen muenden exakt in diesen Lauf.
    drawn_arrows: List[Dict[str, object]] = []

    def segment_hits(l1: float, b1: float, l2: float, b2: float,
                     reach: float) -> int:
        """Wie viele schon gezeichneten Pfeillaufen beruehren dieses Rechteck
        (Berahrung = Abstand Laufstueck <-> Rechteck kleiner als reach)."""
        hits = 0
        for sx1, sy1, sx2, sy2 in arrow_segments:
            dx, dy = sx2 - sx1, sy2 - sy1
            seg_len = (dx * dx + dy * dy) ** 0.5
            if seg_len < 1e-6:
                near = min((sx1 - px) ** 2 + (sy1 - py) ** 2
                           for px in (l1, l2) for py in (b1, b2))
                if near < reach * reach:
                    hits += 1
                continue
            # kuerzester Abstand Rechteckecke/Laufkante zum Streckenzug (grob)
            pts = [(x, y) for x in (l1, l2) for y in (b1, b2)]
            pts += [(l1 + (l2 - l1) * f, (b1 + b2) / 2.0) for f in (0.25, 0.5, 0.75)]
            pts += [((l1 + l2) / 2.0, b1 + (b2 - b1) * f) for f in (0.25, 0.5, 0.75)]
            best = float("inf")
            for px, py in pts:
                t = max(0.0, min(1.0, ((px - sx1) * dx + (py - sy1) * dy) / (seg_len ** 2)))
                qx, qy = sx1 + dx * t, sy1 + dy * t
                best = min(best, (px - qx) ** 2 + (py - qy) ** 2)
            if best < reach * reach:
                hits += 1
        return hits

    def box_exit(ux_: float, uy_: float, hw: float, hh: float, limit: float) -> float:
        """Laenge bis zum Austritt eines Strahls (0,0)+t*(ux,uy) aus der Box
        [-hw,hw]x[-hh,hh]; ohne Austritt innerhalb `limit` wird limit zurueckgegeben."""
        best = limit
        if abs(ux_) > 1e-9:
            for sgn in (1.0, -1.0):
                t = (sgn * hw) / ux_
                if t <= 0.0 or t >= best:
                    continue
                if abs(uy_ * t) <= hh + 0.6:
                    best = t
        if abs(uy_) > 1e-9:
            for sgn in (1.0, -1.0):
                t = (sgn * hh) / uy_
                if t <= 0.0 or t >= best:
                    continue
                if abs(ux_ * t) <= hw + 0.6:
                    best = t
        return best

    def label_spot(parent: str, child: str, text: str,
                   polyline: Optional[Sequence[Tuple[float, float]]] = None
                   ) -> Tuple[float, float, int, int, float, Optional[Tuple[float, float]]]:
        """Platz fuer die Ast-Beschriftung. Erste Regel: die Annotationsbox darf
        KEINEN Schema-Kasten und keine andere Annotationsbox beruehren - wenn in
        Pfeilnaenge nichts frei ist, wird sie weiter raus ins leere Feld gesetzt.
        Zweite Regel: der zugehoerige Fuehrungsstrich endet auf dem echten
        Pfeillauf (polyline = Schaft + Spitze dieses Astes) und ruehrt unterwegs
        keine Kaesten an.
        Gibt (x, y, kaesten, pfeile, abstand_zum_pfeil, auflagepunkt) zurueck."""
        x1, y1 = centers[parent]
        x2, y2 = centers[child]
        dx, dy = x2 - x1, y2 - y1
        norm = max(1e-6, (dx * dx + dy * dy) ** 0.5)
        px_, py_ = -dy / norm, dx / norm
        tw = _est_width(text, 5.6) + 8.0
        half_h = 4.6 + 2.2                    # Box incl. Hinterlegungsinsel
        # Hindernisse: alle Kaesten (auch die beiden des Astes) + bereits
        # gesetzte Annotationsboxen.
        rects = [rect_of(n, 3.2) for n in nodes]
        rects += [r[:4] for r in placed_labels]

        def free(l1: float, b1: float, l2: float, b2: float) -> bool:
            for rx1, ry1, rx2, ry2 in rects:
                if (abs((l1 + l2) / 2.0 - (rx1 + rx2) / 2.0) > (l2 - l1 + rx2 - rx1) / 2.0 + 1.0
                        or abs((b1 + b2) / 2.0 - (ry1 + ry2) / 2.0) > (b2 - b1 + ry2 - ry1) / 2.0 + 1.0):
                    continue
                if l1 <= rx2 and l2 >= rx1 and b1 <= ry2 and b2 >= ry1:
                    return False
            return True

        # Der Lauf des zugehoerigen Pfeils (Schaft + Spitze, bei gekruemmten
        # Aesten die Kurve): kuerzester Punkt darauf, gemessen vom Punkt P.
        pts_ref: List[Tuple[float, float]] = list(polyline) if polyline else [(x1, y1), (x2, y2)]
        cum_ref: List[float] = [0.0]
        for i in range(1, len(pts_ref)):
            cum_ref.append(cum_ref[-1] + ((pts_ref[i][0] - pts_ref[i - 1][0]) ** 2
                                          + (pts_ref[i][1] - pts_ref[i - 1][1]) ** 2) ** 0.5)
        run_len = max(1e-6, cum_ref[-1])

        def on_shaft(cx: float, cy: float) -> Tuple[float, float, float, float]:
            """(abstand, aufiegelpunkt, bogenlaenge dieses Punktes, laenge)"""
            best_d, best_pt, best_s = float("inf"), pts_ref[0], 0.0
            for i in range(1, len(pts_ref)):
                ax_, ay_ = pts_ref[i - 1]
                bx_, by_ = pts_ref[i]
                vx, vy = bx_ - ax_, by_ - ay_
                seg2 = max(1e-9, vx * vx + vy * vy)
                t = max(0.0, min(1.0, ((cx - ax_) * vx + (cy - ay_) * vy) / seg2))
                qx, qy = ax_ + vx * t, ay_ + vy * t
                d2 = (cx - qx) ** 2 + (cy - qy) ** 2
                if d2 < best_d:
                    best_d, best_pt = d2, (qx, qy)
                    best_s = cum_ref[i - 1] + (seg2 ** 0.5) * t
            return best_d ** 0.5, best_pt, best_s, run_len

        def segment_hits_box(sx: float, sy: float, tx: float, ty: float,
                             r1: Tuple[float, float, float, float]) -> bool:
            """Liang-Barsky: schneidet die Strecke das Rechteck?"""
            rx1, ry1, rx2, ry2 = r1
            t0, t1 = 0.0, 1.0
            dxs = tx - sx
            dys = ty - sy
            for p, q in ((-dxs, sx - rx1), (dxs, rx2 - sx), (-dys, sy - ry1), (dys, ry2 - sy)):
                if p == 0.0:
                    if q < 0.0:
                        return False
                    continue
                t = q / p
                if p < 0.0:
                    if t > t1:
                        return False
                    if t > t0:
                        t0 = t
                else:
                    if t < t0:
                        return False
                    if t < t1:
                        t1 = t
            return t0 <= t1

        own_rects = {rect_of(parent, 3.2), rect_of(child, 3.2)}
        target_rect = rect_of(child, 3.2)

        def leader_crosses(cx: float, cy: float, contact: Tuple[float, float]) -> List[Tuple[float, float, float, float]]:
            """Kasten, die der Fuehrungsstrich (Boxrand -> Auflagepunkt) schneidet."""
            vx, vy = contact[0] - cx, contact[1] - cy
            vn = max(1e-6, (vx * vx + vy * vy) ** 0.5)
            ux_, uy_ = vx / vn, vy / vn
            span = vn - 1.0                       # Spitze liegt 1 pt vor dem Lauf
            start = box_exit(ux_, uy_, tw / 2.0 + 1.5, half_h, span)
            if span <= start + 1.0:
                return [(-1.0, -1.0, 0.0, 0.0)]
            sx = cx + ux_ * start
            sy = cy + uy_ * start
            tx = cx + ux_ * span
            ty = cy + uy_ * span
            out: List[Tuple[float, float, float, float]] = []
            for r1 in rects:
                if segment_hits_box(sx, sy, tx, ty, r1):
                    out.append(r1)
            return out

        def contact_best(cx: float, cy: float) -> Tuple[Tuple[float, float], float, bool]:
            """Auflagepunkt auf dem Pfeillauf: moeglichst nah an der Box, aber
            nicht direkt an einer Kastenkante des Astes."""
            exact = on_shaft(cx, cy)
            ok = exact[2] >= 4.0 and exact[2] <= exact[3] - 3.0
            if ok:
                return exact[1], exact[0], True
            best_pt, best_d = exact[1], exact[0]
            for _i in range(1, len(pts_ref)):
                ax_, ay_ = pts_ref[_i - 1]
                bx_, by_ = pts_ref[_i]
                seg_vx, seg_vy = bx_ - ax_, by_ - ay_
                seg_n = (seg_vx * seg_vx + seg_vy * seg_vy) ** 0.5
                for f in (0.0, 0.25, 0.5, 0.75, 1.0):
                    s_len = cum_ref[_i - 1] + seg_n * f
                    if s_len < 4.0 or s_len > run_len - 3.0:
                        continue
                    qx, qy = ax_ + seg_vx * f, ay_ + seg_vy * f
                    d2 = (cx - qx) ** 2 + (cy - qy) ** 2
                    if d2 < best_d * best_d:
                        best_d, best_pt = d2 ** 0.5, (qx, qy)
            return best_pt, best_d, False

        # Suchgebiet: das eigentliche Schema-Feld (oberhalb der Legende,
        # unterhalb des Kopfes), mit kleinem Rand.
        lo_y, hi_y = 46.0, H - 40.0
        lo_x, hi_x = 12.0, W - 12.0
        best: Optional[Tuple[float, float, float, Tuple[float, float, float, float], int, int, int, float]] = None
        best_hard: Optional[Tuple[object, object]] = None
        best_soft: Optional[Tuple[object, object]] = None
        best_own: Optional[Tuple[object, object]] = None

        def offer(cx: float, cy: float, near_bonus: float) -> None:
            """Zwoelegert: (Box, Auflagepunkt). Der Auflagepunkt liegt immer auf
            dem wirklichen Pfeillauf, nie auf der Mittellinie zwischen Kaesten."""
            nonlocal best, best_hard, best_soft, best_own
            l1, l2 = cx - tw / 2.0, cx + tw / 2.0
            b1, b2 = cy - half_h, cy + half_h
            if l1 < lo_x or l2 > hi_x or b1 < lo_y or b2 > hi_y:
                return
            if not free(l1, b1, l2, b2):
                return
            contact, d, on_window = contact_best(cx, cy)
            hits = segment_hits(l1, b1, l2, b2, 4.6)
            crossed = leader_crosses(cx, cy, contact)
            tier = 3
            tier_w = {0: 0.0, 1: 8.0, 2: 16.0, 3: 30.0}
            if d <= 7.0 and not crossed:
                # die Box liegt direkt auf dem Pfeillauf: die Beschriftung sitzt
                # am Ast selbst (Hinterlegungsinsel maskiert den Schaft)
                tier = 1
            elif not crossed:
                tier = 0 if hits == 0 else 1
            elif all(r == target_rect for r in crossed):
                # Der Strich ruehrt nur den Zielkasten des eigenen Pfeils an -
                # dort sitzt die Spitze, das ist als Anbindung gewollt.
                tier = 2
            score = (d + max(0.0, d - 16.0) * 1.25 + hits * 7.0 + near_bonus
                     + tier_w[tier] + (0.0 if on_window else 12.0))
            entry = (score, cx, cy, (l1, b1, l2, b2), 0, hits, 0, d)
            pair = (entry, contact)
            if tier == 0:
                if best_hard is None or score < best_hard[0][0]:
                    best_hard = pair
            elif tier == 1:
                if best_soft is None or score < best_soft[0][0]:
                    best_soft = pair
            elif tier == 2:
                if best_own is None or score < best_own[0][0]:
                    best_own = pair
            elif best is None or score < best[0][0]:
                best = pair

        # 1) Stellen senkrecht zum echten Pfeillauf (Schaft/Kurve), nicht senkrecht
        #    zur gedachten Mittellinie der Kaesten - so entstehen Kandidaten, deren
        #    Fuehrungsstrich um die Kaesten herum frei bleibt.
        seen: List[Tuple[float, float]] = []
        for _i in range(1, len(pts_ref)):
            ax_, ay_ = pts_ref[_i - 1]
            bx_, by_ = pts_ref[_i]
            seg_vx, seg_vy = bx_ - ax_, by_ - ay_
            seg_n = max(1e-6, (seg_vx * seg_vx + seg_vy * seg_vy) ** 0.5)
            nx_, ny_ = -seg_vy / seg_n, seg_vx / seg_n
            for f in (0.15, 0.30, 0.45, 0.60, 0.75, 0.90):
                mx_, my_ = ax_ + seg_vx * f, ay_ + seg_vy * f
                for sign in (1.0, -1.0):
                    for off in (8.0, 13.0, 19.0, 26.0, 34.0, 43.0, 53.0, 64.0):
                        seen.append((mx_ + nx_ * off * sign, my_ + ny_ * off * sign))
        # 2) das leere Feld absuchen (Raster) - ohne Entfernungsdeckel: eine Box
        #    darf auch weiter weg stehen, wenn sie dort frei und gut angebunden ist
        stride = 13.0
        ny = int((hi_y - lo_y) / stride) + 1
        nx = int((hi_x - lo_x) / stride) + 1
        for iy in range(ny):
            cy = lo_y + iy * stride
            for ix in range(nx):
                seen.append((lo_x + ix * stride, cy))
        for cx, cy in seen:
            d_ref = on_shaft(cx, cy)[0]
            if d_ref > 150.0:
                continue
            offer(cx, cy, 1.5 if len(seen) > 400 else 0.0)
        chosen = best_hard or best_soft or best_own or best
        if chosen is None:
            # nirgends ein kastenfreier Platz: alte Fallback-Stelle seitlich
            return (x1 + x2) / 2.0 + 12.0, (y1 + y2) / 2.0, 1, 1, 0.0, None
        entry, contact = chosen
        placed_labels.append((entry[3][0], entry[3][1], entry[3][2], entry[3][3], entry[5]))
        return entry[1], entry[2], 0, int(entry[5]), float(entry[7]), contact

    def draw_arrow(p_start: Tuple[float, float], p_end: Tuple[float, float],
                   color: str, lw: float, style: object, head_len: float,
                   head_wid: float, curved: bool = False,
                   zorder: int = 5) -> None:
        """Pfeil = Schaft (Linie) + gefuellter Dreieck-Kopf.

        Ein FancyArrowPatch verliert bei den kurzen senkrechten beta-Pfeilen
        den Schaft (uebrig bleibt ein kleines Dreieck). Deshalb wird der Kopf
        hier selbst gesetzt und an den freien Lauf zwischen den Kaesten
        angepasst: jeder Pfeil hat Schaft UND deutliche Spitze.
        """
        x1, y1 = float(p_start[0]), float(p_start[1])
        x2, y2 = float(p_end[0]), float(p_end[1])
        chord = max(1e-6, ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5)
        pts: List[Tuple[float, float]]
        if curved:
            dx, dy = x2 - x1, y2 - y1
            mx = (x1 + x2) / 2.0 - dy / chord * 0.30 * chord
            my = (y1 + y2) / 2.0 + dx / chord * 0.30 * chord
            steps = 32
            pts = []
            for i in range(steps + 1):
                t = i / float(steps)
                w0, w1, w2 = (1.0 - t) ** 2, 2.0 * (1.0 - t) * t, t * t
                pts.append((w0 * x1 + w1 * mx + w2 * x2,
                            w0 * y1 + w1 * my + w2 * y2))
        else:
            pts = [(x1, y1), (x2, y2)]
        run = 0.0
        for i in range(1, len(pts)):
            run += ((pts[i][0] - pts[i - 1][0]) ** 2
                    + (pts[i][1] - pts[i - 1][1]) ** 2) ** 0.5
        hl = max(3.4, min(float(head_len), run * 0.72))
        hw = max(3.2, min(float(head_wid), hl * 1.2))
        tx, ty = pts[-1][0] - pts[-2][0], pts[-1][1] - pts[-2][1]
        tn = max(1e-6, (tx * tx + ty * ty) ** 0.5)
        ux, uy = tx / tn, ty / tn
        keep = max(0.7, run - hl + 0.9)      # Schaft endet im Kopf
        cum = 0.0
        shaft: List[Tuple[float, float]] = [pts[0]]
        for i in range(1, len(pts)):
            seg = ((pts[i][0] - pts[i - 1][0]) ** 2
                   + (pts[i][1] - pts[i - 1][1]) ** 2) ** 0.5
            if cum + seg <= keep:
                shaft.append(pts[i])
                cum += seg
            else:
                f = (keep - cum) / max(1e-6, seg)
                shaft.append((pts[i - 1][0] + (pts[i][0] - pts[i - 1][0]) * f,
                              pts[i - 1][1] + (pts[i][1] - pts[i - 1][1]) * f))
                break
        if len(shaft) > 1:
            ax.add_line(Line2D([p[0] for p in shaft], [p[1] for p in shaft],
                               color=color, linewidth=float(lw),
                               linestyle=style, solid_capstyle="round",
                               zorder=int(zorder)))
        bx, by = x2 - ux * hl, y2 - uy * hl
        nx_, ny_ = -uy, ux
        ax.add_patch(Polygon(
            [(x2, y2),
             (bx + nx_ * hw / 2.0, by + ny_ * hw / 2.0),
             (bx - nx_ * hw / 2.0, by - ny_ * hw / 2.0)],
            closed=True, facecolor=color, edgecolor=color,
            linewidth=0.8, joinstyle="round", zorder=int(zorder) + 1))
        # Der Lauf dieses Pfeils wird fuer die Platzierung der Ast-Beschriftungen
        # mitgezaehlt (Text soll nicht auf einer Linie landen) und als Referenz
        # gespeichert, damit ein Fuehrungsstrich exakt in diesem Lauf enden kann.
        arrow_segments.extend((shaft[i - 1][0], shaft[i - 1][1], shaft[i][0], shaft[i][1])
                              for i in range(1, len(shaft)))
        arrow_segments.append((bx, by, x2, y2))
        run_pts: List[Tuple[float, float]] = list(shaft) if len(shaft) > 1 else [(x1, y1)]
        run_pts.append((x2, y2))
        drawn_arrows.append({"pts": run_pts, "start": (p_start[0], p_start[1]),
                             "end": (p_end[0], p_end[1])})

    for parent, child, mode, branch, rare in links:
        if parent not in nodes or child not in nodes:
            continue
        x1, y1 = centers[parent]
        x2, y2 = centers[child]
        w1, h1 = box_size[parent]
        w2, h2 = box_size[child]
        dx, dy = x2 - x1, y2 - y1
        p_start = edge_point(x1, y1, dx, dy, w1 + 4.0, h1 + 4.0)
        p_end = edge_point(x2, y2, -dx, -dy, w2 + 4.0, h2 + 4.0)
        if mode == "alpha":
            color, lw, style = str(pal["alpha_arrow"]), 1.6, "solid"
            head_len, head_wid = 9.0, 7.0
        elif mode == "beta":
            color, lw, style = str(pal["beta_arrow"]), 1.8, "solid"
            head_len, head_wid = 8.2, 7.6
        else:
            color, lw, style = str(pal["it_arrow"]), 1.5, (0, (4.0, 2.5))
            head_len, head_wid = 8.0, 6.8
        if rare:
            color, lw, style = str(pal["rare_arrow"]), 1.7, (0, (5.0, 2.6))
            head_len, head_wid = 7.6, 6.6
        curved = segment_blocks(parent, child)
        draw_arrow(p_start, p_end, color, lw, style, head_len, head_wid,
                   curved=curved)

        # Ast-Beschriftung: nur bei Verzweigungen (Hauptast bleibt beschriftet,
        # wenn der andere Ast deutlich schwacher ist) und bei seltenen Aesten.
        text: Optional[str] = None
        glyph = MODE_GLYPH.get(mode, mode)
        pct = str(branch or "").strip()
        def pct_value(raw: str) -> float:
            try:
                return float(raw.replace("%", "").replace(",", ".").strip())
            except ValueError:
                return -1.0
        if rare:
            text = f"{glyph} {pct}".strip()
        elif outgoing.get(parent, 0) > 1 and pct and pct_value(pct) < 95.0:
            text = f"{glyph} {pct}"
        if text:
            pts_arrow: Optional[Sequence[Tuple[float, float]]] = None
            if drawn_arrows:
                cand_pts = drawn_arrows[-1].get("pts")
                if isinstance(cand_pts, Sequence):
                    pts_arrow = cand_pts
            lx, ly, box_hits, arrow_hits, label_off, contact = label_spot(
                parent, child, text, pts_arrow)
            # Klein und kontrastreich: schwarz (hell) bzw. weiss (dunkel), nicht
            # das Grau/Blau des Pfeils - und immer mit einer kleinen hellen
            # Hinterlegungsinsel, damit die Zahl auch neben Linien lesbar bleibt.
            txt, fs = _fit_text(text, 72.0, 5.6, min_fs=4.6)
            if contact is not None and label_off > 9.0:
                # Fuehrungsstrich: von der Randkante der Annotationsbox direkt
                # auf den Lauf dieses Astes (der Auflagepunkt liegt auf Schaft
                # bzw. Kurve, nicht auf der gedachten Mittellinie zwischen den
                # Kaesten) und bis 1.5 pt vor die Spitze - sichtbar bis an den
                # Pfeil heran.
                vx, vy = contact[0] - lx, contact[1] - ly
                vn = max(1e-6, (vx * vx + vy * vy) ** 0.5)
                ux_, uy_ = vx / vn, vy / vn
                half_w = (_est_width(txt, fs) + 8.0) / 2.0 + 1.2
                half_bh = fs * 0.5 + 3.4
                stop = vn - 1.5
                start = box_exit(ux_, uy_, half_w, half_bh, stop)
                if stop > start + 1.0:
                    ax.add_line(Line2D([lx + ux_ * start, lx + ux_ * stop],
                                       [ly + uy_ * start, ly + uy_ * stop],
                                       color=str(pal["rare_label"]), linewidth=0.8,
                                       linestyle=(0, (1.5, 1.5)), alpha=0.85, zorder=8))
            ax.text(lx, ly, txt, ha="center", va="center", fontsize=fs,
                    color=str(pal["rare_label"]), zorder=9,
                    bbox=dict(boxstyle="round,pad=0.42", facecolor=page_bg,
                              edgecolor="none",
                              alpha=0.90 if not (box_hits or arrow_hits) else 0.95))

    # --- Achsen wie in der Vorlage ---------------------------------------
    min_cx = min(centers[n][0] - box_size[n][0] / 2.0 for n in nodes)
    max_cx = max(centers[n][0] + box_size[n][0] / 2.0 for n in nodes)
    min_cy = min(centers[n][1] - box_size[n][1] / 2.0 for n in nodes)
    max_cy = max(centers[n][1] + box_size[n][1] / 2.0 for n in nodes)
    ax_x = max(20.0, min_cx - 18.0)
    ax_y = min_cy - 14.0
    draw_arrow((ax_x, ax_y + 2.0), (ax_x, max_cy + 10.0), str(pal["axis"]),
               1.4, "solid", 10.0, 8.2, zorder=2)
    draw_arrow((ax_x - 2.0, ax_y), (max_cx + 10.0, ax_y), str(pal["axis"]),
               1.4, "solid", 10.0, 8.2, zorder=2)
    ax.text(ax_x - 9.0, (ax_y + max_cy) / 2.0, "increasing atomic number",
            rotation=90, ha="center", va="center", fontsize=8.2,
            color=str(pal["axis"]))
    ax.text((ax_x + max_cx) / 2.0, ax_y - 11.0, "decreasing atomic mass",
            ha="center", va="center", fontsize=8.2, color=str(pal["axis"]))

    # --- Legende ----------------------------------------------------------
    items: List[Tuple[str, str]] = [
        ("fit", "gamma lines of this nuclide are used in the analysis"),
        ("gamma", "gamma rays, but not in the fitted line list"),
        ("plain", "no gamma lines of its own"),
    ]
    if absent:
        items.append(("absent", "absent in this sample variant"))
    items.append(("alpha", "alpha decay (diagonal)"))
    items.append(("beta", "beta- decay (up)"))
    items.append(("it", "isomeric transition"))
    items.append(("rare", "rare branch, % at arrow"))

    fs_leg = 6.4
    sw, gap = 24.0, 10.0
    widths = [sw + 5.0 + _est_width(t, fs_leg) for _k, t in items]
    leg_rows: List[List[Tuple[str, str]]] = [[]]
    used = 0.0
    limit = max(200.0, W - 2.0 * left_res)
    for (kind, txt), w_item in zip(items, widths):
        if used + w_item > limit and leg_rows[-1]:
            leg_rows.append([])
            used = 0.0
        leg_rows[-1].append((kind, txt))
        used += w_item + gap

    color_of = {
        "fit": str(pal["fit_edge"]), "gamma": str(pal["gamma_only_edge"]),
        "plain": str(pal["box_edge"]), "absent": str(pal["absent_edge"]),
        "alpha": str(pal["alpha_arrow"]), "beta": str(pal["beta_arrow"]),
        "it": str(pal["it_arrow"]), "rare": str(pal["rare_arrow"]),
    }
    y_leg = 6.0 + 12.0 * (len(leg_rows) - 1)
    for chunk in leg_rows:
        x = left_res * 0.8
        for kind, txt in chunk:
            col_main = color_of.get(kind, str(pal["box_edge"]))
            if kind in ("alpha", "beta", "it", "rare"):
                style = {"it": (0, (4.0, 2.5)), "rare": (0, (2.5, 2.0))}.get(kind, "solid")
                end_x = x + (sw * 0.75 if kind == "alpha" else sw * 0.85)
                end_y = y_leg + 4.0 + (-sw * 0.45 if kind == "alpha" else 0.0)
                draw_arrow((x, y_leg + 4.0), (end_x, end_y), col_main, 1.3,
                           style, 6.8, 5.8, zorder=6)
            else:
                fill = {"fit": str(pal["fit_fill"]),
                        "gamma": str(pal["gamma_only_fill"]),
                        "plain": str(pal["box_fill"]),
                        "absent": str(pal["absent_fill"])}.get(kind, str(pal["box_fill"]))
                ax.add_patch(FancyBboxPatch(
                    (x, y_leg - 3.0), sw, 14.0,
                    boxstyle="round,pad=0,rounding_size=3",
                    facecolor=fill, edgecolor=col_main,
                    linewidth=1.4 if kind == "fit" else 1.0,
                    linestyle=(0, (3.0, 2.5)) if kind == "absent" else "solid",
                    zorder=6))
            ax.text(x + sw + 5.0, y_leg + 4.0, txt, ha="left", va="center",
                    fontsize=fs_leg, color=str(pal["legend"]), zorder=6)
            x += sw + 5.0 + _est_width(txt, fs_leg) + gap
        y_leg -= 12.0

    # --- Ausgabe ----------------------------------------------------------
    written = 0
    if pdf_pages is not None:
        try:
            pdf_pages.savefig(fig)     # type: ignore[attr-defined]
            written = 1
        except Exception:
            written = 0
    elif out_path:
        try:
            fmt = "svg" if str(out_path).lower().endswith(".svg") else "png"
            fig.savefig(str(out_path), format=fmt, dpi=int(dpi))
            written = 1
        except Exception:
            written = 0
    try:
        import matplotlib.pyplot as _plt
        _plt.close(fig)
    except Exception:
        pass
    return written
