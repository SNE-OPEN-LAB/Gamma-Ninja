"""Self-test for the GUI: build the window, run two passes, check results and log."""
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

# The self-test must not overwrite the user's saved preferences.
SETTINGS = os.path.join(HERE, "gui_settings.json")
_SAVED = open(SETTINGS, encoding="utf-8").read() if os.path.isfile(SETTINGS) else None

import hard_subtract_gui as G


def wait(app: "G.GammaGui") -> None:
    deadline = time.time() + 120
    while app.worker is not None and app.worker.is_alive() and time.time() < deadline:
        app.root.update()
        time.sleep(0.04)
    for _ in range(30):
        app.root.update()
        time.sleep(0.03)


app = G.GammaGui()
app.chain_var.set("u238")
app._on_chain_change()
app.chain_variant_choice["u238"] = "chemsptd"
app._refresh_variant_ui()
app.nuclide_selected.update({"k40", "cs137"})
app._refresh_nuclide_list()
app.smooth_var.set("30")
app.open_pdf_var.set(False)
app.ranges = [(0.0, 1000.0), (1000.0, 2000.0), (2000.0, 3000.0)]
app._refresh_range_list()

labels = [label for _key, label in app.nuclide_master]
heads = [l.split()[0] for l in labels if l.split()[0] in ("U238", "TH232")]
members = [l.strip() for l in labels if "series]" in l]
print("nuclide list entries:", len(labels), "| chain heads still offered:", heads or "none")
print("single-nuclide rows (first 3):", [l.strip() for l in labels[:3]])
print("chain members as single nuclides:", len(members))
for row in members[:4]:
    print("   ", row)

print("argv:", app._build_argv(app.input_sample_path, app.input_background_path))
app._start_run()
wait(app)

print("Status:", app.status_var.get())
print("Pages:", len(app.pages))
for path, title in app.pages:
    print("   ", os.path.basename(path), "|", title, "|", os.path.getsize(path), "bytes")
print("PDF:", app.pdf_path)
print("net.csv:", app.net_csv_path)
print("roi.csv:", app.roi_csv_path)
print("preview image set:", app.photo is not None)
print("log colors:", app.log_text.cget("foreground"), "on", app.log_text.cget("background"))
print("UI sample:", app.start_button.cget("text"), "|",
        app.nuc_info.cget("text"), "|", app.sample_label.cget("text"))

# --- second pass: default settings, no chain and no nuclides ---
app.chain_var.set("none")
app._on_chain_change()
app.nuclide_selected.clear()
app._refresh_nuclide_list()
app.smooth_var.set("none")
app._start_run()
wait(app)
print("\nSecond run:", app.status_var.get())
print("argv2:", app._build_argv(app.input_sample_path, app.input_background_path))
print("Pages2:", [title for _p, title in app.pages])

# --- the log must be English all the way through ---
GERMAN = re.compile(r"[\u00c4-\u00dc\u00e4-\u00fc\u00df]|\b(Hinweis|Seite|Seiten|Spektrum|"
                    r"Auswertung|Energie|Bereich|Kalibrierung|Kette|Ketten|Zerfallsreihe|Nuklide|"
                    r"Nuklid|Linien|Linie|Punkte|Datei|Ordner|gewaehlt|waehlt|keine|angewendet|"
                    r"gestuetzt|verworfen|erklaert|Befunde|deutliche|Anforderungen|Anker|"
                    r"Markierung|Suche|Vorschlag|Aufbau|Spreizung|uebernommen)\b")
de_lines = [line for line, _flag in app.raw_log if GERMAN.search(line)]
print("\nGerman lines in the log:", len(de_lines), "of", len(app.raw_log), "lines")
for line in de_lines[:6]:
    print("   ", line[:120])
print("Last log lines:")
print(app.log_text.get("end-5l", "end"))

# --- third pass: Compton pattern (on) and dark output ---------------
app.chain_var.set("none")
app._on_chain_change()
app.nuclide_selected.clear()
app.nuclide_selected.update({"cs137", "k40"})
app._refresh_nuclide_list()
app.smooth_var.set("30")
app.compton_var.set(True)
app.compton_mode_var.set("robust")
app.dark_var.set(True)
app._apply_theme()
app._start_run()
wait(app)
print("\nDark run argv:", app._build_argv(app.input_sample_path, app.input_background_path))
print("Dark log colours:", app.log_text.cget("foreground"), "on",
      app.log_text.cget("background"), "| preview bg:", app.preview_label.cget("background"))
compton_lines = [line for line, _f in app.raw_log if "Compton" in line]
print("Compton log lines:", len(compton_lines))
for line in compton_lines[:8]:
    print("   ", line)
if app.pages:
    from PIL import Image
    img = Image.open(app.pages[0][0]).convert("RGB")
    print("first dark preview:", os.path.basename(app.pages[0][0]),
          "| corner pixel:", img.getpixel((4, 4)), "| size:", img.size)

app.dark_var.set(False)
app._apply_theme()
app.compton_var.set(False)
app._start_run()
wait(app)
print("\nLight run argv:", app._build_argv(app.input_sample_path, app.input_background_path))
print("Light log colours:", app.log_text.cget("foreground"), "on",
      app.log_text.cget("background"), "| preview bg:", app.preview_label.cget("background"))
if app.pages:
    img = Image.open(app.pages[0][0]).convert("RGB")
    print("first light preview:", os.path.basename(app.pages[0][0]),
          "| corner pixel:", img.getpixel((4, 4)))
print("Compton lines in light run:", len([l for l, _f in app.raw_log if "Compton" in l]))

# --- fourth pass: per-nuclide roles (calibrate / measure / overlay) ---------
app.chain_var.set("none")
app._on_chain_change()
app.nuclide_selected.clear()
app.nuclide_selected.update({"cs137", "k40", "co60"})
app._refresh_nuclide_list()
app.nuclide_roles.update({"cs137": "roi", "k40": "full", "co60": "overlay"})
app._refresh_nuclide_role_rows()


def role_argv() -> str:
    argv = app._build_argv(app.input_sample_path, app.input_background_path) or []
    return argv[argv.index("--nuclide") + 1]


print("\nRoles argv (k40 full / cs137 roi / co60 overlay):", role_argv())
print("Role rows shown:", len(app.nuc_role_vars),
      "| status:", app.nuc_role_status.cget("text").replace("\n", " | "))
app._remove_nuclide("co60")
app.root.update()
print("After 'remove Co60':", role_argv(), "| rows:", len(app.nuc_role_vars))
app._set_all_nuclide_roles("overlay")
print("After 'all overlay':", role_argv())
print("Status after 'all overlay':", app.nuc_role_status.cget("text").replace("\n", " | "))

# --- fifth pass: both chem-sptd uranium chains in one run ------------------
app.chain_var.set("u238")
app.chain_variant_choice["u238"] = "chemsptd"
app._on_chain_change()
app.chain_extra_var.set(True)
app._on_chain_extra_change()


def chain_argv() -> list:
    argv = app._build_argv(app.input_sample_path, app.input_background_path) or []
    return [argv[i + 1] for i, a in enumerate(argv) if a == "--chain"]


print("\nTwo chem-sptd chains:", chain_argv(),
      "| button:", app.chain_extra_box.cget("text"), app.chain_extra_box.state())
app.variant_var.set("sec")
app._on_variant_change()
print("After 'sec' variant:", chain_argv(), "| button state:", app.chain_extra_box.state())

# --- sixth pass: Auto Detect (no entry, peak inventory, chains, nuclides) ----
app.chain_var.set("none")
app._on_chain_change()
app.nuclide_selected.clear()
app._refresh_nuclide_list()
app.chain_extra_var.set(False)
print("\nAuto button:", app.auto_button.cget("text"),
      "| suggestion panel in the window:", hasattr(app, "auto_frame"),
      "| suggestion code:", hasattr(app, "_refresh_auto_panel"),
      "| 'use' code:", hasattr(app, "_apply_auto_variant"))
print("Auto Detect note:", app.auto_hint.cget("text")[:120], "...")
app._start_auto_run()
wait(app)
argv_auto = app._build_argv(app.input_sample_path, app.input_background_path, auto_mode=True)
print("Auto argv:", argv_auto)
print("Auto run status:", app.status_var.get())
print("AUTOVAR lines kept out of the log:",
      len([l for l, _f in app.raw_log if l.startswith("AUTOVAR")]))
print("AUTODETECT line kept out of the log:",
      len([l for l, _f in app.raw_log if l.startswith("AUTODETECT")]))
for tag in ("Auto Detect 1:", "Auto Detect 2:", "Auto Detect 3:", "Auto Detect 3b:",
            "Auto Detect 4a:", "Auto Detect 4b:"):
    n = len([l for l, _f in app.raw_log if tag in l])
    print(f"log section '{tag}':", n)
print("Auto Detect pages in the preview:", [t for _p, t in app.pages if "Auto Detect" in t])
_sections = sorted({t for _p, t in app.pages if "Auto Detect" in t})
print("Auto Detect sections in the preview:", len(_sections))
if len(_sections) < 5:
    print("PROBLEM: the preview has fewer than five Auto Detect sections")
if any("Auto Detect table page failed" in l for l, _f in app.raw_log):
    print("PROBLEM: the engine reported a failed Auto Detect table page")
print("all preview page titles:", [t for _p, t in app.pages])
na_lines = [l for l, _f in app.raw_log if re.match(r"^\s*NA\d+ - \d+ keV: found", l)]
print("NA marks of Auto Detect in the log:", len(na_lines),
      "| first three:", [l.strip()[:30] for l in na_lines[:3]])
mark_lines = [l for l, _f in app.raw_log if re.match(r"^\s*>> ", l)]
print("marked rows ('>>') in the log:", len(mark_lines),
      "| first:", [l.strip()[:60] for l in mark_lines[:2]])
named_lines = [l for l, _f in app.raw_log if "below 70" in l]
print("rows named below the score line:", len(named_lines),
      "| first:", [l.strip()[:70] for l in named_lines[:2]])
axis_lines = [l for l, _f in app.raw_log if "axis note" in l or "shown only" in l]
print("axis note lines:", len(axis_lines), "| first:", [l.strip()[:80] for l in axis_lines[:2]])
group_lines = [l for l, _f in app.raw_log if "points on these signals" in l]
print("pattern group rows (V0.15):", len(group_lines),
      "| first:", [l.strip()[:80] for l in group_lines[:2]])
skipped_lines = [l for l, _f in app.raw_log if "half-life" in l and "left out" in l]
print("half-life gate line:", [l.strip()[:100] for l in skipped_lines])
print("auto_detect.csv:", app.auto_csv_path,
      "| exists:", bool(app.auto_csv_path and os.path.isfile(app.auto_csv_path)))
if app.auto_csv_path and os.path.isfile(app.auto_csv_path):
    with open(app.auto_csv_path, "r", encoding="utf-8") as _fh:
        _rows = [line.strip().split(",") for line in _fh]
    print("auto_detect.csv columns new in V0.14:",
          [c for c in ("signal_quality", "half_life", "rank", "mark", "chain_member",
                       "pattern", "axis_note_keV") if c in _rows[0]])
    print("auto_detect.csv columns new in V0.15:",
          [c for c in ("pattern_lines", "pattern_signals", "pattern_adjust") if c in _rows[0]])
    print("steps in auto_detect.csv:", sorted({r[8] for r in _rows[1:] if len(r) > 8}))
    _mark_col = _rows[0].index("mark")
    print("marked rows in auto_detect.csv:",
          sum(1 for r in _rows[1:] if len(r) > _mark_col and r[_mark_col] == "best"))
    print("rows below the line in auto_detect.csv:",
          sum(1 for r in _rows[1:] if len(r) > 8 and "below" in r[8]))

# --- seventh pass: Auto Detect with the short-lived nuclides (fresh sample) --
app.auto_fresh_var.set(True)
argv_fresh = app._build_argv(app.input_sample_path, app.input_background_path, auto_mode=True)
print("\nfresh-sample argv:", argv_fresh)
print("half-life flag present:", "--auto-all-half-lives" in argv_fresh)
app._start_auto_run()
wait(app)
skipped_after = [l for l, _f in app.raw_log if "left out" in l and "half-life" in l]
print("half-life gate line after the checkbox:", "yes" if skipped_after else "no - all nuclides listed")
app.auto_fresh_var.set(False)

app.root.destroy()

if _SAVED is not None:
    open(SETTINGS, "w", encoding="utf-8").write(_SAVED)
    print("(saved preferences restored)")
else:
    os.remove(SETTINGS) if os.path.isfile(SETTINGS) else None
