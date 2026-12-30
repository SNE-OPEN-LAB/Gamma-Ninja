# GAMMA-NINJA

Gamma spectra: subtract the background, find the peaks, identify the nuclides,
get several PDF pages as the result.

> **Detector note:** Gamma-Ninja is designed for **NaI(Tl)** and **CsI(Tl)**
> scintillation detectors. The peak-search parameters, resolution model and
> nuclide matching are tuned for the typical FWHM (~7 % at 662 keV) and the
> Compton-continuum shape of these detectors. HPGe or other high-resolution
> semiconductor spectra will produce unreliable peak counts and nuclide
> assignments.

**Version V0.31** (28.12.2026) · Author: SNE-OPEN LAB · Interface and engine
work: QWEN3.8 FlashNext & QWEN4 35B · Code checked for third-party content (SBOM) by SCANOSS.

AI ASSISTED ENGINEERING:
Not Just Prompt Slop - This software was built through rigorous iteration. 
The stats: ~24k lines of Python, 140 compute hours, and 60 hours of human interaction (v0.23) dedicated to bug fixing, testing,refinement and verification. It is a testament to the effort required to build real software with AI. As an ongoing project, this app is a beta-version release — stay tuned for future iterations focused on troubleshooting and enhancement. You can still expect bugs & mistakes - but we are on it to fix it.

![Gamma Ninja GUI](assets/screenshot.jpg)

---

## What this is - and what it is not

Gamma-Ninja is a **private hobby project**. One person's tool for looking at
gamma spectra, written for himself and published because it might be useful to
others. There is no company behind it, no product, no sales, no support
contract, no advertising and no commercial interest of any kind. It is free
software under the MIT license, it is published exactly as it is, and it comes
**without any warranty**. It is a reading aid for spectra - it is not a
released measuring instrument, and it makes no legal statement about a sample.

Measuring radioactive material follows the rules of the country you are in.
The app itself handles no source and stores no dose or activity claim.

**NORM.** The example spectra in `INPUT/` are a **Th232 spectrum from a NORM
source**. NORM = **Naturally Occurring Radioactive Material**: material whose
radioactivity comes from radionuclides that are simply present in nature.
NORM is everywhere: soil, stone, building material, concrete and tiles, 
scale in water and pipe systems etc. 
A NORM sample here is such material, measured long enough that its own decay chains become visible. The example is chosen so that a thorium
series can be followed line by line.

---

## What the app does

Gamma-Ninja takes two gamma spectra (sample and background, one CSV file each),
forms the difference and evaluates the net spectrum:

- peak search in the net spectrum (signal/noise, peak area, width/FWHM)
- matching to gamma lines from the decay schemes stored with the app
  (all nuclide data is local - the app never needs an internet connection)
- energy calibration: found anchor peaks correct the energy axis
- overlay lines of the selected nuclides or decay chain in the plot
- Compton analysis: continuum, Compton edge and backscatter bump
- peak table under the plot (label, detected, x, delta, fwhm, roi values,
  rel_amp, roi_basis)
- result as a PDF with several pages (one page per energy range, optionally a
  logarithmic one too) plus CSV files with the numbers

Nothing is frozen or bundled: the engine (`hard_subtract.py`) and the window
program (`gui/hard_subtract_gui.py`) are plain editable files, a changed line
takes effect on the next start.

## Requirements

- Python 3.9 or newer (3.13 used during development), with tkinter
  (tkinter comes with the python.org installer on Windows and macOS)
- `matplotlib`, `numpy`, `Pillow` — the list is in `requirements.txt`

The libraries are installed **once**; the analysis itself never needs an internet
connection. Every command below can be copied as it stands.

### Windows 10 / 11 — Command Prompt (start menu → `cmd`)

```bat
py -0p
py -3 -m pip install matplotlib numpy pillow
py -3 -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
```

`py` unknown → install Python first (`winget install -e --id Python.Python.3.13`
or the python.org installer with “Add python.exe to PATH” ticked). Access denied
→ `py -3 -m pip install --user matplotlib numpy pillow`. `No module named
'_tkinter'` → tkinter belongs to the Python installer, not to pip: install
Python again with “tcl/tk and IDLE” ticked.

### macOS — Terminal (Launchpad → Terminal)

```bash
python3 --version
python3 -m pip install matplotlib numpy pillow
python3 -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
```

If `python3` asks for developer tools or pip answers `externally-managed-environment`
(Homebrew's Python), build an environment inside the project folder - every
launcher here looks for `.venv` first, so the double-click start works after it:

```bash
cd "/pfad/zu/Gamma-Ninja"
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Same three lines on Windows (`py -3 -m venv .venv`,
`.venv\Scripts\python -m pip install -r requirements.txt`). When a line prints
`libs ok`, `Start_Gamma_Ninja.bat` and `Gamma-Ninja.app` start with no further setup.

## Start it (mouse click)

| System | Double-click | What happens |
|---|---|---|
| **macOS** | `Gamma-Ninja.app` | The analysis window opens. Errors are written to `gui/app.log`. |
| **macOS** | `Start_Gamma_Ninja.command` | Same, but in a Terminal window (handy when something goes wrong). |
| **Windows** | `Start_Gamma_Ninja.bat` | The analysis window opens; the console window shows the log and any error. |

The launchers contain no program code of their own: they look for a Python that
has `matplotlib` and `Pillow` (`.venv` first, then the usual installs) and start
`gui/hard_subtract_gui.py`, or print the install command that fits. The app is
not code-signed - on a downloaded folder, right-click `Gamma-Ninja.app` →
**Open** → **Open** once, or clear the quarantine flag with
`xattr -dr com.apple.quarantine Gamma-Ninja`.

## Put your spectra in

`INPUT/` — two CSV files (energy, counts). The one with more total counts
becomes the sample, the other the background; "Swap roles" reverses that. The
included example is the NORM spectrum described above. Results (PDF, `net.csv`,
`roi.csv`, and for Auto Detect `auto_detect.csv`) are written to `OUTPUT/` on
every run.

## Layout of this folder

```
hard_subtract.py            engine: analysis, plots, PDF pages
gui/hard_subtract_gui.py    the window program (Tkinter)
gui/launch_gamma.sh         start helper used by Gamma-Ninja.app (macOS)
gui/launcher.applescript    source of Gamma-Ninja.app (recompile with osacompile)
gui/Start_Gamma_Analyse.command
gui/selbsttest.py           self test: two runs through the window program
chain_schemes.py            decay chain schemes (Th232 / U238 / U235, variants)
nuclide_schemes.py          decay scheme pages of the single nuclides
nuclide_schemes_bipm.py     scheme entries from BIPM-5 (generated)
nuclide_schemes_icrp.py     scheme entries from ICRP (generated)
bipm_extra.py               line lists and nuclide info from BIPM-5 (generated)
schemes_bipm.json           half-lives, gamma lines, intensities (generated)
AppIcon/                    window banner, fallback pictures, icon
INPUT/  OUTPUT/             your spectra / the results
assets/screenshot.jpg     the picture at the top of this ReadMe
README.txt                  the ReadMe as shown inside the app (Help > ReadMe)
DATA_SOURCES.txt            reference works behind the numbers
Gamma-Ninja.app             double-click start, macOS
Start_Gamma_Ninja.command   double-click start, macOS (with Terminal)
Start_Gamma_Ninja.bat       double-click start, Windows
requirements.txt  LICENSE   install list, license
```

Your saved data lives in `Reference Points/`, `Synthetic Calibration/`,
`Setup Files/`, `Activity Results/` and `Net Spectra History/` (created
on first use). Saved data files follow the naming convention
`<Prefix>_<your name>_<date_time>.json` - RefP_ / SynCal_ / Setup_ /
ActR_ mark the folder, the app builds the name, you only type the
middle.

## Menus and settings in short

1 spectra in `INPUT` (all modes) · 2 decay chain (overlay + calibration) -
Manual Overlay only (Auto Detect checks every chain itself) · 3 single
nuclides with a role each (ROI/FWHM, calibrate - both tick boxes independent,
calibrate alone = axis anchor without ROI/FWHM - or neither = overlay) -
Manual Overlay only (Auto Detect checks every nuclide itself) · 4 smoothing -
Manual Overlay and Auto Detect (Interactive Mode has its own Smooth box) ·
5 plot ranges and log views - Manual Overlay and Auto Detect only
(Interactive Mode has its own "PDF-preferences" button) · 6 Compton pattern
analysis - Manual Overlay only (it needs the selected nuclides / chain).

<img src="assets/Five.png" alt="Gamma Ninja GUI" width="50%">

Below section 1 the **Analysis Options** box holds the three ways to read a
spectrum: **Interactive Mode** (V0.23, the preferred way), **Manual Overlay**
(the old "Run analysis") and **Auto Detect** (top to bottom, in that order).
"Dark output", "Open PDF afterwards" and
"Matrix mode" (green on black) sit in the top-right row of the window;
the **Calculator** button next to them opens the activity calculator
(V0.25+, see below).
Preview of every PDF page in the window · File / Settings / Help menus.

## Interactive Mode (V0.28)

**This is the preferred way to analyze a spectrum.** Interactive Mode is for
the spectrum you want to read yourself: the net spectrum opens in its own
window and you decide signal by signal what it is.
Nothing is assigned or fitted automatically - you mark, identify and calibrate,
and the app writes a report of what you found.

![Gamma Ninja GUI](assets/Four.png)

1. **Look around** - pan with the right mouse button (drag), zoom with the
   wheel, "Reset view" restores the view, "Reset calibration" drops the axis
   fit and all calibration anchors (the marks stay). The window starts as a
   normal window; the "Full screen" checkbox switches to full screen; the
   "Log y-axis" checkbox keeps weak lines visible next to a strong one.
   The boxed **"Stretch"** slider (1×–100×) is a gentle visual gain for the
   same goal: it lifts weak lines next to a strong one in *steps*, so you
   can dial in just enough lift instead of jumping to the log view. It acts
   **only in the linear view** and switches itself off when "Log y-axis" is
   on. It is **display-only** - it never touches the data, the peak search,
   the statistics or the PDF export, and the counts axis rescales with it
   (the ticks move but always keep their true counts). While panning, no
   curve ever leaves the plot box: the y-limits always cover EVERY loaded
   spectrum - sample, background and the historic overlays too - so
   nothing sticks out of the view.
2. **Hover** - a small info box follows the cursor: the energy at the cursor
   and the likely nuclides with a score 0-100. A member of a decay chain is
   named as such (e.g. Pb212 shows [thorium series]); while you hover such a
   signal the fellow signals of the series are marked in the spectrum, and
   the box lists the whole matched chain line by line - tick where a peak
   stands, dash where the line has no peak in this spectrum.
3. **Double-click marks a signal** (NA1, NA2, ...): a double-click on free
   spectrum creates a new mark and opens the selection box; a double-click
   on an existing mark reopens its box (assign, delete, calibrate). The box
   lists the proposed nuclides (a scrollable list of every nuclide whose
   line falls inside the match window, each with its score), accepts a typed
   name as an override (its line list appears), switches the mark to
   "ROI + FWHM" (drawn like the manual overlay mode, table adds FWHM and
   ROI counts) or "keep NA / no selection". While a mark's box is open the
   mark wears an **orange ring** around its dot, so you always see which
   mark the box belongs to.
   - **Press and hold the left button and drag over free spectrum: the
     selection box (rubber band).** On release, every mark whose dot sits
     inside the rectangle is selected and the **selection info window**
     opens: one row per mark (nuclide, literature line, position and the
     delta to the literature value), plus two buttons - **"Done"** closes
     the window and clears the selection, **"Delete"** removes all selected
     marks at once (the axis is then re-fitted from the remaining
     calibration anchors, or back to the raw axis).
   - **Drag a mark** (press on it, move, release) to move it - FWHM and ROI
     are recomputed at the new position; **arrow keys ←/→ nudge** the mark
     of the open selection box by one pixel, **Shift+arrow** by ten.
   - The selection box and the selection info window are **movable**: grab
     any text or frame area of a window (cursor turns into the move
     handle) and drag it aside - lists and buttons keep their own function.
   - Picking a nuclide with several lines in the selection box briefly shows
     its other lines as dashed hint lines in their own colour, and the view
     resets so all of them are visible; the hints disappear when the box
     closes.
4. **Calibrate the axis** - a calibrated mark becomes an anchor, marked with
   a green ring: one anchor shifts the axis as a constant offset, two fit a
   straight line, three or more a polynomial; deleting an anchor falls back
   to the remaining ones. When the picked nuclide is a chain member the box
   offers "chain auto + calibrate" - the dominant signals of the chain (rel.
   strength >= 0.2) are assigned to the peaks that carry them and the axis is
   calibrated over all of them, one click instead of marking each member by
   hand - and "chain auto (no calib)", which annotates the same signals
   without touching the axis. While an offset calibration is active the info
   box shows the old suggestions next to the new ones, each with its score.
5. **"To PDF report"** ends the mode and writes the report PDF
   (`<date>_interactive.pdf`): page 1 the spectrum with the table of your
   signals (centroid, delta, FWHM, ROI counts; an NA without a selection
   lists its best candidates with score and delta), then the zoom pages of
   the "PDF-preferences" ranges, the decay-scheme pages you selected in
   the "PDF-preferences" window (nothing is added automatically), the line
   overview of chains and reference nuclides, and the console report.
6. **Historic spectra (Net Spectra History)** - "To PDF report" first asks
   for a name and saves the calibrated net spectrum (with date/time stamp)
   into the `Net Spectra History` folder. The "Load Historic Data" dropdown
   overlays previously saved spectra in the live preview (each in its own
   colour, max. 30; "Clear hist." removes them all). The **spectrum
   dropdown** (colour swatch + name) picks which loaded spectrum to work
   on: all spectra stay visible, but each keeps its OWN marks and
   calibration, and only the ACTIVE spectrum's marks are shown and go into
   the PDF. In "PDF-preferences", "Sample + background on all pages" and
   "Include loaded historic spectra on all pages" overlay the raw spectra
   and/or the loaded historic spectra as extra curves on ALL pages (main,
   zoom, log) - the two options are mutually exclusive. Spectra without a
   calibration stay on the raw axis, and no two spectra ever share the
   same line colour.

The **'Compton lines'** button (menu bar, second row) lets you annotate the
Compton pattern by hand as well: switch it on, click the spectrum twice to
drop two dashed lines - left = 'Backscatter Peak', right = 'Compton Edge';
the area between them is filled + hatched = 'Compton Continuum' (like the
manual overlay). Saved per spectrum and included in the report PDF's
spectrum pages; switch the tool on again to re-place the lines.

The **'Backgr. Cal.'** button (menu bar, second row) opens the background
calibration tool. Over long counting runs the spectrum can drift, so
sample and background no longer match line by line - the subtraction then
leaves artifacts on sharp peaks. The tool aligns the sample to the
background: a chosen number of marks per spectrum (background =
reference, exact fit - alignment only, the real energy calibration still
happens on the net spectrum). Both spectra are shown at first; picking
'Background' or 'Sample' isolates that one spectrum for setting its marks
(pick the same button again to show both). The **Marks** selector
(2 / 3 / 4) sets how many anchors per spectrum: 2 = linear alignment,
3 or 4 = a polynomial that passes exactly through the anchors (checked
to stay monotonic - no folding of the energy axis). The **Stretch**
slider (1-100x) lifts small
signals for better visibility - the same visual gain as in the interactive
window; display only, data unchanged. **Calibrate** rewrites the aligned sample raw
data and saves it as `INPUT/bgCal_<name>.csv` (the original is renamed),
then the net spectrum reloads automatically. **Caution: raw data is
modified.** Helpful especially for very weak samples; for strong
activities it is usually not needed. Good anchor lines: Pb fluorescence
(~72-88 keV) and K40 (1460 keV). Needs a sample AND a background in INPUT
(not available with a single spectrum). Smoothing stays on - display only,
saved raw data is never smoothed. "Cancel" aborts without changes.

![Gamma Ninja GUI](assets/Twelve.png)

The window's own "Smooth" box (top bar, same list as section 4) and the
"PDF-preferences" button (plot ranges, log views, decay schemes)
shape the report - sections 4 and 5 do not apply here; the peak work
happens at the mouse. Closing the window with X discards the session at
once - it is taken as a deliberate cancel, no confirmation dialog.

## Manual Overlay

The classic way (formerly "Run analysis"): you set up what the engine should
look for - decay chain, single nuclides and their roles - and it evaluates
the spectrum in one run.

![Gamma Ninja GUI](assets/Two.png)

How it works, step by step:

1. **Spectra in `INPUT`** (section 1) - two .csv files; the one with more
   total counts becomes the sample, the other the background ("Swap roles"
   reverses that). A background spectrum is required - without one the
   results may be wrong or the run may fail.
2. **Decay chain** (section 2, optional) - none / Th232 / U238 / U235 with a
   selectable variant. The chain is drawn over the spectrum, its lines can
   calibrate the energy axis, and "Scheme page" adds the extra decay-scheme
   page of the dominant series.

<img src="assets/Six.png" alt="Gamma Ninja GUI" width="50%">

3. **Single nuclides** (sections 3 / 3b) - select one or more nuclides
   (Ctrl/Shift-click), then give each a role: **calibrate** only (its found
   peaks may shift the axis, no ROI/FWHM), **ROI/FWHM** (peak search at its
   lines: area and width into the table and `roi.csv`, the axis stays),
   **calibrate + ROI** (both) or **neither** (its lines are drawn as an
   overlay only). Without a chain, only a nuclide marked "calibrate" moves
   the axis.

<img src="assets/Six_2.png" alt="Gamma Ninja GUI" width="50%">
<img src="assets/Seven_2.png" alt="Gamma Ninja GUI" width="50%">

4. **Smoothing** (section 4), **plot ranges** (section 5 - every range
   becomes one PDF page, "Log-scale views" adds log versions) and **Compton
   pattern analysis** (section 6, off by default) shape the report.

<img src="assets/Seven.png" alt="Gamma Ninja GUI" width="50%">

5. **"Manual Overlay"** starts the run: the engine subtracts the background
   (negative net counts can be clipped to 0), searches the peaks of the
   selected chain and nuclides, calibrates the axis over the calibration
   markers and evaluates the ROI/FWHM regions.

6. **The result** lands in `OUTPUT`: a PDF named for its content
   (`2026-11-18_Eu155+K40_U238-sec.pdf`), `net.csv`, `roi.csv`, the page
   preview in the window and the log below it. "Open PDF afterwards"
   (top-right) opens the PDF right away.

With nothing selected (no chain, no nuclide) only the plain peak search
runs.

## Auto Detect

**Auto Detect is of experimental nature.** Building an algorithm that assigns
the radionuclides beyond any doubt is very hard; the results depend heavily on
the SNR of the spectrum and on the detector calibration. Treat its results
with caution and verify them yourself - the recommendation is to use
**Interactive Mode** instead.

![Gamma Ninja GUI](assets/One.png)

"Auto Detect" (in the Analysis Options box) needs no selection at all. It works in
one fixed order, shows what it finds and **applies nothing**: no fit, no ROI, no
FWHM evaluation. Everything it found is in the PDF and in `auto_detect.csv`;
the window itself proposes nothing.

1. **Peak inventory - NA1, NA2, NA3 ...** every local maximum of the smoothed
   net spectrum, in energy order, with position, centroid, net counts, measured
   FWHM and integrated SNR. Weak maxima stay in the list, marked as weak. The
   same numbers mark the peaks in the plot (`NA1 - 83 keV`).
2. **The decay chains first** - a series is a fingerprint. Every NA peak against
   every chain variant, peak score 0-100; above **70** the peak belongs to that
   chain. Under the table the chains that matched are summarised (candidate
   score, strong lines on peaks, peaks claimed, mean distance, axis note). A
   chain claims its signals only when at least two of its lines stand above the
   score line, and a series whose own strongest lines are missing is ruled out.
   A series with a **diagnostic anchor** (Bi-214 609.3 keV for U-238, Tl-208
   583.2 keV for Th-232, Pa-234m 1001.0 keV for chemically separated uranium)
   is anchored on that peak; a competing series that only reaches the anchored
   series' peaks is held below the line and the reason is printed.
3. **The single nuclides, peak by peak**, for everything no chain explains -
   and the patterns: a nuclide with several strong lines in the measured axis
   is judged with its whole pattern, companion signals add points, a strong line
   with no signal costs points (page 3b).
4. **The summary, split in two**: 4a the chain that was found with all its
   signals, 4b the signals that belong to no chain, each with its most probable
   nuclide.

An **axis note** names a common distance of a candidate's lines (`axis note
-36.0 keV`). It is shown, never applied: Auto Detect shifts no axis - a note is
an offer to look at the calibration, not a match. Single nuclides are judged by
their lines and their pattern alone; the fingerprint rules above are chain rules
only.

PDF pages: "Auto Detect 1 - peak inventory", "2 - cross-check with the decay
chains", "3 - peaks without a chain match", "3b - signals that belong together",
"4a - the decay chain found", "4b - the signals that belong to no chain".
Solid signals are bold, the most probable candidates are framed in colour, the
summary box above the spectrum names the strongest signals in the colour of
their marks in the plot. Single nuclides with a half-life under a year are left
out (a stored sample no longer holds them); `--auto-all-half-lives` or
`--auto-min-half-life DAYS` change that gate. Command line: `--auto-suggest`,
`--auto-apply`, `--auto-smooth`, `--auto-min-score`, `--auto-variants`.

## Activity calculator (V0.25+)

A separate window that turns ROI counts into an activity
concentration (Bq/kg). Open it with the
**Calculator** button in the top-right row of the window, or via File →
"Activity calculator (Bq/kg)".

> **Geometry note (also a banner in the window):** the sample measurement
> must use **exactly the same geometry as the reference measurement** -
> same container, same position, same detector setup. The calibration
> factor only holds for that geometry; anything else voids CF - and every
> result.

ROI counts are net counts (background already subtracted), e.g. the
values the analysis reports for a peak. The math follows
`Cs137_Quantifizierung/Cs137_Quantifizierung.xlsx`:
`A(REF) = C(LAB) · m(REF)`, `R = N / t`, `CF = A(REF) / R(REF)`,
`A(Prob) = CF · R(Prob)`, `C(Prob) = A(Prob) / m(Prob)`.

**Left side - Bq/kg by comparison with a reference measurement**

<img src="assets/Eight.png" alt="Gamma Ninja GUI" width="60%">

- **Reference (saved automatically):** activity concentration (Bq/kg),
  mass (kg), ROI counts and measuring time of one reference measurement.
  The window derives the calibration factor CF = A(REF) / R(REF)
  (Bq per CPS) and remembers the values. **Named reference sets** can be
  saved, loaded, edited and deleted with a file name (Save / Load /
  Delete / New in the reference section).
- **Sample:** name, net mass (kg), ROI counts, measuring time and the
  uncertainty in % (default 25). Result: activity of the sample (Bq) and
  activity concentration (Bq/kg) with the error range from → to.
- **Plot:** every saved measurement as a point with error bar, annotated
  with name, nuclide and date - at most 5 points at a time, the rest via
  the scroll bar. Click a point to load its values back into the form;
  **Shift+Click** marks a point (orange).
- **Calculate / Save / Load results:** the activity is computed by an
  explicit **'Calculate'** click; **'Save'** writes the values into a
  named file in the `Activity Results` folder, **'Load'** reads them
  back into the plot.
- **Save to PDF:** exports the marked points (in their own colour) plus
  an optional free-text note, in the window's display mode (light / dark
  / matrix).

**Right side - Efficiency SIM (Monte Carlo), the alternative calibration**

<img src="assets/Nine.png" alt="Gamma Ninja GUI" width="60%">

- **Setup sketch:** your set-up drawn as a 2.5D cutaway - crystal,
  Marinelli beaker, shield castle (walls / floor), lid, sample. Every
  part has its own dialog + confirmation checkbox; parts sticking into
  each other are refused before the simulation. Lead shot asks for the
  LeadBB diameter - the packing model derives the shield density. The
  shield, copper liner and lid do NOT enter the efficiency curve.
- **Sample matrix:** in the Sample dialog - presets (Soil (dry), Forest
  soil (loose), Water, Air filter, ...) plus an editable density; the
  density is the dominant attenuation parameter in the sample.
- **Simulate efficiency:** the Monte Carlo computes the full-energy-peak
  curve (30-3000 keV, nuclide-independent). "Curve resolution" selects
  the grid points (32 / 64 / 128 / 256, default 64); the loading bar
  runs in the curve window. Valid for classic Marinelli beakers filled
  completely only.

<img src="assets/Eleven.png" alt="Gamma Ninja GUI" width="100%">

- **Curve window:** your saved curves as a library (dropdown / overlay /
  delete - only files you saved are listed); the nuclide selected at the
  top left is marked on the curve. "Save simulation as file" writes the
  curve into `Synthetic Calibration`. While a SIM curve is active, the
  sample activity is computed from the curve at the selected line (it
  takes precedence over the reference factor).
- **Use reference point:** anchors the whole curve to a reference of
  known activity - the reference is reproduced exactly and the MC bias
  is corrected (one point assumes a roughly constant bias over energy).
- **Evaluate Shielding:** an analytic (~+-30 %, not Monte Carlo) check
  of the sketch's shield - transmission per 300 keV band + Pb
  K-fluorescence report.

<img src="assets/Ten.png" alt="Gamma Ninja GUI" width="100%">

## Decay-scheme pages

Every scheme reads left to right: parent level, the daughter's levels with
their energies and J values, the red gamma arrows of that daughter, and the
names of those transitions at the outer edge. Nuclides with two daughters
mirror the same structure to the left. Rare-branch labels are placed on free
ground and tied to their arrow by a dotted leader. The short text under a scheme
- origin, parent, what the picture shows - is written in our own wording;
**BIPM-5 stays named as the source** of the numbers. Labels at peaks in the
spectrum stand at the peak, and a label that would overlap its neighbour moves
one line up with a thin leader to its peak.

![Gamma Ninja GUI](assets/Three.png)

## Console text and the default look

Everything the program says is English at the source: the log, the peak and
calibration notes, the Compton findings, the Auto Detect tables, the `--help`
text and the PDF report pages. German only remains in user input synonyms
(`none` / `keine`, roles `full` / `roi` / `anchor` / `overlay` ...). The window opens in
**dark mode**; untick "Dark output" in the top-right row of the window
(V0.23) for white output (saved in `gui/gui_settings.json`).

## What each version changed

| Version | Change |
|---|---|
| V0.1 - V0.9 | legend and status box into the page header, wheel behaviour, Compton labels in the band above the spectrum, ReadMe inside the app, delta column, PDF named by its content, new pictures |
| V0.10 | English console text at the source, dark output by default |
| V0.11 | decay schemes read in one direction, mirrored schemes for two daughters |
| V0.12 | Auto Detect: peak inventory NA1, NA2, ... and the chain cross-check |
| V0.13 | Auto Detect scoring and the way its list is built |
| V0.14 | Auto Detect as readable table pages, one score per row, the right nuclides found |
| V0.15 | Auto Detect: signals that belong together (patterns, page 3b), a chain claims only an established series |
| V0.16 | Auto Detect: one maximum - one line, axis notes shown but never applied, chain variants and what a sample rules out |
| V0.17 | Auto Detect: prominence gate for the peak inventory, diagnostic anchors for the chains, summary-box colours |
| V0.18 | Auto Detect: line-by-line chain intensities, "chem-sptd" as the variant name |
| V0.19 | X-ray range analysis and annotation fix: chain must-lines, X-ray pattern lines, photopeak rule |
| V0.20 | decay-scheme pages with readable rare-branch labels and our own text, spectrum peak labels anchored on the peak |
| V0.21 | Compton pattern names its peak; manual mode can fit the axis over all chosen lines |
| V0.22 | Auto Detect: one fingerprint window per decay chain, axis notes carry their own signal lines, a series that only borrows another series' fingerprint is named and held below the line - single nuclides untouched |
| V0.23 | Interactive Mode: the net spectrum in its own window - mark signals, identify and calibrate them yourself; the report PDF carries your signal table |
| V0.24 | GUI look: the windows are dark grey in all modes - independent of the macOS system appearance - light colours only in the preview image and the PDF; own grey buttons with white text and a dark hover highlight; Interactive Mode: "PDF-preferences" button (plot ranges, log views, decay schemes from a drop-down - the schemes are added only by this selection), section 5 no longer feeds the interactive report; checkbox texts wrap instead of being cut off |
| V0.25 | Activity calculator: a separate window (Calculator button in the top-right row, File menu) turns ROI counts into Bq/kg via a calibration factor from a reference measurement; the measurement history as a plot with error bars - click a point to load it, scroll bar for the rest |
| V0.26 | Calculator: named reference sets (save / load / edit / delete); "Save to PDF" exports the marked points. Interactive Mode: ROI and FWHM follow the peak's true extent (the signal feet) with a local baseline |
| V0.27 | Interactive Mode: "Clip negatives" is honoured; "Sample + background" as an extra PDF page and as a live overlay of both raw spectra |
| V0.28 | Net Spectra History: "To PDF report" also saves the calibrated net spectrum; saved spectra reload as overlays (up to 30) - every spectrum keeps its own marks and calibration, the dropdown picks the active one. New rounded button design app-wide |
| V0.29 | Fixes: rounded-button halos; the interactive PDF's legends merge into one box inside the plot |
| V0.30 | Efficiency SIM (calculator, right side): Monte Carlo computes the full-energy-peak efficiency curve (30-3000 keV) for your drawn set-up - crystal, Marinelli beaker, shield castle, lid; saved curves form a library. The MC core was corrected - the curve is now physically shaped. Set-ups save/load as named files ("Setup Files") |
| V0.31 | "Evaluate Shielding": analytic shield transmission + Pb K-fluorescence check (not MC, ~+-30 %). Calculator: explicit "Calculate", Save/Load into "Activity Results". "Use reference point" anchors the SIM curve to a known reference. Saved data files follow a naming convention (<Prefix>_<name>_<date_time>.json). Interactive Mode: "Compton lines" tool. MC disclaimer: classic Marinelli beakers filled completely only |

The running version number sits small and grey in the bottom-right corner of the
window and in the title of the ReadMe window.

## License

Open source — see `LICENSE` (MIT) for the code, and `DATA_SOURCES.txt` for the
reference data. Author: SNE-OPEN LAB. Interface and engine work: QWEN3.8
FlashNext & QWEN4 35B. Source checked for third-party content (SBOM) by SCANOSS. The nuclide
data comes from published reference tables (BIPM-5 "Table of Radionuclides",
ICRP); it is stored locally in `schemes_bipm.json`, `bipm_extra.py` and
`nuclide_schemes*.py`. These are the values themselves (half-lives, branches,
gamma energies, intensities) named by their source — every nuclide names its
volume of **BIPM-5 'Table of Radionuclides' (V1 2001 … V8 2013)**. No sentences
from those volumes are quoted: the text under a scheme page and the description
lines in the data files are written here from the data fields. Check the current
terms of use of the reference tables before republishing the data files on their
own.

> This software is a private, non-commercial hobby project and is provided
> 'as is', without warranty of any kind. Use at your own risk. The author is not
> liable for any damages arising from its use.
