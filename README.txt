========================================================================
 GAMMA-NINJA
 Gamma spectra: subtract the background, find the peaks, identify the
          nuclides, get several PDF pages as the result
========================================================================


 Detector: Designed for NaI(Tl) and CsI(Tl) scintillation detectors.
 Peak-search parameters, resolution model and nuclide matching are tuned
 for the typical FWHM (~7% at 662 keV) and Compton-continuum shape of
 these detectors. HPGe or high-resolution semiconductor spectra will
 produce unreliable peak counts and nuclide assignments.

 Author      : SNE-OPEN LAB
 Coding      : QWEN3.8 FlashNext & QWEN4 35B
 Code-Check  : SCANOSS SBOM
 License     : Open Source
 Release     : V0.31  (28.12.2026)
 This ReadMe: README.txt in the project folder - open it inside the app
              with Help > ReadMe (its own reading window, no editor).

AI ASSISTED ENGINEERING:
Not Just Prompt Slop - This software was built through rigorous iteration. 
The stats: ~24k lines of Python, 140 compute hours, and 60 hours of human interaction (v0.23) dedicated to bug fixing, testing,refinement and verification. It is a testament to the effort required to build real software with AI. As an ongoing project, this app is a beta-version release — stay tuned for future iterations focused on troubleshooting and enhancement. You can still expect bugs & mistakes - but we are on it to fix it.


0. WHAT THIS IS - AND WHAT IT IS NOT
------------------------------------
Gamma-Ninja is a private hobby project: one person's tool for looking at gamma
spectra, published because it might be useful to others. No company behind it,
no product, no sales, no support contract, no advertising, no commercial
interest of any kind. Free software under the MIT license, published exactly as
it is, WITHOUT ANY WARRANTY. 

It is a reading aid for spectra, not a released measuring instrument, and it makes no legal statement about a sample. Measuring
radioactive material follows the rules of the country you are in.

The example spectra in INPUT/ are a Th232 spectrum from a NORM source. NORM =
Naturally Occurring Radioactive Material: NORM is everywhere - soil, stone, building material, concrete and tiles, scale in water and pipe systems etc.
Such a sample is measured long enough that its own decay chains become visible.
The example is chosen so that a thorium series can be followed line by line.

1. WHAT THE APP DOES
--------------------
Gamma-Ninja takes two gamma spectra (sample and background, one CSV file
each), forms the difference and evaluates the net spectrum:

  - peak search in the net spectrum (signal/noise, peak area, width/FWHM)
  - matching to gamma lines from the decay schemes stored with the app
    (nuclide data in the project folder: schemes_bipm.json, bipm_extra.py,
    nuclide_schemes*.py - all local, no internet access)
  - energy calibration: found anchor peaks correct the energy axis
  - overlay lines of the selected nuclides or decay chain in the plot
  - Compton analysis: continuum, Compton edge and backscatter bump
    (their labels sit in the band above the spectrum, so the peak labels
    stay free; a clear peak standing on the proven edge or bump carries
    that mark instead of a separate 'NA' mark, V0.21)
  - peak table under the plot: label, detected, x, delta, fwhm, roi_lo,
    roi_hi, roi_width, roi_counts, rel_amp, roi_basis. delta = literature
    energy minus the energy found at x (keV), so it says how far this line
    is still off after the calibration
  - result as a PDF with several pages (one page per energy range,
    optionally a logarithmic one too) plus CSV files with the numbers

The engine is hard_subtract.py, the window program is
gui/hard_subtract_gui.py. Both are plain editable files in the project
folder - a changed line takes effect immediately.


2. LAYOUT OF THE PROJECT FOLDER
-------------------------------
  INPUT/    the two spectra (sample + background, any .csv names) - two
            example spectra are included in this release
  OUTPUT/   <date>_<nuclides>_<chain>.pdf, net.csv, roi.csv
            (rebuilt on every run; the PDF is named for its content,
            e.g. 2026-11-18_Eu155+K40_U238-sec.pdf; the PDF, net.csv and
            auto_detect.csv of one finished run are included as well)
  Your saved data (created on first use): Reference Points/ (RefP_*.json),
  Synthetic Calibration/ (SynCal_*.json), Setup Files/ (Setup_*.json),
  Activity Results/ (ActR_*.json), Net Spectra History/ (*.csv) - the
  data files follow the naming <Prefix>_<your name>_<date_time>.json
  (the app builds the name, you only type the middle)
  Schemes/  decay schemes of the nuclides
  AppIcon/  icon for the app wrapper "Gamma-Ninja.app"
  _tools/   test runs, pictures, backups of earlier versions
  App_Hinweise.txt   development diary (German), kept locally - see .gitignore


3. HOW TO USE IT, IN SHORT STEPS
--------------------------------
The form on the left is grouped into sections 1 to 6:

  1 Spectra in the INPUT folder
     Put two .csv files into INPUT; the one with more total counts becomes
     the sample, the other the background. "Swap roles" reverses that.
     "Open INPUT folder" (File menu) opens the folder.

     Right below section 1 the window shows the "Analysis Options" box: it
     lists the three ways to read a spectrum - Interactive Mode, Manual
     Overlay and Auto Detect. The explanation of these three modes follows
     further below (sections "Interactive Mode", "Manual Overlay" and
     "Auto Detect").

  2 Decay chain (overlay + calibration)
     none / Th232 / U238 / U235, variant selectable. A chain calibrates the
     axis and draws every line of the series. "Scheme page" adds the extra
     page with the dominant chain (half-lives, alpha and beta arrows, the
     gamma lines used in this run marked in gold).
     Relevant for Manual Overlay only: Auto Detect checks every chain on its
     own; Interactive Mode does not use it.

  3 Single nuclides (multi-select)
     Click the nuclides you want, Ctrl/Shift-click for several ones.
     Section 3b gives each selected nuclide its role (the two tick boxes
     "calibrate" and "ROI/FWHM" are independent):
        calibrate only   its found peaks may shift the energy axis, but there
                         is no ROI/FWHM evaluation (no roi.csv / table row)
        ROI/FWHM         peak search here, peak area and width in the table
                         and in roi.csv (does not move the axis on its own)
        calibrate + ROI  peak search, area/width in the table and in roi.csv,
                         and the peaks may shift the energy axis
        neither          lines in the plot only, no evaluation (overlay)
     Without a chain, only a nuclide that says "calibrate" moves the axis.
     Relevant for Manual Overlay only: Auto Detect checks every nuclide on
     its own; Interactive Mode does not use it.

  4 Smoothing (--smooth)
     5 / 15 / 30 / 45 / 60 / 120 or none (none = raw spectrum).
     Relevant for Manual Overlay and Auto Detect; Interactive Mode has its
     own Smooth box in the window (section 4 does not apply there).

  5 Plot ranges (zoom, keV) and log views
     Every range becomes one PDF page; add ranges, remove unwanted ones.
     "Log-scale views" adds a version with a logarithmic counts axis to
     every range - the linear pages stay as they are.
     Relevant for Manual Overlay and Auto Detect: they use them for the PDF
     pages. Interactive Mode does not use them (since V0.24) - its report
     pages are shaped by the window's own "PDF-preferences" button.

  6 Compton pattern analysis
     Compton analysis on/off, sensitivity "robust" (clear edges only) or
     "sensitive" (also weak ones). The log and the console report pages
     are written in English.
     ("Dark output" and "Open PDF afterwards" are app-wide switches and sit
     in V0.23 in the top-right row of the window, above the preview buttons;
     section 6 is the Compton pattern alone.)
     Relevant for Manual Overlay only: it needs the selected nuclides or
     chain; Auto Detect and Interactive Mode do not use it.

  Analysis Options (below section 1)
     The three buttons decide how the spectrum is read; all three write a
     result PDF into OUTPUT. They appear top to bottom in this order:
     Interactive Mode, Manual Overlay, Auto Detect.

     "Interactive Mode" is the preferred way to analyze a spectrum: it
     opens the net spectrum in its own window with pan and zoom; you mark
     the signals with the mouse (see below). The window's own Smooth box
     and the "PDF-preferences" button (plot ranges, log views, extra
     decay schemes) only shape the PDF report of this mode - the peak
     selection itself happens at the mouse.

     "Manual Overlay" (formerly "Run analysis") does the work: a result PDF
     named for its content (OUTPUT/2026-11-18_Eu155+K40_U238-sec.pdf),
     net.csv, roi.csv, the page preview in the window and the log below it.
     "Open PDF afterwards" (top-right) opens the PDF right away.
     May need inputs in sections 2, 3, 4, 5 and 6.

     "Auto Detect" runs without any entry and without any fit (see below).
     It is of experimental nature - handle its results with caution and
     prefer Interactive Mode. May need inputs in sections 4 & 5.

  Interactive Mode (V0.23, in the Analysis Options box)
     The preferred way to analyze a spectrum. For the spectrum you want to
     read yourself: the net spectrum opens in its own window and you decide
     signal by signal what it is. Nothing is assigned or fitted
     automatically.

     Look around: pan with the right or middle mouse button (drag), zoom
     with the wheel, "Reset view" restores the view, "Reset calibration"
     drops the axis fit and all calibration anchors (the marks stay). The
     wheel zooms freely along the energy axis; the counts axis follows the
     signals of the current view on every zoom and on every pan, so strong
     signals are never cut off or left outside the window. The window
     starts as a normal window ("Full screen" checkbox toggles full screen);
     the "Log y-axis" checkbox keeps weak lines visible next to a strong
     one (the log pages of the PDF carry no bands, no FWHM and no
     amplitude bars - the numbers stay in the table). The boxed "Stretch"
     slider (1x-100x) is a gentle visual gain for the same goal: it lifts
     weak lines next to a strong one in steps, so you can dial in just
     enough lift instead of jumping to the log view. It acts only in the
     linear view and switches itself off when "Log y-axis" is on. It is
     display-only - it never touches the data, the peak search, the
     statistics or the PDF export, and the counts axis rescales with it
     (the ticks move but always keep their true counts).

     Hover: a small info box follows the cursor - the energy at the cursor
     and the likely nuclides with a score (0-100). A member of a decay
     chain is named as such (Pb212 shows [thorium series]); while you
     hover such a signal the fellow signals of the series are marked in
     the spectrum, and the box lists the whole matched chain line by
     line - tick where a peak stands, dash where the line has no peak in
     this spectrum.

     Double-click: sets a new mark ("NA1", "NA2", ...) on free spectrum,
     or reopens the selection box of an existing mark. While a mark's box
     is open the mark wears an orange ring around its dot. In the box pick
     one of the proposed nuclides - a scrollable list of every nuclide
     whose line falls inside the match window, each with its score - or
     type a name in as an override (the line list of that nuclide appears,
     e.g. for Bi214 the 609.3 keV line). "keep NA / no selection" leaves
     the mark unassigned. A mark can carry "ROI + FWHM": it is then drawn
     like the manual overlay mode and the table adds FWHM and ROI counts.
     Picking a nuclide with several lines briefly shows its other lines as
     dashed hint lines in their own colour and resets the view so all of
     them are visible; the hints disappear when the box closes.
     - Press and hold the left button and drag over free spectrum: the
       selection box (rubber band). On release every mark whose dot sits
       inside the rectangle is selected and the selection info window
       opens: one row per mark (nuclide, literature line, position, delta
       to the literature value) with the buttons "Done" (close, clear
       selection) and "Delete" (remove all selected marks at once; the
       axis is re-fitted from the remaining anchors or back to raw).
     - Drag a mark (press on it, move, release) to move it - FWHM and ROI
       are recomputed at the new position; arrow keys Left/Right nudge the
       mark of the open selection box by one pixel, Shift+arrow by ten.
     - The selection box and the selection info window are movable: grab
       any text or frame area (cursor turns into the move handle) and drag
       it aside - lists and buttons keep their own function.
     Every mark can be edited again later: assign, delete, calibrate.

     Calibrate: a calibrated mark becomes an anchor, marked with a green
     ring. One anchor shifts the axis as a constant offset, two as a
     straight line, three or more as a polynomial; deleting an anchor
     falls back to the remaining ones. An override plus "calibrate" fixes
     an offset or gain error the automatic suggestions cannot see. When
     the picked nuclide is a chain member the box offers "chain auto +
     calibrate" (the dominant signals of the chain, rel. strength >= 0.2,
     are assigned to the peaks that carry them and the axis is calibrated
     over all of them - one click instead of marking each member by hand)
     and "chain auto (no calib)" (the same signals annotated, axis
     untouched). While an offset calibration is active the info box shows
     the old suggestions next to the new ones, each with its score.

     "To PDF report" ends the mode and writes the report PDF
     (<date>_interactive.pdf): page 1 the spectrum with the table of your
     signals (centroid, delta, FWHM, ROI counts - an NA without a
     selection lists its best candidates with their score and delta),
     then the zoom pages of the "PDF-preferences" ranges, the decay-scheme
     pages you selected in the "PDF-preferences" window (nothing is added
     automatically), the line overview of chains and reference nuclides,
     and the console report. The PDF opens when written if "Open PDF
     afterwards" is ticked. The window's own "Smooth" box (top bar, same
     list as section 4) and the "PDF-preferences" button (ranges, log
     views, schemes) shape the report - sections 4 and 5 do not apply
     here; the peak work happens at the mouse.
     Closing the window with X discards the session at once - it is taken
     as a deliberate cancel, no confirmation dialog.

     Historic spectra (Net Spectra History):
     "To PDF report" first asks for a name and saves the calibrated net
     spectrum (with date/time stamp) into the "Net Spectra History"
     folder. The "Load Historic Data" dropdown overlays previously saved
     spectra in the live preview (each in its own colour, max. 30;
     "Clear hist." removes them all). The spectrum dropdown (colour
     swatch + name) picks which loaded spectrum to work on: all spectra
     stay visible, but each keeps its OWN marks and calibration, and only
     the ACTIVE spectrum's marks are shown and go into the PDF. In the
     "PDF-preferences", "Sample + background on all pages" and "Include
     loaded historic spectra on all pages" overlay the raw spectra and/or
     the loaded historic spectra as extra curves on ALL pages (main,
     zoom, log) - the two options are mutually exclusive. Spectra without
     a calibration stay on the raw axis, and no two spectra ever share
     the same line colour.

     The "Compton lines" button (menu bar) marks the Compton pattern by
     hand: switch it on, click the spectrum twice for two dashed lines -
     left = "Backscatter Peak", right = "Compton Edge"; the area between
     them is filled + hatched = "Compton Continuum" (like the manual
     overlay). Saved per spectrum and included in the PDF's spectrum
     pages; switch the tool on again to re-place the lines.

     The "Backgr. Cal." button (menu bar) opens the background
     calibration tool. Over long counting runs the spectrum can
     drift, so sample and background no longer match line by line -
     the subtraction then leaves artifacts on sharp peaks. The tool
     aligns the sample to the background: two marks per spectrum
     (background = reference, linear fit - alignment only, the real
     energy calibration still happens on the net spectrum). Both
     spectra are shown at first; picking "Background" or "Sample"
     isolates that one spectrum for setting its marks (pick the same
     button again to show both). The "Marks" selector (2 / 3 / 4)
     sets how many anchors per spectrum: 2 = linear alignment, 3 or
     4 = a polynomial that passes exactly through the anchors
     (checked to stay monotonic - no folding of the energy axis).
     The "Stretch" slider (1-100x)
     lifts small signals for better visibility - the same visual
     gain as in the interactive window; display only, data
     unchanged. "Calibrate" rewrites the aligned
     sample raw data and saves it as INPUT/bgCal_<name>.csv (the
     original is renamed), then the net spectrum reloads
     automatically. CAUTION: raw data is modified. Helpful especially
     for very weak samples; for strong activities it is usually not
     needed. Good anchor lines: Pb fluorescence (~72-88 keV) and K40
     (1460 keV). Needs a sample AND a background in INPUT (not
     available with a single spectrum). Smoothing stays on - display
     only, saved raw data is never smoothed. "Cancel" aborts without
     changes.

  Manual Overlay (in the Analysis Options box)
     The classic way (formerly "Run analysis"): you set up what the engine
     should look for and it evaluates the spectrum in one run.
     Step by step:
     1. Spectra in the INPUT folder (section 1): two .csv files, the one
        with more total counts becomes the sample, the other the background
        ("Swap roles" reverses that). A background spectrum is required -
        without one the results may be wrong or the run may fail.
     2. Decay chain (section 2, optional): none / Th232 / U238 / U235 with
        a selectable variant. The chain is drawn over the spectrum, its
        lines can calibrate the energy axis, "Scheme page" adds the extra
        decay-scheme page of the dominant series.
     3. Single nuclides (sections 3 / 3b): select one or more nuclides
        (Ctrl/Shift-click) and give each a role - "calibrate" only (its
        found peaks may shift the axis, no ROI/FWHM), "ROI/FWHM" (peak
        search at its lines: area and width in the table and roi.csv, the
        axis stays), "calibrate + ROI" (both) or "neither" (lines drawn as
        an overlay only). Without a chain, only a nuclide marked
        "calibrate" moves the axis.
     4. Smoothing (section 4), plot ranges (section 5 - one PDF page per
        range, "Log-scale views" adds log versions) and Compton pattern
        analysis (section 6, off by default) shape the report.
     5. "Manual Overlay" starts the run: the engine subtracts the
        background (negative net counts can be clipped to 0), searches the
        peaks of the selected chain and nuclides, calibrates the axis over
        the calibration markers and evaluates the ROI/FWHM regions.
     6. The result lands in OUTPUT: a PDF named for its content (e.g.
        2026-11-18_Eu155+K40_U238-sec.pdf), net.csv, roi.csv, the page
        preview in the window and the log below it. "Open PDF afterwards"
        (top-right) opens the PDF right away.
     With nothing selected (no chain, no nuclide) only the plain peak
     search runs.

  Auto Detect (in the Analysis Options box)
     Experimental nature: building an algorithm that assigns the
     radionuclides beyond any doubt is very hard. The result depends heavily
     on the SNR and on the detector calibration - treat it with caution and
     verify it yourself; the recommendation is to use Interactive Mode.
     Runs without any entry and without any fit. It searches the net spectrum
     (net counts smoothed with 30 bins) for every local maximum and numbers them
     NA1, NA2, NA3 ... - the same numbers mark the peaks in the spectrum plot
     ("NA1 - 83 keV"). Then the fixed order: first every NA peak against the
     decay chains - a series is a fingerprint - with a peak score from 0 to 100;
     above 70 points the peak belongs to that chain, below it the report says
     "no chain match found". After that every peak the chains did not explain,
     one by one (NA1, NA2, ...), against the gamma lines of the known nuclides,
     and - new in V0.15 - the patterns: a nuclide with two or more strong lines in
     the measured axis is judged with its whole pattern, the other signals of the
     same nuclide are searched for, a companion is worth +8 points (max +16) and a
     strong line of the pattern that carries no signal costs 18 points (max -40).
     Finally the summary in two parts: the decay chain that was found, with
     all the signals it claims (a chain claims only when at least two of its lines
     stand above the score line), and the signals no chain explains, each with its
     most probable isotope. No calibration, no ROI, no FWHM evaluation, no fit:
     Auto Detect indicates. Everything it found is in the result PDF, on the
     table pages "Auto Detect 1 - peak inventory", "Auto Detect 2 - cross-check
     with the decay chains", "Auto Detect 3 - peaks without a chain match,
     against the single nuclides", "Auto Detect 3b - signals that belong together
     (pattern of one nuclide)", "Auto Detect 4a - the decay chain found, with
     all its signals" and "Auto Detect 4b - the signals that belong to no chain"
     (4a is skipped when no chain was found), and in auto_detect.csv: solid
     signals in bold, the most probable hits framed in colour, a half-life column,
     and the best candidate of every peak named even when it stays below the
     score line. The window itself shows no candidates - you read the PDF and
     pick your nuclide there.
     The checkmark next to the Auto Detect button ("also short-lived
     nuclides (fresh samples)") adds the nuclides with a half-life under a
     year, which are otherwise left out because a stored sample no longer
     holds them.

  Preview on the right
     Change pages with the two arrow buttons in the preview header or in
     the page field, pick the part shown in "Zoom", "Full size" shows the
     page on the whole screen (own zoom, move it with the mouse or the
     arrow keys), plus "Open PDF" and "Open OUTPUT". Mouse wheel: over the
     form on the left the form moves, over the preview the image moves
     (Shift + wheel sideways).

  Menus
     File    : open INPUT folder, OUTPUT folder, result PDF,
               activity calculator (V0.25+), quit
     Settings: save preferences, restore default ranges, hide the title
               banner
     (V0.23: "Dark output" and "Open PDF afterwards" moved to the top-right
      row of the window, above the preview buttons.)
     (V0.23 adds a third look to that top-right row: the "Matrix mode"
      checkbox - black background, glowing green text and lines, like a
      terminal; the functional colours keep their meaning.)
     Help    : ReadMe (README.txt) - this file, read in the window

  Activity calculator (V0.25+)
     A separate window that turns ROI counts into an activity concentration
     (Bq/kg) - no spectrum analysis needed. Open it with the "Calculator"
     button in the top-right row of the window, or via File > "Activity
     calculator (Bq/kg)".

     Left side - Bq/kg by comparison with a reference
     measurement:

     Reference (saved automatically): activity concentration (Bq/kg), mass
     (kg), ROI counts and measuring time of one reference measurement. The
     window derives the calibration factor CF = A(REF)/R(REF) (Bq per CPS).
     Named reference sets can be saved, loaded, edited and deleted with a
     file name (Save / Load / Delete / New).

     Sample: name, net mass (kg), ROI counts, measuring time and the
     uncertainty in % (default 25). Result: activity (Bq) and activity
     concentration (Bq/kg) with the error range from -> to.

     Plot: every saved measurement as a point with error bar, annotated
     with name, nuclide and date - at most 5 points at a time, the rest via
     the scroll bar. Click a point to load its values back; Shift+Click
     marks a point (orange). "Save to PDF" exports the marked points (in
     their own colour) plus an optional free-text note, in the window's
     display mode (light / dark / matrix).

     Calculate / Save / Load: the activity is computed by an explicit
     "Calculate" click; "Save" writes the values into a named file in the
     Activity Results folder, "Load" reads them back into the plot.

     Right side - Efficiency SIM (Monte Carlo), the alternative calibration:

     Setup sketch: your set-up drawn as a 2.5D cutaway - crystal, Marinelli
     beaker, shield castle (walls / floor), lid, sample. Every part has its
     own dialog + confirmation checkbox; parts sticking into each other are
     refused before the simulation. Lead shot asks for the LeadBB diameter -
     the packing model derives the shield density. The shield, copper liner
     and lid do NOT enter the efficiency curve.

     Sample matrix: in the Sample dialog - presets (Soil (dry), Forest soil
     (loose), Water, Air filter, ...) plus an editable density; the density
     is the dominant attenuation parameter in the sample.

     Simulate efficiency: the Monte Carlo computes the full-energy-peak curve
     (30-3000 keV, nuclide-independent). "Curve resolution" selects the grid
     points (32 / 64 / 128 / 256, default 64); the loading bar runs in the
     curve window. Valid for classic Marinelli beakers filled completely only.

     Curve window: your saved curves as a library (dropdown / overlay /
     delete - only files you saved are listed); the nuclide selected at the
     top left is marked on the curve. "Save simulation as file" writes the
     curve into Synthetic Calibration. While a SIM curve is active, the
     sample activity is computed from the curve at the selected line (it
     takes precedence over the reference factor).

     Use reference point: anchors the whole curve to a reference of known
     activity - the reference is reproduced exactly and the MC bias is
     corrected (one point assumes a roughly constant bias over energy).

     Evaluate Shielding: an analytic (~+-30 %, not Monte Carlo) check of the
     sketch's shield - transmission per 300 keV band + Pb K-fluorescence
     report.

     GEOMETRY NOTE (also a banner in the window): the sample measurement
     must use exactly the same geometry as the reference measurement -
     same container, same position, same detector setup. The calibration
     factor only holds for that geometry; anything else voids CF - and
     every result. ROI counts are net counts (background already
     subtracted), e.g. the values the analysis reports for a peak.


4. WHICH PAGES END UP IN THE PDF
--------------------------------
One page per chosen energy range (default 0-1000 / 1000-2000 /
2000-3000 keV), plus one extra page per range when "Log-scale views" is
on. When a calibration is applied (decay chain or "calibrate" nuclides),
an extra "unfitted" page comes along: overlay at the literature energies,
axis without correction, no score table. The score table appears on the
main page when the calibration fits, and with a chain and "Scheme page"
the page of the dominant decay chain is added. Each page title names the
range, the overlay and the calibration; the legend and the status box
("fitted" / "unfitted" / "log") sit in the header to the right of the
title, not over the spectrum. Peak labels (nuclide, energy, intensity)
sit in the free band above the curve.
Under a plot sits a table: either the peak/ROI table (label, detected, x,
delta, fwhm, roi_lo, roi_hi, roi_width, roi_counts, rel_amp, roi_basis) or
- when a chain calibrated the run - the chain score table. In both, the
difference between the literature energy and the measured energy is
visible: "delta" in the peak table, "Residual" in the score table.


Auto Detect summary pages: 3b lists the signals that belong to one pattern (one
nuclide, several strong lines in the axis) with the score before and after the
pattern; 4a lists the decay chain that was found - its total
score over the whole inventory and every signal it claims, each signal named
with the chain member whose line it is; 4b lists only the signals that no chain
explains, best peak score first, with the most probable isotope. When no chain
was found, 4a is skipped and 4b covers every signal.

5. STARTING THE APP
-------------------
macOS  : double-click "Gamma-Ninja.app" (it finds the project folder next to
         itself), or "Start_Gamma_Ninja.command" if you want a terminal window
         with the log. In a terminal:  python3 gui/hard_subtract_gui.py
Windows: double-click "Start_Gamma_Ninja.bat" - it looks for a Python 3 that
         has matplotlib and Pillow, starts gui\hard_subtract_gui.py and shows
         the interpreters it can see if none of them has the libraries.

   Install the three libraries once (the analysis itself needs no internet):

   Windows, in a Command Prompt (start menu -> cmd):
       py -0p
       py -3 -m pip install matplotlib numpy pillow
       py -3 -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
   access denied:  py -3 -m pip install --user matplotlib numpy pillow
   no Python yet:  winget install -e --id Python.Python.3.13
       (or the python.org installer with "Add python.exe to PATH" ticked)
   "No module named '_tkinter'": tkinter comes with the Python installer,
       not with pip - reinstall Python with "tcl/tk and IDLE" ticked.

   macOS, in Terminal:
       python3 --version
       python3 -m pip install matplotlib numpy pillow
       python3 -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
   If pip answers "externally-managed-environment" (Homebrew Python) or if
   python3 asks for developer tools, make an environment of its own here:
       cd "/pfad/zu/Gamma-Ninja"
       python3 -m venv .venv
       .venv/bin/python -m pip install -r requirements.txt
   the same on Windows:
       py -3 -m venv .venv
       .venv\Scripts\python -m pip install -r requirements.txt
   Every launcher looks for .venv in this folder before any other Python.

Errors after a double-click: gui/app.log (the macOS launchers write it; the
Windows launcher keeps the log in its own console window)
Start notes in short: section 5 above; the window writes gui/app.log.


6. LIMITS WORTH KNOWING
-----------------------
  - Two CSV files are needed; with nothing selected (no chain, no nuclide)
    only the plain peak search runs.
  - Auto Detect is a report, not a decision: what it shows depends on the
    smoothing (fixed 30 bins for its peak census) and on the score line
    (70 points), so check both in the log before you trust a candidate. A
    peak can be claimed by a chain and still sit too far from its line -
    that shows up as "no chain match found".
  - Lines, intensities and half-lives come from the local schemes; newly
    added nuclides may be missing there.
  - save_svg_plot does not know the Compton markers yet (nothing is
    missing on the PDF path).


7. VERSION
----------
The running number sits small and grey in the bottom-right corner of the
window, and in the title of the ReadMe window (currently V0.31). Every
change of the interface gets the next number. The detailed development
notes live in the author's diary (German), which is kept out of this
repository; every state is also kept as a tag/commit here.

  V0.1 - V0.9   legend and status box out of the spectrum and into the page
                header, wheel behaviour, Compton labels in the band above the
                spectrum, ReadMe readable inside the app, delta column in the
                peak table, result PDF named by its content, new pictures
  V0.10         English console text at the source, dark output by default
  V0.11         decay schemes read in one direction, mirrored for two daughters
  V0.12         Auto Detect: peak inventory NA1, NA2, ... and the chain check
  V0.13         Auto Detect scoring and the way its list is built
  V0.14         Auto Detect as readable table pages, one score per row
  V0.15         Auto Detect: signals that belong together (patterns, page 3b),
                a chain claims only an established series
  V0.16         Auto Detect: one maximum - one line, axis notes shown but never
                applied, chain variants and what a sample rules out
  V0.17         Auto Detect: prominence gate for the peak inventory, diagnostic
                anchors for the chains, colours of the summary box
  V0.18         Auto Detect: line-by-line chain intensities, "chem-sptd" as the
                variant name
  V0.19         X-ray range analysis and annotation fix: chain must-lines,
                X-ray pattern lines, photopeak rule
  V0.20         decay-scheme pages with readable rare-branch labels and our own
                text, spectrum peak labels anchored on the peak
  V0.21         Compton pattern names its peak; manual mode can fit the axis
                over all chosen lines
  V0.22         Auto Detect: one fingerprint window per decay chain, an axis
                note carries its own signal lines, a series that only borrows
                another series' fingerprint is named and held below the score
                line - single nuclides are judged exactly as before
  V0.23         Interactive Mode: the net spectrum in its own window - mark
                signals, identify and calibrate them yourself; the report
                PDF carries your signal table
  V0.24         GUI look: the windows are dark grey in all modes (independent
                of the macOS system appearance), light colours only in the
                preview image and the PDF; own grey buttons with white text,
                dark hover highlight; Interactive Mode: "PDF-preferences"
                button (plot ranges, log views, decay schemes - added only by this selection), section
                5 no longer feeds the interactive report; checkbox texts wrap
                instead of being cut off
  V0.25         Activity calculator: a separate window (Calculator button in
                the top-right row, File menu) turns ROI counts into Bq/kg via
                a calibration factor from a reference measurement; the
                measurement history as a plot with error bars - click a point
                to load it, scroll bar for the rest
  V0.26         Calculator: named reference sets (save / load / edit /
                delete); 'Save to PDF' exports the marked points.
                Interactive Mode: ROI and FWHM follow the peak's true extent
                (the signal feet) with a local baseline
  V0.27         Interactive Mode: 'Clip negatives' is honoured; 'Sample +
                background' as an extra PDF page and as a live overlay of
                both raw spectra
  V0.28         Net Spectra History: 'To PDF report' also saves the
                calibrated net spectrum; saved spectra reload as overlays
                (up to 30) - every spectrum keeps its own marks and
                calibration, the dropdown picks the active one. New rounded
                button design app-wide
  V0.29         Fixes: rounded-button halos; the interactive PDF's legends
                merge into one box inside the plot
  V0.30         Efficiency SIM (calculator, right side): Monte Carlo
                computes the full-energy-peak efficiency curve (30-3000 keV)
                for your drawn set-up - crystal, Marinelli beaker, shield
                castle, lid; saved curves form a library. The MC core was
                corrected - the curve is now physically shaped. Set-ups
                save/load as named files ('Setup Files')
  V0.31         'Evaluate Shielding': analytic shield transmission + Pb
                K-fluorescence check (not MC, ~+-30 %). Calculator: explicit
                'Calculate', Save/Load into 'Activity Results'. 'Use
                reference point' anchors the SIM curve to a known reference.
                Saved data files follow a naming convention
                (<Prefix>_<name>_<date_time>.json). Interactive Mode:
                'Compton lines' tool. MC disclaimer: classic Marinelli
                beakers filled completely only

DATA_SOURCES.txt names the reference works behind the numbers (BIPM - Table of
Radionuclides, volumes 1-8, and ICRP), the license terms of that material and
the attribution text to keep with it.

8. LICENSE
----------
A private, non-commercial hobby project. Open source: use, modification and
redistribution are free within the open-source terms; the license text (MIT)
is in the LICENSE file.
Author: SNE-OPEN LAB. Interface and engine work:
QWEN3.8 FlashNext & QWEN4 35B. Source checked for third-party content (SBOM) by
SCANOSS.

The MIT terms above cover the code and the documentation of this folder. The
nuclide data (half-lives, decay branches, gamma energies and intensities) are
values taken from published reference tables - the eight volumes of BIPM-5
'Table of Radionuclides' (V1 2001, V2 2004, V3 2006, V4 2008, V5 2009, V6 2011,
V7 2012, V8 2013; the data files name the volume of every nuclide, e.g.
'vol': 'V4') - and from ICRP, stored locally and named by their source in the
data files ('source': 'BIPM-5', V1..V8). Nothing from those volumes is quoted:
the short text under a decay-scheme page and the description lines in the data
files are sentences written here from the data fields themselves. Before publishing the data
files elsewhere than in this project, check the current terms of use of the
reference tables and keep the attribution with them.

No warranty: this software is provided 'as is', without warranty of any
kind. Use at your own risk. The author is not liable for any damages
arising from its use.

========================================================================
