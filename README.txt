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
 Release     : V0.23  (09.12.2026)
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
  Schemes/  decay schemes of the nuclides
  AppIcon/  icon for the app wrapper "Gamma-Ninja.app"
  _tools/   test runs, pictures, backups of earlier versions
  App_Hinweise.txt   development diary (German), kept locally - see .gitignore


3. HOW TO USE IT, IN SHORT STEPS
--------------------------------
The form on the left is grouped into sections 1 to 6; below them the start
row and the Auto Detect button:

  1 Spectra in the INPUT folder
     Put two .csv files into INPUT; the one with more total counts becomes
     the sample, the other the background. "Swap roles" reverses that.
     "Open INPUT folder" (File menu) opens the folder.

  2 Decay chain (overlay + calibration)
     none / Th232 / U238 / U235, variant selectable. A chain calibrates the
     axis and draws every line of the series. "Scheme page" adds the extra
     page with the dominant chain (half-lives, alpha and beta arrows, the
     gamma lines used in this run marked in gold).

  3 Single nuclides (multi-select)
     Click the nuclides you want, Ctrl/Shift-click for several ones.
     Section 3b gives each selected nuclide its role:
        ROI/FWHM   peak search here, peak area and width in the table and
                   in roi.csv
        calibrate  its found peaks may shift the energy axis
        overlay    lines in the plot only, no evaluation
     Without a chain, only a nuclide that says "calibrate" moves the axis.

  4 Smoothing (--smooth)
     5 / 15 / 30 / 45 / 60 / 120 or none (none = raw spectrum).

  5 Plot ranges (zoom, keV) and log views
     Every range becomes one PDF page; add ranges, remove unwanted ones.
     "Log-scale views" adds a version with a logarithmic counts axis to
     every range - the linear pages stay as they are.

  6 Compton pattern analysis
     Compton analysis on/off, sensitivity "robust" (clear edges only) or
     "sensitive" (also weak ones). The log and the console report pages
     are written in English.
     ("Dark output" and "Open PDF afterwards" are app-wide switches and sit
     in V0.23 in the top-right row of the window, above the preview buttons;
     section 6 is the Compton pattern alone.)

  Analysis Options (below section 1)
     The three buttons decide how the spectrum is read; all three write a
     result PDF into OUTPUT.

     "Manual Overlay" (formerly "Run analysis") does the work: a result PDF
     named for its content (OUTPUT/2026-11-18_Eu155+K40_U238-sec.pdf),
     net.csv, roi.csv, the page preview in the window and the log below it.
     "Open PDF afterwards" (top-right) opens the PDF right away.
     May need inputs in sections 2, 3, 4, 5 and 6.

     "Auto Detect" runs without any entry and without any fit (see below).
     May need inputs in sections 4 & 5.

     "Interactive Mode" opens the net spectrum in its own window with pan
     and zoom; you mark the signals with the mouse (see below). Sections
     4 & 5 only shape the PDF report of this mode - the peak selection
     itself happens at the mouse.

  Auto Detect (in the Analysis Options box)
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

  Interactive Mode (V0.23, in the Analysis Options box)
     The net spectrum in its own window - pan with the right mouse button
     (drag), zoom with the wheel, "Reset view" restores, and "Reset calibration" drops
     the axis fit and all calibration anchors (the marks stay). Hovering the cursor
     over a signal shows a small info box that travels with the mouse: the
     energy at the cursor and the likely nuclides with a score (0-100, from
     the match window of the resolution model and the line strength; a chain
     member is named as such, e.g. Pb212 shows [thorium series]). When the
     hovered signal belongs to a decay chain, the box names the series and
     its score and the other signals of the series are marked in the
     spectrum as long as you hover (blue ticks).
     A left click marks the signal ("NA1", "NA2", ...) and opens the
     selection box: pick one of the proposed nuclides, or type a name in as
     an override - the line list of that nuclide appears, e.g. for Bi214 the
     609.3 keV line - and then "calibrate".
     The box lists EVERY nuclide whose line falls inside the match window in
     a scrollable list, each with its score - the window keeps the far-away
     nuclides out, so the list stays sensible. When the picked nuclide is a
     chain member, the box offers "chain auto + calibrate": it asks whether
     A second button, "chain auto (no calib)", assigns the same dominant
     chain signals as pure annotations - no calibration anchor.
     the dominant signals of that chain (rel. strength >= 0.2) shall be
     assigned to the peaks that carry them and the axis be calibrated over
     all of them - one click instead of marking each series member by hand.
     The report's annotations follow the Auto Detect look: a dashed vertical
     line with the label at its top. A mark can carry a second display mode,
     "ROI + FWHM": the signal is then drawn like in the manual overlay mode
     (red area, FWHM line, triangle at the tip) and the table adds FWHM and
     ROI counts - the simple mode lists centroid, delta and the calibration
     mode. When a chain was evaluated interactively, its decay-scheme page is
     added to the report as well. The calibration is the crowbar
     method of V0.23: one calibrated signal shifts the axis as a constant
     offset, two as a straight line, three or more as a polynomial; the
     calibration anchors are marked with a green ring (legend in the window)
     and deleting such a mark falls back to the remaining anchors. The user
     knows the sample better than the axis: an override plus "calibrate"
     fixes a brutal offset or gain error the automatic suggestions cannot
     see. "keep NA / no selection" leaves the mark unassigned. Every mark
     can be clicked again later: assign, delete, calibrate.
     While an offset calibration is active the info box shows the old
     suggestions (raw axis) next to the new ones (offset applied), both with
     their score; after a linear or polynomial fit it shows the plain list
     of the calibrated axis.
     "To PDF report" ends the mode: the window packs the session into
     OUTPUT/interactive_spec.json and the engine writes the report PDF
     (<date>_interactive.pdf): page 1 the spectrum with the table of your
     signals (centroid, delta, FWHM, ROI counts - an NA without a selection
     lists its best candidates with their score and delta), then the zoom
     pages of section 5, the decay-scheme pages of the selected nuclides,
     the line overview of chains and reference nuclides as always, and the
     console report. The PDF opens when written (if "Open PDF afterwards"
     is ticked). Smoothing (section 4) and ranges (section 5) shape the
     report only; the window itself shows the census-smoothed spectrum.
     Closing the window with X asks before discarding marks and
     calibration.
     Section 1 carries the clip checkbox ("Clip negative net counts to
     0"): it drives ALL analysis modes - the manual/auto runs (--clip)
     and the interactive window/report alike. The candidate lists and the
     PDF name the Barium K X-ray of a Cs-137 sample "Ba-X" ("Ba" works
     as an override). The Matrix mode checkbox (green on black) reaches
     the PDF as well (--matrix / apply_matrix_plot_mode), while the
     functional colours (NA marks, chain ticks, calibration rings) keep
     their values so every legend stays meaningful.
     The interactive window also carries a "Log y-axis" checkbox (a symlog
     scale, like the PDF's log views) so weak lines stay visible next to a
     strong one; its peak inventory smooths exactly once, like the auto path
     (an earlier double smoothing hid weak U238 lines).
     V0.23.2: clicking a mark again reopens its selection box for every
     change (both boxes now hang with the cursor as their bottom-left
     corner, above the click, so they never cover the mark; near the screen
     top they flip below). The window starts full screen ("Full screen"
     checkbox toggles it), and the hover box lists the WHOLE matched
     chain line by line - tick where a peak stands, dash where the line
     has no peak in this spectrum. The tick rule is the auto report's
     "the chain reaches it too" window, so a peak a few keV off a line
     (U238_weak: NA4 280.7 vs Pb214 295.2) is a chain signal there too.
     The hover/selection boxes are embedded panels placed over the
     plot (V0.23.3) - no OS windows at all, so nothing can ever
     inherit the full-screen state of the plot.
     The hover box forwards clicks/motions over a mark to the plot, so a
     mark stays editable even while the box covers it.
     Re-editing a mark now always shows the candidate list as well (the
     old code restored the selection WITHOUT the list, so the mask had
     nothing to pick from).
     The section-5 log checkbox also shapes the interactive report:
     every linear page gets its logarithmic twin.
     While the selection panel is open the hover box steps aside (it would
     sit on top of it near the cursor), and both panels flush their geometry
     right after placing, so the list is filled at the click itself.

  Preview on the right
     Change pages with the two arrow buttons in the preview header or in
     the page field, pick the part shown in "Zoom", "Full size" shows the
     page on the whole screen (own zoom, move it with the mouse or the
     arrow keys), plus "Open PDF" and "Open OUTPUT". Mouse wheel: over the
     form on the left the form moves, over the preview the image moves
     (Shift + wheel sideways).

  Menus
     File    : open INPUT folder, OUTPUT folder, result PDF, quit
     Settings: save preferences, restore default ranges, hide the title
               banner and the page logo
     (V0.23: "Dark output" and "Open PDF afterwards" moved to the top-right
      row of the window, above the preview buttons.)
     (V0.23 adds a third look to that top-right row: the "Matrix mode"
      checkbox - black background, glowing green text and lines, like a
      terminal; the functional colours keep their meaning.)
     Help    : ReadMe (README.txt) - this file, read in the window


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
window, and in the title of the ReadMe window (currently V0.23). Every
change of the interface gets the next number. The detailed development
notes live in the author's diary (German), which is kept out of this
repository; every state is also kept as a tag/commit here.

  V0.1 - V0.8   legend and status box out of the spectrum and into the page
                header, wheel behaviour, Compton labels in the band above the
                spectrum, ReadMe readable inside the app, delta column in the
                peak table, result PDF named by its content, new pictures
  V0.9          SNE seal at a fixed size on every page, page-logo switch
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
  V0.23         Interactive Mode: the net spectrum in its own window with
                pan and zoom, hover shows the likely nuclides with a score,
                a left click marks NA1, NA2, ... and opens the selection box
                (candidate, override, calibrate: crowbar method offset ->
                linear -> polynomial, green ring = calibration anchor, chain
                fingerprint as hover hint); the report PDF carries the user's
                signal table. UI: the start buttons moved into the "Analysis
                Options" box below section 1 (Auto Detect / Manual Overlay /
                Interactive Mode), "Dark output" and "Open PDF afterwards"
                to the top-right row, section 6 is the Compton pattern alone
                Marks sit exactly at the clicked position (no snap) and on the
                spectrum line (interpolated); chain members are named in the
                candidate lists ([thorium series] for Pb212)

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
