#!/bin/bash
# ==================================================================
#  GAMMA-NINJA - double-click start for macOS
#
#  Double-clicking a .command file opens a Terminal window; the
#  analysis window opens with it and this Terminal shows the log and
#  any error. Engine and window program stay plain editable files -
#  nothing is frozen or bundled, a changed line takes effect at once.
#
#  Needs on the Mac: Python 3 with matplotlib, numpy and Pillow
#  (tkinter comes with Python). Spectra go into INPUT, results are
#  written to OUTPUT - both next to this file.
# ==================================================================
cd "$(dirname "$0")" || exit 1
SRC="gui/hard_subtract_gui.py"
if [ ! -f "$SRC" ]; then
    echo "Gamma-Ninja: $SRC was not found next to this file."
    echo "Keep this launcher in the Gamma-Ninja project folder."
    exit 127
fi

PY=""
for candidate in \
    "$PWD/.venv/bin/python3" \
    /Library/Frameworks/Python.framework/Versions/Current/bin/python3 \
    /opt/homebrew/bin/python3 \
    /usr/local/bin/python3 \
    "$HOME/venv/bin/python3" \
    "$HOME/.venv/bin/python3" \
    /usr/bin/python3 \
    python3
do
    if [ -x "$candidate" ] && \
       "$candidate" -c "import matplotlib, numpy, PIL, tkinter" >/dev/null 2>&1; then
        PY="$candidate"
        break
    fi
done

if [ -z "$PY" ]; then
    echo "Gamma-Ninja found no Python 3 with matplotlib, numpy, Pillow and tkinter."
    echo "Search order was: .venv in this folder, python.org, Homebrew, /usr/local,"
    echo "~/venv, /usr/bin/python3."
    echo
    echo "Put the libraries into a Python that exists (Terminal):"
    echo "    python3 -m pip install matplotlib numpy pillow"
    echo "Test that must print libs ok:"
    echo "    python3 -c \"import matplotlib, numpy, PIL, tkinter; print('libs ok')\""
    echo
    echo "If pip may not write (Homebrew: externally-managed-environment), make an"
    echo "environment in this folder - this launcher looks for it first:"
    echo "    cd \"$PWD\""
    echo "    python3 -m venv .venv"
    echo "    .venv/bin/python -m pip install -r requirements.txt"
    echo
    echo "Only tkinter missing: tkinter comes with the Python installer, not with pip."
    exit 127
fi

echo "Starting Gamma-Ninja with: $PY"
echo "(the analysis window opens; this Terminal shows the log and any error)"
echo
"$PY" "$SRC"
status=$?
if [ "$status" -ne 0 ]; then
    echo
    echo "Gamma-Ninja stopped, return code $status. The lines above say what went wrong."
    echo "Press Return to close this Terminal window."
    read _
fi
exit "$status"
