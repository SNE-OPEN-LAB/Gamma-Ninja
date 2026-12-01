#!/bin/bash
# Startet die grafische Oberflaeche von hard_subtract.py (Doppelklick im Finder).
cd "$(dirname "$0")" || exit 1
exec python3 hard_subtract_gui.py
