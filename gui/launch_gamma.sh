#!/bin/sh
# Start helper for the gamma analysis window app.
#
#   sh gui/launch_gamma.sh --check   : only verify python + sources, print interpreter
#   sh gui/launch_gamma.sh           : start the analysis window (errors -> gui/app.log)
#
# Everything stays inside this workspace folder; nothing is bundled or frozen,
# so the analysis code remains plain, editable files.

SELF="$0"
GUI_DIR=$(CDPATH= cd -- "$(dirname -- "$SELF")" && pwd)
ROOT=$(CDPATH= cd -- "$GUI_DIR/.." && pwd)
SRC="$GUI_DIR/hard_subtract_gui.py"
LOG="$GUI_DIR/app.log"

if [ ! -f "$SRC" ]; then
    echo "Analyse-Fenster nicht gefunden: $SRC" >&2
    exit 127
fi

PY=""
for candidate in \
    "$ROOT/.venv/bin/python3" \
    /Library/Frameworks/Python.framework/Versions/Current/bin/python3 \
    /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 \
    /usr/local/bin/python3 \
    /opt/homebrew/bin/python3 \
    "$HOME/venv/bin/python3" \
    "$HOME/.venv/bin/python3" \
    /usr/bin/python3
do
    if [ -x "$candidate" ] && \
       "$candidate" -c "import matplotlib, numpy, PIL, tkinter" >/dev/null 2>&1; then
        PY="$candidate"
        break
    fi
done

if [ -z "$PY" ]; then
    echo "Kein Python mit matplotlib, numpy, Pillow und tkinter gefunden." >&2
    echo "Suchreihenfolge war: .venv in diesem Ordner, dann python.org," >&2
    echo "Homebrew, /usr/local, ~/venv, /usr/bin/python3." >&2
    echo >&2
    echo "Pakete in einen vorhandenen Python einbauen (Terminal):" >&2
    echo "    python3 -m pip install matplotlib numpy pillow" >&2
    echo "Test, der 'libs ok' ausgeben muss:" >&2
    echo "    python3 -c \"import matplotlib, numpy, PIL, tkinter; print('libs ok')\"" >&2
    echo >&2
    echo "pip darf nicht schreiben (Homebrew: externally-managed-environment) -" >&2
    echo "eigene Umgebung in diesem Ordner anlegen; dieser Starter sucht sie zuerst:" >&2
    echo "    cd \"$ROOT\"" >&2
    echo "    python3 -m venv .venv" >&2
    echo "    .venv/bin/python -m pip install -r requirements.txt" >&2
    echo >&2
    echo "Fehlt nur tkinter: tkinter gehört zum Python-Installer, nicht zu pip." >&2
    exit 127
fi

if [ "$1" = "--check" ]; then
    echo "OK: $PY"
    echo "OK: $SRC"
    exit 0
fi

cd "$ROOT" || exit 1
echo "=== $(date '+%Y-%m-%d %H:%M:%S') start: $PY $SRC ===" >> "$LOG"
"$PY" "$SRC" >> "$LOG" 2>&1
status=$?
if [ $status -ne 0 ]; then
    echo "Start fehlgeschlagen (Code $status). Letzte Zeilen aus gui/app.log:" >&2
    tail -n 25 "$LOG" >&2
fi
exit $status
