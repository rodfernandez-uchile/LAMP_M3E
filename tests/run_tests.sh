#!/bin/sh
# Needs Python 3 and GNU Octave.
cd "$(dirname "$0")" || exit 1
python3 extract_functions.py ../LAMP_M3E.m app_functions.m &&
octave-cli --no-gui -q --eval "source app_functions.m; source setup_model.m; source test_model.m"
