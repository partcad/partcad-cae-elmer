#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""Make PartCAD's sandbox helpers importable, as they are when PartCAD runs the script.

The analysis script imports `cae_support`, which lives beside PartCAD's
meta-wrapper and is on `sys.path` whenever PartCAD runs an implementation --
and with it the record writer, and PartCAD's reader of a result, which the
tests read back what a run wrote with. Under pytest nothing put them there, so
this does: from the directory `$PARTCAD_WRAPPERS` names (a checkout of
PartCAD's `src/partcad/wrappers`, which is what CI tests against), or else from
the `partcad` installed beside the tests -- found without importing it. A
PartCAD too old to have them skips the tests that need them rather than failing
them, with the version they need said in the reason.
"""

import importlib.util
import os
import sys


def _wrappers():
    """Where PartCAD's wrappers are: '$PARTCAD_WRAPPERS', or the 'partcad' installed here; None for neither."""
    named = os.environ.get("PARTCAD_WRAPPERS")
    if named:
        return named
    spec = importlib.util.find_spec("partcad")
    for location in (spec.submodule_search_locations or []) if spec else []:
        return os.path.join(location, "wrappers")
    return None


WRAPPERS = _wrappers()
if WRAPPERS and os.path.isfile(os.path.join(WRAPPERS, "cae_support.py")) and WRAPPERS not in sys.path:
    sys.path.append(WRAPPERS)

sys.path.insert(0, os.path.dirname(__file__))
