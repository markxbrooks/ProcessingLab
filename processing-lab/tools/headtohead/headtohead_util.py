"""Shared helpers for the head-to-head scripts."""
import glob
import os

# Programs of the original four-way comparison, in the order they are
# reported. Anything else found in a session (Stage 1 variants, for example)
# is appended in alphabetical order.
PREFERRED_ORDER = ["pl", "xds", "dials", "mosflm", "xds_sensor"]

LABELS = {
    "pl": "ProcessingLab",
    "xds": "XDS",
    "dials": "DIALS",
    "mosflm": "Mosflm+Aimless",
    "xds_sensor": "XDS+SENSOR_THICKNESS",
}


def discover_names(session, tag):
    """Merge names under ``session`` that have an Aimless log for ``tag``.

    Returns PREFERRED_ORDER first (those that exist), then the rest sorted,
    so adding a variant does not reorder the established columns.
    """
    pattern = os.path.join(session, "merge", "*", tag, "aimless.log")
    found = {os.path.basename(os.path.dirname(os.path.dirname(p)))
             for p in glob.glob(pattern)}
    ordered = [n for n in PREFERRED_ORDER if n in found]
    return ordered + sorted(found - set(ordered))


def label(name):
    """Display label for a merge name, falling back to the name itself."""
    return LABELS.get(name, name)
