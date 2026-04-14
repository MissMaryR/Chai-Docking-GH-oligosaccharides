#!/usr/bin/env python3
"""
parse_gh_info.py
================
Parses a GH_oligo_info.txt file and returns structured data.

Expected file format (three sections, separated by blank lines):

    GH - oligo pairs:
    39 - CL3, CR3, H2B, H3B, XY3
    41 - CL3, CR3, H2B

    [optional free-text lines, e.g. family description]

    39 - 174 822
    41 - 409 220

    CL3 = 3 glucose units beta 1-4
    H2B = ...   (or any description line — used as documentation only)

Rules for each section:
  Pairs      : "<ID> - <OLIGO>, <OLIGO>, ..."   (values contain letters/commas)
  Positions  : "<ID> - <INT> <INT>"             (two integers after the dash)
  Description: everything else is ignored by the parser (kept for human readers)
"""

import re
from pathlib import Path


# ------------------------------------------------------------------
# Glycan string library
# Maps oligo shorthand names to Chai-1 glycan notation (CCD codes).
# CCD codes used:
#   BGC = beta-D-glucopyranose
#   XYS = beta-D-xylopyranose  (beta linkages)
#   XYP = alpha-D-xylopyranose (alpha linkages)
#
# Bond syntax "X-1" = bond from O<X> of the preceding ring to C1 of
# the following ring.  Anomeric stereochemistry is set by the CCD code.
#
# To add a new oligo: add an entry here with a unique key matching the
# name used in GH_oligo_info.txt.
# ------------------------------------------------------------------
OLIGO_GLYCAN_STRINGS = {
    # cellotriose: Glc-beta1,4-Glc-beta1,4-Glc
    "CL3": "BGC(4-1 BGC(4-1 BGC))",
    # laminariose: Glc-beta1,3-Glc-beta1,3-Glc
    "CR3": "BGC(3-1 BGC(3-1 BGC))",
    # xylotriose: Xyl-beta1,4-Xyl-beta1,4-Xyl
    "XY3": "XYS(4-1 XYS(4-1 XYS))",
    # 2x Glc-beta1,4 + Xyl-alpha1,6 on the reducing end (3 sugars)
    "H2B": "BGC(4-1 BGC(6-1 XYP))",
    # Xyl-alpha1,6 on the non-reducing end + 3x Glc-beta1,4 (4 sugars)
    # Root BGC (non-reducing end) branches: O6 -> XYP and O4 -> chain
    "H3B": "BGC(6-1 XYP)(4-1 BGC(4-1 BGC))",
}

# ------------------------------------------------------------------
# Parsing helpers
# ------------------------------------------------------------------
_PAIR_RE = re.compile(
    r"^([A-Za-z0-9]+)\s+-\s+([A-Za-z][A-Za-z0-9,\s]+)$"
)
_POS_RE = re.compile(
    r"^([A-Za-z0-9]+)\s+-\s+(\d+)\s+(\d+)\s*$"
)


def parse(info_path: str | Path) -> dict:
    """
    Parse a GH_oligo_info.txt file.

    Returns
    -------
    dict with keys:
        "pairs"     : {gh3_id: [oligo, ...]}
        "positions" : {gh3_id: (pos_glu_int, pos_asp_int)}
        "oligo_strings" : {oligo_name: chai_glycan_string}

    Raises ValueError if an oligo name appears in the pairs section but
    has no entry in OLIGO_GLYCAN_STRINGS.
    """
    text = Path(info_path).read_text()

    pairs: dict[str, list[str]] = {}
    positions: dict[str, tuple[int, int]] = {}
    unknown_oligos: list[str] = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue

        m_pos = _POS_RE.match(line)
        if m_pos:
            gh3_id = m_pos.group(1)
            positions[gh3_id] = (int(m_pos.group(2)), int(m_pos.group(3)))
            continue

        m_pair = _PAIR_RE.match(line)
        if m_pair:
            gh3_id = m_pair.group(1)
            if gh3_id.lower() == "gh":          # skip header "GH - oligo pairs:"
                continue
            oligos = [o.strip() for o in m_pair.group(2).split(",") if o.strip()]
            pairs[gh3_id] = oligos
            for o in oligos:
                if o not in OLIGO_GLYCAN_STRINGS:
                    unknown_oligos.append(o)

    if unknown_oligos:
        missing = sorted(set(unknown_oligos))
        raise ValueError(
            f"Oligo(s) {missing} found in info file but not in OLIGO_GLYCAN_STRINGS. "
            f"Add them to parse_gh_info.py before proceeding."
        )

    missing_pos = set(pairs) - set(positions)
    if missing_pos:
        raise ValueError(
            f"No catalytic positions found for: {sorted(missing_pos)}. "
            f"Check GH_oligo_info.txt."
        )

    return {
        "pairs": pairs,
        "positions": positions,
        "oligo_strings": OLIGO_GLYCAN_STRINGS,
    }


# ------------------------------------------------------------------
# Quick CLI sanity check
# ------------------------------------------------------------------
if __name__ == "__main__":
    import sys, json

    path = sys.argv[1] if len(sys.argv) > 1 else "example/GH_oligo_info.txt"
    result = parse(path)
    print(json.dumps(
        {
            "pairs": result["pairs"],
            "positions": {k: list(v) for k, v in result["positions"].items()},
            "oligos_defined": list(result["oligo_strings"].keys()),
        },
        indent=2,
    ))
