#!/usr/bin/env python3

import sys
import json
import yaml
from pathlib import Path

def main(figaro_json, out_yaml, min_read_retention):
    figaro_json = Path(figaro_json)
    out_yaml = Path(out_yaml)

    with figaro_json.open() as f:
        candidates = json.load(f)

    if not candidates:
        raise RuntimeError(f"No candidates in {figaro_json}")

    # FIGARO's readRetentionPercent is e.g. 92.9 => convert to 0-1
    for c in candidates:
        c["readRetentionFrac"] = c["readRetentionPercent"] / 100.0

    # Filter by minimum read retention if specified (e.g. 0.6)
    filtered = [c for c in candidates if c["readRetentionFrac"] >= min_read_retention]
    if not filtered:
        # Fall back to "best overall" if none meet the threshold
        filtered = candidates

    # Sort by score descending (higher score is better in FIGARO)
    best = sorted(filtered, key=lambda c: c["score"], reverse=True)[0]

    trunc_f, trunc_r = best["trimPosition"]
    maxee_f, maxee_r = best["maxExpectedError"]
    read_frac = best["readRetentionFrac"]

    out_yaml.parent.mkdir(parents=True, exist_ok=True)

    payload = {
        "figaro_16S": {
            "trunc_len_f": int(trunc_f),
            "trunc_len_r": int(trunc_r),
            "maxee_f": float(maxee_f),
            "maxee_r": float(maxee_r),
            "read_retained_fraction": float(read_frac),
            "source": str(figaro_json)
        }
    }

    with out_yaml.open("w") as f:
        yaml.safe_dump(payload, f)

    print(f"Wrote FIGARO-derived parameters to {out_yaml}", file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(f"Usage: {sys.argv[0]} FIGARO_JSON OUT_YAML MIN_READ_RETENTION")
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
