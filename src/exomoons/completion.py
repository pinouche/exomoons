"""Validate saved Pandora results independently of the queue's cancellation bookkeeping."""
import math

import numpy as np


def missing_parts(m, parts):
    """Return required but unmeasured parts. Applicability exemptions must be recorded."""
    from .vet import PLANET_EDGE
    missing = []
    cancelled = set(str(m.get("pandora_cancelled", "")).split(","))
    for part in sorted(set(parts)):
        if part == "wide" and PLANET_EDGE not in str(m.get("det_warnings_vet", m.get("det_warnings"))):
            continue
        na = m.get(f"na_{part}")
        if part in ("sap", "depth") and isinstance(na, (bool, np.bool_)) and na:
            continue
        try:
            finite = math.isfinite(float(m.get(f"dlnz_{part}")))
        except (TypeError, ValueError, OverflowError):
            finite = False
        candidate = m.get(f"cand_{part}")
        need_candidate = part not in ("aligned_s", "cap", "drop1", "drop2")
        if (part in cancelled or not finite or isinstance(m.get(f"error_{part}"), str)
                or (need_candidate and not isinstance(candidate, (bool, np.bool_)))):
            missing.append(part)
    return missing
