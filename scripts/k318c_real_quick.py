"""Kepler-318 c: the default test alone on the real light curve in one cadence mode (fix / fixclean), for an interim
report while the full real-data jobs (k318c_jobs.py run real) are still running -> results_kepler/k318c/real_quick_<mode>.json"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k318c_jobs as J  # noqa: E402  (frozen pipeline path)

if __name__ == "__main__":
    import k318c_common as K
    from exomoons.config import RESULTS
    mode = sys.argv[1]
    c = K.context()
    keep, info = K.keep_for(c, mode)
    out = dict(mode=mode, **{k: v for k, v in info.items() if k != "dropped"})
    J._default(dict(p=c["p"], g=c["g"], lcd=c["lcd"], keep=keep), out, 1)
    (RESULTS / "k318c" / f"real_quick_{mode}.json").write_text(json.dumps(out, default=str))
    print({k: v for k, v in out.items() if not k.startswith("jk_")})
