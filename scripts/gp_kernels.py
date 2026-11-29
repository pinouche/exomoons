"""The GP rerun with richer noise models: one SHO term (default), two SHO terms (slow + fast), rotation + SHO."""
import sys
import time
import warnings
warnings.filterwarnings("ignore")
if __name__ == "__main__":
    from exomoons import vet
    pid, kernel = sys.argv[1], sys.argv[2]
    t0 = time.time()
    c = vet._context(pid)
    r = vet._gp_detect(c, kernel=kernel)
    print(pid, kernel, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()}, f"{time.time() - t0:.0f} s", flush=True)
