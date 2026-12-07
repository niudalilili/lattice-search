
import flint, time, random
from flint import fmpz_mat
print("flint", flint.__version__)
m = fmpz_mat([[1,2],[3,4]])
names = [n for n in dir(m) if not n.startswith("_")]
print("fmpz_mat methods:", ", ".join(sorted(names)))
for cand in ("lll", "LLL", "is_lll_reduced"):
    print(cand, hasattr(m, cand))
import flint as f
print("has fmpz_mpoly:", hasattr(f, "fmpz_mpoly"), "| fmpz_poly_factor:", hasattr(f, "fmpz_poly_factor"))
