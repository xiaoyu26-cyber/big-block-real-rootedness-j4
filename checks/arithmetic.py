"""Select the interval backend. Both backends have identical proof predicates."""
import builtins
import os
if os.environ.get("BIGBLOCKS_BACKEND") == "mpfi":
    from mpfi_backend import iv, min_iv as min_bound, max_iv as max_bound
else:
    from mpmath import iv
    min_bound, max_bound = builtins.min, builtins.max
