"""Plot pooled VGN subtype maps with uniform or animal-specific symbols."""
import sys, pickle
from vgn.config import SUBTYPES
from vgn.maps import draw

work, out = sys.argv[1:3]
only = sys.argv[3:]
for d, col, name, stem, rule in SUBTYPES:
    if only and stem not in only:
        continue
    sec = pickle.load(open(f"{work}/calls/{d}_sections.pkl", "rb"))
    for ba in (False, True):
        E, L, n, na = draw(sec, col, name, stem, ba, out)
        print("wrote", stem, "by_animal" if ba else "white", n, "cells", na, "animals", flush=True)
