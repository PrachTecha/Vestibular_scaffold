"""Stack the marker and neuronal channels for each section."""
import sys
from vgn.config import DATASETS
from vgn.load import load

which, src, work = sys.argv[1:4]
for d in DATASETS if which == "all" else [which]:
    print("==", d)
    load(d, src, work)
