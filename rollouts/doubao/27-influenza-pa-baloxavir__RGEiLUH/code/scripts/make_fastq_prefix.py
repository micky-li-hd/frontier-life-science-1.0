#!/usr/bin/env python3
import gzip,itertools,sys
from pathlib import Path
src=Path(sys.argv[1]); dst=Path(sys.argv[2]); n=int(sys.argv[3])
with gzip.open(src,'rt') as inp, gzip.open(dst,'wt',compresslevel=1) as out:
    for line in itertools.islice(inp,4*n): out.write(line)
print(dst)
