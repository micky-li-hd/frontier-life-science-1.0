import gzip
import sys
from pathlib import Path

for name in sys.argv[1:]:
    source = Path(name)
    target = source.with_suffix('.clean.fastq.gz')
    count = 0
    try:
        with gzip.open(source, 'rt') as handle, gzip.open(target, 'wt', compresslevel=1) as output:
            while True:
                lines = [handle.readline() for _ in range(4)]
                if not lines[0] or not all(lines):
                    break
                output.writelines(lines)
                count += 1
    except (EOFError, gzip.BadGzipFile):
        pass
    print(source.name, 'complete_reads', count, 'output', target.name)
