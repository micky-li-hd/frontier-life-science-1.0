import gzip
import re
import sys
from pathlib import Path

for name in sys.argv[1:]:
    source = Path(name)
    mate = re.search(r'_([12])\.range\.gz$', source.name).group(1)
    target = source.with_name(source.name.replace('.range.gz', f'.m{mate}.fastq.gz'))
    count = 0
    try:
        with gzip.open(source, 'rt') as handle, gzip.open(target, 'wt', compresslevel=1) as output:
            while True:
                header = handle.readline()
                sequence = handle.readline()
                plus = handle.readline()
                quality = handle.readline()
                if not header or not all([sequence, plus, quality]):
                    break
                header = header.rstrip('\n')
                first, *rest = header.split(' ', 1)
                if first.startswith('@'):
                    first = first[1:]
                first = first.rstrip('/12') + f'/M{mate}'
                output.write('@' + first + (' ' + rest[0] if rest else '') + '\n')
                output.write(sequence + plus + quality)
                count += 1
    except (EOFError, gzip.BadGzipFile):
        pass
    print(source.name, 'mate', mate, 'reads', count, '->', target.name)
