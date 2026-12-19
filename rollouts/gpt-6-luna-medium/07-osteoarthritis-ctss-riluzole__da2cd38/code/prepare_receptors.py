from pathlib import Path
for inp,out in [('2F1G.pdb','receptor.pdb'),('3N4C.pdb','receptor3.pdb')]:
 lines=[l[:16]+' '+l[17:] for l in Path(inp).read_text().splitlines(keepends=True)
        if l.startswith('ATOM  ') and l[21]=='A' and l[16] in ' A' and int(l[22:26])>=1]
 Path(out).write_text(''.join(lines)+'TER\nEND\n')
