from pathlib import Path
import json
src=Path('../arp-gravity-pilot-22/field.py').read_text()
exec(src[src.index('import numpy'):src.index('protocol=')]+src[src.index('pc='):src.index('rows=[]')].replace('L=8000.','L=box'))
out=[]
for box,n in [(8000,63),(12000,95),(16000,127)]:
    a,b=[solve(n,.01,h,length) for h,length in [(0,0),(1e-6,10)]]
    assert all(s['positive'] and s['residual']<1e-8 for s in (a,b))
    x,y=a['acceleration_a0'],b['acceleration_a0']
    out.append(dict(box=box,n=n,aqual=a,detuned=b,maxPct=gap(y,x)))
    print(box,gap(y,x),flush=True)
    Path('boxes.json').write_text(json.dumps(out,indent=2))
