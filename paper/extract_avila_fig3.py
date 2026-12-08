import pymupdf as fitz, math, csv
d=fitz.open('/tmp/avila/a.pdf'); pg=d[2]
def conv(x,y):
    T=10**((x-100.6)/94.35)
    k=10**(-(y-104.94)/69.45)
    return T,k
groups={}
for x in pg.get_drawings():
    r=x['rect']
    if r.x0<80 or r.x1>290 or r.y0<56 or r.y1>211: continue
    if abs(r.width-2.0)<0.05 and abs(r.height-2.0)<0.05 and x['type']=='s' and x.get('color') in [(0.0,0.0,1.0),(0.0,0.0,0.6269530057907104),(0.5019530057907104,0.0,0.0),(1.0,0.0,0.0)]:
        cx,cy=(r.x0+r.x1)/2,(r.y0+r.y1)/2
        groups.setdefault(x['color'],[]).append(conv(cx,cy))
for c,v in groups.items():
    v.sort(); print(c,len(v),'T',round(v[0][0],2),round(v[-1][0],2),'kmax',round(max(a[1] for a in v),3))
import json; json.dump({str(k):v for k,v in groups.items()},open('raw.json','w'))
