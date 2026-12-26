"""Independent offline verification. Python 3.9+, standard library only."""
import csv
from itertools import combinations
import json
import math as m
from pathlib import Path
import re
import sys

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

html = Path(__file__).with_name("index.html").read_text(encoding="utf-8")
data = json.loads(re.search(r'<script id="stations" type="application/json">(.+?)</script>', html).group(1))
require(len(data) == len(set(x[0] for x in data)) == 70, "station count or codes")
R = 6371.0088
t = m.radians(1/60)
gw = 8*t*R
pw = gw / m.cos((max(d[2] for d in data)+1)*t)

def location(row):
    code, name, lat, lon = row
    require(24*60 < lat < 46*60 and 122*60 < lon < 154*60, name)
    b, l = lat*t, lon*t
    flat = (l, m.log(m.tan(m.pi/4+b/2)))
    xyz = (m.cos(b)*m.cos(l), m.cos(b)*m.sin(l), m.sin(b))
    return (code, flat, xyz)

def distances(a, b):
    return (b[0], R*m.dist(a[1],b[1]), 2*R*m.asin(m.dist(a[2],b[2])/2))

places = list(map(location, data))
tested = reversed_count = 0
rows = []
for o in places:
    paths = [distances(o,p) for p in places if o != p]
    for a,b in combinations(paths,2):
        tested += 1
        if a[1] > b[1]:
            a,b = b,a
        dp, dg = b[1]-a[1], a[2]-b[2]
        if min(dp,dg) <= 0:
            continue
        reversed_count += 1
        if dp > pw and dg > gw:
            rows.append((min(dp/b[1],dg/a[2]),o[0],a[0],b[0],100*a[1]/b[1],100,a[2],b[2],dg))
rows.sort(reverse=True)
require((tested, reversed_count, len(rows), len(set(r[1] for r in rows))) == (164220,1126,295,62), "census")
require(rows[0][1:4] == ("UN","IS","WN") and abs(rows[0][-1]-92.213667271) < 1e-7, "Uno")
require(max(rows,key=lambda x:x[-1])[1:4] == ("YJ","MC","WN"), "largest difference")
require(min(rows,key=lambda x:x[6])[1:4] == ("OF","NG","AS"), "shortest example")
print(f"{tested} comparisons / {reversed_count} inversions / {len(rows)} pass both bounds")
print(f"First case {rows[0][1:4]} | {rows[0][6]:.3f} vs {rows[0][7]:.3f} km")
if len(sys.argv) > 1:
    with Path(sys.argv[1]).open(encoding="utf-8-sig",newline="") as f:
        reader = csv.reader(f)
        require(next(reader) == ["origin","screen_nearer","sphere_nearer","screen_short_index","screen_long_index","sphere_to_first_km","sphere_to_second_km","gap_km"],"header")
        supplied = list(reader)
    require(len(supplied)==len(rows),"CSV count")
    for i,(actual,ref) in enumerate(zip(supplied,rows),2):
        require(len(actual)==8 and tuple(actual[:3])==ref[1:4], f"row {i} identity")
        require(all(abs(float(x)-y)<1e-7 for x,y in zip(actual[3:],ref[4:])), f"row {i} values")
    print(f"CSV matched all {len(rows)} rows")
