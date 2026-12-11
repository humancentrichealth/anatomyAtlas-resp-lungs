# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Degenerate-free welded topology, registered segment and cut evidence for release."""
from collections import deque
from hashlib import sha256
from pathlib import Path
from subprocess import run
from math import dist
from struct import unpack_from,pack,unpack
from itertools import product
from functools import lru_cache
import json,sys
import author as a
from attachment import registered_targets
from topology import inspect_leaf,decode_geometry
from crossings import surface_pair_screen

CENTROID_REPLAY=Path(__file__).parent/'native_cap_replay.py'

def exact_cap_cut(row):
    inputs=[row['sourceLeaf']['path'],row['sourceField']['path']]
    pin=Path(inputs[0]).parent.parent/'exact-paired-wall-registration.json'
    registration=json.loads(pin.read_bytes()) if pin.exists() else None
    extra=[registration['fullNativeFrameSource']['path'],row['role']] if registration else []
    result=run([sys.executable,'-B',str(CENTROID_REPLAY),*inputs,*map(str,row['planeABCD']),*extra],
          cwd='C:/github/synth',capture_output=True,encoding='utf8',check=True,timeout=240)
    value=json.loads(result.stdout)
    assert value['leafSha256']==row['sourceLeaf']['sha256'] and value['fieldSha256']==row['sourceField']['sha256']
    assert value['rawTissueTriangles']==row['rawRegion1Triangles'] and value['rawLumenTriangles']==row['rawRegion2Triangles']
    groups=value['connectedPositiveCapGroups']
    exact=sum(g['exactContourCentroids'] for g in groups)
    assert len(value['closedNativeContourAreasMm2'])>=1 and exact>=350 and row['rawRegion1Triangles']>=200, value
    value['compiledQualifiedTriangleCount']=exact
    value['offTargetComponents']=sum(g['exactContourCentroids']==0 for g in groups)
    value['unqualifiedRendererEdgeTriangles']=row['rawRegion2Triangles']-exact
    value['implementation']=a.pin(CENTROID_REPLAY)
    value['qualifiedTriangleFraction']=exact/row['rawRegion2Triangles']
    if registration:
        assert value['registeredFullMeshSha256']==registration['fullNativeFrameSource']['sha256']
        value['nativePairedWallRegistration']=a.pin(pin)
        value['excludedAdministrativeTriangleCount']=sum(g['classifications'].get('administrative-sector-edge',0) for g in groups)
        value['qualifiedAngularStationFractionOfLocalWindow']=.48/.52
        value['qualifyingAreaMm2']=sum(g['exactCentroidAreaMm2'] for g in groups)
        value['rawSignedAreaMm2']=sum(g['nativeAreaMm2'] for g in groups)
        value['qualifiedSurfaceAreaFractionOfRawNativeCap']=value['qualifyingAreaMm2']/value['rawSignedAreaMm2']
    return value

def lattice(path):
    raw=path.read_bytes()
    assert raw[:4]==b'SDFB'
    count=unpack_from('<I',raw,8)[0]; origin=unpack_from('<3f',raw,12); spacing=unpack_from('<3f',raw,24)
    scale=unpack_from('<f',raw,36)[0]; n=unpack_from('<3I',raw,40)
    stride=(len(raw)-64)//count; bricks={}
    for offset in range(64,len(raw),stride):
        x,y,z,k=unpack_from('<IIIB',raw,offset)
        bricks[k,x,y,z]=offset
    top=max(k[0] for k in bricks);shape=tuple((v*8-1)*2**top+1 for v in n)
    h=tuple(d/2**top for d in spacing)
    @lru_cache(maxsize=250000)
    def signed(p,level=top):
        x,y,z=p
        o=bricks.get((level,x//8,y//8,z//8))
        if o is not None:
            i=x%8+8*(y%8)+64*(z%8)
            value=unpack_from('<h',raw,o+64+2*i)[0]
            if value:return unpack('<f',pack('<f',value*scale))[0]
            return -scale/4 if raw[o+1088+i//8] & 1<<(i%8) else scale/4
        if not level:return 32767*scale
        axes=[[(v//2,1.)] if not v%2 else [(v//2,.5),(v//2+1,.5)] for v in p]
        return sum(wx*wy*wz*signed((i,j,k),level-1) for (i,wx),(j,wy),(k,wz) in product(*axes))
    def coords(p):
        return tuple(x+y*z for x,y,z in zip(origin,p,h))
    def quant(point):
        return tuple(max(0,min(n-1,round((p-o)/d))) for p,o,d,n in zip(point,origin,h,shape))
    return shape,signed,coords,quant

STEPS=tuple(tuple(s*v for v in offset) for offset in product((0,1),repeat=3) if any(offset) for s in (-1,1))

def flood(field,anchors,mode):
    shape,phi,geometry,idx=lattice(field)
    choices=[idx(x) for x in anchors]
    seeds=[p for p in choices if phi(p)>0]
    assert seeds, (anchors,[(p,phi(p)) for p in choices],field)
    q=deque([seeds[0]]); visited={seeds[0]:None}; endpoint=None
    while q:
        p=q.popleft()
        if any(x==0 or x==n-1 for x,n in zip(p,shape)):
            endpoint=p
            break
        for shift in STEPS:
            step=tuple(x+y for x,y in zip(p,shift))
            if step not in visited and all(0<=x<n for x,n in zip(step,shape)) and phi(step)>0:
                q.append(step);visited[step]=p
    ray=[]
    if endpoint is not None:
        step=endpoint
        while step is not None:
            ray.append(step)
            step=visited[step]
    return {'role':mode,'field':a.pin(field),'effectiveShape':shape,'anchor':geometry(seeds[0]),'anchorPhiM':phi(seeds[0]),
            'positiveVisitedNodes':len(visited),'boundaryReached':endpoint is not None,
            'boundaryWitnessMetres':[geometry(x) for x in ray[::-1]],
            'boundaryWitnessSignsM':[phi(x) for x in ray[::-1]]}

def topology_receipt(leaf):
    native=inspect_leaf(leaf)
    assert not any(native[k] for k in ('boundaryEdges','nonmanifoldEdges','unbalancedEdges','degenerateFaces'))
    verts,faces=decode_geometry(leaf)
    pairs=surface_pair_screen(verts,faces)
    assert pairs['crossingPairs']==0, (leaf,pairs)
    return {'asset':a.pin(leaf),'native':native,'properCrossingScreen':pairs}
