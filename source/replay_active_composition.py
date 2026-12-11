# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Resolve the active Q42 display and replay the actual packed native combined anatomy."""
from collections import defaultdict
from itertools import product
from math import dist,floor
from pathlib import Path
from struct import unpack_from
import io
import json
import sys

import author as a
from topology import decode_geometry, read_cbor
from semantics import ask

HILAR_SOURCE_KEYS=set(('complete-distal-airway', 'right-pulmonary-artery','left-pulmonary-artery',
    'right-superior-pulmonary-vein','right-inferior-pulmonary-vein','left-superior-pulmonary-vein','left-inferior-pulmonary-vein'))

def index(bundle):
    with bundle.open('rb') as handle:
        header=handle.read(64)
        assert header[:4]==b'QBDL'
        at,size=unpack_from('<QQ',header,12);handle.seek(at)
        return {r['key']:r for r in read_cbor(io.BytesIO(handle.read(size)))}

def match_visual(combined,components):
    decoded,original_faces=decode_geometry(combined)
    # Material-aware compilation may duplicate positions for flat shading.
    ids={}
    for p in decoded:
        ids.setdefault(p,len(ids))
    verts=list(ids)
    faces=[tuple(ids[decoded[i]] for i in f) for f in original_faces]
    # Position quantization bounds are computed independently for the combined
    # native member and each retained standalone member.
    quantum=lambda vs:sum(((max(v[i] for v in vs)-min(v[i] for v in vs))/65535)**2 for i in range(3))**.5
    whole_quantum=quantum(verts)
    cell=2.e-5
    def bucket(p):
        return tuple(floor(x/cell) for x in p)
    grid=defaultdict(list)
    for i,p in enumerate(verts):grid[bucket(p)].append(i)
    surface={tuple(sorted(f)) for f in faces}
    offsets=tuple(product((-1,0,1),repeat=3))
    reports={}
    for name,asset in components.items():
        v,t=decode_geometry(asset);tolerance=whole_quantum+quantum(v)+1.e-7
        lookup=[]
        for p in v:
            key=bucket(p)
            candidates=[i for delta in offsets for i in grid[tuple(x+y for x,y in zip(key,delta))]]
            if not candidates:
                lookup.append((None,float('inf'))); continue
            i=min(candidates,key=lambda j:dist(p,verts[j]))
            lookup.append((i,dist(p,verts[i])))
        kept=0
        for tri in t:
            matched=[lookup[i][0] for i in tri]
            if all(i is not None for i in matched) and all(lookup[i][1]<=tolerance for i in tri) and tuple(sorted(matched)) in surface:
                kept+=1
        assert kept==len(t),(name,kept,len(t))
        reports[name]={'nativeSource':a.pin(asset),'sourceTriangleCount':len(t),
                      'matchedCombinedTriangles':kept,'maximumMatchedVertexDeviationMetres':max(d for _,d in lookup),
                      'combinedCoordinateEncodingBoundMetres':tolerance}
    return reports

def replay(bundle,export,folder,manifest):
    members=index(bundle)
    plan=json.loads(manifest.read_bytes())
    branches=plan['constituents']
    vault=export/'element.q42'
    root='<'+plan['assetId']+'>'
    predicates=lambda k:'<'+a.NS+k+'>'
    values=ask(folder,vault,f'SELECT ?member ?digest WHERE {{ {root} {predicates("recommendedInteriorDisplay")} ?choice . ?choice {predicates("hmcMemberKey")} ?member . ?choice {predicates("sourceSha256")} ?digest }}','display-graph-readback')
    assert len(values)==1
    chosen=values[0]['?member']
    assert chosen==branches[plan['layerChoice']]['member']
    assert plan['placement']=={'translationMetres':[0,0,0],'rigidQuaternionXYZW':[0,0,0,1]}
    reconciled={}
    for key,component in branches.items():
        member=component['member']
        payload=export/member.removeprefix('outputs/')
        index_entry=members[member]
        assert component['sha256']==bytes(index_entry['sha256']).hex()==a.pin(payload)['sha256']
        reconciled[key]=payload
    assert values[0]['?digest']==a.pin(reconciled[plan['layerChoice']])['sha256']
    components={k:v for k,v in reconciled.items() if k in HILAR_SOURCE_KEYS}
    assert set(components)==HILAR_SOURCE_KEYS
    seven=match_visual(reconciled['bronchovascular-combined-view'],components)
    exposed=match_visual(reconciled[plan['layerChoice']],components)
    from lung_chart import LOBES
    lobe_sources={name:export/'components'/(name+'.10d') for name,_,_ in LOBES}
    lobar_incidence=match_visual(reconciled['five-lobe-registered-view'],lobe_sources)
    body=decode_geometry(reconciled[plan['layerChoice']])[1]
    assert len(body)>sum(v['sourceTriangleCount'] for v in exposed.values())
    rendered=folder/'selected-combined-preview'
    if not rendered.exists():
        a.native(folder,['preview','--asset',reconciled[plan['layerChoice']],'--out',rendered,
                         '--hmc',bundle,'--asset-key',chosen],'native-display-execution.log')
    observation=json.loads((rendered/'review-receipt.json').read_bytes())
    assert observation['source']['sha256']==values[0]['?digest']
    report={'package':a.pin(bundle),'nativeAssemblyGraph':values,'selectedAssetKey':chosen,
            'viewMode':plan['layerChoice'],'placement':plan['placement'],'memberResolution':{k:a.pin(v) for k,v in reconciled.items()},
            'completeBronchovascularAssemblyTriangleMatches':seven,'cutawayBronchovascularAssemblyTriangleMatches':exposed,'fiveLobeRegisteredTriangleMatches':lobar_incidence,
            'nativeRenderedSourceReceipt':a.pin(rendered/'review-receipt.json'),
            'threeNativeViews':[a.pin(rendered/(name+'-view-assumed.png')) for name in ('front','side','three-quarter')]}
    proof=folder/'active-assembly-native-replay.json'
    if not proof.exists():a.save(proof,report)
    return report

if __name__=='__main__':
    bundle,export,folder,manifest=map(Path,sys.argv[1:5])
    folder.mkdir(exist_ok=True,parents=True)
    replay(bundle,export,folder,manifest)
