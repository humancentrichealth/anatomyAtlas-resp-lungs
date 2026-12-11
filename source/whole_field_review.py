# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Reopen the neutral 56 field without assigning region-2 triangles to a local target."""
from collections import deque
from pathlib import Path
from struct import unpack_from
import json
import author as a
from proof_measure import lattice, STEPS

def whole_field_report():
    source=a.HERE/'native-whole-sac-b/export'/(a.SLUG+'.sdfb')
    measurements=json.loads((a.HERE/'pleura-separated-signs.json').read_bytes())
    anchors={'airway':(0.,.127,0.)}
    for side, item in measurements['registeredSideReadbacks'].items():
        anchors[side]=item['basalRecessCrossingMeasurements'][1]['lumenAnchorMetres']
    dims,phi,x,y=lattice(source)
    seeds={role:y(p) for role,p in anchors.items()}
    for role,seed in seeds.items():
        samples=[tuple(u+v for u,v in zip(seed,d)) for d in [(0,0,0),*STEPS]]
        seeds[role]=max((p for p in samples if all(0<=s<n for s,n in zip(p,dims))),
                        key=lambda p:phi(p))
    observation={}
    for role,seed in seeds.items():
        report={'sampledMetres':x(seed),'signMetres':phi(seed)}
        observation[role]=report
        if phi(seed)<=0:
            report['openAtWholeResolution']=None
            continue
        queue=deque([seed])
        visited={seed}
        exterior=False
        while queue:
            p=queue.popleft()
            exterior|=any(v in (0,dims[i]-1) for i,v in enumerate(p))
            for delta in STEPS:
                q=tuple(u+v for u,v in zip(p,delta))
                if q not in visited and all(0<=v<dims[i] for i,v in enumerate(q)) and phi(q)>0:
                    visited.add(q)
                    queue.append(q)
        report.update({'positiveNodes':len(visited),'openAtWholeResolution':exterior,
                       'reachesOtherPositiveAnchors':sorted(k for k,v in seeds.items() if k!=role and v in visited)})
    return {'wholeField':a.pin(source),'effectiveShape':dims,'signObservations':observation,
            'scope':'Unassigned whole-lung 56 field. Local same-frame selected sources establish typed picks and distinguish physiological potential pleural intervals from whole-lattice alias.'}

if __name__=='__main__':
    a.save(a.HERE/'whole-56-neutral-signed-replay.json',whole_field_report())
