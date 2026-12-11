# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure exact lateral pleural wall–space–visceral sequences and decode their native signs."""
from pathlib import Path
import json,sys
import author as a
from attachment import ray_crossings
from proof_measure import flood,lattice
from topology import decode_geometry

def lateral_measurement(mesh,side,y,z):
    sign=-1 if side=='right' else 1
    origin=(.26*sign,y,z); heading=(-sign,0.,0.)
    hits=ray_crossings(mesh,origin,heading)
    assert len(hits)>=3,(side,y,z,hits)
    outside,parietal,visceral=hits[:3]
    positions=[origin[0]-sign*d for d in hits[:3]]
    return {'stationYMetres':y,'stationZMetres':z,'orthogonalXYZMetres':[positions[0],y,z],
            'outerWallThenParietalThenVisceralXMetres':positions,
            'supportingWallThicknessMm':(parietal-outside)*1000.,
            'visiblePleuralPotentialGapMm':(visceral-parietal)*1000.,
            'lumenAnchorMetres':[(positions[1]+positions[2])/2.,y,z]}

def field_anchors(mesh,side):
    sites=[]
    for y,z in ((-.100,-.024),(-.101,-.062),(-.100,.012),(-.099,-.050),(-.102,-.002)):
        sites.append(lateral_measurement(mesh,side,y,z))
    return sites

def measure(whole,right,left,write):
    mesh=decode_geometry(whole)
    observations={}
    for side,leaf in (('right',right),('left',left)):
        field=leaf.with_suffix('.sdfb')
        focus=field_anchors(mesh,side)
        costal=[lateral_measurement(mesh,side,y,z) for y,z in ((.085,-.024),(.048,-.021),(-.010,-.013))]
        registration=leaf.parent.parent/'exact-paired-wall-registration.json'
        if registration.exists():
            radial=json.loads(registration.read_bytes())['nativePairedSurfaceStations']
            anchors=[tuple((x+y)/2 for x,y in zip(r['nativeParietalMetres'],r['nativeVisceralMetres'])) for r in radial[8:16]]
        else:
            anchors=[m['lumenAnchorMetres'] for m in focus]
        bounded=flood(field,anchors,side)
        observations[side]={'costalCrossingMeasurements':costal,'basalRecessCrossingMeasurements':focus,
                            'localNativePath':bounded,'nativeSourceLeaf':a.pin(leaf),
                            'sameCoordinateRegistration':a.pin(registration) if registration.exists() else None}
        print(side,[(k['visiblePleuralPotentialGapMm'],k['lumenAnchorMetres']) for k in focus],
            bounded['positiveVisitedNodes'],bounded['boundaryReached'],flush=True)
    separation={'mounted':a.pin(whole),'registeredSideReadbacks':observations,
          'interpretation':'A thin visual teaching gap between native parietal and visceral boundary surfaces and a deeper basal costodiaphragmatic recess. The model measurements exceed physiological costal film thickness. The right and left fields use geometrically separate hemithoraces in one registered coordinate chart.'}
    if write:
        assert not any(v['localNativePath']['boundaryReached'] for v in observations.values()),separation
        a.save(a.HERE/write,separation)
    return separation

if __name__=='__main__':
    p=Path(sys.argv[1]);mesh=decode_geometry(p)
    if len(sys.argv)==2:
        print(json.dumps({s:field_anchors(mesh,s) for s in ('right','left')},indent=2))
    else:
        measure(p,Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4])
