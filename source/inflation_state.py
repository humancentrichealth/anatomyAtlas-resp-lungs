# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Two repeatable native lobe poses of the common pulmonary inflation chart."""
from math import prod
from pathlib import Path
import author as a
import lung_chart as c
from topology import decode_geometry

ANCHOR={'right':(-.055,.042,-.015),'left':(.060,.045,-.014)}
TRAVEL=(.006,.015,.008)

def transform(point,side,effort):
    if not isinstance(effort,(float,int)) or not 0.<=effort<=1.:
        raise ValueError('Pulmonary teaching effort must be between zero and one')
    anchor=ANCHOR[side]
    return tuple(o+(p-o)*(1+effort*k) for o,p,k in zip(anchor,point,TRAVEL))


def volume_geometry(path):
    p,t=decode_geometry(path)
    v=0.
    for a,b,c in t:
        ax,ay,az=p[a]; bx,by,bz=p[b]; cx,cy,cz=p[c]
        v+=ax*(by*cz-bz*cy)+ay*(bz*cx-bx*cz)+az*(bx*cy-by*cx)
    return abs(v)/6


def produce_levels(run):
    outputs=[];rows=[]
    for state,effort in (('reference',0.),('inspiration',1.)):
        for key,label,_ in c.LOBES:
            side,level=key.split('_'); var=key+'_'+state
            chart=c.middle() if level=='middle' else getattr(c,level)(side)
            moved=[[transform(p,side,effort) for p in ring] for ring in chart]
            rows.append(a.loft(var,moved,True,2,'linear'))
            rows.append(a.encode(var+'_leaf',var,a.IRI+'#'+label+'-'+state))
            outputs.append(f'{{key:"{key}-{state}.10d",resource:{var}_leaf}}')
    folder=a.HERE/run
    out=a.produce(folder,a.source(rows,outputs),'inflation.hmc')
    evidence=[]
    ratio=prod(1+k for k in TRAVEL)
    assert transform(ANCHOR['right'],'right',0.)==transform(ANCHOR['right'],'right',1.)
    assert transform(ANCHOR['left'],'left',0.)==transform(ANCHOR['left'],'left',1.)
    for invalid in (-.1,1.1):
        try: transform(ANCHOR['right'],'right',invalid)
        except ValueError: pass
        else: raise RuntimeError('Unbounded effort admitted')
    for key,label,_ in c.LOBES:
        side=key.split('_')[0]
        before=out/(key+'-reference.10d');after=out/(key+'-inspiration.10d')
        shape=decode_geometry(before)[0];pose=decode_geometry(after)[0]
        expected=tuple(min(p[i] for p in shape) for i in range(3))
        observed=tuple(min(p[i] for p in pose) for i in range(3))
        volume_0=volume_geometry(before); volume_1=volume_geometry(after)
        assert volume_1>volume_0 and abs(volume_1/volume_0-ratio)<.0003
        evidence.append({'lobe':label,'hilarPivotMetres':ANCHOR[side],
           'referenceLeaf':a.pin(before),'inspirationLeaf':a.pin(after),
           'referenceMinimumXYZMetres':expected,'inspirationMinimumXYZMetres':observed,
           'referenceVolumeM3':volume_0,'inspirationVolumeM3':volume_1,'volumeRatio':volume_1/volume_0})
    a.save(folder/'pose-geometry-receipt.json',{'axisGains':TRAVEL,'nativeGeometryPoses':evidence,
          'scope':'Prescribed low-amplitude teaching pose about fixed hilar pivots. Visceral pleural motion follows its affiliated lobe in the positional chart; parietal wall carries no coupled biomechanical or disease model.'})

if __name__=='__main__':
    import sys
    produce_levels(sys.argv[1])
