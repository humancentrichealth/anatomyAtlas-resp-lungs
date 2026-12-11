# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact native posterolateral pleural wall registration through transverse mesh rays."""
from math import cos,sin,atan2,hypot
from pathlib import Path
import json
import sys

import author as a
from topology import decode_geometry

def transverse_edges(mesh,y):
    vertices,faces=mesh
    output=[]
    for tri in faces:
        points=[vertices[i] for i in tri]
        if min(p[1] for p in points)>=y or max(p[1] for p in points)<y:
            continue
        intersections=[]
        for p,q in zip(points,points[1:]+points[:1]):
            if (p[1]<y)==(q[1]<y):
                continue
            factor=(y-p[1])/(q[1]-p[1])
            intersections.append((p[0]+factor*(q[0]-p[0]),p[2]+factor*(q[2]-p[2])))
        if len(intersections)==2 and intersections[0]!=intersections[1]:
            output.append(intersections)
    return output

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

def crossing_axes(edges,center,direction):
    values=[]
    for p,q in edges:
        edge=(q[0]-p[0],q[1]-p[1])
        det=cross(direction,edge)
        if abs(det)<1.e-12:
            continue
        launch=(p[0]-center[0],p[1]-center[1])
        along=cross(launch,edge)/det
        u=cross(launch,direction)/det
        if along>0. and -1.e-7<=u<=1+1.e-7:
            values.append(round(along,8))
    return sorted(set(values))

def make_chart(mesh,side,which):
    sign=-1 if side=='right' else 1
    center=(sign*.101,-.018)
    # Physical wall stations also exist at the final exact axial plane.
    ys=(-.1075,-.105,-.103,-.100,-.097,-.093,-.089,-.086) if which=='cavity' else (-.110,-.1075,-.105,-.103,-.100,-.097,-.093,-.089,-.086,-.082)
    polars=[-.96+.52*i/24 for i in range(25)] if which=='cavity' else [-1.00+.60*i/24 for i in range(25)]
    witness=[]; groups=[]
    for y in ys:
        edges=transverse_edges(mesh,y); outer=[]; inner=[]
        for theta in polars:
            direction=(sign*cos(theta),sin(theta))
            hits=crossing_axes(edges,center,direction)
            assert len(hits)>=3,(side,y,theta,hits)
            visceral,parietal,external=hits[-3:]
            assert visceral<parietal<external,(side,y,theta,hits)
            def at(d):
                return (center[0]+d*direction[0],y,center[1]+d*direction[1])
            if which=='cavity':
                outside=parietal
                inside=visceral
                if y==-.100:
                    witness.append({'polarRadians':theta,'nativeParietalMetres':at(parietal),
                         'nativeVisceralMetres':at(visceral),'radialGapMetres':parietal-visceral})
            else:
                outside=external
                inside=visceral-.004
            outer.append(at(outside));inner.append(at(inside))
        ring=outer+inner[::-1]
        groups.append(ring[::-1] if side=='right' else ring)
    return groups,witness

def contract_internal_end_caps(rings,side):
    # Close the administrative cavity ends inside the original radial ranges.
    # Keep the registered cap plane, the paired wall rays and their diagonals.
    sign=-1 if side=='right' else 1
    center=(sign*.101,-.018)
    midpoint=-.70
    for ring in (rings[0],rings[-1]):
        n=len(ring)//2
        radii=[hypot(ring[k][0]-center[0],ring[k][2]-center[1]) for k in (n//2,n+n//2)]
        centre_distance=sum(radii)/2
        for i,p in enumerate(ring):
            theta=atan2(p[2]-center[1],sign*(p[0]-center[0]))
            theta=midpoint+.20*(theta-midpoint)
            distance=centre_distance+(1 if radii[i//n]>centre_distance else -1)*.002
            ring[i]=(center[0]+sign*distance*cos(theta),p[1],center[1]+distance*sin(theta))
    return rings


def make(tag,side,source,port_caps=False):
    mesh=decode_geometry(source)
    exterior,_=make_chart(mesh,side,'wall')
    cavity,stations=make_chart(mesh,side,'cavity')
    if len(stations)!=25:
        raise ValueError("The selected physical axial plane must have paired native registration")
    if port_caps:
        cavity=contract_internal_end_caps(cavity,side)
    rows=[a.loft('regional_wall',exterior,True,2,'linear'),
          a.loft('regional_native_gap',cavity[::-1],True,2,'linear'),
          a.assembly('costodiaphragmatic_window',[('registered-tissue-wall','regional_wall'),('native-gap','regional_native_gap')]),
          a.seal('sealed','costodiaphragmatic_window.mesh',a.TARGETS[side],48,side+'-registered-recess-paired-wall')]
    folder=a.HERE/tag
    proof=folder/'exact-paired-wall-registration.json'
    record={'fullNativeFrameSource':a.pin(source),'selectedAxialYMetres':-.100,'nativePairedSurfaceStations':stations,
         'scope':'Posterolateral sector of the unchanged measured full pleural interval. Administrative side and end walls close the exported same-frame field. The contracted-end variant closes the cavity around its remote mid-sector radial anchors. The anatomical parietal and visceral faces inside the selected sector are read directly from the native primary mesh.'}
    if not proof.exists():a.save(proof,record)
    a.produce(folder,a.source(rows,[f'{{key:"{side}.10d",resource:sealed.asset}}',f'{{key:"{side}.sdfb",resource:sealed.field}}']),'posterolateral-recess.hmc')

if __name__=='__main__':
    make(sys.argv[1],sys.argv[2],Path(sys.argv[3]),len(sys.argv)>4)
