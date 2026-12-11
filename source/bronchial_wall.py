# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Smooth the shared distal outer skin before applying itself as the airway wall datum."""
from bronchial_chart import arbor, N, add, cross, dot, mul, sub, unit
from collections import defaultdict
from math import sqrt

def charts():
    tubes,mouths=arbor(False)
    ids={};vertices=[];patches={}
    def weld(point):
        p=tuple(round(v,9) for v in point)
        if p not in ids:
            ids[p]=len(vertices)
            vertices.append(p)
        return ids[p]
    for edge,rings in tubes.items():
        patches[edge]=[tuple(weld(p) for p in r) for r in rings]
    ends={key:tuple(weld(p) for p in ring) for key,ring in mouths.items()}
    boundary={v for ring in ends.values() for v in ring}
    faces=[]
    for rings in patches.values():
        for a,b in zip(rings,rings[1:]):
            for i in range(N):
                n=(i+1)%N
                faces.extend(((a[i],b[i],b[n]),(a[i],b[n],a[n])))
    neighbours=[set() for p in vertices]
    incident=[[] for p in vertices]
    for face in faces:
        for i in face:
            incident[i].append(face)
            neighbours[i].update(k for k in face if k!=i)
    if any(not n for n in neighbours):
        raise ValueError("Unlinked airway wall vertex")
    preserved=boundary|{i for i,p in enumerate(vertices) if p[1]>.103 and abs(p[0])<.020}
    def smooth(points,amount):
        return [p if i in preserved else add(p,mul(sub(tuple(
                sum(points[j][axis] for j in neighbours[i])/len(neighbours[i]) for axis in range(3)),p),amount))
                for i,p in enumerate(points)]
    outer=vertices
    for _ in range(3):
        outer=smooth(smooth(outer,.46),-.24)
    inner=[]
    for i,p in enumerate(outer):
        vectors=[]
        for u,v,w in incident[i]:
            e=sub(outer[v],outer[u]);f=sub(outer[w],outer[u])
            n=cross(e,f)
            if dot(n,n)>1.e-24:
                vectors.append(unit(n))
        mean=unit(tuple(sum(n[k] for n in vectors) for k in range(3)))
        min_dot=min(dot(mean,n) for n in vectors)
        thin=.00030*max(.35,min(1.,(min_dot+.05)/.65))
        thickness=.00072 if p[1]>.111 and abs(p[0])<.015 else thin
        inner.append(sub(p,mul(mean,thickness)))
    def material(points):
        return ({k:[[points[i] for i in r] for r in rings] for k,rings in patches.items()},
                {k:[points[i] for i in r] for k,r in ends.items()})
    return material(outer),material(inner)

