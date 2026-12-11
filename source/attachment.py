# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Exact three-dimensional lobe containment checks for the complete bronchial chart."""
from pathlib import Path
from bronchial_chart import SEGMENTS, PARENT, centre, add, cross, dot, lerp, mul, sub
from topology import decode_geometry
from author import pin,save


def ray_crossings(mesh,point,direction=(1.,.193,.069)):
    vertices,triangles=mesh
    intersections=[]
    for t0,t1,t2 in triangles:
        a,b,c=vertices[t0],vertices[t1],vertices[t2]
        e1,e2=sub(b,a),sub(c,a)
        h=cross(direction,e2); det=dot(e1,h)
        if abs(det)<1.e-14:continue
        s=sub(point,a);u=dot(s,h)/det
        if not 0<=u<=1:continue
        q=cross(s,e1);v=dot(direction,q)/det
        if v<0 or u+v>1:continue
        t=dot(e2,q)/det
        if t>1.e-7:
            intersections.append(t)
    return sorted({round(t,8) for t in intersections})


def registered_targets(directory):
    meshes={l:decode_geometry(directory/(l.replace('-','_')+'.10d')) for l in {d[0] for d in SEGMENTS.values()}}
    evidence={}
    for key,(landmark,name) in SEGMENTS.items():
        tip=centre(key); origin=centre(PARENT[key])
        owners=[l for l,m in meshes.items() if len(ray_crossings(m,tip))%2]
        expected=meshes[landmark]
        identified_sites=[]
        for s in (.6,.72,.84,.94,1.):
            point=lerp(origin,tip,s)
            crossings=ray_crossings(expected,point)
            if len(crossings)%2: identified_sites.append({'pointM':point,'forwardRayMetres':crossings[0]})
        evidence[key]={'segment':name,'receivingLobe':landmark,'tipMetres':tip,'contains':owners,
                       'registeredInteriorStations':identified_sites}
    return evidence

if __name__=='__main__':
    import sys
    result=registered_targets(Path(sys.argv[1]))
    for k,v in result.items():print(k,v['contains'],len(v['registeredInteriorStations']))
