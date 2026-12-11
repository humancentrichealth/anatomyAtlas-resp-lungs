# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Explicit 18-segment metric bronchial arbor for native welded loft junctions."""
from math import atan2, cos, dist, pi, sin, sqrt

N=24
# Measured/truncated teaching points in mm. Every binary branch has one inlet
# and two exits; lobar names decorate the actual parent nodes.
P={
 'trachea':(0,173,-22,9.4), 'carina':(0,76,-23,8.9),
 'right-main':(-34,45,-23,7.4), 'left-main':(42,47,-22,6.7),
 'right-upper':(-52,67,-19,5.4), 'intermedius':(-52,13,-25,6.7),
 'right-middle':(-73,37,13,4.9), 'right-lower':(-72,-18,-38,5.8),
 'left-upper':(59,59,-16,5.8), 'left-lower':(65,-22,-36,5.6),
 'right-upper-pair':(-74,88,-27,4.3), 'right-basal':(-84,-53,-29,4.7),
 'right-basal-medial-pair':(-80,-69,0,3.9), 'right-basal-lateral-pair':(-106,-62,-52,3.9),
 'left-superior-division':(75,82,-19,4.6), 'left-lingular-division':(76,20,29,4.4),
 'left-basal':(80,-56,-33,4.6), 'left-basal-lateral-pair':(105,-61,-53,3.9),
 'right-b1':(-87,132,-31,3.2), 'right-b2':(-106,98,-60,3.2), 'right-b3':(-105,76,30,3.4),
 'right-b4':(-132,32,29,3.1), 'right-b5':(-76,23,44,3.0),
 'right-b6':(-108,31,-70,3.3), 'right-b7':(-59,-73,-27,3.0), 'right-b8':(-94,-81,43,3.1),
 'right-b9':(-141,-77,-18,3.1), 'right-b10':(-114,-79,-75,3.1),
 'left-b1-b2':(81,131,-37,3.3),'left-b3':(105,78,28,3.2),
 'left-b4':(96,16,55,3.0),'left-b5':(90,-6,58,3.0),
 'left-b6':(112,25,-73,3.3),'left-b7-b8':(76,-75,44,3.1),
 'left-b9':(140,-77,-24,3.0),'left-b10':(110,-80,-78,3.1),
}
TREE={
 'trachea':('carina',),
 'carina':('right-main','left-main'),
 'right-main':('right-upper','intermedius'),
 'right-upper':('right-upper-pair','right-b3'),
 'right-upper-pair':('right-b1','right-b2'),
 'intermedius':('right-middle','right-lower'),
 'right-middle':('right-b4','right-b5'),
 'right-lower':('right-b6','right-basal'),
 'right-basal':('right-basal-medial-pair','right-basal-lateral-pair'),
 'right-basal-medial-pair':('right-b7','right-b8'),
 'right-basal-lateral-pair':('right-b9','right-b10'),
 'left-main':('left-upper','left-lower'),
 'left-upper':('left-superior-division','left-lingular-division'),
 'left-superior-division':('left-b1-b2','left-b3'),
 'left-lingular-division':('left-b4','left-b5'),
 'left-lower':('left-b6','left-basal'),
 'left-basal':('left-b7-b8','left-basal-lateral-pair'),
 'left-basal-lateral-pair':('left-b9','left-b10'),
}
SEGMENTS={
 'right-b1':('right-upper','apical'), 'right-b2':('right-upper','posterior'), 'right-b3':('right-upper','anterior'),
 'right-b4':('right-middle','lateral'), 'right-b5':('right-middle','medial'),
 'right-b6':('right-lower','superior'), 'right-b7':('right-lower','medial basal'),
 'right-b8':('right-lower','anterior basal'), 'right-b9':('right-lower','lateral basal'),
 'right-b10':('right-lower','posterior basal'),
 'left-b1-b2':('left-upper','apicoposterior'), 'left-b3':('left-upper','anterior'),
 'left-b4':('left-upper','superior lingular'), 'left-b5':('left-upper','inferior lingular'),
 'left-b6':('left-lower','superior'), 'left-b7-b8':('left-lower','anteromedial basal'),
 'left-b9':('left-lower','lateral basal'), 'left-b10':('left-lower','posterior basal')}
PARENT={child:parent for parent,children in TREE.items() for child in children}

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(a):
    n=sqrt(dot(a,a))
    return mul(a,1/n)
def lerp(a,b,t):return add(mul(a,1-t),mul(b,t))
def centre(k):return tuple(v*.001 for v in P[k][:3])
def width(k,inner):
    r=P[k][3]
    return .001*(r if inner else r+max(1.1,r*.26))
def project(a,d):return sub(a,mul(d,dot(a,d)))

def frames(k):
    here=centre(k); children=TREE.get(k,())
    if len(children)==2:
        a,b=(unit(sub(centre(c),here)) for c in children)
        d=unit(add(a,b))
    else:
        d=unit(sub(here,centre(PARENT[k]))) if k in PARENT else unit(sub(centre('carina'),here))
    aim=sub(centre(children[0]),centre(children[1])) if len(children)==2 else ((0.,0.,1.) if abs(d[2])<.85 else (1.,0.,0.))
    v=unit(project(aim,d)); u=cross(d,v)
    return d,u,v

def disc(k,inner):
    _,u,v=frames(k); p=centre(k); r=width(k,inner)
    return [add(p,add(mul(u,r*cos(2*pi*i/N)),mul(v,r*sin(2*pi*i/N)))) for i in range(N)]

def halves(ring):
    l=N//2
    chord=[lerp(ring[0],ring[l],i/l) for i in range(1,l)]
    return ring[:l+1]+chord[::-1],ring[l:]+ring[:1]+chord

def avg(ring):
    return tuple(sum(q[i] for q in ring)/len(ring) for i in range(3))

def align_circle(source,target):
    a=avg(source);b=avg(target)
    p=unit(sub(source[0],a))
    off=max(range(N),key=lambda i:dot(p,unit(sub(target[i],b))))
    return target[off:]+target[:off]

def interpolate_ring(a,b,c,t):
    x=avg(a); y=avg(b)
    return [add(c,lerp(sub(p,x),sub(q,y),t)) for p,q in zip(a,b)]

def regular(p,u,v,r):
    return [add(p,add(mul(u,r*cos(2*pi*i/N)),mul(v,r*sin(2*pi*i/N)))) for i in range(N)]

def bezier(a,b,c,d,t):
    s=1-t
    p=add(add(mul(a,s**3),mul(b,3*s*s*t)),add(mul(c,3*s*t*t),mul(d,t**3)))
    tangent=unit(add(add(mul(sub(b,a),s*s),mul(sub(c,b),2*s*t)),mul(sub(d,c),t*t)))
    return p,tangent

def arbor(inner=False):
    root=disc('trachea',inner)
    openings={}; edges={}
    incoming={'trachea':root}
    for k,children in TREE.items():
        ring=incoming[k]
        parent_axis,u,v=frames(k); pr=width(k,inner)
        for branch,(child,begin) in enumerate(zip(children,halves(disc(k,inner)) if len(children)==2 else (ring,))):
            end_axis=frames(child)[0]
            a=avg(begin); d=centre(child); span=dist(a,d)
            sideways=mul(v,1 if branch==0 else -1) if len(children)==2 else (0.,0.,0.)
            initial=unit(add(parent_axis,mul(sideways,.55)))
            b=add(a,mul(initial,span*.40)); c=sub(d,mul(end_axis,span*.33))
            tube=[begin]; transported=u; previous=begin
            for t in (.08,.16,.25,.36,.48,.60,.72,.83,.92):
                position,tangent=bezier(a,b,c,d,t)
                projected=project(transported,tangent)
                transported=unit(projected) if dot(projected,projected)>.03 else unit(project(v,tangent))
                v_now=cross(transported,tangent)
                if len(children)==2:
                    r=pr*.33+(width(child,inner)-pr*.33)*min(1.,max(0.,(t-.16)/.65))
                else:
                    r=pr+(width(child,inner)-pr)*t
                ring_now=align_circle(previous,regular(position,transported,v_now,r))
                if t<.17 and len(children)==2:
                    ring_now=interpolate_ring(begin,ring_now,position,t/.17)
                tube.append(ring_now)
                previous=ring_now
            target=align_circle(previous,disc(child,inner));tube.append(target)
            incoming[child]=target
            edges[(k,child)]=tube
            if child in SEGMENTS:
                openings[child]=target
    return edges,{'trachea':root,**openings}
