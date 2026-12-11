# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Adult bilateral lung chart in metres, x left, y superior, z anterior."""
from math import asin, cos, copysign, sin, pi, sqrt, exp

OBLIQUE_CENTRE={'right':(-.092,.018,0.),'left':(.093,.010,0.)}
OBLIQUE_NORMAL=[0.,.894427191,.447213595]
HORIZONTAL=.055
LOBES=(
 ('right_upper','right-upper-lobe',[.78,.49,.43,1.]),
 ('right_middle','right-middle-lobe',[.84,.60,.38,1.]),
 ('right_lower','right-lower-lobe',[.63,.42,.56,1.]),
 ('left_upper','left-upper-lobe',[.78,.49,.43,1.]),
 ('left_lower','left-lower-lobe',[.63,.42,.56,1.]))
# Vertical chart stations start on the raised diaphragmatic convexity and
# narrow toward the superior apex.
LEVELS=(
 (-.120,.17),(-.118,.44),(-.115,.69),(-.111,.88),(-.106,.99),
 (-.098,1.04),(-.084,1.07),(-.064,1.075),(-.040,1.045),(-.014,1.00),
 (.012,.93),(.038,.85),(.063,.76),(.088,.65),(.111,.51),(.131,.37),
 (.147,.24),(.156,.13),(.161,.058),(.1625,.014))


def radius(y):
    for (a,ra),(b,rb) in zip(LEVELS,LEVELS[1:]):
        if y<=b:
            return ra+(rb-ra)*max(0.,(y-a)/(b-a))
    return LEVELS[-1][1]


def point(side,y,theta,lateral=0.,basal=0.,superior=0.):
    sign=-1 if side=='right' else 1
    r=radius(y); height=(y+.120)/.2825
    u,v=cos(theta),sin(theta)
    centre=.100-.027*height+.009*height**4
    width=(.070 if sign<0 else .067)*r
    depth=(.094 if sign<0 else .092)*r
    x=sign*(centre+(width+lateral*r)*u)
    z=-.014-.012*height+(depth+lateral*r)*v
    root=exp(-((y-.012)/.047)**2-((z+.013)/.047)**2)
    x+=sign*(.007*max(0.,-u)**3+.022*root*max(0.,-u)**6)*r
    if sign>0:
        notch=exp(-((y-.002)/.034)**2-((z-.045)/.037)**2)
        x+=.026*notch*max(0.,-u)**2*r
        z-=.010*notch*max(0.,-u)*r
        z+=.014*exp(-((y+.030)/.021)**2)*max(0.,v)**3*r
    dome=.017*max(0.,1.-r*r)**1.5*exp(-((y+.123)/.018)**2)
    return (x,y+dome+basal*(1-height)**4+superior*height**4,z)


def angles(side):
    direction=-1 if side=='right' else 1
    return [direction*2*pi*i/96 for i in range(96)]


def envelope(side,lateral=0.,basal=0.,superior=0.):
    return [[point(side,y,t,lateral,basal,superior) for t in angles(side)] for y,_ in LEVELS]


def fissure_y(side,t,offset):
    lo,hi=-.101,.157
    threshold=OBLIQUE_CENTRE[side][1]+offset
    for _ in range(28):
        y=(lo+hi)*.5; p=point(side,y,t)
        if p[1]+.5*p[2]<threshold:
            lo=y
        else:
            hi=y
    return (lo+hi)*.5


def lower(side):
    angles_=angles(side)
    ends=[fissure_y(side,t,-.0006) for t in angles_]
    base=[-.120,-.118,-.115,-.111,-.106,-.098]
    return ([[point(side,y,t) for t in angles_] for y in base]+
            [[point(side,-.098+(end+.098)*i/22,t) for t,end in zip(angles_,ends)] for i in range(1,23)])


def upper(side):
    angles_=angles(side)
    starts=[max(fissure_y(side,t,.0006),HORIZONTAL+.0005 if side=='right' else -.2) for t in angles_]
    rims=[[point(side,y+(.131-y)*i/23,t) for t,y in zip(angles_,starts)] for i in range(24)]
    if side=='right':
        # The medial underside follows the two physical fissural planes across their kink.
        edge=rims[0]; centre_x=sum(p[0] for p in edge)/len(edge); centre_z=sum(p[2] for p in edge)/len(edge)
        floor=[]
        for rho in (.004,.22,.47,.72):
            ring=[]
            for x,_,z in edge:
                q=centre_x+rho*(x-centre_x); s=centre_z+rho*(z-centre_z)
                ring.append((q,max(HORIZONTAL+.0005,OBLIQUE_CENTRE[side][1]+.0006-.5*s),s))
            floor.append(ring)
        rims=floor+rims
    return rims+[[point(side,y,t) for t in angles_] for y in (.147,.156,.161,.1625)]


def middle():
    """Right anterior wedge using the same elliptical radial envelope as its neighbors."""
    def anterior(y):
        return point('right',y,pi/2)[2]
    def transverse(y,z):
        depth=.094*radius(y)
        origin=-.014-.012*((y+.120)/.2825)
        angle=asin(max(-.9997,min(.9997,(z-origin)/depth)))
        a=point('right',y,angle)[0]
        b=point('right',y,pi-angle)[0]
        return a,b
    rings=[]
    for z in (-.071,-.068,-.063,-.055,-.045,-.036,-.025,-.014,-.003,.009,.021,.032,.042,.051,.059,.066,.072,.076):
        lo=OBLIQUE_CENTRE['right'][1]+.00078-.5*z
        hi=HORIZONTAL-.00066
        if z>anterior(hi)-.0009:
            a,b=lo,hi
            for _ in range(27):
                mid=.5*(a+b)
                if anterior(mid)>z+.0009:
                    a=mid
                else:
                    b=mid
            hi=.5*(a+b)
        if hi-lo<.0013:
            continue
        ring=[]
        for i in range(96):
            theta=-2*pi*i/96
            yt=copysign(abs(sin(theta))**.23,sin(theta)); xt=copysign(abs(cos(theta))**.30,cos(theta))
            y=.5*(hi+lo)+.5*(hi-lo)*yt
            left,right=transverse(y,z)
            half=.5*(right-left)-.00065
            if z in (-.071,.076):half*=.65
            ring.append((.5*(left+right)+half*xt,y,z))
        rings.append(ring)
    return rings
