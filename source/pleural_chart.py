# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Paired parietal and visceral pleural sheets in the native lung coordinate frame."""
from math import cos, exp, pi, sin
from lung_chart import point

def layer(side,cavity=False,window=None,sector=False):
    # Space is closed by actual medial and terminal reflection strips. The
    # measured paired lateral sheets follow a common registered polar chart.
    physical_low,physical_high=window if window else (-.137,.153)
    low,high=physical_low,physical_high
    if cavity:
        low+=.0011; high-=.0011
    candidates=(-.137,-.133,-.128,-.122,-.116,-.110,-.102,-.093,-.077,-.057,-.035,-.011,
                .017,.044,.070,.092,.110,.125,.137,.145,.150,.153)
    end_samples=[physical_low+i*.00125 for i in range(1,12)]+[physical_high-i*.00125 for i in range(1,12)]
    ordered=sorted(set(round(y,7) for y in (*candidates,*end_samples)))
    levels=[low,*[y for y in ordered if low+.00055<y<high-.00055],high]
    sign=-1 if side=='right' else 1
    initial_reach=2.42
    n=39
    slots=list(range(7,17)) if sector else list(range(n))
    centre_slot=.5*(slots[0]+slots[-1])
    rings=[]
    for y in levels:
        sample=max(-.109,min(.151,y))
        fraction=min(1.,(y-physical_low)/.014,(physical_high-y)/.014)
        reach=.018+initial_reach*fraction*fraction*(3-2*fraction)
        if cavity:
            reach=max(.007,reach-.012)
        ring=[]
        for outer in (True,False):
            order=slots if outer else slots[::-1]
            full_reach=.018+initial_reach-(.012 if cavity else 0.)
            centre_angle=-full_reach+2*full_reach*centre_slot/(n-1)
            for i in order:
                theta=centre_angle+2*reach*(i-centre_slot)/(n-1)
                px,py,pz=point(side,sample,theta)
                # Basal pleural reflection extends down from the diaphragmatic
                # lobe margin, with extra posterolateral room.
                recess=exp(-((y+.126)/.0175)**2)*(.80+.20*max(0.,-sin(theta)))
                baseline=.0012+max(0.,-.109-y)*.10
                separation=.00185+.0062*recess
                cover=baseline+separation if outer else baseline
                if cavity:
                    cover+=-.00069 if outer else .00069
                ring.append((px+sign*cover*cos(theta),y,pz+cover*sin(theta)))
        if side=='right':
            ring.reverse()
        rings.append(ring)
    return rings
