# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Conformal parietal wall paired with the actual underlying five lobar surfaces."""
from math import cos, exp, sin
from lung_chart import point,angles,LEVELS

# Positive outer support tissue, inward parietal surface, positive visceral
# lobar skin inside. The actual pleural compartment is between the latter two.
COSTAL_GAP=.0019
BASAL_EXTRA=.0052
FASCIAL_RADIAL=.0035

def skin(side,external):
    sign=-1 if side=='right' else 1
    rings=[]
    ys=sorted({y for y,_ in LEVELS}|{-.117,-.113,-.108,-.102,-.090,-.072,-.053,-.027,.000,.025,.052,.076,.101,.121,.140,.153,.159,.162})
    for y in ys:
        level=[]
        for theta in angles(side):
            px,py,pz=point(side,y,theta)
            low=exp(-((y+.106)/.021)**2)
            basal=low*(.72+.28*max(0.,-sin(theta)))
            gap=COSTAL_GAP+BASAL_EXTRA*basal
            grow=gap+(FASCIAL_RADIAL if external else 0.)
            inferior=(.009 if external else .005)*exp(-((y+.120)/.031)**2)
            superior=(.0105 if external else .0055)*exp(-((y-.1625)/.027)**2)
            level.append((px+sign*grow*cos(theta),py-inferior+superior,pz+grow*sin(theta)))
        rings.append(level)
    return rings
